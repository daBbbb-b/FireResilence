"""L4-METHOD-011 per-unit ignition line (Line B): kernels.

Ignitions are drawn inside each unit and run on the same shared fire proxy,
60-m road-contact rule and candidate gateways as Line A. Outcomes are the
unit's own road nodes. Conditional topological proxies only: gateways are not
verified safe exits and nothing here is an evacuation or fire forecast.
"""

from __future__ import annotations

from collections.abc import Hashable, Sequence
from dataclasses import dataclass
import json
from pathlib import Path

import networkx as nx
import numpy as np
import shapely
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

from src.road_exposure import RoadExposureIndex, _edge_geometry


ENTROPY = 20261102
MAX_K = 32
K_PREFIXES = (8, 10, 16, 32)
V2_HAZARD_WEIGHTS = {
    "Moderate": 1.0, "High": 2.0, "Very High": 2.0,
    "NonWildland": 0.1, "Outside mapped zones": 0.1,
}
FAR_FACTOR = 1.25
STRICT_OD_SAMPLE = 100


def load_v2_square(path: Path):
    """Read only the square polygon from one V2 explorer asset wrapper."""
    content = Path(path).read_text(encoding="utf-8")
    prefix = "window.receiveCommunity("
    if not content.startswith(prefix) or not content.endswith(");"):
        raise ValueError(f"Unrecognised V2 explorer asset wrapper: {path}")
    data = json.loads(content[len(prefix):-2])
    if data.get("GEOID") != Path(path).stem:
        raise ValueError(f"Asset grid ID mismatch: {path}")
    return shapely.geometry.shape(data["community"]["features"][0]["geometry"])


def parse_grid_id(grid_id: str) -> tuple[int, int]:
    parts = grid_id.split("_")
    if len(parts) != 3 or parts[0] != "G1500":
        raise ValueError(f"Not a V2 grid id: {grid_id}")
    return int(parts[1]), int(parts[2])


def weighted_permutation(weights: np.ndarray, col: int, row: int,
                         entropy: int = ENTROPY) -> np.ndarray:
    """Weighted order without replacement (Efraimidis-Spirakis keys u**(1/w)).

    Deterministic from (entropy, col, row); the first K entries are the
    nested K-prefix. Weights must be positive and finite.
    """
    w = np.asarray(weights, dtype=np.float64)
    if w.ndim != 1 or len(w) == 0 or not np.isfinite(w).all() or (w <= 0).any():
        raise ValueError("Ignition weights must be positive and finite")
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([entropy, col, row])))
    u = rng.random(len(w))
    keys = np.log(u) / w  # monotone in u**(1/w); larger is earlier
    return np.argsort(-keys, kind="stable")


def hazard_class_of_points(x: np.ndarray, y: np.ndarray, lra_polygons: Sequence,
                           lra_classes: Sequence[str], sra_polygons: Sequence,
                           sra_classes: Sequence[str]) -> np.ndarray:
    """LRA first, SRA second, else 'Outside mapped zones' (V2 class names)."""
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    out = np.full(len(x), "Outside mapped zones", dtype=object)
    assigned = np.zeros(len(x), dtype=bool)
    for polygons, classes in ((lra_polygons, lra_classes), (sra_polygons, sra_classes)):
        for polygon, name in zip(polygons, classes, strict=True):
            hit = shapely.contains_xy(polygon, x, y) & ~assigned
            out[hit] = name
            assigned |= hit
    return out


def class_weights(classes: np.ndarray, table: dict[str, float] = V2_HAZARD_WEIGHTS) -> np.ndarray:
    return np.asarray([table[c] for c in classes], dtype=np.float64)


@dataclass(frozen=True)
class NetworkArrays:
    """Fixed arc/node arrays aligned with the METHOD-004 contact index."""

    node_ids: tuple[Hashable, ...]
    node_pos: dict
    src: np.ndarray
    dst: np.ndarray
    length: np.ndarray
    exits: np.ndarray  # node positions of the candidate gateways
    x: np.ndarray
    y: np.ndarray


def build_network_arrays(graph: nx.MultiDiGraph, index: RoadExposureIndex,
                         exits: Sequence[Hashable]) -> NetworkArrays:
    node_pos = {n: i for i, n in enumerate(index.node_ids)}
    src = np.fromiter((node_pos[u] for u, _, _ in index.edge_ids), dtype=np.int64,
                      count=len(index.edge_ids))
    dst = np.fromiter((node_pos[v] for _, v, _ in index.edge_ids), dtype=np.int64,
                      count=len(index.edge_ids))
    length = np.fromiter(
        (float(graph.edges[u, v, k].get("length", np.nan)) for u, v, k in index.edge_ids),
        dtype=np.float64, count=len(index.edge_ids))
    if not np.isfinite(length).all() or (length <= 0).any():
        raise ValueError("Every directed arc needs a positive finite length")
    ex = np.asarray(sorted(node_pos[e] for e in exits), dtype=np.int64)
    x = np.fromiter((float(graph.nodes[n]["x"]) for n in index.node_ids), dtype=np.float64,
                    count=len(index.node_ids))
    y = np.fromiter((float(graph.nodes[n]["y"]) for n in index.node_ids), dtype=np.float64,
                    count=len(index.node_ids))
    return NetworkArrays(index.node_ids, node_pos, src, dst, length, ex, x, y)


def _dedupe_min(src: np.ndarray, dst: np.ndarray, w: np.ndarray, n: int):
    """Keep the shortest of parallel arcs: csr duplicates would otherwise sum."""
    if len(src) == 0:
        return src, dst, w
    keys = src.astype(np.int64) * n + dst
    order = np.lexsort((w, keys))
    keys_sorted = keys[order]
    first = np.ones(len(order), dtype=bool)
    first[1:] = keys_sorted[1:] != keys_sorted[:-1]
    sel = order[first]
    return src[sel], dst[sel], w[sel]


def exit_distances(net: NetworkArrays, failed_edge: np.ndarray,
                   failed_node: np.ndarray) -> np.ndarray:
    """Shortest directed distance from every node to a surviving gateway.

    inf means no directed path; a failed node is inf. Failed arcs and arcs
    touching failed nodes are removed; failed gateways are not sources.
    """
    n = len(net.node_ids)
    keep = ~failed_edge & ~failed_node[net.src] & ~failed_node[net.dst]
    s, d, w = _dedupe_min(net.src[keep], net.dst[keep], net.length[keep], n)
    sources = net.exits[~failed_node[net.exits]]
    if len(sources) == 0:
        return np.full(n, np.inf)
    reverse = csr_matrix((w, (d, s)), shape=(n, n))
    dist = dijkstra(reverse, directed=True, indices=sources, min_only=True)
    dist = np.asarray(dist, dtype=np.float64)
    dist[failed_node] = np.inf
    return dist


@dataclass(frozen=True)
class UnitNodes:
    """Origin nodes of one unit and its strict-inside subgraph."""

    grid_id: str
    nodes: np.ndarray            # node positions strictly covered by the square
    strict_edges: np.ndarray     # arc positions with both ends and geometry inside
    od_sample: np.ndarray        # <= STRICT_OD_SAMPLE node positions for V2-style OD


def unit_nodes(net: NetworkArrays, graph: nx.MultiDiGraph, index: RoadExposureIndex,
               square, grid_id: str, entropy: int = ENTROPY) -> UnitNodes:
    inside = shapely.covers(square, shapely.points(net.x, net.y))
    nodes = np.flatnonzero(inside)
    both = inside[net.src] & inside[net.dst]
    candidates = np.flatnonzero(both)
    kept = []
    for position in candidates.tolist():
        geometry, _ = _edge_geometry(graph, index.edge_ids[position])
        if shapely.covers(square, geometry):
            kept.append(position)
    col, row = parse_grid_id(grid_id)
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([entropy, 7, col, row])))
    if len(nodes) > STRICT_OD_SAMPLE:
        sample = np.sort(rng.choice(nodes, size=STRICT_OD_SAMPLE, replace=False))
    else:
        sample = nodes.copy()
    return UnitNodes(grid_id, nodes, np.asarray(kept, dtype=np.int64), sample)


@dataclass(frozen=True)
class UnitBaseline:
    unit: UnitNodes
    d0: np.ndarray               # exit distance of each unit node (inf if none)
    access0: np.ndarray          # bool per unit node: baseline-accessible
    strict_baseline: dict        # {"pairs": [(i, j)], "d0": array} on local ids


def strict_distances(net: NetworkArrays, unit: UnitNodes, failed_edge: np.ndarray,
                     failed_node: np.ndarray) -> np.ndarray:
    """Directed distances among the OD sample on the strict-inside subgraph."""
    pos = {int(n): i for i, n in enumerate(unit.nodes)}
    m = len(unit.nodes)
    e = unit.strict_edges
    keep = ~failed_edge[e] & ~failed_node[net.src[e]] & ~failed_node[net.dst[e]]
    e = e[keep]
    s = np.fromiter((pos[int(v)] for v in net.src[e]), dtype=np.int64, count=len(e))
    d = np.fromiter((pos[int(v)] for v in net.dst[e]), dtype=np.int64, count=len(e))
    s, d, w = _dedupe_min(s, d, net.length[e], m)
    graph = csr_matrix((w, (s, d)), shape=(m, m))
    sample_local = np.asarray([pos[int(v)] for v in unit.od_sample], dtype=np.int64)
    out = dijkstra(graph, directed=True, indices=sample_local)
    out = np.asarray(out, dtype=np.float64)[:, sample_local]
    dead = failed_node[unit.od_sample]
    out[dead, :] = np.inf
    out[:, dead] = np.inf
    return out


def build_unit_baseline(net: NetworkArrays, unit: UnitNodes) -> UnitBaseline:
    none_e = np.zeros(len(net.src), dtype=bool)
    none_n = np.zeros(len(net.node_ids), dtype=bool)
    d_all = exit_distances(net, none_e, none_n)
    d0 = d_all[unit.nodes]
    access0 = np.isfinite(d0)
    base = strict_distances(net, unit, none_e, none_n)
    np.fill_diagonal(base, np.inf)
    reach = np.isfinite(base)
    return UnitBaseline(unit, d0, access0, {"d0": base, "reach": reach})


def evaluate_snapshot(net: NetworkArrays, base: UnitBaseline, failed_edge: np.ndarray,
                      failed_node: np.ndarray, dist_all: np.ndarray | None = None) -> dict:
    """Metrics for one failure mask in the unit's own square (fixed baseline)."""
    unit = base.unit
    if dist_all is None:
        dist_all = exit_distances(net, failed_edge, failed_node)
    d1 = dist_all[unit.nodes]
    n0 = int(base.access0.sum())
    failed_here = failed_node[unit.nodes]
    burned = int((base.access0 & failed_here).sum())
    intact = base.access0 & ~failed_here
    n_intact = int(intact.sum())
    still = intact & np.isfinite(d1)
    cut = int((intact & ~np.isfinite(d1)).sum())
    d0_mean = float(base.d0[base.access0].mean()) if n0 else float("nan")
    if still.any():
        d1_mean = float(d1[still].mean())
        ratio = float((d1[still] / base.d0[still]).mean())
        far = int((d1[still] > FAR_FACTOR * base.d0[still]).sum())
    else:
        d1_mean = ratio = float("nan")
        far = 0
    share_far = (far + cut) / n_intact if n_intact else float("nan")
    strict = strict_distances(net, unit, failed_edge, failed_node)
    reach0 = base.strict_baseline["reach"]
    d0s = base.strict_baseline["d0"]
    pairs = int(reach0.sum())
    if pairs:
        alive = reach0 & np.isfinite(strict)
        conn = float(alive.sum() / pairs)
        eff = float(np.minimum(1.0, d0s[alive] / np.maximum(strict[alive], 1e-9)).sum() / pairs)
    else:
        conn = eff = float("nan")
    return {
        "n_unit_nodes": int(len(unit.nodes)),
        "n_baseline_accessible": n0,
        "burned_origins": burned,
        "intact_origins": n_intact,
        "route_cut_origins": cut,
        "burn_frac": burned / n0 if n0 else float("nan"),
        "cut_frac": cut / n0 if n0 else float("nan"),
        "loss_frac": (burned + cut) / n0 if n0 else float("nan"),
        "cut_given_intact": cut / n_intact if n_intact else float("nan"),
        "exit_d0_mean_m": d0_mean,
        "exit_d1_mean_m": d1_mean,
        "exit_ratio_mean": ratio,
        "share_far_or_cut": share_far,
        "strict_pairs": pairs,
        "strict_connectivity": conn,
        "strict_efficiency": eff,
    }
