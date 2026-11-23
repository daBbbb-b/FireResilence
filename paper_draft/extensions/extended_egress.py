"""V4 egress indicators with a configurable horizon, wind set, fire variant and protected corridors.

The network, exits, origin populations and the four indicators are those of
experiment_v4/src/run_dynamic_egress.py (its functions are imported, not copied). Added here:

- `--horizon` and `--step`: evaluate snapshots beyond 120 minutes when the fires were simulated longer;
- `--winds`, `--suffix`, `--arrivals`: other wind profiles or treated-fuel fires;
- `--protect FILE [--protect-nodes]`: road corridors that fire cannot close (and, optionally, their end junctions);
- population columns per snapshot: residents at origins closed by fire (`pop_closed`) and residents
  without a route that stays open long enough (`pop_unsafe`, which includes the closed origins).

With the default arguments and `--resample-missing` the four indicators equal the V4 tables.

    python paper_draft/extensions/extended_egress.py --resample-missing --out OUT

`load_context`, `local_network` and `fire_rows` are also used by regional_egress.py, which evaluates every
square's network under fires that started anywhere.
"""
import argparse
import csv
import json
from pathlib import Path
import sys

import geopandas as gpd
import numpy as np
from shapely import reverse
from shapely.geometry import Point
from shapely.ops import substring

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "experiment_v4"))
from src.line_b import load_v2_square  # noqa: E402
from src.road_exposure import load_road_exposure_index  # noqa: E402
from src.run_dynamic_egress import contacts, distances, latest_departures, measures, save, speed  # noqa: E402

COLUMNS = ["minute", "safety", "connectivity", "reliability", "efficiency", "origin_count", "baseline_od_count",
           "pop_total", "pop_closed", "pop_unsafe", "n_closed", "n_unsafe"]


def closure(flat, lookup, horizon):
    rows, pixels, size = lookup
    result = np.full(size, np.inf)
    np.minimum.at(result, rows, flat[pixels])
    result[result > horizon] = np.inf
    return result


def load_context(root, gateways_path, population_path, contacts_path=None):
    """Road network, contact index, exits and origin populations shared by all squares."""
    with population_path.open() as f:
        populations = {}
        for row in csv.DictReader(f):
            populations.setdefault(row["grid_id"], []).append((int(row["node_id"]), float(row["population"])))
    gateways = {r["grid_id"]: r["exits"] for r in json.loads(gateways_path.read_text())}
    idx = load_road_exposure_index(contacts_path or root / "roads/fire_contacts_60m.npz")
    roads = gpd.read_file(root / "roads/osm_drive_5km.gpkg", layer="edges",
                          ignore_geometry=True).set_index(["u", "v", "key"]).loc[list(idx.edge_ids)]
    velocity = roads.maxspeed.map(speed)
    velocity = velocity.fillna(velocity.groupby(roads.highway).transform("median")).fillna(velocity.median())
    travel0 = np.maximum(roads.length.to_numpy() * .06 / velocity.to_numpy(), 1e-8)
    ni = {int(n): i for i, n in enumerate(idx.node_ids)}
    ei = {tuple(map(int, e)): i for i, e in enumerate(idx.edge_ids)}
    u0, v0 = (np.array([ni[int(e[j])] for e in idx.edge_ids]) for j in (0, 1))
    geometry = gpd.read_file(root / "roads/osm_drive_5km.gpkg", layer="edges").to_crs(26910).set_index(["u", "v", "key"]).geometry
    geometry = geometry.loc[list(idx.edge_ids)]
    points = gpd.read_file(root / "roads/osm_drive_5km.gpkg", layer="nodes").to_crs(26910).set_index("osmid").geometry
    return dict(root=root, populations=populations, gateways=gateways, idx=idx, travel0=travel0, ni=ni, ei=ei,
                u0=u0, v0=v0, geometry=geometry, points=points)


def local_network(ctx, grid):
    """The strict-local network of one square with its boundary exits, as in V4."""
    idx, ni, ei, u0, v0, geometry, points = (ctx[k] for k in ("idx", "ni", "ei", "u0", "v0", "geometry", "points"))
    origins, pop = map(np.array, zip(*ctx["populations"][grid]))
    origins = np.array([ni[int(n)] for n in origins])
    exits = ctx["gateways"].get(grid, [])
    sinks = np.arange(len(ni), len(ni) + len(exits))
    extra = [(ei[a["u"], a["v"], a["key"]], q, a["fraction_from_u"])
             for q, e in zip(sinks, exits) for a in e["approaches"]]
    edge = np.array([i for i, _, _ in extra], dtype=int)
    u = np.r_[u0, u0[edge]]
    v = np.r_[v0, [q for _, q, _ in extra]].astype(int)
    travel = np.r_[ctx["travel0"], np.maximum(1e-8, ctx["travel0"][edge] * [f for _, _, f in extra])]

    square = load_v2_square(ctx["root"] / "squares" / f"{grid}.js")
    local = {node: i for i, node in enumerate(origins)}
    candidate = np.flatnonzero(np.isin(u0, origins) & np.isin(v0, origins))
    strict = candidate[geometry.iloc[candidate].covered_by(square).to_numpy()]
    prefixes = []
    for j, (e, q, fraction) in enumerate(extra):
        if u0[e] not in local:
            continue
        line = geometry.iloc[e]
        a = points.loc[int(idx.edge_ids[e][0])]
        if Point(line.coords[-1]).distance(a) < Point(line.coords[0]).distance(a):
            line = reverse(line)
        if square.buffer(1e-6).covers(substring(line, 0, fraction, normalized=True)):
            prefixes.append(len(u0) + j)
    local_edges = np.r_[strict, np.array(prefixes, dtype=int)]
    original_ids = np.r_[strict, edge[np.array(prefixes, dtype=int) - len(u0)]]
    local_sinks = np.arange(len(origins), len(origins) + len(sinks))
    u_l = np.array([local[u[i]] for i in local_edges], dtype=int)
    v_l = np.array([local[v[i]] if v[i] in local else len(origins) + v[i] - len(ni) for i in local_edges], dtype=int)
    travel_l = travel[local_edges]
    count = len(origins) + len(sinks)
    incoming = [[] for _ in range(count)]
    for i, node in enumerate(v_l):
        incoming[node].append(i)
    sources = np.arange(len(origins))
    ec = contacts([idx.edge_cell_indices[i] for i in original_ids])
    nc = contacts([idx.node_cell_indices[i] for i in origins])
    baseline = distances(u_l, v_l, travel_l, np.ones(len(u_l), dtype=bool), local_sinks, count)[:, sources]
    return dict(origins=origins, pop=pop, n_sinks=len(sinks), u_l=u_l, v_l=v_l, travel_l=travel_l,
                local_sinks=local_sinks, count=count, incoming=incoming, sources=sources, ec=ec, nc=nc,
                baseline=baseline, original_ids=original_ids,
                pixels=np.unique(np.r_[ec[1], nc[1]]))


def fire_rows(net, flat, horizon, snapshots, open_edges=None, open_nodes=None):
    """Indicator rows (COLUMNS) of one fire on one square's network."""
    origins, pop, baseline, sources = net["origins"], net["pop"], net["baseline"], net["sources"]
    u_l, v_l, travel_l, local_sinks, count = net["u_l"], net["v_l"], net["travel_l"], net["local_sinks"], net["count"]
    edge_close = closure(flat, net["ec"], horizon)
    node_close = closure(flat, net["nc"], horizon)
    if open_edges is not None:
        edge_close[open_edges] = np.inf
    if open_nodes is not None:
        node_close[open_nodes] = np.inf
    closed_at = node_close.copy()
    node_close = np.r_[node_close, np.full(net["n_sinks"], np.inf)]
    latest = latest_departures(u_l, v_l, travel_l, edge_close, node_close, local_sinks, net["incoming"])[sources]
    cached, rows = {}, []
    for t in snapshots:
        if t == 0:
            current = baseline
            safe = np.isfinite(baseline).any(axis=0)
            closed = np.zeros(len(origins), dtype=bool)
        else:
            available = (edge_close > t) & (node_close[u_l] > t) & (node_close[v_l] > t)
            key = int(available.sum())
            if key not in cached:
                cached[key] = distances(u_l, v_l, travel_l, available, local_sinks, count)[:, sources]
            current = cached[key]
            safe = latest > t
            closed = closed_at <= t
        rows.append([t, safe.mean(), *measures(baseline, current, pop), len(origins), np.isfinite(baseline).sum(),
                     pop.sum(), pop[closed].sum(), pop[~safe].sum(), int(closed.sum()), int((~safe).sum())])
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    v4 = REPO / "experiment_v4"
    p.add_argument("--data", type=Path, default=v4 / "data")
    p.add_argument("--gateways", type=Path, default=v4 / "output/square_boundary_gateways/gateways.json")
    p.add_argument("--population", type=Path, default=v4 / "output/square_origin_population/node_population.csv")
    p.add_argument("--arrivals", type=Path, help="folder with <square>_r<rank>_<wind>_<suffix>.npz")
    p.add_argument("--suffix", default="W")
    p.add_argument("--winds", default="diablo,onshore")
    p.add_argument("--horizon", type=int, default=120)
    p.add_argument("--step", type=int, default=10)
    p.add_argument("--ranks", default="1-32")
    p.add_argument("--grids", default="", help="comma-separated squares; default all")
    p.add_argument("--resample-missing", action="store_true")
    p.add_argument("--protect", type=Path, help='JSON {"square": [[osm_u, osm_v], ...]}')
    p.add_argument("--protect-nodes", action="store_true")
    p.add_argument("--contacts", type=Path, help="contact index for another closure distance (build_contact_index.py); default 60 m")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()

    root = args.data
    arrivals = args.arrivals or root / "fires/arrivals"
    winds = args.winds.split(",")
    first, last = map(int, args.ranks.split("-"))
    ranks = range(first, last + 1)
    wanted = set(args.grids.split(",")) if args.grids else None
    protected = json.loads(args.protect.read_text()) if args.protect else {}
    args.out.mkdir(parents=True, exist_ok=True)
    ctx = load_context(root, args.gateways, args.population, args.contacts)

    # Same reuse rule and random stream as V4: squares with fewer than 32 ignitions reuse complete pairs.
    files = {}
    rng = np.random.default_rng(20261106)
    draws = [["grid_id", "ignition_rank", "source_ignition_rank", "resampled"]]
    for grid in sorted(ctx["populations"]):
        path = {(r, w): arrivals / f"{grid}_r{r:02d}_{w}_{args.suffix}.npz" for r in ranks for w in winds}
        paired = [r for r in ranks if all(path[r, w].is_file() for w in winds)]
        if args.resample_missing:
            if not paired:
                raise ValueError(f"{grid}: no complete ignition for winds {winds}")
            source = {r: r if r in paired else int(rng.choice(paired)) for r in ranks}
        else:
            source = {r: r for r in paired}
        files[grid] = [(r, w, source[r], path[source[r], w]) for r in source for w in winds]
        draws.extend((grid, r, s, r != s) for r, s in source.items())
    save(args.out / "ignition_draws.csv", draws)
    snapshots = range(0, args.horizon + 1, args.step)
    idx = ctx["idx"]

    for grid, cases in files.items():
        if wanted is not None and grid not in wanted:
            continue
        target = args.out / f"{grid}.csv"
        if target.exists() or not cases:
            continue
        net = local_network(ctx, grid)

        # Protected corridors: every directed edge between the two junctions, inside this square.
        pairs = {frozenset(map(int, pair)) for pair in protected.get(grid, [])}
        open_edges = np.array([frozenset((int(idx.edge_ids[i][0]), int(idx.edge_ids[i][1]))) in pairs
                               for i in net["original_ids"]], dtype=bool)
        corridor_nodes = {n for pair in pairs for n in pair}
        open_nodes = np.array([int(idx.node_ids[g]) in corridor_nodes for g in net["origins"]], dtype=bool)

        rows = [["grid_id", "ignition_rank", "source_ignition_rank", "wind", *COLUMNS, "protected_edges",
                 "protected_nodes"]]
        completed = {}
        for rank, wind, source_rank, path in cases:
            if path not in completed:
                with np.load(path) as fire:
                    flat = fire["arrival_min"].ravel()
                completed[path] = fire_rows(net, flat, args.horizon, snapshots, open_edges,
                                            open_nodes if args.protect_nodes else None)
            rows.extend([grid, rank, source_rank, wind, *row, int(open_edges.sum()), int(open_nodes.sum())]
                        for row in completed[path])
        save(target, rows)
        print(f"{grid}: {len(rows) - 1} rows", flush=True)


if __name__ == "__main__":
    main()
