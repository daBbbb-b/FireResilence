"""Intersection graph preparation and minimum-weight sparse directed routing."""
from __future__ import annotations

import json

import geopandas as gpd
import networkx as nx
import numpy as np
import osmnx as ox
import pandas as pd
import shapely
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

from .common import atomic_json, log, path, utc_now


def parquet_safe(frame):
    """Retain heterogeneous OSM attributes losslessly as JSON strings."""
    frame = frame.copy()
    for column in frame.columns:
        if column != frame.geometry.name and frame[column].dtype == object:
            if frame[column].map(lambda v: isinstance(v, (list, tuple, dict))).any():
                frame[column] = frame[column].map(lambda v: json.dumps(v, default=str))
    return frame


def export_master(g):
    nodes, edges = ox.graph_to_gdfs(g)
    parquet_safe(nodes).to_parquet(path("data/processed/networks/master_nodes.parquet"))
    parquet_safe(edges).to_parquet(path("data/processed/networks/master_edges.parquet"))


def configure_osm(cfg):
    ox.settings.cache_folder = path("temp/osm")
    ox.settings.data_folder = path("data/raw/osm")
    ox.settings.logs_folder = path("temp/osm")
    ox.settings.imgs_folder = path("temp/osm")
    ox.settings.use_cache = True
    ox.settings.log_console = True
    ox.settings.log_file = False
    ox.settings.requests_timeout = cfg["overpass_timeout_s"]
    ox.settings.overpass_url = cfg["overpass_url"]


def graph_audit(g):
    return {"nodes": len(g), "directed_edges": g.number_of_edges(),
            "weak_components": nx.number_weakly_connected_components(g),
            "strong_components": nx.number_strongly_connected_components(g),
            "directed_length_m": sum(d["length"] for *_, d in g.edges(data=True))}


def master_graph(cfg, communities):
    target = path("data/processed/networks/master.graphml")
    configure_osm(cfg)
    if target.exists():
        source = json.loads(path("data/raw/osm/driving_simplified.source.json").read_text(encoding="utf-8"))
        downloaded = gpd.GeoSeries([shapely.from_wkt(source["download_polygon_wkt"])], crs=4326).to_crs(cfg["crs"]).iloc[0]
        if not downloaded.covers(shapely.union_all(communities.geometry.array)):
            raise RuntimeError("Cached OSM download does not cover all study squares; a new regional graph is needed")
        g = ox.load_graphml(target, node_dtypes={"is_intersection": lambda v: str(v).lower() == "true"})
        if not path("data/processed/networks/master_edges.parquet").exists():
            export_master(g)
        audit_file = path("data/processed/networks/consolidation_audit.json")
        if not audit_file.exists():
            raw_meta = json.loads(path("data/raw/osm/driving_simplified.source.json").read_text(encoding="utf-8"))
            atomic_json(audit_file, {"before": raw_meta["audit"], "after": graph_audit(g),
                        "tolerance_radius_m": cfg["intersection_tolerance_m"],
                        "length_policy": "Post-consolidation full projected edge geometry length"})
        return g
    raw = path("data/raw/osm/driving_simplified.graphml")
    if raw.exists():
        g = ox.load_graphml(raw)
    else:
        # Add a collar so regional download clipping does not remove local intersections.
        region = shapely.union_all(communities.geometry.array).buffer(cfg["buffer_m"] + 500)
        polygon = gpd.GeoSeries([region], crs=cfg["crs"]).to_crs(4326).iloc[0]
        g = ox.graph_from_polygon(polygon, network_type="drive", simplify=True,
                                  retain_all=True, truncate_by_edge=True)
        ox.save_graphml(g, raw)
        atomic_json(raw.with_suffix(".source.json"), {
            "provider": "OpenStreetMap contributors / Overpass", "url": cfg["overpass_url"],
            "retrieved_utc": utc_now(), "osmnx_version": ox.__version__,
            "network_type": "drive", "retain_all": True,
            "download_polygon_wkt": polygon.wkt, "audit": graph_audit(g)})
    g = ox.project_graph(g, to_crs=cfg["crs"])
    before = graph_audit(g)
    # OSMnx takes a buffer RADIUS: 5 m merges topologically connected clusters
    # whose node buffers overlap (about 10 m); chains may form larger clusters.
    g = ox.consolidate_intersections(g, tolerance=cfg["intersection_tolerance_m"],
                                     rebuild_graph=True, dead_ends=True, reconnect_edges=True)
    counts = ox.stats.count_streets_per_node(g)
    for n, d in g.nodes(data=True):
        d["is_intersection"] = bool(counts[n] >= 3)
        d["street_count"] = int(counts[n])
    for u, v, k, d in g.edges(keys=True, data=True):
        if "geometry" not in d:
            d["geometry"] = shapely.LineString([(g.nodes[u]["x"], g.nodes[u]["y"]),
                                                (g.nodes[v]["x"], g.nodes[v]["y"])])
        # Reconnected junction centroids slightly change lengths. Use the full
        # post-consolidation polyline, never endpoint straight-line distance.
        d["length"] = float(d["geometry"].length)
        d["edge_id"] = f"{u}:{v}:{k}"
    after = graph_audit(g)
    if any(d["length"] <= 0 for *_, d in g.edges(data=True)):
        raise RuntimeError("Zero/negative edge length after intersection consolidation")
    ox.save_graphml(g, target)
    export_master(g)
    atomic_json(path("data/processed/networks/consolidation_audit.json"), {
        "before": before, "after": after, "tolerance_radius_m": cfg["intersection_tolerance_m"],
        "length_policy": "Post-consolidation full projected edge geometry length",
        "note": "Consolidation contracts junction interiors; minor length and SCC changes require inspection."})
    log(f"Master graph ready: {after}")
    return g


def sparse_graph(nodes, edges, failed_nodes=None, failed_edges=None):
    """Collapse parallel edges by MINIMUM, not scipy's default duplicate sum."""
    ids = list(nodes.index)
    lookup = {int(n): i for i, n in enumerate(ids)}
    valid = np.ones(len(edges), dtype=bool)
    if failed_edges is not None:
        valid &= ~failed_edges
    if failed_nodes is not None:
        blocked = set(nodes.index[np.asarray(failed_nodes)])
        valid &= ~edges.u.isin(blocked).to_numpy() & ~edges.v.isin(blocked).to_numpy()
    e = edges.loc[valid, ["u", "v", "length"]].groupby(["u", "v"], as_index=False).length.min()
    rows = e.u.map(lookup).to_numpy(dtype=np.int32)
    cols = e.v.map(lookup).to_numpy(dtype=np.int32)
    matrix = csr_matrix((e.length.to_numpy(), (rows, cols)), shape=(len(ids), len(ids)))
    return matrix, lookup


def distance_matrix(matrix, origin_indices, destination_indices, chunk_size=64):
    out = np.empty((len(origin_indices), len(destination_indices)), dtype=np.float64)
    for first in range(0, len(origin_indices), chunk_size):
        idx = origin_indices[first:first + chunk_size]
        out[first:first + len(idx)] = dijkstra(matrix, directed=True, indices=idx)[:, destination_indices]
    return out


def internal_network_frames(square, master_nodes, master_edges):
    footprint = square
    # Both endpoints being inside is insufficient: a curved road can leave
    # and re-enter the square. Retain only geometries fully covered by it.
    idx = master_edges.sindex.query(footprint, predicate="intersects")
    edges = master_edges.iloc[idx].copy().reset_index()
    edges = edges.loc[edges.geometry.covered_by(footprint)].copy()
    ids = set(edges.u) | set(edges.v)
    nodes = master_nodes.loc[master_nodes.index.isin(ids)].copy().sort_index()
    # Keep every original intersection inside the square, including ones that
    # become isolated when all their roads leave the square. Do not manufacture
    # new intersections at boundary cuts.
    x0, y0, x1, y1 = footprint.bounds
    inside = ((master_nodes.x >= x0) & (master_nodes.x < x1)
              & (master_nodes.y >= y0) & (master_nodes.y < y1))
    internal = master_nodes.index[inside & master_nodes.is_intersection.astype(bool)]
    nodes = master_nodes.loc[master_nodes.index.isin(ids | set(internal))].copy().sort_index()
    nodes["is_origin"] = nodes.index.isin(internal)
    nodes["is_destination"] = nodes.is_origin
    return nodes, edges


def local_network(cfg, community, master_nodes, master_edges):
    geoid = community.GEOID
    folder = path(f"data/processed/grid1500/networks/{geoid}")
    folder.mkdir(exist_ok=True)
    nodes, edges = internal_network_frames(community.geometry, master_nodes, master_edges)
    matrix, lookup = sparse_graph(nodes, edges)
    origins = nodes.index[nodes.is_origin].to_numpy(dtype=np.int64)
    destinations = nodes.index[nodes.is_destination].to_numpy(dtype=np.int64)
    baseline_file = path(f"data/processed/grid1500/baseline_od/{geoid}.npz")
    baseline = distance_matrix(matrix, [lookup[int(n)] for n in origins],
                               [lookup[int(n)] for n in destinations], cfg["dijkstra_chunk_size"]) if len(origins) and len(destinations) else np.empty((len(origins), len(destinations)))
    np.fill_diagonal(baseline, np.inf)
    np.savez_compressed(baseline_file, origin_ids=origins, destination_ids=destinations,
                        distances_m=baseline, baseline_reachable=np.isfinite(baseline))
    parquet_safe(nodes).to_parquet(folder / "nodes.parquet")
    parquet_safe(edges).to_parquet(folder / "edges.parquet", index=False)
    atomic_json(folder / "definition.json", {
        "grid_id": geoid, "origins": len(origins), "destinations": len(destinations),
        "possible_ordered_od_count": len(origins) * (len(origins) - 1),
        "baseline_unreachable_od_count": len(origins) * (len(origins) - 1) - int(np.isfinite(baseline).sum()),
        "baseline_od_count": int(np.isfinite(baseline).sum()),
        "buffer_m": 0,
        "edge_boundary_policy": "Full road geometry must be covered by study square",
        "origins_policy": "All true intersections in half-open square, including isolated ones",
        "destinations_policy": "Same internal intersections; self pairs excluded",
        "denominator_policy": "Fixed baseline-reachable ordered internal OD pairs"})
    return nodes, edges, origins, destinations, baseline
