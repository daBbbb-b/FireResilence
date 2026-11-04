"""Build and audit the regional METHOD-004 road exposure contact index offline."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import time

import networkx as nx
import numpy as np
import osmnx as ox
import pandas as pd
from shapely import Point

from scripts.fetch_osm_network import study_geometries, validate_graph
from src.exit_reachability import directed_exit_reachability
from src.road_exposure import (
    RoadExposureIndex,
    _edge_geometry,
    build_road_exposure_index,
    save_road_exposure_index,
)


ROOT = Path(__file__).resolve().parents[1]
DEM_FILE = "berkeley_oakland_dem_slope_30m.npz"
FUEL_FILE = "berkeley_oakland_fbfm40_2024_30m.npz"
GRAPH_FILE = "berkeley_oakland_drive_5km.graphml"
OUTSIDE_LENGTH_TOLERANCE_M = 1e-6


def _load_inputs(data_root: Path):
    processed = data_root / "processed"
    dem_path = processed / "dem" / DEM_FILE
    fuel_path = processed / "landfire" / FUEL_FILE
    dem_receipt = json.loads((processed / "dem/receipt.json").read_text(encoding="utf-8"))
    fuel_receipt = json.loads((processed / "landfire/receipt.json").read_text(encoding="utf-8"))
    if dem_receipt.get("product_title") != "USGS 1 Arc Second n38w123 20250826":
        raise ValueError("Unexpected or unreviewed USGS 3DEP DEM source receipt")
    if fuel_receipt.get("source") != "LF 2024 CONUS FBFM40 / USGS-USFS":
        raise ValueError("Unexpected or unreviewed LANDFIRE fuel source receipt")
    with np.load(dem_path, allow_pickle=False) as dem, np.load(
        fuel_path, allow_pickle=False
    ) as fuel:
        dem_grid = {
            "first_x_center_m": float(dem["first_x_center_m"]),
            "first_y_center_m": float(dem["first_y_center_m"]),
            "cell_size_m": float(dem["cell_size_m"]),
            "crs_epsg": int(dem["crs_epsg"]),
        }
        fuel_grid = {
            "first_x_center_m": float(fuel["first_x_center_m"]),
            "first_y_center_m": float(fuel["first_y_center_m"]),
            "cell_size_m": float(fuel["cell_size_m"]),
            "crs_epsg": int(fuel["crs_epsg"]),
        }
        if dem_grid != fuel_grid:
            raise ValueError("DEM and LANDFIRE grids are not exactly aligned")
        elevation = dem["elevation_m"].copy()
        dem_mask = dem["within_buffer"].astype(bool)
        fuel_code = fuel["fuel_code"].copy()
        fuel_mask = fuel["within_buffer"].astype(bool)
    if not np.array_equal(dem_mask, fuel_mask):
        raise ValueError("DEM and LANDFIRE routing-buffer masks differ")
    if elevation.shape != fuel_code.shape or not np.isfinite(elevation[dem_mask]).all():
        raise ValueError("DEM and LANDFIRE arrays are malformed or incomplete")
    graph = ox.load_graphml(processed / "osm" / GRAPH_FILE)
    validate_graph(graph)
    _, routing_region, _ = study_geometries(
        processed / "tiger2024/berkeley_oakland_units.gpkg"
    )
    return graph, routing_region, elevation, fuel_code, dem_mask, dem_grid


def audit_graph_domain(
    graph: nx.MultiDiGraph,
    index: RoadExposureIndex,
    routing_region,
) -> tuple[pd.DataFrame, pd.DataFrame, frozenset, frozenset]:
    """Measure exact directed-arc length outside the source polygon and node support."""
    node_rows = []
    node_supported = set()
    node_contacts = dict(zip(index.node_ids, index.node_cell_indices, strict=True))
    for node in index.node_ids:
        x = float(graph.nodes[node]["x"])
        y = float(graph.nodes[node]["y"])
        in_domain = bool(routing_region.covers(Point(x, y)))
        if in_domain:
            node_supported.add(node)
        count = int(len(node_contacts[node]))
        node_rows.append({
            "node_id": int(node),
            "x_m": x,
            "y_m": y,
            "in_source_domain": in_domain,
            "contact_cell_count": count,
            "no_modelled_wildland_contact": count == 0,
        })

    edge_rows = []
    edge_supported = set()
    edge_contacts = dict(zip(index.edge_ids, index.edge_cell_indices, strict=True))
    for edge in index.edge_ids:
        geometry, substituted = _edge_geometry(graph, edge)
        length = float(geometry.length)
        outside_length = float(geometry.difference(routing_region).length)
        if outside_length <= OUTSIDE_LENGTH_TOLERANCE_M:
            outside_length = 0.0
        out_of_domain = outside_length > 0.0
        if not out_of_domain and edge[0] in node_supported and edge[1] in node_supported:
            edge_supported.add(edge)
        contact_count = int(len(edge_contacts[edge]))
        edge_rows.append({
            "u": int(edge[0]),
            "v": int(edge[1]),
            "key": int(edge[2]),
            "edge_id": f"{edge[0]}|{edge[1]}|{edge[2]}",
            "geometry_length_m": length,
            "outside_length_m": outside_length,
            "outside_length_fraction": outside_length / length if length else 0.0,
            "out_of_source_domain": out_of_domain,
            "geometry_substituted": bool(substituted),
            "contact_cell_count": contact_count,
            "no_modelled_wildland_contact": contact_count == 0,
        })
    return (
        pd.DataFrame(edge_rows),
        pd.DataFrame(node_rows),
        frozenset(edge_supported),
        frozenset(node_supported),
    )


def _optional_node_id(value) -> int | None:
    if pd.isna(value):
        return None
    parsed = int(value)
    if float(value) != parsed:
        raise ValueError(f"Noninteger OSM node ID in regional origin table: {value!r}")
    return parsed


def _write_json(path: Path, value: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + ".partial")
    try:
        partial.write_text(
            json.dumps(value, indent=2, ensure_ascii=False, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        partial.replace(path)
    finally:
        partial.unlink(missing_ok=True)


def _append_progress(path: Path, value: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a", encoding="utf-8") as stream:
        stream.write(json.dumps(value, ensure_ascii=False, sort_keys=True) + "\n")


def _write_csv(path: Path, frame: pd.DataFrame) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + ".partial")
    try:
        frame.to_csv(partial, index=False, float_format="%.8f")
        partial.replace(path)
    finally:
        partial.unlink(missing_ok=True)


def build(
    data_root: Path,
    results_root: Path,
    index_output: Path,
    progress_file: Path,
) -> dict:
    started = time.perf_counter()
    graph, routing_region, elevation, fuel, inside, grid = _load_inputs(data_root)
    if grid["crs_epsg"] != 26910 or grid["cell_size_m"] != 30.0:
        raise ValueError("METHOD-004 requires the fixed 30-m EPSG:26910 grid")

    progress_file.parent.mkdir(parents=True, exist_ok=True)
    progress_file.unlink(missing_ok=True)

    def progress(event: dict[str, int]) -> None:
        _append_progress(progress_file, {
            "phase": event["phase"],
            "completed": event["completed"],
            "total": event["total"],
            "elapsed_seconds": round(time.perf_counter() - started, 3),
        })

    index = build_road_exposure_index(
        graph, elevation, fuel, inside,
        first_x_center_m=grid["first_x_center_m"],
        first_y_center_m=grid["first_y_center_m"],
        cell_size_m=grid["cell_size_m"],
        crs_epsg=grid["crs_epsg"],
        contact_radius_m=60.0,
        progress_callback=progress,
    )
    save_road_exposure_index(index, index_output)
    edge_frame, node_frame, supported_edges, supported_nodes = audit_graph_domain(
        graph, index, routing_region
    )

    origin_path = results_root / "origin_access.csv"
    gateway_path = results_root / "candidate_gateways.csv"
    if not origin_path.is_file() or not gateway_path.is_file():
        raise FileNotFoundError("Run python -m scripts.build_regional_access before this stage")
    origins = pd.read_csv(origin_path)
    gateways = pd.read_csv(gateway_path)
    if len(origins) != 455 or origins["GEOID"].nunique() != 455:
        raise ValueError("Expected the fixed 455-row full-BG origin cohort")
    if gateways.empty or gateways["node_id"].isna().any():
        raise ValueError("The fixed candidate gateway table must be nonempty and complete")

    node_domain = node_frame.set_index("node_id")["in_source_domain"].to_dict()
    node_contact_count = node_frame.set_index("node_id")["contact_cell_count"].to_dict()
    origin_rows = []
    for record in origins.to_dict("records"):
        node = _optional_node_id(record["node_id"])
        if node is None:
            support = "unsnapped"
        elif node not in graph:
            support = "missing_graph_node"
        elif not node_domain[node]:
            support = "out_of_source_domain"
        elif node_contact_count[node] == 0:
            support = "in_domain_no_modelled_wildland_contact"
        else:
            support = "in_domain_with_modelled_wildland_contact"
        origin_rows.append({
            "GEOID": int(record["GEOID"]),
            "node_id": node,
            "population_full_bg": record["population_full_bg"],
            "support_status": support,
        })
    origin_frame = pd.DataFrame(origin_rows)

    parsed_gateways = [_optional_node_id(value) for value in gateways["node_id"]]
    if any(node is None for node in parsed_gateways):
        raise ValueError("Candidate gateway IDs must be nonmissing integers")
    gateway_nodes = tuple(sorted(set(parsed_gateways)))
    if any(node not in graph for node in gateway_nodes):
        raise ValueError("Candidate gateway IDs must resolve to OSM graph nodes")
    gateway_rows = []
    for node in gateway_nodes:
        gateway_rows.append({
            "node_id": node,
            "in_source_domain": bool(node_domain[node]),
            "contact_cell_count": int(node_contact_count[node]),
            "no_modelled_wildland_contact": node_contact_count[node] == 0,
        })
    gateway_frame = pd.DataFrame(gateway_rows)

    matched_exits = tuple(node for node in gateway_nodes if node in supported_nodes)
    matched_origins = tuple(sorted({
        row["node_id"] for row in origin_rows
        if row["node_id"] is not None and row["node_id"] in supported_nodes
    }))
    if not matched_exits:
        raise ValueError("No candidate gateway remains on matched source-domain support")
    full_match = directed_exit_reachability(graph, matched_origins, matched_exits)
    conservative = graph.subgraph(supported_nodes).copy()
    for edge in tuple(conservative.edges(keys=True)):
        if edge not in supported_edges:
            conservative.remove_edge(*edge)
    conservative_match = directed_exit_reachability(
        conservative, matched_origins, matched_exits
    )
    if not conservative_match.baseline_reachable.issubset(full_match.baseline_reachable):
        raise AssertionError("Removing out-of-domain graph support cannot create access")

    lost_nodes = full_match.baseline_reachable - conservative_match.baseline_reachable
    origin_frame["matched_source_domain"] = origin_frame["node_id"].map(
        lambda node: node is not None and node in supported_nodes
    )
    origin_frame["baseline_reachable_to_matched_exits"] = origin_frame["node_id"].map(
        lambda node: node in full_match.baseline_reachable if node is not None else None
    )
    origin_frame["conservative_reachable_to_matched_exits"] = origin_frame["node_id"].map(
        lambda node: node in conservative_match.baseline_reachable if node is not None else None
    )
    origin_frame["access_depends_on_out_of_domain_graph_support"] = origin_frame["node_id"].map(
        lambda node: node in lost_nodes if node is not None else None
    )
    lost_bg = origin_frame.loc[origin_frame.access_depends_on_out_of_domain_graph_support.eq(True)]
    baseline_bg = origin_frame.loc[
        origin_frame.baseline_reachable_to_matched_exits.eq(True)
    ]
    conservative_bg = origin_frame.loc[
        origin_frame.conservative_reachable_to_matched_exits.eq(True)
    ]
    lost_population = pd.to_numeric(lost_bg["population_full_bg"], errors="coerce")
    baseline_population = pd.to_numeric(baseline_bg["population_full_bg"], errors="coerce")
    conservative_population = pd.to_numeric(
        conservative_bg["population_full_bg"], errors="coerce"
    )

    outside_edges = edge_frame.loc[edge_frame.out_of_source_domain]
    no_contact_edges = edge_frame.loc[edge_frame.no_modelled_wildland_contact]
    no_contact_inside_edges = no_contact_edges.loc[~no_contact_edges.out_of_source_domain]
    no_contact_outside_edges = no_contact_edges.loc[no_contact_edges.out_of_source_domain]
    outside_nodes = node_frame.loc[~node_frame.in_source_domain]
    no_contact_nodes = node_frame.loc[node_frame.no_modelled_wildland_contact]
    no_contact_inside_nodes = no_contact_nodes.loc[no_contact_nodes.in_source_domain]
    no_contact_outside_nodes = no_contact_nodes.loc[~no_contact_nodes.in_source_domain]
    origin_support_counts = origin_frame.support_status.value_counts().sort_index().to_dict()
    baseline_node_count = len(full_match.baseline_reachable)
    conservative_node_count = len(conservative_match.baseline_reachable)
    baseline_bg_population = float(baseline_population.sum())
    conservative_bg_population = float(conservative_population.sum())
    summary = {
        "method": "METHOD-004 regional contact-index and source-domain coverage audit",
        "source_domain": (
            "Exact 5-km TIGER routing-buffer polygon in EPSG:26910; fire-arrival "
            "and contact cells use the aligned 30-m DEM/LANDFIRE centre mask."
        ),
        "contact_radius_m": 60.0,
        "grid": {
            "shape_rows_cols": list(index.grid_shape),
            "first_x_center_m": grid["first_x_center_m"],
            "first_y_center_m": grid["first_y_center_m"],
            "cell_size_m": grid["cell_size_m"],
            "crs_epsg": grid["crs_epsg"],
            "in_buffer_cell_count": int(inside.sum()),
            "eligible_wildland_cell_count": int(len(index.valid_cell_flat_indices)),
        },
        "network": {
            "nodes": graph.number_of_nodes(),
            "directed_arcs": graph.number_of_edges(),
            "directed_arc_geometry_total_length_m": float(edge_frame.geometry_length_m.sum()),
            "missing_geometry_straight_segment_substitutions": index.geometry_substitution_count,
            "unique_edge_footprints": index.unique_edge_footprints,
        },
        "source_domain_coverage": {
            "nodes_outside_source_domain": int(len(outside_nodes)),
            "directed_arcs_with_any_geometry_outside_source_domain": int(len(outside_edges)),
            "full_directed_geometry_length_of_outside_arcs_m": float(
                outside_edges.geometry_length_m.sum()
            ),
            "outside_geometry_length_on_those_arcs_m": float(
                outside_edges.outside_length_m.sum()
            ),
            "no_contact_directed_arcs": int(len(no_contact_edges)),
            "directed_geometry_length_of_no_contact_arcs_m": float(
                no_contact_edges.geometry_length_m.sum()
            ),
            "no_contact_arcs_fully_inside_source_domain": int(len(no_contact_inside_edges)),
            "directed_geometry_length_of_in_domain_no_contact_arcs_m": float(
                no_contact_inside_edges.geometry_length_m.sum()
            ),
            "no_contact_arcs_with_geometry_outside_source_domain": int(
                len(no_contact_outside_edges)
            ),
            "directed_geometry_length_of_out_of_domain_no_contact_arcs_m": float(
                no_contact_outside_edges.geometry_length_m.sum()
            ),
            "no_contact_nodes": int(len(no_contact_nodes)),
            "no_contact_nodes_inside_source_domain": int(len(no_contact_inside_nodes)),
            "no_contact_nodes_outside_source_domain": int(len(no_contact_outside_nodes)),
        },
        "cohort_and_gateway_support": {
            "full_block_group_rows": int(len(origin_frame)),
            "origin_support_status_counts": {
                str(key): int(value) for key, value in origin_support_counts.items()
            },
            "candidate_gateway_nodes": int(len(gateway_frame)),
            "candidate_gateways_outside_source_domain": int(
                (~gateway_frame.in_source_domain).sum()
            ),
            "candidate_gateways_without_modelled_wildland_contact": int(
                gateway_frame.no_modelled_wildland_contact.sum()
            ),
        },
        "matched_conservative_routing_comparison": {
            "matched_origin_nodes": int(len(matched_origins)),
            "matched_candidate_exits": int(len(matched_exits)),
            "baseline_reachable_origin_nodes_with_matched_exits": int(baseline_node_count),
            "conservative_reachable_origin_nodes": int(conservative_node_count),
            "origin_nodes_losing_access_after_out_of_domain_pruning": int(len(lost_nodes)),
            "baseline_reachable_bg_rows": int(len(baseline_bg)),
            "conservative_reachable_bg_rows": int(len(conservative_bg)),
            "bg_rows_losing_access_after_out_of_domain_pruning": int(len(lost_bg)),
            "bg_rows_losing_access_missing_population_estimate": int(
                lost_population.isna().sum()
            ),
            "full_bg_population_estimate_losing_access": float(lost_population.sum()),
            "baseline_reachable_full_bg_population_estimate": baseline_bg_population,
            "conservative_reachable_full_bg_population_estimate": conservative_bg_population,
            "origin_node_access_retention": (
                conservative_node_count / baseline_node_count if baseline_node_count else None
            ),
            "bg_row_access_retention": (
                len(conservative_bg) / len(baseline_bg) if len(baseline_bg) else None
            ),
        },
        "interpretation": (
            "This is a no-fire topological coverage bound on matched in-domain origins "
            "and candidate exits. Directed-arc lengths count reverse directions separately. "
            "No-contact means no eligible wildland cell centre within 60 m, not passability "
            "or safety. The conservative graph removes every arc with any geometry outside "
            "the exact source polygon and every node outside it; it is not a fire or evacuation result."
        ),
    }

    _write_csv(results_root / "edge_domain_coverage.csv", edge_frame)
    _write_csv(results_root / "node_domain_coverage.csv", node_frame)
    _write_csv(results_root / "origin_domain_coverage.csv", origin_frame)
    _write_csv(results_root / "candidate_gateway_domain_coverage.csv", gateway_frame)
    _write_json(results_root / "road_exposure_coverage.json", summary)
    _append_progress(progress_file, {
        "phase": "complete",
        "completed": graph.number_of_edges(),
        "total": graph.number_of_edges(),
        "elapsed_seconds": round(time.perf_counter() - started, 3),
        "index_output": str(index_output),
    })
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=ROOT / "data")
    parser.add_argument("--results-root", type=Path, default=ROOT / "results/regional")
    parser.add_argument("--index-output", type=Path, default=ROOT / "temp/road_exposure_index.npz")
    parser.add_argument("--progress-file", type=Path, default=ROOT / "temp/road_exposure_progress.json")
    args = parser.parse_args()
    started = time.perf_counter()
    summary = build(args.data_root, args.results_root, args.index_output, args.progress_file)
    print(json.dumps({
        "elapsed_seconds": round(time.perf_counter() - started, 3),
        "summary": summary,
        "index_output": str(args.index_output),
    }, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
