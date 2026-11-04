"""Offline METHOD-001/002 baseline: representative BG nodes and outward gateways.

Usage: python -m scripts.build_regional_access

Inputs are the already downloaded TIGER, OSM, CAL FIRE and ACS data snapshots.
This stage never downloads data and never treats a candidate gateway as a
verified safe exit. No fire, failed roads, actual evacuees or traffic are
modelled here. Save small auditable tables and a deterministic JSON summary.
"""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import asdict
import json
from pathlib import Path
import time

import geopandas as gpd
import networkx as nx
import osmnx as ox
import pandas as pd
import shapely

from scripts.fetch_osm_network import study_geometries, validate_graph
from src.exit_reachability import directed_exit_reachability
from src.regional_access import nominate_outward_gateways, snap_block_group_origins


ROOT = Path(__file__).resolve().parents[1]


def high_fhsz(data_root: Path):
    """Use both original mapped High+ vintages; never promote Moderate to safe."""
    path = data_root / "processed/fhsz/berkeley_oakland_fhsz.gpkg"
    parts = []
    counts = {}
    for layer in ("lra_2025_recommended", "sra_2024_effective"):
        area = gpd.read_file(path, layer=layer)
        if area.crs is None or area.crs.to_epsg() != 26910:
            raise ValueError(f"Wrong CAL FIRE CRS: {layer}")
        part = area.loc[area.FHSZ.isin([2, 3]), "geometry"]
        if part.empty or not part.is_valid.all():
            raise ValueError(f"Missing or invalid High+ polygons: {layer}")
        counts[layer] = int(len(part))
        parts.extend(part.tolist())
    high = shapely.union_all(parts)
    if high.is_empty or not high.is_valid:
        raise ValueError("High+ union is missing or invalid")
    return high, counts


def nested_buffer_comparison(
    graph: nx.MultiDiGraph,
    city_union,
    gateways: tuple,
    origins: tuple,
    *,
    buffer_m: float = 3500,
) -> tuple[dict, dict]:
    """Compare 5-km and 3.5-km topology on *matched* origins and exits.

    Excluded gateways and origins are extent-censored, not fire-isolated.
    A changed path under a matched exit set measures only routing truncation;
    the difference from dropping gateways is separately recorded.
    """
    area = city_union.buffer(buffer_m)
    ids = list(graph.nodes)
    points = shapely.points(
        [float(graph.nodes[n]["x"]) for n in ids],
        [float(graph.nodes[n]["y"]) for n in ids],
    )
    contained = set(n for n, flag in zip(ids, shapely.covers(area, points), strict=True) if flag)
    kept_exits = tuple(n for n in gateways if n in contained)
    retained_origins = sorted({o.node_id for o in origins if o.node_id in contained and o.node_id is not None},
                              key=lambda n: (type(n).__name__, str(n)))
    flags = {}
    stats = {
        "nested_buffer_m": buffer_m,
        "nested_graph_nodes": len(contained),
        "gateway_extent_censored": len(gateways) - len(kept_exits),
        "origin_extent_censored_bg": sum(o.node_id is not None and o.node_id not in contained for o in origins),
        "matched_exit_count": len(kept_exits),
        "matched_origin_bg": sum(o.node_id is not None and o.node_id in contained for o in origins),
    }
    if not kept_exits:
        stats["comparison_defined"] = False
        for o in origins:
            flags[o.geoid] = (None, o.node_id is not None)
        return stats, flags

    full = directed_exit_reachability(graph, retained_origins, kept_exits)
    nested = directed_exit_reachability(graph.subgraph(contained), retained_origins, kept_exits)
    if not nested.reachable.issubset(full.reachable):
        raise AssertionError("Truncating a graph cannot create previously absent paths")
    cutoff = full.reachable - nested.reachable
    stats.update({
        "comparison_defined": True,
        "matched_exits_full_graph_reachable_origins": len(full.reachable),
        "matched_exits_nested_reachable_origins": len(nested.reachable),
        "unique_origin_nodes_cut_by_truncation": len(cutoff),
    })
    for o in origins:
        if o.node_id is None:
            flags[o.geoid] = (None, False)
        elif o.node_id not in contained:
            flags[o.geoid] = (None, True)
        else:
            flags[o.geoid] = (o.node_id in nested.reachable, False)
    return stats, flags


def build(data_root: Path, results_root: Path) -> dict:
    start = time.perf_counter()
    graph_file = data_root / "processed/osm/berkeley_oakland_drive_5km.graphml"
    graph = ox.load_graphml(graph_file)
    validate_graph(graph)
    city, routing_region, _ = study_geometries(
        data_root / "processed/tiger2024/berkeley_oakland_units.gpkg"
    )
    bg = gpd.read_file(
        data_root / "processed/acs2024/core_block_groups_acs2024.gpkg",
        layer="core_bg_social",
    )
    high, high_source_count = high_fhsz(data_root)
    gateways = nominate_outward_gateways(graph, city, routing_region, high)
    origins = snap_block_group_origins(graph, bg)
    if len(origins) != len(bg):
        raise AssertionError("Some full block groups lost their origin records")

    origin_nodes = sorted({o.node_id for o in origins if o.node_id is not None},
                          key=lambda n: (type(n).__name__, str(n)))
    # Multiple BGs may legitimately choose the same road node. Compute access
    # per unique node and map it *back* onto the fixed, full BG cohort.
    access = directed_exit_reachability(graph, origin_nodes, gateways.node_ids)
    nested, nested_flags = nested_buffer_comparison(
        graph, city, gateways.node_ids, origins
    )

    records = []
    for o in origins:
        record = asdict(o)
        record["node_id"] = str(o.node_id) if o.node_id is not None else None
        record["baseline_gateway_access"] = (
            o.node_id in access.baseline_reachable if o.node_id is not None else None
        )
        record["nested_gateway_access"] = nested_flags[o.geoid][0]
        record["nested_extent_censored"] = nested_flags[o.geoid][1]
        records.append(record)
    output = bg.drop(columns="geometry").merge(
        pd.DataFrame(records).rename(columns={"geoid": "GEOID"}),
        on="GEOID", validate="one_to_one", how="inner",
    ).sort_values("GEOID").reset_index(drop=True)
    if len(output) != len(bg):
        raise AssertionError("ACS to snapped-unit join dropped block groups")

    crossing = pd.DataFrame(gateways.crossings)
    accepted = crossing.loc[crossing.accepted]
    gateway_records = []
    for nid in gateways.node_ids:
        subset = accepted.loc[accepted.target_node == str(nid)]
        gateway_records.append({
            "node_id": str(nid),
            "x_m": float(graph.nodes[nid]["x"]),
            "y_m": float(graph.nodes[nid]["y"]),
            "accepted_outward_arcs": int(len(subset)),
            "highway_classes": ";".join(sorted(set(
                item for classes in subset.highway_classes for item in classes.split(";")
            ))),
            "nearest_high_fhsz_m": float(subset.high_fhsz_distance_m.min()),
            "nearest_routing_boundary_m": float(subset.routing_boundary_distance_m.min()),
        })
    gateway_frame = pd.DataFrame(gateway_records)

    sampled = output.loc[output.snap_status != "unsnapped"]
    accessible = sampled.loc[sampled.baseline_gateway_access == True]  # noqa: E712
    inaccessible = sampled.loc[sampled.baseline_gateway_access == False]  # noqa: E712
    finite = lambda frame: pd.to_numeric(frame.population_full_bg, errors="coerce").dropna()
    if (finite(output) < 0).any():
        raise ValueError("Negative ACS population estimate cannot be treated as weight")
    valid_accessible = finite(accessible)
    valid_matched = output.loc[
        (output.snap_status != "unsnapped") & (~output.nested_extent_censored)
        & output.nested_gateway_access.notna()
    ]
    # Matched support cuts are access losses due solely to the nested extent.
    nested_changes = valid_matched.loc[
        valid_matched.baseline_gateway_access.eq(True)
        & valid_matched.nested_gateway_access.eq(False)
    ]
    # The nested comparator can also lose access when an exit is removed.
    # This flag is conservative; matched-exit-only topology differences are
    # separately stored in nested_buffer_comparison.
    nested["bg_baseline_access_changed_vs_primary"] = int(len(nested_changes))
    nested["full_bg_population_changed_vs_primary"] = float(finite(nested_changes).sum())
    nested["matched_valid_population_bg"] = int(finite(valid_matched).size)
    nested["matched_valid_population_sum"] = float(finite(valid_matched).sum())
    nested["truncation_attention_over_one_percent"] = bool(
        len(nested_changes) / max(1, len(valid_matched)) > 0.01
    )

    stats = {
        "method": "METHOD-001/002 full-BG deterministic node origin and directed candidate outward gateway",
        "spatial_reference": "EPSG:26910 metres",
        "input_osm_graphml": graph_file.as_posix(),
        "osm_retrieved_utc": graph.graph.get("osm_retrieved_utc", "unrecorded"),
        "network_nodes": graph.number_of_nodes(),
        "network_directed_arcs": graph.number_of_edges(),
        "core_full_block_groups": int(len(output)),
        "gateway_screenline_m": 2000,
        "routing_buffer_m": 5000,
        "boundary_margin_m": 500,
        "high_fhsz_negative_setback_m": 500,
        "high_fhsz_layers": high_source_count,
        "outward_directed_arc_crossings_before_filters": int(len(crossing)),
        "outward_crossings_ineligible_class": int((~crossing.class_ok).sum()),
        "outward_crossings_failed_boundary_guard": int((~crossing.boundary_margin_ok).sum()),
        "outward_crossings_failed_high_fhsz_setback": int((~crossing.hazard_setback_ok).sum()),
        "accepted_crossing_arcs": int(crossing.accepted.sum()),
        "distinct_candidate_gateways": len(gateways.node_ids),
        "origin_status_bg": dict(sorted(Counter(output.snap_status).items())),
        "unique_snapped_origin_nodes": len(origin_nodes),
        "baseline_accessible_snapped_bg": int(len(accessible)),
        "preexisting_inaccessible_snapped_bg": int(len(inaccessible)),
        "baseline_accessible_full_bg_population_estimate": float(valid_accessible.sum()),
        "baseline_accessible_bg_valid_population": int(valid_accessible.size),
        "baseline_accessible_bg_missing_population": int(len(accessible) - valid_accessible.size),
        "preexisting_inaccessible_full_bg_population_estimate": float(finite(inaccessible).sum()),
        "unsnapped_full_bg_population_estimate": float(finite(output.loc[output.snap_status == "unsnapped"]).sum()),
        "all_cohort_full_bg_population_estimate": float(finite(output).sum()),
        "all_cohort_bg_missing_population": int(len(output) - finite(output).size),
        "nested_extent_audit": nested,
        "disclaimer": "Candidate roads are not validated safe exits. One node and full-BG ACS weights are proxies, not predicted evacuation, capacity or observed population cut off. No fire was modelled.",
    }
    results_root.mkdir(parents=True, exist_ok=True)
    output.to_csv(results_root / "origin_access.csv", index=False, float_format="%.8f")
    gateway_frame.to_csv(results_root / "candidate_gateways.csv", index=False, float_format="%.8f")
    crossing.to_csv(results_root / "outward_crossing_audit.csv", index=False, float_format="%.8f")
    (results_root / "baseline_summary.json").write_text(
        json.dumps(stats, indent=2, ensure_ascii=False, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(f"Regional candidate-access build completed in {time.perf_counter() - start:.3f} s")
    return stats


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=ROOT / "data")
    parser.add_argument("--results-root", type=Path, default=ROOT / "results/regional")
    args = parser.parse_args()
    print(json.dumps(build(args.data_root, args.results_root), indent=2))


if __name__ == "__main__":
    main()
