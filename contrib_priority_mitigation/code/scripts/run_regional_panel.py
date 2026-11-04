"""Run the locked, paired METHOD-006 regional fire/road-access panel offline."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import time

import numpy as np
import osmnx as ox
import pandas as pd

from scripts.build_fire_arrival import _load_inputs
from scripts.fetch_osm_network import validate_graph
from src.exit_reachability import directed_exit_reachable_nodes
from src.fire_arrival import fire_arrival
from src.regional_panel import SNAPSHOT_MINUTES, run_regional_field
from src.road_exposure import load_road_exposure_index
from src.regional_scenarios import nested_sample

ROOT = Path(__file__).resolve().parents[1]
RATE_M_MIN = 6.0


def _read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def _atomic_json(path: Path, value: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + ".partial")
    try:
        partial.write_text(json.dumps(value, indent=2, ensure_ascii=False, sort_keys=True) + "\n", encoding="utf-8")
        partial.replace(path)
    finally:
        partial.unlink(missing_ok=True)


def _atomic_csv(path: Path, frame: pd.DataFrame, *, float_format: str = "%.8f") -> None:
    """Atomically export a table; high-precision experiments must opt in.

    The original regional-stage 8-place format is retained for backward
    reproducibility. Area-conserving MAUP fractions require 17 significant
    digits for an accurate float64 round-trip.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + ".partial")
    try:
        frame.to_csv(partial, index=False, float_format=float_format)
        partial.replace(path)
    finally:
        partial.unlink(missing_ok=True)


def _atomic_npz(path: Path, **arrays) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + ".partial")
    try:
        with partial.open("wb") as stream:
            np.savez_compressed(stream, **arrays)
        partial.replace(path)
    finally:
        partial.unlink(missing_ok=True)


def _node_id(value) -> int | None:
    if pd.isna(value):
        return None
    parsed = int(value)
    if float(value) != parsed:
        raise ValueError(f"Noninteger OSM node ID in BG origin table: {value!r}")
    return parsed


def _load_regional_inputs(data_root: Path, results_root: Path, index_path: Path):
    elevation, fuel, inside, grid = _load_inputs(data_root)
    graph_path = data_root / "processed/osm/berkeley_oakland_drive_5km.graphml"
    graph = ox.load_graphml(graph_path)
    validate_graph(graph)
    if graph.number_of_nodes() != 20289 or graph.number_of_edges() != 52562:
        raise ValueError("Expected the frozen 20,289-node / 52,562-arc OSM graph")

    origins = pd.read_csv(results_root / "regional/origin_access.csv", dtype={"GEOID": str})
    origins = origins.sort_values("GEOID", kind="stable").reset_index(drop=True)
    if (len(origins) != 455 or origins.GEOID.nunique() != 455
            or not origins.GEOID.map(lambda v: len(v) == 12 and v.isdecimal()).all()):
        raise ValueError("Expected the exact 455-row unique full-BG cohort")
    origin_nodes = tuple(_node_id(v) for v in origins.node_id)
    populations = pd.to_numeric(origins.population_full_bg, errors="coerce").to_numpy(dtype=np.float64)

    gateways = pd.read_csv(results_root / "regional/candidate_gateways.csv")
    if gateways.empty or gateways.node_id.isna().any():
        raise ValueError("The frozen candidate gateway table is missing or malformed")
    exits = tuple(sorted({_node_id(v) for v in gateways.node_id}))
    if any(v is None or v not in graph for v in exits) or len(exits) != 41:
        raise ValueError("Expected the frozen set of 41 candidate gateway nodes")

    index = load_road_exposure_index(index_path)
    if (index.grid_shape != elevation.shape or len(index.edge_ids) != graph.number_of_edges()
            or len(index.node_ids) != graph.number_of_nodes()
            or set(index.edge_ids) != set(graph.edges(keys=True))
            or set(index.node_ids) != set(graph.nodes)):
        raise ValueError("METHOD-004 contact index does not match the frozen OSM graph/grid")
    coverage = _read_json(results_root / "regional/road_exposure_coverage.json")
    if float(coverage.get("contact_radius_m", -1)) != 60.0:
        raise ValueError("Expected the prospective primary 60-m contact rule")
    manifest = _read_json(results_root / "regional/ignition_manifest.json")
    if (manifest.get("entropy") != 20261029 or manifest.get("bit_generator") != "PCG64"
            or manifest.get("fire_scenario", {}).get("snapshot_minutes") != list(SNAPSHOT_MINUTES)):
        raise ValueError("Ignition manifest does not match the locked METHOD-006 design")
    baseline = directed_exit_reachable_nodes(graph, exits)
    if not any(node is not None and node in baseline for node in origin_nodes):
        raise ValueError("No BG origin is baseline-accessible to the candidate gateways")
    return {
        "data_root": data_root, "elevation": elevation, "fuel": fuel, "inside": inside,
        "grid": grid, "graph": graph, "origins": origins,
        "geoids": tuple(origins.GEOID.astype(str)), "origin_nodes": origin_nodes,
        "populations": populations, "exits": exits, "baseline_reachable": baseline,
        "index": index, "coverage": coverage, "manifest": manifest,
    }


def _checkpoint_signature(inputs: dict, seeds_per_city: int) -> str:
    dem = _read_json(inputs["data_root"] / "processed/dem/receipt.json")
    fuel = _read_json(inputs["data_root"] / "processed/landfire/receipt.json")
    signature = {
        "schema": 1, "entropy": inputs["manifest"]["entropy"],
        "numpy_version": inputs["manifest"]["numpy_version"],
        "seeds_per_city": seeds_per_city, "rate_m_min": RATE_M_MIN,
        "wind_profiles": inputs["manifest"]["fire_scenario"]["wind_profiles"],
        "snapshots": list(SNAPSHOT_MINUTES), "grid": inputs["grid"],
        "dem_product": dem.get("product_title"), "dem_retrieved_utc": dem.get("retrieved_utc"),
        "fuel_source": fuel.get("source"), "fuel_retrieved_utc": fuel.get("retrieved_utc"),
        "contact_radius_m": inputs["index"].contact_radius_m,
        "graph_nodes": inputs["graph"].number_of_nodes(),
        "graph_arcs": inputs["graph"].number_of_edges(),
        "candidate_gateways": len(inputs["exits"]),
        "candidate_gateway_node_ids": list(inputs["exits"]),
        "full_bg_rows": len(inputs["geoids"]),
        "bg_geoids": list(inputs["geoids"]),
        "bg_origin_node_ids": [-1 if node is None else int(node) for node in inputs["origin_nodes"]],
        "bg_full_population_estimates": [
            None if not np.isfinite(value) else float(value) for value in inputs["populations"]
        ],
    }
    return json.dumps(signature, sort_keys=True, separators=(",", ":"))


def _load_checkpoint(path: Path, signature: str, scenario_id: str, current_seeds_per_city: int):
    with np.load(path, allow_pickle=False) as saved:
        saved_signature = json.loads(str(saved["signature"].item()))
        current_signature = json.loads(signature)
        saved_n = int(saved_signature.pop("seeds_per_city", current_seeds_per_city))
        current_signature.pop("seeds_per_city", None)
        if (saved_signature != current_signature or saved_n > current_seeds_per_city
                or saved_n not in {32, 64, 128, 256}
                or str(saved["scenario_id"].item()) != scenario_id):
            raise ValueError(f"Stale or mismatched checkpoint: {path}")
        status = np.asarray(saved["status_codes"], dtype=np.uint8)
        metrics = json.loads(str(saved["metrics_json"].item()))
        first = json.loads(str(saved["first_rows_json"].item()))
        if status.shape != (len(SNAPSHOT_MINUTES), 455) or len(metrics) != len(SNAPSHOT_MINUTES) or len(first) != 455:
            raise ValueError(f"Malformed checkpoint: {path}")
        return status, metrics, first


def _save_checkpoint(path: Path, signature: str, scenario_id: str,
                     status: np.ndarray, metrics: list[dict], first: list[dict]) -> None:
    _atomic_npz(
        path, signature=np.asarray(signature), scenario_id=np.asarray(scenario_id),
        status_codes=np.asarray(status, dtype=np.uint8),
        metrics_json=np.asarray(json.dumps(metrics, ensure_ascii=False, separators=(",", ":"))),
        first_rows_json=np.asarray(json.dumps(first, ensure_ascii=False, separators=(",", ":"))),
    )


def run_panel(
    data_root: Path,
    results_root: Path,
    index_path: Path,
    checkpoint_dir: Path,
    *,
    seeds_per_city: int = 64,
    resume: bool = True,
) -> dict:
    if seeds_per_city not in {32, 64, 128, 256}:
        raise ValueError("METHOD-006 panel size must be 32, 64, 128, or 256 per city")
    started = time.perf_counter()
    inputs = _load_regional_inputs(data_root, results_root, index_path)
    manifest = inputs["manifest"]
    sampled = nested_sample(manifest, seeds_per_city)
    winds = manifest["fire_scenario"]["wind_profiles"]
    signature = _checkpoint_signature(inputs, seeds_per_city)
    baseline_access = np.asarray([
        node is not None and node in inputs["baseline_reachable"]
        for node in inputs["origin_nodes"]
    ], dtype=bool)
    valid_population = np.isfinite(inputs["populations"])
    denominator = float(inputs["populations"][baseline_access & valid_population].sum())

    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    progress_path = checkpoint_dir / "progress.jsonl"
    progress_path.write_text("", encoding="utf-8")
    scenario_ids: list[str] = []
    block_ids: list[str] = []
    city_strata: list[str] = []
    wind_names: list[str] = []
    status_panels: list[np.ndarray] = []
    metric_rows: list[dict] = []
    first_rows: list[dict] = []
    total_fields = len(sampled) * len(winds)
    completed_fields = 0

    for record in sampled:
        block_id = f"{'B' if record['city'] == 'Berkeley' else 'O'}-{record['seed_rank']:03d}"
        for wind in winds:
            wind_name = str(wind["name"])
            scenario_id = f"{block_id}-{wind_name}"
            checkpoint = checkpoint_dir / f"{scenario_id}.npz"
            field_started = time.perf_counter()
            if resume and checkpoint.is_file():
                status, metrics, first = _load_checkpoint(
                    checkpoint, signature, scenario_id, seeds_per_city
                )
                for row in metrics:
                    row["scenario_weight"] = 1.0 / (4.0 * seeds_per_city)
                reused = True
            else:
                fire = fire_arrival(
                    inputs["elevation"], inputs["fuel"], inputs["inside"],
                    int(record["row"]), int(record["col"]),
                    wind_bearing_deg=float(wind["downwind_bearing_grid_deg"]),
                    wind_k=float(wind["wind_k"]),
                    reference_rate_m_min=RATE_M_MIN,
                    first_x_center_m=float(inputs["grid"]["first_x_center_m"]),
                    first_y_center_m=float(inputs["grid"]["first_y_center_m"]),
                    cell_size_m=float(inputs["grid"]["cell_size_m"]),
                    crs_epsg=int(inputs["grid"]["crs_epsg"]),
                )
                status, metrics, first = run_regional_field(
                    inputs["graph"], inputs["index"], fire.arrival_minutes,
                    inputs["origin_nodes"], inputs["populations"], inputs["exits"],
                    inputs["baseline_reachable"],
                    scenario_id=scenario_id,
                    block_id=block_id,
                    city=str(record["city"]),
                    seed_rank=int(record["seed_rank"]),
                    ignition_row=int(record["row"]),
                    ignition_col=int(record["col"]),
                    wind_name=wind_name,
                    wind_bearing_deg=float(wind["downwind_bearing_grid_deg"]),
                    wind_k=float(wind["wind_k"]),
                    reference_rate_m_min=RATE_M_MIN,
                    scenario_weight=1.0 / (4.0 * seeds_per_city),
                )
                for row in metrics:
                    row["reached_wildland_cells_within_240min"] = int((fire.status == 1).sum())
                    row["nontraversable_fuel_cells"] = int((fire.status == 0).sum())
                    row["right_censored_traversable_cells"] = int((fire.status == 2).sum())
                _save_checkpoint(checkpoint, signature, scenario_id, status, metrics, first)
                reused = False

            for row in first:
                row["GEOID"] = inputs["geoids"][int(row["GEOID_index"])]
                del row["GEOID_index"]
            scenario_ids.append(scenario_id)
            block_ids.append(block_id)
            city_strata.append(str(record["city"]))
            wind_names.append(wind_name)
            status_panels.append(status)
            metric_rows.extend(metrics)
            first_rows.extend(first)
            completed_fields += 1
            event = {
                "scenario_id": scenario_id,
                "completed_fields": completed_fields,
                "total_fields": total_fields,
                "reused_checkpoint": reused,
                "elapsed_field_seconds": round(time.perf_counter() - field_started, 3),
                "elapsed_total_seconds": round(time.perf_counter() - started, 3),
            }
            with progress_path.open("a", encoding="utf-8") as stream:
                stream.write(json.dumps(event, sort_keys=True) + "\n")
            if completed_fields == 1 or completed_fields % 8 == 0 or completed_fields == total_fields:
                print(json.dumps(event), flush=True)

    # A block is the independent ignition unit; both wind fields must be present.
    pair_counts = pd.Series(block_ids).value_counts()
    if len(pair_counts) != len(sampled) or not pair_counts.eq(len(winds)).all():
        raise AssertionError("Every ignition block must contain both paired wind profiles")
    status_array = np.stack(status_panels, axis=0).astype(np.uint8, copy=False)
    metrics_frame = pd.DataFrame(metric_rows)
    first_frame = pd.DataFrame(first_rows)
    if len(metrics_frame) != total_fields * len(SNAPSHOT_MINUTES):
        raise AssertionError("Scenario snapshot output is incomplete")
    if len(first_frame) != total_fields * len(inputs["geoids"]):
        raise AssertionError("Scenario first-isolation output is incomplete")
    if not np.allclose(metrics_frame.baseline_accessible_valid_population_estimate, denominator):
        raise AssertionError("The full-BG baseline population denominator changed across scenarios")

    output_dir = (
        results_root / "regional" if seeds_per_city == 64
        else results_root / "regional" / f"panel_{seeds_per_city}_per_city"
    )
    _atomic_csv(output_dir / "scenario_snapshot_metrics.csv", metrics_frame)
    _atomic_csv(output_dir / "scenario_first_isolation.csv", first_frame)
    _atomic_npz(
        output_dir / "scenario_bg_status.npz",
        status_codes=status_array,
        geoids=np.asarray(inputs["geoids"], dtype="U12"),
        scenario_ids=np.asarray(scenario_ids, dtype="U32"),
        block_ids=np.asarray(block_ids, dtype="U16"),
        city_strata=np.asarray(city_strata, dtype="U16"),
        wind_profiles=np.asarray(wind_names, dtype="U16"),
        snapshot_minutes=np.asarray(SNAPSHOT_MINUTES, dtype=np.int16),
        population_full_bg_estimate=inputs["populations"].astype(np.float64),
        origin_node_ids=np.asarray([-1 if node is None else int(node) for node in inputs["origin_nodes"]], dtype=np.int64),
        baseline_accessible_mask=baseline_access,
        baseline_population_denominator=np.asarray(denominator, dtype=np.float64),
    )

    at_120 = metrics_frame.loc[metrics_frame.snapshot_min.eq(120)]
    mean_loss = float(np.average(
        at_120.newly_isolated_full_bg_population_estimate,
        weights=at_120.scenario_weight,
    ))
    mean_fraction = None if denominator == 0 else mean_loss / denominator
    city_wind_means = {}
    for (city, wind), group in at_120.groupby(["city_stratum", "wind_profile"], sort=True):
        city_wind_means[f"{city}/{wind}"] = {
            "mean_newly_isolated_full_bg_population_estimate": float(
                np.average(group.newly_isolated_full_bg_population_estimate, weights=group.scenario_weight)
            ),
            "mean_fraction_of_fixed_baseline_population": (
                None if denominator == 0 else float(
                    np.average(group.newly_isolated_population_fraction_of_fixed_baseline,
                               weights=group.scenario_weight)
                )
            ),
            "fields": int(len(group)),
        }
    summary = {
        "stage": "L2-METHOD-003/004/006 integrated regional fire-road access panel",
        "design": {
            "seed_entropy": manifest["entropy"],
            "bit_generator": manifest["bit_generator"],
            "numpy_version": manifest["numpy_version"],
            "seeds_per_city": seeds_per_city,
            "independent_ignition_blocks": len(sampled),
            "wind_specific_fields": total_fields,
            "paired_winds_per_block": len(winds),
            "snapshots_min": list(SNAPSHOT_MINUTES),
            "reference_rate_m_min": RATE_M_MIN,
            "contact_radius_m": inputs["index"].contact_radius_m,
            "scenario_weight": 1.0 / total_fields,
            "city_and_wind_weights": "50/50 balanced conditional design; not incident frequencies",
        },
        "cohort": {
            "full_bg_rows": len(inputs["geoids"]),
            "baseline_accessible_bg_rows": int(baseline_access.sum()),
            "baseline_accessible_valid_population_estimate": denominator,
            "preexisting_inaccessible_bg_rows": int((~baseline_access & np.asarray([
                node is not None for node in inputs["origin_nodes"]
            ], dtype=bool)).sum()),
            "unsnapped_bg_rows": int(sum(node is None for node in inputs["origin_nodes"])),
            "missing_population_estimate_rows": int((~valid_population).sum()),
            "zero_population_estimate_rows": int((inputs["populations"] == 0).sum()),
        },
        "reference_120_minute_summary": {
            "mean_newly_isolated_full_bg_population_estimate": mean_loss,
            "mean_fraction_of_fixed_baseline_population": mean_fraction,
            "city_wind_means": city_wind_means,
        },
        "domain_coverage_caveat": {
            "no_contact_directed_arcs": inputs["coverage"]["source_domain_coverage"]["no_contact_directed_arcs"],
            "no_contact_nodes": inputs["coverage"]["source_domain_coverage"]["no_contact_nodes"],
            "candidate_gateways_without_modelled_wildland_contact": inputs["coverage"]["cohort_and_gateway_support"]["candidate_gateways_without_modelled_wildland_contact"],
            "origin_support_status_counts": inputs["coverage"]["cohort_and_gateway_support"]["origin_support_status_counts"],
            "interpretation": "No modelled wildland-cell contact is unknown exposure, not evidence of passability or safety.",
        },
        "outputs": [
            str(output_dir / "scenario_snapshot_metrics.csv"),
            str(output_dir / "scenario_first_isolation.csv"),
            str(output_dir / "scenario_bg_status.npz"),
        ],
        "interpretation": (
            "Conditional modeled reachability to candidate outward road gateways. "
            "Gateways are not verified safe exits; full-BG ACS estimates are origin-proxy weights, "
            "not observed evacuees or people actually cut off. Fire and closure assumptions are uncalibrated."
        ),
    }
    _atomic_json(output_dir / "scenario_panel_summary.json", summary)
    return {
        "summary": summary,
        "elapsed_seconds": round(time.perf_counter() - started, 3),
        "reused_checkpoints": int(sum(
            bool(json.loads(line).get("reused_checkpoint"))
            for line in progress_path.read_text(encoding="utf-8").splitlines()
        )),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=ROOT / "data")
    parser.add_argument("--results-root", type=Path, default=ROOT / "results")
    parser.add_argument("--index", type=Path, default=ROOT / "temp/road_exposure_index.npz")
    parser.add_argument("--checkpoint-dir", type=Path, default=ROOT / "temp/regional_panel_64")
    parser.add_argument("--seeds-per-city", type=int, choices=(32, 64, 128, 256), default=64)
    parser.add_argument("--no-resume", action="store_true")
    args = parser.parse_args()
    result = run_panel(
        args.data_root, args.results_root, args.index, args.checkpoint_dir,
        seeds_per_city=args.seeds_per_city, resume=not args.no_resume,
    )
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
