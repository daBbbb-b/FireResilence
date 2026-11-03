"""L4-METHOD-011 Line B: per-unit ignitions on V2's 1.5-km squares.

  python -m scripts.run_line_b --workers 16

Reads V2 square polygons from the read-only V2 explorer package, reuses the
frozen Line A DEM/fuel/network/contact index, writes results/line_b/.
Outputs are conditional topological proxies, not evacuation results.
"""

from __future__ import annotations

import argparse
import json
from multiprocessing import Pool
from pathlib import Path
import time

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

from scripts.run_regional_panel import _atomic_csv, _atomic_json, _load_regional_inputs
from src.fire_arrival import fire_arrival, traversable_fuel_mask
from src.line_b import (
    ENTROPY, MAX_K, build_network_arrays, build_unit_baseline, class_weights,
    evaluate_snapshot, exit_distances, hazard_class_of_points, load_v2_square, parse_grid_id,
    unit_nodes, weighted_permutation,
)
from src.regional_panel import SNAPSHOT_MINUTES
from src.road_exposure import exposure_times


ROOT = Path(__file__).resolve().parents[1]
V2_ASSETS = Path("D:/Projects/wildfire-grid1500-explorer/assets")
RATE_M_MIN = 6.0
_STATE: dict = {}


def _fhsz_layers(data_root: Path):
    path = data_root / "processed/fhsz/berkeley_oakland_fhsz.gpkg"
    out = []
    for layer in ("lra_2025_recommended", "sra_2024_effective"):
        frame = gpd.read_file(path, layer=layer).to_crs(26910)
        frame = frame[frame.FHSZ_Description.isin(["Moderate", "High", "Very High", "NonWildland"])]
        out.append((list(frame.geometry), list(frame.FHSZ_Description)))
    return out


def build_units(inputs: dict, data_root: Path, assets: Path) -> tuple[dict, dict, list[dict]]:
    """Squares, eligible-cell weighted permutations and the unit manifest."""
    grid = inputs["grid"]
    burnable = traversable_fuel_mask(inputs["fuel"], inputs["inside"]) & np.isfinite(inputs["elevation"])
    flat = np.flatnonzero(burnable)
    rows, cols = np.divmod(flat, inputs["fuel"].shape[1])
    x = grid["first_x_center_m"] + cols * grid["cell_size_m"]
    y = grid["first_y_center_m"] - rows * grid["cell_size_m"]
    (lra_p, lra_c), (sra_p, sra_c) = _fhsz_layers(data_root)
    squares = {p.stem: load_v2_square(p) for p in sorted(assets.glob("G1500_*.js"))}
    manifest_units: list[dict] = []
    ignitions: dict[str, list[dict]] = {}
    for grid_id, square in squares.items():
        col, row = parse_grid_id(grid_id)
        hit = shapely.covers(square, shapely.points(x, y))
        eligible = np.flatnonzero(hit)
        record = {"grid_id": grid_id, "col": col, "row": row,
                  "square_area_m2": float(square.area), "eligible_cells": int(len(eligible))}
        if len(eligible):
            classes = hazard_class_of_points(x[eligible], y[eligible], lra_p, lra_c, sra_p, sra_c)
            weights = class_weights(classes)
            order = weighted_permutation(weights, col, row)[:MAX_K]
            ignitions[grid_id] = [{
                "rank": rank, "row": int(rows[eligible[i]]), "col": int(cols[eligible[i]]),
                "x_center_m": float(x[eligible[i]]), "y_center_m": float(y[eligible[i]]),
                "hazard_class": str(classes[i]), "weight": float(weights[i]),
            } for rank, i in enumerate(order.tolist(), start=1)]
            record["class_counts"] = json.dumps({c: int((classes == c).sum()) for c in sorted(set(classes))})
        record["ignitions_drawn"] = len(ignitions.get(grid_id, []))
        manifest_units.append(record)
    return squares, ignitions, manifest_units


def _init_worker(data_root: str, results_root: str, index_path: str, squares_wkt: dict,
                 checkpoint_dir: str):
    inputs = _load_regional_inputs(Path(data_root), Path(results_root), Path(index_path))
    net = build_network_arrays(inputs["graph"], inputs["index"], inputs["exits"])
    inputs["net"] = net
    inputs["squares"] = {k: shapely.from_wkt(v) for k, v in squares_wkt.items()}
    inputs["checkpoint_dir"] = checkpoint_dir
    _STATE.update(inputs)


def run_grid(task: tuple[str, list[dict], list[dict]]) -> tuple[str, str, float]:
    grid_id, ignition_list, winds = task
    started = time.perf_counter()
    s = _STATE
    net, index = s["net"], s["index"]
    unit = unit_nodes(net, s["graph"], index, s["squares"][grid_id], grid_id)
    out_path = Path(s["checkpoint_dir"]) / f"{grid_id}.csv"
    if len(unit.nodes) < 2:
        pd.DataFrame().to_csv(out_path, index=False)
        return grid_id, "unsupported_nodes", time.perf_counter() - started
    base = build_unit_baseline(net, unit)
    if base.access0.sum() < 1:
        pd.DataFrame().to_csv(out_path, index=False)
        return grid_id, "unsupported_access", time.perf_counter() - started
    rows: list[dict] = []
    for ign in ignition_list:
        for wind in winds:
            fire = fire_arrival(
                s["elevation"], s["fuel"], s["inside"], int(ign["row"]), int(ign["col"]),
                wind_bearing_deg=float(wind["downwind_bearing_grid_deg"]),
                wind_k=float(wind["wind_k"]), reference_rate_m_min=RATE_M_MIN,
                first_x_center_m=float(s["grid"]["first_x_center_m"]),
                first_y_center_m=float(s["grid"]["first_y_center_m"]),
                cell_size_m=float(s["grid"]["cell_size_m"]), crs_epsg=int(s["grid"]["crs_epsg"]),
            )
            exposure = exposure_times(index, fire.arrival_minutes)
            edge_t, node_t = exposure.edge_arrival_min, exposure.node_arrival_min
            cache: dict[tuple[int, int], tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
            for minute in SNAPSHOT_MINUTES:
                failed_edge = np.isfinite(edge_t) & (edge_t <= minute)
                failed_node = np.isfinite(node_t) & (node_t <= minute)
                key = (int(failed_edge.sum()), int(failed_node.sum()))
                if key not in cache:
                    cache.clear()
                    cache[key] = (failed_edge, failed_node,
                                  exit_distances(net, failed_edge, failed_node))
                fe, fn, dist_all = cache[key]
                metrics = evaluate_snapshot(net, base, fe, fn, dist_all)
                rows.append({
                    "grid_id": grid_id, "ignition_rank": int(ign["rank"]),
                    "ignition_class": ign["hazard_class"], "wind_profile": wind["name"],
                    "snapshot_min": minute, "failed_arcs": key[0], "failed_nodes": key[1],
                    "fire_cells_reached": int((fire.status == 1).sum()), **metrics,
                })
    frame = pd.DataFrame(rows)
    partial = out_path.with_name(out_path.name + ".partial")
    frame.to_csv(partial, index=False, float_format="%.8f")
    partial.replace(out_path)
    return grid_id, "ok", time.perf_counter() - started


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=ROOT / "data")
    parser.add_argument("--results-root", type=Path, default=ROOT / "results")
    parser.add_argument("--out", type=Path, default=ROOT / "results/line_b")
    parser.add_argument("--index", type=Path, default=ROOT / "temp/road_exposure_index.npz")
    parser.add_argument("--checkpoint-dir", type=Path, default=ROOT / "temp/line_b")
    parser.add_argument("--assets", type=Path, default=V2_ASSETS)
    parser.add_argument("--workers", type=int, default=12)
    parser.add_argument("--limit-grids", type=int, default=0)
    parser.add_argument("--max-k", type=int, default=MAX_K)
    parser.add_argument("--no-resume", action="store_true")
    args = parser.parse_args()
    started = time.perf_counter()
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    args.checkpoint_dir.mkdir(parents=True, exist_ok=True)

    inputs = _load_regional_inputs(args.data_root, args.results_root, args.index)
    squares, ignitions, unit_rows = build_units(inputs, args.data_root, args.assets)
    winds = inputs["manifest"]["fire_scenario"]["wind_profiles"]
    _atomic_csv(out / "unit_manifest.csv", pd.DataFrame(unit_rows))
    _atomic_json(out / "ignition_manifest.json", {
        "schema_version": 1, "method": "L4-METHOD-011 per-unit weighted ignitions",
        "entropy": ENTROPY, "max_k": MAX_K, "bit_generator": "PCG64",
        "weights": "V2 class weights (Moderate 1, High 2, Very High 2, NonWildland 0.1, outside 0.1)",
        "wind_profiles": winds, "reference_rate_m_min": RATE_M_MIN,
        "snapshot_minutes": list(SNAPSHOT_MINUTES), "ignitions": ignitions,
    })
    squares_wkt = {k: v.wkt for k, v in squares.items()}
    tasks = []
    for grid_id in sorted(squares):
        if grid_id not in ignitions:
            continue
        done = args.checkpoint_dir / f"{grid_id}.csv"
        if done.is_file() and not args.no_resume:
            continue
        tasks.append((grid_id, ignitions[grid_id][: args.max_k], winds))
    if args.limit_grids:
        tasks = tasks[: args.limit_grids]
    print(json.dumps({"grids_with_cells": len(ignitions), "todo": len(tasks)}), flush=True)
    del inputs
    state_args = (str(args.data_root), str(args.results_root), str(args.index), squares_wkt,
                  str(args.checkpoint_dir))

    with Pool(args.workers, initializer=_init_worker, initargs=state_args) as pool:
        for n, (grid_id, status, seconds) in enumerate(pool.imap_unordered(run_grid, tasks), start=1):
            print(json.dumps({"done": n, "of": len(tasks), "grid": grid_id, "status": status,
                              "seconds": round(seconds, 1),
                              "elapsed": round(time.perf_counter() - started, 1)}), flush=True)

    frames = [pd.read_csv(p) for p in sorted(args.checkpoint_dir.glob("G1500_*.csv"))
              if p.stat().st_size > 5]
    metrics = pd.concat(frames, ignore_index=True)
    _atomic_csv(out / "fire_snapshot_metrics.csv", metrics, float_format="%.8f")
    print(json.dumps({"rows": len(metrics), "grids": int(metrics.grid_id.nunique()),
                      "runtime_s": round(time.perf_counter() - started, 1)}), flush=True)


if __name__ == "__main__":
    main()
