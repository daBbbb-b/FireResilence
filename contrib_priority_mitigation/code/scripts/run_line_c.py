"""Line C evaluation: ELMFIRE arrivals -> 60-m road failure -> Line B outcomes (L5-METHOD-012).

  python -m scripts.run_line_c --work ~/wf/work --variant W --ranks 1-8 --workers 4

Reads work/arrivals/<grid>_r<rank>_<wind>_<variant>.npz written by
scripts/elmfire/run_batch.py, applies the all-cell contact index (and, as a
diagnostic, the original wildland-only index) and evaluates the same own-square
outcomes as Line B. Conditional model output, not an evacuation result.
"""

from __future__ import annotations

import argparse
import json
from multiprocessing import Pool
from pathlib import Path
import time

import numpy as np
import pandas as pd
import shapely

from scripts.run_line_b import V2_ASSETS, build_units
from scripts.run_regional_panel import _atomic_csv, _load_regional_inputs
from src.line_b import (
    build_network_arrays, build_unit_baseline, evaluate_snapshot, exit_distances, unit_nodes,
)
from src.regional_panel import SNAPSHOT_MINUTES
from src.road_exposure import exposure_times, load_road_exposure_index

ROOT = Path(__file__).resolve().parents[1]
HORIZON_MIN = 120
SNAPS = tuple(m for m in SNAPSHOT_MINUTES if m <= HORIZON_MIN)
_STATE: dict = {}


def parse_ranks(text: str) -> list[int]:
    lo, hi = text.split("-")
    return list(range(int(lo), int(hi) + 1))


def _init_worker(data_root, results_root, index_path, all_index_path, squares_wkt, urban_path,
                 arrivals_dir, variant, checkpoint_dir):
    inputs = _load_regional_inputs(Path(data_root), Path(results_root), Path(index_path))
    inputs["net"] = build_network_arrays(inputs["graph"], inputs["index"], inputs["exits"])
    all_index = load_road_exposure_index(Path(all_index_path))
    if all_index.edge_ids != inputs["index"].edge_ids or all_index.node_ids != inputs["index"].node_ids:
        raise ValueError("All-cell index must keep the original edge and node order")
    inputs["all_index"] = all_index
    inputs["squares"] = {k: shapely.from_wkt(v) for k, v in squares_wkt.items()}
    inputs["urban"] = np.load(urban_path) if urban_path else None
    inputs.update(arrivals_dir=arrivals_dir, variant=variant, checkpoint_dir=checkpoint_dir)
    _STATE.update(inputs)


def _snapshots(net, base, edge_t, node_t):
    out = []
    cache: dict = {}
    for minute in SNAPS:
        failed_edge = np.isfinite(edge_t) & (edge_t <= minute)
        failed_node = np.isfinite(node_t) & (node_t <= minute)
        key = (int(failed_edge.sum()), int(failed_node.sum()))
        if key not in cache:
            cache.clear()
            cache[key] = (failed_edge, failed_node, exit_distances(net, failed_edge, failed_node))
        fe, fn, dist_all = cache[key]
        out.append((minute, key, evaluate_snapshot(net, base, fe, fn, dist_all)))
    return out


def run_grid(task):
    grid_id, ignition_list, winds, ranks = task
    started = time.perf_counter()
    s = _STATE
    net, index, all_index = s["net"], s["index"], s["all_index"]
    unit = unit_nodes(net, s["graph"], index, s["squares"][grid_id], grid_id)
    out_path = Path(s["checkpoint_dir"]) / f"{grid_id}.csv"
    if len(unit.nodes) < 2:
        pd.DataFrame().to_csv(out_path, index=False)
        return grid_id, "unsupported_nodes", 0, time.perf_counter() - started
    base = build_unit_baseline(net, unit)
    if base.access0.sum() < 1:
        pd.DataFrame().to_csv(out_path, index=False)
        return grid_id, "unsupported_access", 0, time.perf_counter() - started
    rows, missing = [], 0
    for ign in ignition_list:
        if ign["rank"] not in ranks:
            continue
        for wind in winds:
            path = Path(s["arrivals_dir"]) / f"{grid_id}_r{ign['rank']:02d}_{wind}_{s['variant']}.npz"
            if not path.is_file():
                missing += 1
                continue
            arrival = np.load(path)["arrival_min"].astype(np.float64)
            new = exposure_times(all_index, arrival)
            old = exposure_times(index, arrival)
            reached = int(np.isfinite(arrival).sum())
            urban_reached = int((np.isfinite(arrival) & s["urban"]).sum()) if s["urban"] is not None else -1
            new_snaps = _snapshots(net, base, new.edge_arrival_min, new.node_arrival_min)
            old_snaps = _snapshots(net, base, old.edge_arrival_min, old.node_arrival_min)
            for (minute, key, metrics), (_, okey, ometrics) in zip(new_snaps, old_snaps, strict=True):
                rows.append({
                    "grid_id": grid_id, "ignition_rank": int(ign["rank"]),
                    "ignition_class": ign["hazard_class"], "wind_profile": wind,
                    "variant": s["variant"], "snapshot_min": minute,
                    "failed_arcs": key[0], "failed_nodes": key[1],
                    "fire_cells_reached": reached, "urban_cells_reached": urban_reached,
                    "ignited": bool(reached > 0), **metrics,
                    "old_failed_arcs": okey[0], "old_loss_frac": ometrics["loss_frac"],
                    "old_burn_frac": ometrics["burn_frac"],
                })
    frame = pd.DataFrame(rows)
    partial = out_path.with_name(out_path.name + ".partial")
    frame.to_csv(partial, index=False, float_format="%.8f")
    partial.replace(out_path)
    return grid_id, "ok", missing, time.perf_counter() - started


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--variant", choices=("V", "W", "L"), default="W")
    parser.add_argument("--winds", default="diablo,onshore,diablo_extreme")
    parser.add_argument("--ranks", default="1-8")
    parser.add_argument("--data-root", type=Path, default=ROOT / "data")
    parser.add_argument("--results-root", type=Path, default=ROOT / "results")
    parser.add_argument("--index", type=Path, default=ROOT / "temp/road_exposure_index.npz")
    parser.add_argument("--all-index", type=Path, default=ROOT / "temp/road_exposure_index_allcells.npz")
    parser.add_argument("--manifest", type=Path, default=ROOT / "results/line_b/ignition_manifest.json")
    parser.add_argument("--assets", type=Path, default=V2_ASSETS)
    parser.add_argument("--urban", type=Path, default=None, help="npy bool mask of urban (fuel 91) cells")
    parser.add_argument("--out", type=Path, default=ROOT / "results/line_c")
    parser.add_argument("--checkpoint-dir", type=Path, default=None)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--limit-grids", type=int, default=0)
    args = parser.parse_args()
    started = time.perf_counter()
    ranks = set(parse_ranks(args.ranks))
    winds = args.winds.split(",")
    ck = args.checkpoint_dir or (ROOT / f"temp/line_c_{args.variant}")
    ck.mkdir(parents=True, exist_ok=True)
    args.out.mkdir(parents=True, exist_ok=True)

    inputs = _load_regional_inputs(args.data_root, args.results_root, args.index)
    squares, _, _ = build_units(inputs, args.data_root, args.assets)
    manifest = json.loads(args.manifest.read_text(encoding="utf-8"))["ignitions"]
    summary = pd.read_csv(args.results_root / "line_b/unit_summary.csv")
    supported = sorted(summary.grid_id)
    tasks = [(g, manifest[g], winds, ranks) for g in supported if g in manifest]
    if args.limit_grids:
        tasks = tasks[: args.limit_grids]
    squares_wkt = {k: v.wkt for k, v in squares.items()}
    del inputs
    print(json.dumps({"units": len(tasks), "ranks": sorted(ranks), "winds": winds,
                      "variant": args.variant}), flush=True)
    state_args = (str(args.data_root), str(args.results_root), str(args.index), str(args.all_index),
                  squares_wkt, str(args.urban) if args.urban else None,
                  str(args.work / "arrivals"), args.variant, str(ck))
    with Pool(args.workers, initializer=_init_worker, initargs=state_args) as pool:
        for n, (grid_id, status, missing, seconds) in enumerate(
                pool.imap_unordered(run_grid, tasks), start=1):
            print(json.dumps({"done": n, "of": len(tasks), "grid": grid_id, "status": status,
                              "missing_fires": missing, "seconds": round(seconds, 1)}), flush=True)
    frames = [pd.read_csv(p) for p in sorted(ck.glob("G1500_*.csv")) if p.stat().st_size > 5]
    metrics = pd.concat(frames, ignore_index=True)
    _atomic_csv(args.out / f"fire_snapshot_metrics_{args.variant}.csv", metrics, float_format="%.8f")
    print(json.dumps({"rows": len(metrics), "units": int(metrics.grid_id.nunique()),
                      "runtime_s": round(time.perf_counter() - started, 1)}), flush=True)


if __name__ == "__main__":
    main()
