"""Fires started at the 1991 Tunnel Fire ignition cells, for several sets of inputs, against the 1991 record.

    python tunnel_benchmark.py --perimeter OUT/historical_fires/FRAP-TUNNEL-1991_r01_diablo_W.npz \
        --buildings INPUTS/buildings/building_cells.npz --manifest elm/regional240/regional_manifest.json \
        --runs corrected=elm/c_tunnel480/arrivals all_footprints=elm/urban/fp0/tunnel/arrivals ... \
        --out paper_draft/corrected_results/tunnel_benchmark.csv

The fires are run with run_fires.py (--only TUNNEL) on inputs prepared by corrected_inputs.py or
build_urban_inputs.py. One row per input set, fire and elapsed time: burned area, overlap with the mapped
perimeter (recall = share of the perimeter burned, precision = share of the burned cells inside it), buildings
whose centroid lies in a burned cell (all Overture footprints, the same count for every input set) and the
largest distance from the ignition cell. The perimeter is the final outline and the buildings are today's, so
this is a comparison of size, direction and pace, not a reconstruction of the 1991 fire.
"""
import argparse
import csv
import json
from pathlib import Path
import re

import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--perimeter", type=Path, required=True)
    parser.add_argument("--buildings", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--runs", nargs="+", required=True, help="label=folder with TUNNEL_r*_W.npz arrival files")
    parser.add_argument("--minutes", default="60,120,240,480")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    with np.load(args.perimeter) as f:
        inside = np.isfinite(f["arrival_min"])
    with np.load(args.buildings) as f:
        centroids = f["centroids"].astype(np.int64)
    ignition = {int(i["rank"]): (int(i["row"]), int(i["col"])) for i in json.loads(args.manifest.read_text())["ignitions"]["TUNNEL"]}
    minutes = [int(m) for m in args.minutes.split(",")]
    rows = []
    for run in args.runs:
        label, folder = run.split("=", 1)
        for path in sorted(Path(folder).glob("TUNNEL_r*_W.npz")):
            rank, wind = re.match(r"TUNNEL_r(\d+)_(.+)_W$", path.stem).groups()
            row0, col0 = ignition[int(rank)]
            with np.load(path) as f:
                arrival = f["arrival_min"]
            for minute in minutes:
                burned = arrival <= minute
                overlap = int((burned & inside).sum())
                yy, xx = np.nonzero(burned)
                rows.append({"inputs": label, "case": path.stem, "wind": wind, "minute": minute, "burned_cells": int(burned.sum()),
                             "burned_km2": round(float(burned.sum() * 0.0009), 4), "overlap_cells": overlap,
                             "perimeter_cells": int(inside.sum()), "recall": overlap / inside.sum(),
                             "precision": overlap / max(int(burned.sum()), 1), "iou": overlap / int((burned | inside).sum()),
                             "buildings": int(centroids[burned].sum()), "buildings_in_perimeter": int(centroids[burned & inside].sum()),
                             "perimeter_buildings": int(centroids[inside].sum()),
                             "reach_m": round(float(30 * np.hypot(yy - row0, xx - col0).max()), 1) if len(yy) else 0.0})
    with args.out.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"perimeter {int(inside.sum())} cells ({inside.sum() * 0.0009:.2f} km2), buildings with centroid inside today: {int(centroids[inside].sum())}")
    print(f"{'inputs':24s} {'wind':15s} {'min':>4s} {'n':>2s} {'km2':>7s} {'recall':>7s} {'prec':>6s} {'iou':>6s} {'bldgs':>7s} {'reach_m':>8s}   medians over ignition cells")
    keys = []
    for r in rows:
        key = (r["inputs"], r["wind"], r["minute"])
        if key not in keys:
            keys.append(key)
    for key in keys:
        sub = [r for r in rows if (r["inputs"], r["wind"], r["minute"]) == key]

        def med(name):
            return float(np.median([r[name] for r in sub]))

        print(f"{key[0]:24s} {key[1]:15s} {key[2]:4d} {len(sub):2d} {med('burned_km2'):7.3f} {med('recall'):7.3f} {med('precision'):6.2f} "
              f"{med('iou'):6.3f} {med('buildings'):7.0f} {med('reach_m'):8.0f}")


if __name__ == "__main__":
    main()
