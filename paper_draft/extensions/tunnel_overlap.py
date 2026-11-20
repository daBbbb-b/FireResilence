"""Overlap of the ELMFIRE fires started at the 1991 Tunnel Fire proxy ignition with the mapped FRAP perimeter.

    python tunnel_overlap.py --perimeter OUT/historical_fires/FRAP-TUNNEL-1991_r01_diablo_W.npz \
        --arrivals elm/regional240/arrivals elm/tunnel480/arrivals --out paper_draft/extension_results/tunnel_overlap.csv

For each simulated fire and elapsed time: burned cells, cells inside the perimeter, recall (share of the perimeter
burned), precision (share of burned cells inside the perimeter) and intersection over union. The perimeter is a
final outline without a time stamp, so this is a plausibility check of size and direction, not a validation.
"""
import argparse
import csv
from pathlib import Path
import re

import numpy as np


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--perimeter", type=Path, required=True)
    p.add_argument("--arrivals", type=Path, nargs="+", required=True)
    p.add_argument("--minutes", default="60,120,240,360,480")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    with np.load(args.perimeter) as f:
        inside = np.isfinite(f["arrival_min"])
    rows = [["case", "simulated_minutes", "minute", "burned_cells", "perimeter_cells", "overlap_cells", "recall",
             "precision", "iou", "centroid_dx_m", "centroid_dy_m"]]
    py, px = np.nonzero(inside)
    for folder in args.arrivals:
        for path in sorted(folder.glob("TUNNEL_r*_W.npz")):
            with np.load(path) as f:
                a = f["arrival_min"]
            simulated = int(re.search(r"(\d+)$", folder.parent.name).group(1))    # .../regional240/arrivals
            for t in map(int, args.minutes.split(",")):
                if t > simulated:
                    continue
                burned = np.isfinite(a) & (a <= t)
                overlap = int((burned & inside).sum())
                union = int((burned | inside).sum())
                by, bx = np.nonzero(burned)
                rows.append([path.stem, simulated, t, int(burned.sum()), int(inside.sum()), overlap,
                             overlap / inside.sum(), overlap / max(burned.sum(), 1), overlap / union,
                             30 * (bx.mean() - px.mean()) if len(bx) else "", -30 * (by.mean() - py.mean()) if len(by) else ""])
    with args.out.open("w", newline="") as f:
        csv.writer(f).writerows(rows)
    print(f"[OK] {len(rows) - 1} rows")


if __name__ == "__main__":
    main()
