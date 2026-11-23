"""Reduce the per-snapshot tables of extended_egress.py to two small tables that the paper notebook reads.

    python paper_draft/extensions/summarize_fires.py --run OUT_DIR --label reference --horizons 120,180,240 --dest paper_draft/extension_results

Writes <dest>/<label>_fires.csv (one row per square, fire sample and horizon: normalised AUC of the four
indicators and residents affected at the horizon) and <dest>/<label>_curves.csv (mean curve per square and wind).
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

METRICS = ["safety", "connectivity", "reliability", "efficiency"]
KEYS = ["grid_id", "ignition_rank", "source_ignition_rank", "wind"]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run", type=Path, required=True)
    p.add_argument("--label", required=True)
    p.add_argument("--horizons", default="120")
    p.add_argument("--dest", type=Path, required=True)
    args = p.parse_args()
    args.dest.mkdir(parents=True, exist_ok=True)
    table = pd.concat([pd.read_csv(path) for path in sorted(args.run.glob("G1500_*.csv"))], ignore_index=True)
    table = table.sort_values(KEYS + ["minute"])
    baseline_unsafe = table[table.minute == 0].set_index(KEYS).pop_unsafe.rename("pop_unsafe_at_0")
    parts = []
    for horizon in map(int, args.horizons.split(",")):
        part = table[table.minute <= horizon]
        auc = part.groupby(KEYS)[METRICS].agg(lambda s: np.trapezoid(s.to_numpy(), dx=1.0) / (len(s) - 1))
        end = part[part.minute == horizon].set_index(KEYS)[
            ["origin_count", "pop_total", "pop_closed", "pop_unsafe", "n_closed", "n_unsafe"]]
        parts.append(auc.join(end).join(baseline_unsafe).assign(horizon=horizon).reset_index())
    fires = pd.concat(parts, ignore_index=True)
    fires.insert(0, "scenario", args.label)
    fires.to_csv(args.dest / f"{args.label}_fires.csv", index=False, float_format="%.8g")
    curves = table.groupby(["grid_id", "wind", "minute"])[METRICS + ["pop_closed", "pop_unsafe"]].mean().reset_index()
    curves.insert(0, "scenario", args.label)
    curves.to_csv(args.dest / f"{args.label}_curves.csv", index=False, float_format="%.8g")
    print(f"[OK] {args.label}: {len(fires)} fire rows, {len(curves)} curve rows")


if __name__ == "__main__":
    main()
