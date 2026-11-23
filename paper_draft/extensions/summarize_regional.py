"""Reduce the per-snapshot output of regional_egress.py to small tables for the paper notebook.

    python summarize_regional.py --run OUT_DIR --label spill120 --horizons 120 --dest paper_draft/extension_results

Writes <dest>/<label>_pairs.csv, one row per fire, square it reached and horizon (normalised AUC of the four
indicators, residents affected at the horizon), and <dest>/<label>_nofire.csv, the same columns for each square
without fire. A fire missing from the pairs table for a square leaves that square at its no-fire values.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

METRICS = ["safety", "connectivity", "reliability", "efficiency"]
END = ["origin_count", "pop_total", "pop_closed", "pop_unsafe", "n_closed", "n_unsafe"]


def reduce(table, keys, horizon):
    part = table[table.minute <= horizon].sort_values(keys + ["minute"])
    auc = part.groupby(keys)[METRICS].agg(lambda s: np.trapezoid(s.to_numpy(), dx=1.0) / (len(s) - 1))
    end = part[part.minute == horizon].set_index(keys)[END + [c for c in ("n_leaving", "pop_leaving") if c in part.columns]]
    return auc.join(end).assign(horizon=horizon).reset_index()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run", type=Path, required=True)
    p.add_argument("--label", required=True)
    p.add_argument("--horizons", default="120")
    p.add_argument("--dest", type=Path, required=True)
    args = p.parse_args()
    args.dest.mkdir(parents=True, exist_ok=True)
    horizons = list(map(int, args.horizons.split(",")))
    parts = [pd.read_csv(path).assign(grid_id=path.stem) for path in sorted(args.run.glob("G1500_*.csv"))]
    table = pd.concat(parts, ignore_index=True)
    keys = ["fire", "unit", "rank", "wind", "grid_id"]
    pairs = pd.concat([reduce(table, keys, h) for h in horizons], ignore_index=True)
    pairs.to_csv(args.dest / f"{args.label}_pairs.csv", index=False, float_format="%.8g")
    nofire = pd.read_csv(args.run / "no_fire.csv")
    nofire = pd.concat([reduce(nofire, ["grid_id"], h) for h in horizons], ignore_index=True)
    nofire.to_csv(args.dest / f"{args.label}_nofire.csv", index=False, float_format="%.8g")
    print(f"[OK] {args.label}: {len(pairs)} pair rows over {pairs.fire.nunique()} fires, {len(nofire)} no-fire rows")


if __name__ == "__main__":
    main()
