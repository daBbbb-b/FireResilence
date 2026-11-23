"""Per-square means over a square's own fire samples, from a pairs table of summarize_regional.py.

    python summarize_own.py --pairs DIR/safe120_pairs.csv [more pairs files] --draws ignition_draws.csv --out squares.csv

For every pairs file, horizon and square: the mean over the square's 64 fire samples (32 ignition ranks x 2 winds,
reused ignitions weighted as in V4) of the four AUCs and of the resident columns. A fire without a row for its own
square caused no loss there: AUCs of 1 and no residents affected.
"""
import argparse
from pathlib import Path

import pandas as pd

METRICS = ["safety", "connectivity", "reliability", "efficiency"]
PEOPLE = ["pop_closed", "pop_unsafe", "pop_leaving"]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pairs", type=Path, nargs="+", required=True)
    p.add_argument("--draws", type=Path, required=True)
    p.add_argument("--winds", default="diablo,onshore")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    draws = pd.read_csv(args.draws)
    winds = args.winds.split(",")
    samples = pd.concat([draws[["grid_id", "ignition_rank", "source_ignition_rank"]].assign(wind=w) for w in winds])
    parts = []
    for path in args.pairs:
        pairs = pd.read_csv(path)
        own = pairs[pairs.unit == pairs.grid_id]
        people = [c for c in PEOPLE if c in own.columns]
        for horizon, part in own.groupby("horizon"):
            merged = samples.merge(part, how="left", left_on=["grid_id", "source_ignition_rank", "wind"],
                                   right_on=["grid_id", "rank", "wind"])
            merged[METRICS] = merged[METRICS].fillna(1.0)
            merged[people] = merged[people].fillna(0.0)
            table = merged.groupby("grid_id")[METRICS + people].mean()
            table["fires_with_loss"] = merged.groupby("grid_id")["fire"].count()
            parts.append(table.assign(label=path.stem.replace("_pairs", ""), horizon=horizon).reset_index())
    out = pd.concat(parts, ignore_index=True)
    out.to_csv(args.out, index=False, float_format="%.8g")
    print(f"[OK] {args.out}: {len(out)} rows, labels {sorted(out.label.unique())}")


if __name__ == "__main__":
    main()
