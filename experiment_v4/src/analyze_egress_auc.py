"""Summarize the final four egress metrics as normalized square-level AUCs."""
from pathlib import Path

import numpy as np
import pandas as pd

FIELDS = ["safety", "connectivity", "reliability", "efficiency"]
MINUTES = np.arange(0, 121, 10)


def main():
    project = Path(__file__).resolve().parents[1]
    folder = project / "output/strict_local_v2_resampled"
    expected = pd.MultiIndex.from_product(
        [range(1, 33), ["diablo", "onshore"], MINUTES],
        names=["ignition_rank", "wind", "minute"])
    rows = []
    for path in sorted(folder.glob("G1500_*.csv")):
        frame = pd.read_csv(path).set_index(expected.names)
        if not frame.index.is_unique or len(frame) != len(expected) or not expected.difference(frame.index).empty:
            raise ValueError(f"Incomplete or duplicated snapshots in {path}")
        curves = frame.reindex(expected)[FIELDS].to_numpy().reshape(32, 2, 13, 4).mean(axis=(0, 1))
        rows.append((path.stem, *np.trapezoid(curves, x=MINUTES, axis=0) / 120))
    if len(rows) != 111:
        raise ValueError(f"Expected 111 squares, found {len(rows)}")
    pd.DataFrame(rows, columns=["grid_id", *FIELDS]).to_csv(folder / "square_auc.csv", index=False)


if __name__ == "__main__":
    main()
