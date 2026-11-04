"""All-cell 60-m road contact index for ELMFIRE fires (L5-METHOD-012).

The METHOD-004 index only holds traversable wildland cells, so burning urban
cells could never fail a road. Here every in-buffer 30 m cell with a finite
DEM value is an eligible contact cell; graph, grid, radius and ordering are
otherwise identical, so the edge and node order matches the original index.
Not a fire or egress result.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import time

import numpy as np

from scripts.build_road_exposure import _load_inputs
from src.road_exposure import build_road_exposure_index, save_road_exposure_index

ROOT = Path(__file__).resolve().parents[1]
ANY_TRAVERSABLE_CODE = 102  # any code listed in FUEL_MULTIPLIERS; only the mask is used


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=ROOT / "data")
    parser.add_argument("--out", type=Path, default=ROOT / "temp/road_exposure_index_allcells.npz")
    args = parser.parse_args()
    started = time.perf_counter()
    graph, _, elevation, fuel, inside, grid = _load_inputs(args.data_root)
    all_cells = np.full(fuel.shape, ANY_TRAVERSABLE_CODE, dtype=fuel.dtype)
    index = build_road_exposure_index(
        graph, elevation, all_cells, inside,
        first_x_center_m=grid["first_x_center_m"], first_y_center_m=grid["first_y_center_m"],
        cell_size_m=grid["cell_size_m"], crs_epsg=grid["crs_epsg"], contact_radius_m=60.0)
    save_road_exposure_index(index, args.out)
    print(json.dumps({
        "out": str(args.out), "eligible_cells": int(len(index.valid_cell_flat_indices)),
        "edges": len(index.edge_ids), "nodes": len(index.node_ids),
        "arcs_without_contact": int(sum(len(c) == 0 for c in index.edge_cell_indices)),
        "seconds": round(time.perf_counter() - started, 1)}))


if __name__ == "__main__":
    main()
