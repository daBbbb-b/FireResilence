"""Road-to-fire-cell contact index at another closure distance.

V4 closes a link or node when fire arrives within 60 m of it (roads/fire_contacts_60m.npz, every 30 m cell of the
routing buffer is a possible contact, see contrib_priority_mitigation/code/scripts/build_allcell_index.py). This
script builds the same index with another radius, so that extended_egress.py --contacts can test how much the
results depend on that distance. It needs the processed inputs of the team's ELMFIRE line (street graph, DEM and
fuel grids) and osmnx.

    python build_contact_index.py --data-root RESEARCH_REPO/data --radius 30 --out fire_contacts_30m.npz
"""
import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "contrib_priority_mitigation/code"))
from scripts.build_road_exposure import _load_inputs  # noqa: E402
from src.road_exposure import build_road_exposure_index, save_road_exposure_index  # noqa: E402


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root", type=Path, required=True)
    p.add_argument("--radius", type=float, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    started = time.perf_counter()
    graph, _, elevation, fuel, inside, grid = _load_inputs(args.data_root)
    every_cell = np.full(fuel.shape, 102, dtype=fuel.dtype)        # any traversable code: only the mask is used
    index = build_road_exposure_index(
        graph, elevation, every_cell, inside, first_x_center_m=grid["first_x_center_m"],
        first_y_center_m=grid["first_y_center_m"], cell_size_m=grid["cell_size_m"], crs_epsg=grid["crs_epsg"],
        contact_radius_m=args.radius)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    save_road_exposure_index(index, args.out)
    print(json.dumps({"out": str(args.out), "radius_m": args.radius, "edges": len(index.edge_ids),
                      "nodes": len(index.node_ids), "eligible_cells": int(len(index.valid_cell_flat_indices)),
                      "contacts": int(sum(len(c) for c in index.edge_cell_indices)),
                      "seconds": round(time.perf_counter() - started, 1)}))


if __name__ == "__main__":
    main()
