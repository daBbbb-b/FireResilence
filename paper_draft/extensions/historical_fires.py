"""Mapped historical fire perimeters as end-state fire rasters on the ELMFIRE grid.

    python historical_fires.py --frap paper_draft/inputs/frap/frap_domain_26910.geojson \
        --grid experiment_v4/data/fires/grid.json --squares-dir experiment_v4/data/squares --out OUT

CAL FIRE FRAP perimeters (firep25_1) give only the final burned outline, no time course. Every 30 m cell whose
centre lies inside a perimeter that touches a study square gets arrival time 0 and all other cells none, so
regional_egress.py evaluates the network as if the whole mapped area had burned before evacuation starts (an
upper bound on road loss for that footprint, not a reconstruction of the event). Files are named like ELMFIRE
outputs, `FRAP-<NAME>-<YEAR>_r01_diablo_W.npz`; the wind label is a placeholder required by the file pattern.
"""
import argparse
import json
from pathlib import Path
import re

import geopandas as gpd
import numpy as np
from shapely import contains_xy
from shapely.geometry import box


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--frap", type=Path, required=True)
    p.add_argument("--grid", type=Path, required=True)
    p.add_argument("--squares-dir", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    grid = json.loads(args.grid.read_text())
    x0, dx, _, y0, _, dy = grid["geotransform"]
    xs = x0 + (np.arange(grid["nx"]) + .5) * dx
    ys = y0 + (np.arange(grid["ny"]) + .5) * dy
    xx, yy = np.meshgrid(xs, ys)
    squares = [box(int(n.split("_")[1]) * 1500, int(n.split("_")[2][:4]) * 1500,
                   (int(n.split("_")[1]) + 1) * 1500, (int(n.split("_")[2][:4]) + 1) * 1500)
               for n in (f.stem for f in args.squares_dir.glob("G1500_*.js"))]
    study = gpd.GeoSeries(squares, crs=26910).union_all()
    frap = gpd.read_file(args.frap).to_crs(26910)
    for _, fire in frap.sort_values("YEAR_").iterrows():
        if not fire.geometry.intersects(study):
            continue
        inside = contains_xy(fire.geometry, xx, yy)
        if not inside.any():
            print(f"[WARN] {fire.FIRE_NAME} {fire.YEAR_}: no cell centre inside, skipped")
            continue
        name = re.sub(r"[^A-Z0-9]+", "", str(fire.FIRE_NAME).upper())
        arrival = np.where(inside, 0.0, np.inf).astype(np.float32)
        np.savez_compressed(args.out / f"FRAP-{name}-{int(fire.YEAR_)}_r01_diablo_W.npz", arrival_min=arrival)
        print(json.dumps({"fire": str(fire.FIRE_NAME), "year": int(fire.YEAR_), "cells": int(inside.sum()),
                          "km2_cells": round(inside.sum() * dx * dx / 1e6, 4),
                          "km2_polygon": round(fire.geometry.area / 1e6, 4), "objectid": int(fire.OBJECTID)}))


if __name__ == "__main__":
    main()
