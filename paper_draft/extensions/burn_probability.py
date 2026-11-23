"""Burn probability of every cell from the regional fires (2,048 ignitions per city, three winds, 240 min).

    python burn_probability.py --arrivals RUN/elm/urban/fp0_veg10_wn/regional240/arrivals \
        --landscape RUN/elm/urban/fp0_veg10_wn/common/landscape_wui.tif \
        --buildings RUN/inputs/buildings/building_cells.npz --out OUT/burn_probability.npz

For each wind and city of ignition, the count of fires whose arrival time is finite in a cell. A cell's burn
probability under one wind is count / 4096: the chance that a fire started at a random burnable cell within 1 km of
either city (half the ignitions in each city) reaches it within 240 minutes. Building cells (fuel model 91) and the
number of Overture buildings per cell are stored with it, so the probabilities can be summed over buildings.
"""
import argparse
import json
import re
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from osgeo import gdal

FBFM = 3
NAME = re.compile(r"LA_(Berkeley|Oakland)_r(\d+)_(diablo_extreme|diablo|onshore)_W\.npz")


def count(paths):
    total = None
    for p in paths:
        with np.load(p) as z:
            burned = np.isfinite(z["arrival_min"])
        total = burned.astype(np.uint16) if total is None else total + burned
    return total


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--arrivals", type=Path, required=True)
    p.add_argument("--landscape", type=Path, required=True)
    p.add_argument("--buildings", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--workers", type=int, default=4)
    args = p.parse_args()

    groups = {}
    for f in sorted(args.arrivals.iterdir()):
        m = NAME.fullmatch(f.name)
        if m:
            groups.setdefault((m.group(3), m.group(1)), []).append(f)
    counts, n = {}, {}
    with ProcessPoolExecutor(args.workers) as ex:
        for key, files in groups.items():
            chunks = [files[i::args.workers] for i in range(args.workers)]
            parts = list(ex.map(count, chunks))
            counts[f"{key[0]}_{key[1]}"] = sum(parts[1:], parts[0]).astype(np.uint16)
            n[f"{key[0]}_{key[1]}"] = len(files)
            print(f"[OK] {key}: {len(files)} fires", flush=True)

    ds = gdal.Open(str(args.landscape))
    fuel = ds.GetRasterBand(FBFM + 1).ReadAsArray()
    with np.load(args.buildings) as b:
        nbuild = b["count"]
    out = {f"count_{k}": v for k, v in counts.items()}
    out.update(building=fuel == 91, building_count=nbuild, geotransform=np.array(ds.GetGeoTransform()))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.out, **out)
    summary = {"fires": n, "building_cells": int((fuel == 91).sum()), "buildings": int(nbuild[fuel == 91].sum())}
    for w in ("onshore", "diablo", "diablo_extreme"):
        c = counts[f"{w}_Berkeley"].astype(np.float64) + counts[f"{w}_Oakland"]
        prob = c / (n[f"{w}_Berkeley"] + n[f"{w}_Oakland"])
        bld = fuel == 91
        summary[w] = {"mean_building_cell_prob": float(prob[bld].mean()),
                      "max_building_cell_prob": float(prob[bld].max()),
                      "building_cells_ever_burned": int((c[bld] > 0).sum())}
    args.out.with_suffix(".json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
