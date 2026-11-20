"""Variants of ELMFIRE's 2017 Tubbs Fire validation case that test two of our input rules on a second real fire.

    python tubbs_input_test.py --case CASE_DIR --out NEW_CASE_DIR --min-footprint-frac 0.10
    python tubbs_input_test.py --case CASE_DIR --out NEW_CASE_DIR --canopy tree_canopy_2016.tif [--canopy-threshold 10]

The new case folder links everything of the validation case and replaces only the fuel and building rasters:

--min-footprint-frac F   building cells whose footprint fraction is below F stop being building cells and become
                         the case's code for developed land without a building (fuel model 256, no fuel). This is
                         the rule the team's inputs used (F = 0.10) and that build_urban_inputs.py drops.
--canopy RASTER          the vegetation rule of build_urban_inputs.py: developed cells without a building (256)
                         with at least --canopy-threshold percent tree canopy take the surface fuel model, canopy
                         height, base height and bulk density of the nearest cell that has canopy fuel, and their
                         own canopy cover.

The case is then run and scored like the original (tubbs_validation_metrics.py). Needs GDAL python, numpy, scipy.
"""
import argparse
import json
from pathlib import Path
import shutil

import numpy as np
from osgeo import gdal
from scipy.ndimage import distance_transform_edt

RASTERS = "data/archive_payload/fuels_weather"


def read(path):
    ds = gdal.Open(str(path))
    band = ds.GetRasterBand(1)
    return band.ReadAsArray(), band.GetNoDataValue(), ds


def write(path, array, like):
    out = gdal.GetDriverByName("GTiff").CreateCopy(str(path), like, options=["COMPRESS=DEFLATE"])
    out.GetRasterBand(1).WriteArray(array)
    out.FlushCache()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--min-footprint-frac", type=float, default=0.0)
    parser.add_argument("--canopy", type=Path)
    parser.add_argument("--canopy-threshold", type=float, default=10.0)
    args = parser.parse_args()
    source = args.case.resolve() / RASTERS
    target = args.out / RASTERS
    target.mkdir(parents=True, exist_ok=True)
    (args.out / "logs").mkdir(exist_ok=True)
    (args.out / "outputs").mkdir(exist_ok=True)
    shutil.copy(args.case / "elmfire.data.in", args.out / "elmfire.data.in")
    for folder in ("data/archive_payload/misc", "data/viirs_observation"):
        link = args.out / folder
        if not link.exists():
            link.parent.mkdir(parents=True, exist_ok=True)
            link.symlink_to((args.case.resolve() / folder), target_is_directory=True)
    replaced = {"fbfm40b", "bfm13", "ff", "baa_m", "ssd_min", "nbf", "cc", "ch", "cbh", "cbd"}
    for item in source.iterdir():
        if item.stem not in replaced and not (target / item.name).exists():
            (target / item.name).symlink_to(item)

    data = {name: read(source / f"{name}.tif") for name in replaced}
    fuel = data["fbfm40b"][0].copy()
    footprint = data["ff"][0]
    building = fuel == 91
    receipt = {"source_case": str(args.case), "building_cells": int(building.sum())}
    arrays = {name: data[name][0].copy() for name in replaced}

    drop = building & (footprint < args.min_footprint_frac)
    fuel[drop] = 256
    arrays["bfm13"][drop] = 0
    for name in ("ff", "baa_m", "ssd_min", "nbf"):
        arrays[name][drop] = data[name][1] if data[name][1] is not None else -9999
    receipt.update({"min_footprint_frac": args.min_footprint_frac, "building_cells_dropped": int(drop.sum()),
                    "building_cells_left": int((fuel == 91).sum())})

    if args.canopy:
        canopy = read(args.canopy)[0].astype(np.int16)
        original = data["fbfm40b"][0]
        donors = (original >= 101) & (original <= 204) & (data["cc"][0] > 0)
        _, (rows, cols) = distance_transform_edt(~donors, return_indices=True)
        fill = (fuel == 256) & (canopy >= args.canopy_threshold)
        fuel[fill] = original[rows[fill], cols[fill]]
        arrays["cc"][fill] = canopy[fill]
        for name in ("ch", "cbh", "cbd"):
            arrays[name][fill] = data[name][0][rows[fill], cols[fill]]
        receipt.update({"canopy_raster": args.canopy.name, "canopy_threshold_percent": args.canopy_threshold,
                        "developed_cells_without_building": int((fuel == 256).sum() + fill.sum()),
                        "developed_cells_given_vegetation": int(fill.sum())})
    arrays["fbfm40b"] = fuel
    for name in replaced:
        write(target / f"{name}.tif", arrays[name], data[name][2])
    write(target / "fbfm40b_original.tif", data["fbfm40b"][0], data["fbfm40b"][2])      # for scoring: the case's own building cells
    (args.out / "input_test_receipt.json").write_text(json.dumps(receipt, indent=1) + "\n")
    print(json.dumps(receipt, indent=1))


if __name__ == "__main__":
    main()
