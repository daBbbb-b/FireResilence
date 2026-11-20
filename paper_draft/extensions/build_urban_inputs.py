"""ELMFIRE inputs in which the built-up area is described the way ELMFIRE's validation cases describe it.

    python build_urban_inputs.py --source ~/wf/work/common --buildings DIR/building_cells.npz --out WORK/common \
        [--min-footprint-frac 0] [--canopy tree_canopy_2024.tif --canopy-threshold 10] [--winds DIR]

Three things differ from the inputs made by corrected_inputs.py, each of them optional:

1. Building cells. A cell is a building cell if it holds any part of a footprint (--min-footprint-frac 0), as in
   the input archives of ELMFIRE's Tubbs and Camp validation cases, where a third of the building cells have less
   than 10% of their area under a roof. The team's inputs required 10%; cells below it became nonburnable if
   LANDFIRE called them developed.
2. Vegetation in developed cells without a building (--canopy). LANDFIRE gives developed land (fuel model 91) no
   fuel and no canopy, so yards, street trees and wooded lots could not burn. Where the NLCD tree canopy cover
   of such a cell is at least --canopy-threshold percent (10% is the cover at which LANDFIRE calls land
   tree-dominated), the cell takes the surface fuel model, canopy height, base height and bulk density of the
   nearest LANDFIRE cell that has canopy fuel, and its own measured canopy cover. Cells below the threshold
   (pavement, lawns, bare lots) stay nonburnable.
3. Wind (--winds): a folder with wx_<profile>/ws.tif and wd.tif made by terrain_winds.py replaces the uniform wind.

The building size raster is written in metres (see corrected_inputs.py). With --min-footprint-frac 0.10 and no
other option the script reproduces the inputs of corrected_inputs.py; `--check DIR` compares against them.
Needs GDAL python, numpy, scipy. The source folder is not modified.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from osgeo import gdal, osr
from scipy.ndimage import distance_transform_edt

NODATA = -9999
CELL_AREA = 900.0
FBFM, CC, CH, CBH, CBD = 3, 4, 5, 6, 7        # band positions in landscape.tif (after elevation, slope, aspect)


def read(path):
    ds = gdal.Open(str(path))
    return [ds.GetRasterBand(i).ReadAsArray() for i in range(1, ds.RasterCount + 1)], ds.GetGeoTransform()


def write(path, arrays, gt, dtype):
    ds = gdal.GetDriverByName("GTiff").Create(str(path), arrays[0].shape[1], arrays[0].shape[0], len(arrays), dtype,
                                              options=["COMPRESS=DEFLATE", "ZLEVEL=6"])
    ds.SetGeoTransform(gt)
    srs = osr.SpatialReference()
    srs.ImportFromEPSG(26910)
    ds.SetProjection(srs.ExportToWkt())
    for i, array in enumerate(arrays, start=1):
        band = ds.GetRasterBand(i)
        band.WriteArray(array)
        band.SetNoDataValue(NODATA)
    ds.FlushCache()


def burnable(code):
    return (code >= 101) & (code <= 204)


def build(args):
    source, out = args.source, args.out
    out.mkdir(parents=True, exist_ok=True)
    stack, gt = read(source / "landscape.tif")
    landfire = stack[FBFM].copy()
    with np.load(args.buildings) as f:
        foot_area, count, area_sum, sep_min = f["foot_area"], f["count"], f["area_sum"], f["sep_min"]
    fraction = np.clip(foot_area.astype(np.float64) / CELL_AREA, 0.0, 1.0)
    building = fraction > 0 if args.min_footprint_frac <= 0 else fraction >= args.min_footprint_frac
    developed = landfire == 91

    fuel = landfire.copy()
    fuel[developed & ~building] = 99
    fuel[building] = 91
    receipt = {"min_footprint_frac": args.min_footprint_frac, "cells": int(fuel.size), "building_cells": int(building.sum()),
               "building_cells_below_0.10": int((building & (fraction < 0.10)).sum()),
               "landfire_developed_cells": int(developed.sum()),
               "landfire_burnable_cells_made_building": int((building & burnable(landfire)).sum()),
               "developed_cells_without_building": int((developed & ~building).sum())}

    if args.canopy:
        canopy = read(args.canopy)[0][0].astype(np.int16)
        donors = burnable(landfire) & (stack[CC] > 0)
        distance, (rows, cols) = distance_transform_edt(~donors, return_indices=True)
        fill = developed & ~building & (canopy >= args.canopy_threshold)
        fuel[fill] = landfire[rows[fill], cols[fill]]
        stack[CC] = stack[CC].copy()
        stack[CC][fill] = canopy[fill]
        for band in (CH, CBH, CBD):
            stack[band] = stack[band].copy()
            stack[band][fill] = stack[band][rows[fill], cols[fill]]
        codes, counts = np.unique(fuel[fill], return_counts=True)
        receipt.update({"canopy_raster": Path(args.canopy).name, "canopy_threshold_percent": args.canopy_threshold,
                        "developed_cells_given_vegetation": int(fill.sum()),
                        "developed_cells_left_nonburnable": int((developed & ~building & ~fill).sum()),
                        "vegetation_fuel_models": {int(c): int(k) for c, k in zip(codes, counts)},
                        "median_distance_to_donor_m": float(np.median(distance[fill]) * 30.0) if fill.any() else None,
                        "mean_canopy_cover_given_percent": float(canopy[fill].mean()) if fill.any() else None})
    stack[FBFM] = fuel
    stack = [band.astype(np.int16) for band in stack]
    write(out / "landscape_wui.tif", stack, gt, gdal.GDT_Int16)

    if args.treatment:      # roadside strips of the fuel-clearing intervention, same rule as the ELMFIRE line's run_treated.py
        (out / "treat").mkdir(exist_ok=True)
        cleared = {}
        for square, item in json.loads(args.treatment.read_text())["squares"].items():
            for width, cells in item["treatment_cells"].items():
                flat = np.asarray(cells, dtype=np.int64)
                bands = [band.copy() for band in stack]
                strip = flat[burnable(bands[FBFM].ravel()[flat])]
                bands[FBFM].ravel()[strip] = 99
                for band in (CC, CH, CBH, CBD):
                    bands[band].ravel()[strip] = 0
                write(out / "treat" / f"{square}_w{width}.tif", bands, gt, gdal.GDT_Int16)
                cleared[f"{square}_w{width}"] = int(len(strip))
        receipt["treated_landscapes"] = len(cleared)
        receipt["cells_cleared_median"] = float(np.median(list(cleared.values())))

    mean_area = np.where(count > 0, area_sum / np.maximum(count, 1), 0.0)

    def masked(values):
        return np.where(building, values, NODATA).astype(np.float32)

    write(out / "baa.tif", [masked(np.sqrt(mean_area))], gt, gdal.GDT_Float32)
    write(out / "ssd.tif", [masked(sep_min)], gt, gdal.GDT_Float32)
    write(out / "ff.tif", [masked(fraction)], gt, gdal.GDT_Float32)
    write(out / "nbf.tif", [masked(np.full(fraction.shape, 0.1))], gt, gdal.GDT_Float32)
    write(out / "bfm.tif", [np.where(building, 1, NODATA).astype(np.int16)], gt, gdal.GDT_Int16)

    made = {"landscape_wui.tif", "baa.tif", "ssd.tif", "ff.tif", "nbf.tif", "bfm.tif", "wui_receipt.json", "treat", "urban_mask.npy"}
    wind_folders = {p.name: p for p in (args.winds.iterdir() if args.winds else []) if p.name.startswith("wx_")}
    for item in source.iterdir():
        if item.name in made:
            continue
        target = wind_folders.get(item.name, item)
        link = out / item.name
        if link.is_symlink():
            link.unlink()
        link.symlink_to(target.resolve())
    if args.perimeter:      # what the rules change inside one mapped fire perimeter (cells with a finite value in the npz)
        with np.load(args.perimeter) as f:
            inside = np.isfinite(f["arrival_min"])
        earlier = landfire.copy()                       # the fuel raster of corrected_inputs.py: 10% rule, no vegetation rule
        earlier[developed & ~(fraction >= 0.10)] = 99
        earlier[fraction >= 0.10] = 91
        receipt["perimeter"] = {
            "cells": int(inside.sum()), "landfire_developed_share": float(developed[inside].mean()),
            "building_share_10pct_rule": float((earlier == 91)[inside].mean()), "building_share": float((fuel == 91)[inside].mean()),
            "nonburnable_share_10pct_rule": float((~burnable(earlier) & (earlier != 91))[inside].mean()),
            "nonburnable_share": float((~burnable(fuel) & (fuel != 91))[inside].mean()),
            "vegetation_share_10pct_rule": float(burnable(earlier)[inside].mean()), "vegetation_share": float(burnable(fuel)[inside].mean())}
        if args.canopy:
            receipt["perimeter"]["tree_canopy_mean_percent"] = float(canopy[inside].mean())
    grid_total = float(fuel.size)
    receipt["grid_shares"] = {"building": float((fuel == 91).sum() / grid_total), "vegetation": float(burnable(fuel).sum() / grid_total),
                              "nonburnable": float((~burnable(fuel) & (fuel != 91)).sum() / grid_total)}
    receipt["wind"] = str(args.winds) if args.winds else "uniform (source)"
    receipt["building_plan_dimension_median_m"] = float(np.median(np.sqrt(mean_area[building])))
    receipt["building_separation_median_m"] = float(np.median(sep_min[building]))
    (out / "urban_inputs_receipt.json").write_text(json.dumps(receipt, indent=1) + "\n")
    print(json.dumps(receipt, indent=1))


def check(out, reference):
    """Compare every raster this script writes with the same raster in another prepared folder."""
    for name in ("landscape_wui.tif", "baa.tif", "ssd.tif", "ff.tif", "nbf.tif", "bfm.tif"):
        a, b = read(out / name)[0], read(reference / name)[0]
        worst = max(float(np.abs(x.astype(np.float64) - y.astype(np.float64)).max()) for x, y in zip(a, b))
        differing = sum(int((x != y).sum()) for x, y in zip(a, b))
        print(f"{name}: largest difference {worst:.6g}, cells that differ {differing}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--buildings", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--min-footprint-frac", type=float, default=0.0)
    parser.add_argument("--canopy", type=Path)
    parser.add_argument("--canopy-threshold", type=float, default=10.0)
    parser.add_argument("--winds", type=Path)
    parser.add_argument("--treatment", type=Path, help="selection.json of the ELMFIRE line's intervention experiment: also write "
                                                       "OUT/treat/<square>_w<width>.tif with the roadside strips cleared")
    parser.add_argument("--perimeter", type=Path, help="npz with arrival_min finite inside a mapped fire perimeter: the receipt "
                                                       "then states what the rules change inside it")
    parser.add_argument("--check", type=Path, help="prepared folder to compare the written rasters with")
    arguments = parser.parse_args()
    build(arguments)
    if arguments.check:
        check(arguments.out, arguments.check)
