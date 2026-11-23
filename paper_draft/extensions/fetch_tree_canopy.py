"""Tree canopy cover on a 30 m fire grid from the USFS / NLCD Tree Canopy Cover product (v2025-6, annual).

    python fetch_tree_canopy.py --grid COMMON/grid.json --out DIR --years 1990,2024
    python fetch_tree_canopy.py --template some_raster.tif --out DIR --years 2016

For each year the script asks the image service of the product for exactly the grid of the fire model (same
projection, extent and cells, nearest neighbour) and writes DIR/tree_canopy_<year>.tif with percent canopy cover
per cell (0 to 100; larger values are "no data" codes of the product and are written as 0). The grid is taken
from grid.json of the prepared inputs (EPSG:26910) or from any raster on the grid (--template).
Needs GDAL python (the ELMFIRE python environment has it). Input preparation only.
"""
import argparse
import json
from pathlib import Path
import urllib.parse
import urllib.request

import numpy as np
from osgeo import gdal, osr

SERVICE = "https://imagery.geoplatform.gov/iipp/rest/services/Vegetation/USFS_EDW_NLCD_TCC_CONUS/ImageServer"


def request(url, params):
    full = url + "?" + urllib.parse.urlencode(params)
    with urllib.request.urlopen(urllib.request.Request(full, headers={"User-Agent": "course-project-script"}), timeout=180) as response:
        return response.read()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=Path)
    parser.add_argument("--template", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--years", default="2024")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    srs = osr.SpatialReference()
    if args.template:
        template = gdal.Open(str(args.template))
        gt, nx, ny = template.GetGeoTransform(), template.RasterXSize, template.RasterYSize
        srs.ImportFromWkt(template.GetProjection())
        epsg = int(srs.GetAuthorityCode(None)) if srs.AutoIdentifyEPSG() == 0 and srs.GetAuthorityCode(None) else None
    else:
        grid = json.loads(args.grid.read_text())
        gt, nx, ny, epsg = grid["geotransform"], grid["nx"], grid["ny"], 26910
        srs.ImportFromEPSG(epsg)
    x0, y_top, cell = gt[0], gt[3], gt[1]
    target = (gt, nx, ny, srs.ExportToWkt())
    if epsg is None:
        # a projection without an EPSG code (the Tubbs case uses a Lambert grid on a sphere): ask for the product's
        # own Albers grid around the area and resample here
        albers = osr.SpatialReference()
        albers.ImportFromEPSG(5070)
        srs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
        albers.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
        transform = osr.CoordinateTransformation(srs, albers)
        edge = [(x0 + i * cell * nx / 20, y) for i in range(21) for y in (y_top, y_top - ny * cell)]
        edge += [(x, y_top - j * cell * ny / 20) for j in range(21) for x in (x0, x0 + nx * cell)]
        points = np.array([transform.TransformPoint(x, y)[:2] for x, y in edge])
        ax0, ay0 = np.floor(points.min(axis=0) / 30.0) * 30.0 - 300.0
        ax1, ay1 = np.ceil(points.max(axis=0) / 30.0) * 30.0 + 300.0
        epsg, nx, ny = 5070, int(round((ax1 - ax0) / 30.0)), int(round((ay1 - ay0) / 30.0))
        gt, x0, y_top, cell = (ax0, 30.0, 0.0, ay1, 0.0, -30.0), ax0, ay1, 30.0
        srs = albers
    bbox = f"{x0},{y_top - ny * cell},{x0 + nx * cell},{y_top}"

    catalog = json.loads(request(SERVICE + "/query", {"where": "1=1", "outFields": "objectid,name,beginyear", "returnGeometry": "false", "f": "json"}))
    by_year = {int(f["attributes"]["beginyear"]): f["attributes"] for f in catalog["features"]}
    receipt = {"service": SERVICE, "epsg": epsg, "years": {}}
    for year in [int(y) for y in args.years.split(",")]:
        item = by_year[year]
        data = request(SERVICE + "/exportImage", {
            "bbox": bbox, "bboxSR": epsg, "imageSR": epsg, "size": f"{nx},{ny}", "format": "tiff", "pixelType": "U8",
            "interpolation": "RSP_NearestNeighbor", "renderingRule": json.dumps({"rasterFunction": "None"}),
            "mosaicRule": json.dumps({"mosaicMethod": "esriMosaicLockRaster", "lockRasterIds": [item["objectid"]]}),
            "f": "image"})
        raw = args.out / f"tree_canopy_{year}_raw.tif"
        raw.write_bytes(data)
        ds = gdal.Open(str(raw))
        assert (ds.RasterXSize, ds.RasterYSize) == (nx, ny), (ds.RasterXSize, ds.RasterYSize)
        got = ds.GetGeoTransform()
        assert max(abs(a - b) for a, b in zip(got, gt)) < 0.01, got
        values = ds.GetRasterBand(1).ReadAsArray()
        ds = None
        cover = np.where(values <= 100, values, 0).astype(np.uint8)
        fetched = gdal.GetDriverByName("MEM").Create("", nx, ny, 1, gdal.GDT_Byte)
        fetched.SetGeoTransform(gt)
        fetched.SetProjection(srs.ExportToWkt())
        fetched.GetRasterBand(1).WriteArray(cover)
        out = gdal.GetDriverByName("GTiff").Create(str(args.out / f"tree_canopy_{year}.tif"), target[1], target[2], 1, gdal.GDT_Byte, options=["COMPRESS=DEFLATE"])
        out.SetGeoTransform(target[0])
        out.SetProjection(target[3])
        if (gt, nx, ny) == target[:3]:
            out.GetRasterBand(1).WriteArray(cover)
        else:
            gdal.ReprojectImage(fetched, out, None, None, gdal.GRA_NearestNeighbour)
            cover = out.GetRasterBand(1).ReadAsArray()
        out.FlushCache()
        raw.unlink()
        codes, counts = np.unique(values[values > 100], return_counts=True)
        receipt["years"][year] = {"raster": item["name"], "cells_with_canopy": int((cover > 0).sum()), "mean_cover_percent": float(cover.mean()),
                                  "mean_cover_where_present": float(cover[cover > 0].mean()) if (cover > 0).any() else 0.0,
                                  "codes_above_100": {int(c): int(k) for c, k in zip(codes, counts)}}
        print(year, receipt["years"][year], flush=True)
    (args.out / "tree_canopy_receipt.json").write_text(json.dumps(receipt, indent=1) + "\n")


if __name__ == "__main__":
    main()
