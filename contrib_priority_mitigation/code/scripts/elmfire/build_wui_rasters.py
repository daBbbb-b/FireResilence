"""Building footprints -> ELMFIRE WUI rasters on the project's 30 m EPSG:26910 grid (Linux build host).

  python build_wui_rasters.py --work DIR [--release 2026-10-21.0] [--min-footprint-frac 0.10]

Footprints: Overture Maps buildings theme (public S3, anonymous; includes OSM and
Microsoft ML footprints). Per 30 m cell it derives ELMFIRE's WUI inputs:
mean building plan area (m2), minimum separation to the nearest other building
(m, capped 999 as in ELMFIRE's generate_wui_rasters.py), footprint fraction,
non-burnable fraction (constant placeholder, same as ELMFIRE's generator) and
building fuel model (constant 1 = ST01). Urban cells are those with footprint
fraction >= threshold; LANDFIRE FBFM40 91 cells below the threshold become 99
(non-burnable) in the WUI landscape so roads and lots carry no building fuel.
Writes work/common/{landscape_wui,baa,ssd,nbf,ff,bfm}.tif + wui_receipt.json.
Input preparation only; no fire or egress result.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path

import duckdb
import numpy as np
from osgeo import gdal, osr
from pyproj import Transformer
import shapely
from shapely import STRtree

gdal.UseExceptions()
CELL = 30.0
NODATA = -9999
FBFM_BAND = 4


def _read_band(path: Path, band: int) -> np.ndarray:
    ds = gdal.Open(str(path))
    return ds.GetRasterBand(band).ReadAsArray()


def _write(path: Path, arrays: list[np.ndarray], gt, dtype) -> None:
    ds = gdal.GetDriverByName("GTiff").Create(
        str(path), arrays[0].shape[1], arrays[0].shape[0], len(arrays), dtype,
        options=["COMPRESS=DEFLATE", "ZLEVEL=6"])
    ds.SetGeoTransform(gt)
    srs = osr.SpatialReference()
    srs.ImportFromEPSG(26910)
    ds.SetProjection(srs.ExportToWkt())
    for i, a in enumerate(arrays, start=1):
        b = ds.GetRasterBand(i)
        b.WriteArray(a)
        b.SetNoDataValue(NODATA)
    ds.FlushCache()


def fetch_footprints(release: str, bbox_ll: tuple[float, float, float, float]) -> list[bytes]:
    con = duckdb.connect()
    con.execute("INSTALL httpfs; LOAD httpfs; SET s3_region='us-west-2';")
    xmin, ymin, xmax, ymax = bbox_ll
    url = f"s3://overturemaps-us-west-2/release/{release}/theme=buildings/type=building/*"
    rows = con.execute(
        f"SELECT geometry FROM read_parquet('{url}', hive_partitioning=1) "
        "WHERE bbox.xmin <= ? AND bbox.xmax >= ? AND bbox.ymin <= ? AND bbox.ymax >= ?",
        [xmax, xmin, ymax, ymin]).fetchall()
    return [bytes(r[0]) for r in rows]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--release", default="2026-10-21.0")
    ap.add_argument("--min-footprint-frac", type=float, default=0.10)
    ap.add_argument("--nonburnable-frac", type=float, default=0.1)
    args = ap.parse_args()
    common = args.work / "common"
    grid = json.loads((common / "grid.json").read_text())
    gt, nx, ny = grid["geotransform"], grid["nx"], grid["ny"]
    x0, y_top = gt[0], gt[3]
    xmax_m, ymin_m = x0 + nx * CELL, y_top - ny * CELL

    to_ll = Transformer.from_crs(26910, 4326, always_xy=True)
    corners = [to_ll.transform(x, y) for x in (x0, xmax_m) for y in (ymin_m, y_top)]
    bbox_ll = (min(c[0] for c in corners), min(c[1] for c in corners),
               max(c[0] for c in corners), max(c[1] for c in corners))
    wkbs = fetch_footprints(args.release, bbox_ll)
    geoms = shapely.from_wkb(np.array(wkbs, dtype=object))
    to_utm = Transformer.from_crs(4326, 26910, always_xy=True)
    geoms = shapely.transform(geoms, lambda c: np.column_stack(to_utm.transform(c[:, 0], c[:, 1])))
    geoms = geoms[~shapely.is_empty(geoms)]
    geoms = shapely.make_valid(geoms)
    inside = shapely.intersects(geoms, shapely.box(x0, ymin_m, xmax_m, y_top))
    geoms = geoms[inside]
    area = shapely.area(geoms)
    keep = area >= 4.0  # drop slivers/sheds under 4 m2
    geoms, area = geoms[keep], area[keep]
    print(f"[OK] buildings in AOI: {len(geoms)} (downloaded {len(wkbs)})")

    tree = STRtree(geoms)
    q_idx, nn_idx = tree.query_nearest(geoms, max_distance=100.0, exclusive=True, all_matches=False)
    sep = np.full(len(geoms), 999.0)
    d = shapely.distance(geoms[q_idx], geoms[nn_idx])
    np.minimum.at(sep, q_idx, d)

    foot = np.zeros((ny, nx))
    cnt = np.zeros((ny, nx))
    area_sum = np.zeros((ny, nx))
    sep_min = np.full((ny, nx), 999.0)
    bounds = shapely.bounds(geoms)
    for i in range(len(geoms)):
        ix0 = max(int((bounds[i, 0] - x0) // CELL), 0)
        ix1 = min(int((bounds[i, 2] - x0) // CELL), nx - 1)
        iy0 = max(int((y_top - bounds[i, 3]) // CELL), 0)
        iy1 = min(int((y_top - bounds[i, 1]) // CELL), ny - 1)
        for iy in range(iy0, iy1 + 1):
            for ix in range(ix0, ix1 + 1):
                cell = shapely.box(x0 + ix * CELL, y_top - (iy + 1) * CELL,
                                   x0 + (ix + 1) * CELL, y_top - iy * CELL)
                a = shapely.area(shapely.intersection(geoms[i], cell))
                if a <= 0:
                    continue
                foot[iy, ix] += a
                cnt[iy, ix] += 1
                area_sum[iy, ix] += area[i]
                if sep[i] < sep_min[iy, ix]:
                    sep_min[iy, ix] = sep[i]
    ff = np.clip(foot / (CELL * CELL), 0.0, 1.0)
    urban = ff >= args.min_footprint_frac
    mean_area = np.where(cnt > 0, area_sum / np.maximum(cnt, 1), 0.0)

    ds = gdal.Open(str(common / "landscape.tif"))
    stack = [ds.GetRasterBand(b).ReadAsArray() for b in range(1, ds.RasterCount + 1)]
    fbfm = stack[FBFM_BAND - 1].copy()
    was91 = fbfm == 91
    new_fbfm = fbfm.copy()
    new_fbfm[was91 & ~urban] = 99
    new_fbfm[urban] = 91
    stack[FBFM_BAND - 1] = new_fbfm
    _write(common / "landscape_wui.tif", stack, gt, gdal.GDT_Int16)

    def masked(a: np.ndarray, fill: float = NODATA) -> np.ndarray:
        return np.where(urban, a, fill).astype(np.float32)

    _write(common / "baa.tif", [masked(mean_area)], gt, gdal.GDT_Float32)
    _write(common / "ssd.tif", [masked(sep_min)], gt, gdal.GDT_Float32)
    _write(common / "ff.tif", [masked(ff)], gt, gdal.GDT_Float32)
    _write(common / "nbf.tif", [masked(np.full_like(ff, args.nonburnable_frac))], gt, gdal.GDT_Float32)
    _write(common / "bfm.tif", [np.where(urban, 1, NODATA).astype(np.int16)], gt, gdal.GDT_Int16)

    receipt = {
        "retrieved_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "source": f"Overture Maps buildings, release {args.release}",
        "buildings_in_aoi": int(len(geoms)),
        "min_footprint_frac": args.min_footprint_frac,
        "nonburnable_frac_assumed": args.nonburnable_frac,
        "building_fuel_model": 1,
        "cells_urban": int(urban.sum()),
        "cells_landfire_91": int(was91.sum()),
        "cells_landfire_91_kept": int((was91 & urban).sum()),
        "cells_landfire_91_to_99": int((was91 & ~urban).sum()),
        "cells_non91_made_urban": int((urban & ~was91).sum()),
        "ff_urban_mean": float(ff[urban].mean()),
        "mean_area_urban_median": float(np.median(mean_area[urban])),
        "sep_urban_median": float(np.median(sep_min[urban])),
    }
    (common / "wui_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
