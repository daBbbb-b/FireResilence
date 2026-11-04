"""ELMFIRE engine pilot helpers (run on the Linux build host; needs GDAL python).

  python elm_pilot.py prepare --data DIR --work DIR
  python elm_pilot.py run --work DIR --case NAME --row R --col C --wind diablo|onshore [--variant S|N]

Inputs are the same 30-m EPSG:26910 LANDFIRE LF2024 / USGS 3DEP grid used by
the rest of the project. Weather is constant (assumption, see
research/DESIGN_DECISIONS.md L5-METHOD-012). Outputs are arrival times in minutes
on the same grid. Conditional model output, not a forecast.
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import time

import numpy as np
from osgeo import gdal, osr

gdal.UseExceptions()
FT_TO_M = 1.0
WINDS = {  # wind_from_deg (meteorological), speed mph, dead moisture percent M1/M10/M100
    "diablo": {"wd": 45.0, "ws": 25.0, "m1": 3.0, "m10": 4.0, "m100": 6.0},
    "onshore": {"wd": 270.0, "ws": 12.0, "m1": 3.0, "m10": 4.0, "m100": 6.0},
    # exploratory extreme offshore-wind probe (not part of the registered reference winds)
    "diablo_extreme": {"wd": 45.0, "ws": 45.0, "m1": 2.0, "m10": 3.0, "m100": 5.0},
}
TSTOP_S = 14400.0


def _geo(data: Path):
    ds = gdal.Open(str(data / "LF2024_FBFM40_CONUS_berkeley_oakland_30m.tif"))
    return ds.GetGeoTransform(), ds.RasterXSize, ds.RasterYSize


def _write(path: Path, arrays: list[np.ndarray], gt, dtype, nodata=-9999):
    drv = gdal.GetDriverByName("GTiff")
    ds = drv.Create(str(path), arrays[0].shape[1], arrays[0].shape[0], len(arrays), dtype,
                    options=["COMPRESS=DEFLATE", "ZLEVEL=6"])
    ds.SetGeoTransform(gt)
    srs = osr.SpatialReference()
    srs.ImportFromEPSG(26910)
    ds.SetProjection(srs.ExportToWkt())
    for i, a in enumerate(arrays, start=1):
        b = ds.GetRasterBand(i)
        b.WriteArray(a)
        b.SetNoDataValue(nodata)
    ds.FlushCache()


def _read(path: Path) -> np.ndarray:
    ds = gdal.Open(str(path))
    return ds.GetRasterBand(1).ReadAsArray()


def aspect_from_dem(dem: np.ndarray, cell: float = 30.0) -> np.ndarray:
    """Downslope azimuth, degrees clockwise from north; flat cells 0."""
    d_row, d_col = np.gradient(dem.astype(np.float64), cell)
    dz_east = d_col
    dz_north = -d_row  # rows increase southward
    az = np.degrees(np.arctan2(-dz_east, -dz_north)) % 360.0
    flat = (np.hypot(dz_east, dz_north) < 1e-6)
    az[flat] = 0.0
    return az


def prepare(data: Path, work: Path) -> None:
    common = work / "common"
    common.mkdir(parents=True, exist_ok=True)
    gt, nx, ny = _geo(data)
    dem_npz = np.load(data / "berkeley_oakland_dem_slope_30m.npz")
    dem = dem_npz["elevation_m"].astype(np.float32)
    slope = dem_npz["slope_deg"].astype(np.float32)
    inside = dem_npz["within_buffer"].astype(bool)
    dem_i = np.where(np.isfinite(dem), np.round(dem), 0).astype(np.int16)
    slp_i = np.where(np.isfinite(slope), np.round(slope), 0).astype(np.int16)
    asp_i = np.round(aspect_from_dem(np.where(np.isfinite(dem), dem, 0))).astype(np.int16)
    layers = {n: _read(data / f"LF2024_{n}_CONUS_berkeley_oakland_30m.tif")
              for n in ("FBFM40", "CC", "CH", "CBH", "CBD")}
    for n, a in layers.items():
        assert a.shape == (ny, nx), n
    stack = [dem_i, slp_i, asp_i] + [layers[n].astype(np.int16) for n in ("FBFM40", "CC", "CH", "CBH", "CBD")]
    _write(common / "landscape.tif", stack, gt, gdal.GDT_Int16)
    ones = np.ones((ny, nx), dtype=np.float32)
    _write(common / "adj.tif", [ones], gt, gdal.GDT_Float32)
    _write(common / "phi.tif", [ones], gt, gdal.GDT_Float32)
    for name, wx in WINDS.items():
        d = common / f"wx_{name}"
        d.mkdir(exist_ok=True)
        for key in ("ws", "wd", "m1", "m10", "m100"):
            _write(d / f"{key}.tif", [ones * np.float32(wx[key])], gt, gdal.GDT_Float32)
    (common / "grid.json").write_text(json.dumps({
        "geotransform": gt, "nx": nx, "ny": ny, "epsg": 26910, "winds": WINDS, "tstop_s": TSTOP_S}))
    print("[OK] prepared", common)


NAMELIST = """&INPUTS
FUELS_AND_TOPOGRAPHY_DIRECTORY = './inputs'
LANDSCAPE_FILENAME             = 'landscape'
ADJ_FILENAME                   = 'adj'
PHI_FILENAME                   = 'phi'
DT_METEOROLOGY                 = 3600.0
WEATHER_DIRECTORY              = './inputs'
WS_FILENAME                    = 'ws'
WD_FILENAME                    = 'wd'
M1_FILENAME                    = 'm1'
M10_FILENAME                   = 'm10'
M100_FILENAME                  = 'm100'
LH_MOISTURE_CONTENT            = 30.0
LW_MOISTURE_CONTENT            = 60.0
{bldg_inputs}/
&OUTPUTS
OUTPUTS_DIRECTORY    = './outputs'
DTDUMP               = 3600.
DUMP_TIME_OF_ARRIVAL = .TRUE.
CONVERT_TO_GEOTIFF   = .FALSE.
/
&TIME_CONTROL
SIMULATION_DT    = {dt}
SIMULATION_TSTOP = {tstop}
{dtmax}/
&SIMULATOR
NUM_IGNITIONS = 1
X_IGN(1)      = {x}
Y_IGN(1)      = {y}
T_IGN(1)      = 0.0
WX_BILINEAR_INTERPOLATION = .TRUE.
WSMFEFF_LOW_MULT = 0.011364
/
{spotting}
{wui}&MISCELLANEOUS
{misc}PATH_TO_GDAL = 'auto'
SCRATCH      = './scratch'
/
"""

BLDG_INPUTS = """BLDG_AREA_FILENAME             = 'baa'
BLDG_FOOTPRINT_FRAC_FILENAME   = 'ff'
BLDG_FUEL_MODEL_FILENAME       = 'bfm'
BLDG_NONBURNABLE_FRAC_FILENAME = 'nbf'
BLDG_SEPARATION_DIST_FILENAME  = 'ssd'
"""
WUI_NAMELIST = """&WUI
BLDG_SPREAD_MODEL_TYPE                = 2
USE_BLDG_SPREAD_MODEL                 = .TRUE.
USE_CONSTANT_BLDG_SPREAD_MODEL_PARAMS = .FALSE.
HRR_ELLIPSE_ADJ                       = 0.5
/
"""
WUI_MISC = """MISCELLANEOUS_INPUTS_DIRECTORY = './inputs'
BUILDING_FUEL_MODEL_FILE       = 'building_fuel_models.csv'
"""
# ELMFIRE's own Tubbs-fire validation row for ST01 (HRR timing, fuel load, ignition parameters).
BUILDING_FUEL_MODEL_ROWS = "".join(
    f"{i},ST0{i},300,300,18300,36300,1000000,700,10500,0.89,10,0.6\n" for i in range(1, 6))
# Spotting block of ELMFIRE's Tubbs-fire validation case (needed for building-sourced embers).
SPOTTING_WUI = """&SPOTTING
ENABLE_SPOTTING = .TRUE.
ENABLE_SURFACE_FIRE_SPOTTING = .TRUE.
USE_SUPERSEDED_SPOTTING = .FALSE.
GENERATION_MODEL = 'PER-MW'
SPOTTING_DISTANCE_MODEL = 'EMPIRICAL'
ACCUMULATION_MODEL = 'EULERIAN'
IGNITION_MODEL = 'PHYSICAL'
USE_PHYSICAL_SPOTTING_DURATION = .FALSE.
EMBER_GR_PER_MW_BLDG = 20.0
EMBER_GR_PER_MW_VEGE = 33.3
CRITICAL_SPOTTING_FIRELINE_INTENSITY(:) = 0.0
SURFACE_FIRE_SPOTTING_PERCENT_MULT(91) = 1.0
SURFACE_FIRE_SPOTTING_PERCENT_MULT(102) = 1.0
SURFACE_FIRE_SPOTTING_PERCENT_MULT(103) = 1.0
GLOBAL_SURFACE_FIRE_SPOTTING_PERCENT_MAX = 100.0
GLOBAL_SURFACE_FIRE_SPOTTING_PERCENT_MIN = 100.0
P_EPS = 0.01
DIFF_WILDLAND_IGNITION = .TRUE.
USE_CROSSWIND_DISTRIBUTION = .FALSE.
USE_EMBER_CONSUMPTION = .FALSE.
LOCAL_IGNITION_TIME = 0.0
CELL_IGNITION_DELAY = 1000.0
NO_SURFACE_FIRE = .FALSE.
/
"""

SPOTTING = """&SPOTTING
CRITICAL_SPOTTING_FIRELINE_INTENSITY(:)   = 0.
EMBER_GR                                  = 1.0
ENABLE_SPOTTING                           = .TRUE.
PIGN                                      = 100.0
PIGN_MAX                                  = 100.0
PIGN_MIN                                  = 100.0
TAU_EMBERGEN                              = 10.0
GENERATION_MODEL                          = 'PER-AREA'
SPOTTING_DISTANCE_MODEL                   = 'EMPIRICAL'
ACCUMULATION_MODEL                        = 'LAGRANGIAN'
IGNITION_MODEL                            = 'SIMPLE'
P_EPS                                     = 0.001
EMBER_SAMPLING_FACTOR                     = 50.0
GLOBAL_SURFACE_FIRE_SPOTTING_PERCENT_MAX  = 100.0
GLOBAL_SURFACE_FIRE_SPOTTING_PERCENT_MIN  = 100.0
USE_SUPERSEDED_SPOTTING                   = .FALSE.
/
"""


def run_case(work: Path, case: str, row: int, col: int, wind: str, variant: str, elmfire_bin: str,
             tstop_s: float | None = None, landscape: Path | None = None) -> dict:
    """S: surface+crown+spotting (PER-AREA). V: Tubbs-case spotting. L: W landscape and numerics without the building model. W: V plus footprints and the UCB/UMD WUI model."""
    common = work / "common"
    grid = json.loads((common / "grid.json").read_text())
    gt = grid["geotransform"]
    x = gt[0] + (col + 0.5) * gt[1]
    y = gt[3] + (row + 0.5) * gt[5]
    case_dir = work / "cases" / case
    shutil.rmtree(case_dir, ignore_errors=True)
    (case_dir / "inputs").mkdir(parents=True)
    (case_dir / "outputs").mkdir()
    (case_dir / "scratch").mkdir()
    wui = variant == "W"
    wui_land = variant in ("W", "L")  # L: W's landscape and numerics, building model switched off
    tubbs = variant in ("W", "V", "L")  # V: Tubbs spotting, original landscape and default dtmax
    land = landscape or common / ("landscape_wui.tif" if wui_land else "landscape.tif")
    os.symlink(land, case_dir / "inputs" / "landscape.tif")
    for f in ("adj.tif", "phi.tif") + (("baa.tif", "ssd.tif", "ff.tif", "nbf.tif", "bfm.tif") if wui else ()):
        os.symlink(common / f, case_dir / "inputs" / f)
    for f in (common / f"wx_{wind}").glob("*.tif"):
        os.symlink(f, case_dir / "inputs" / f.name)
    if wui:
        (case_dir / "inputs" / "building_fuel_models.csv").write_text(BUILDING_FUEL_MODEL_ROWS)
    if tubbs:
        spotting = SPOTTING_WUI
    elif variant == "S":
        spotting = SPOTTING
    else:
        spotting = "&SPOTTING\nENABLE_SPOTTING = .FALSE.\n/\n"
    dtmax = "SIMULATION_DTMAX = 15.0\nTARGET_CFL = 0.45\n" if wui else ""
    (case_dir / "inputs" / "elmfire.data").write_text(NAMELIST.format(
        tstop=tstop_s or grid["tstop_s"], x=f"{x:.1f}", y=f"{y:.1f}", spotting=spotting,
        dt="1.0" if tubbs else "30.0", dtmax=dtmax,
        bldg_inputs=BLDG_INPUTS if wui else "", wui=WUI_NAMELIST if wui else "",
        misc=WUI_MISC if wui else ""))
    started = time.perf_counter()
    p = subprocess.run([elmfire_bin, "./inputs/elmfire.data"], cwd=case_dir,
                       capture_output=True, text=True, timeout=14400)
    seconds = time.perf_counter() - started
    toa = sorted((case_dir / "outputs").glob("time_of_arrival_*.bil"))
    if p.returncode != 0 or not toa:
        return {"case": case, "ok": False, "seconds": seconds, "stderr": p.stderr[-400:], "stdout": p.stdout[-400:]}
    ds = gdal.Open(str(toa[-1]))
    a = ds.GetRasterBand(1).ReadAsArray().astype(np.float32)
    nodata = ds.GetRasterBand(1).GetNoDataValue()
    minutes = np.where((a > 0) | (a == 0), a / 60.0, np.inf).astype(np.float32)
    if nodata is not None:
        minutes[a == nodata] = np.inf
    minutes[a < 0] = np.inf
    np.savez_compressed(work / "arrivals" / f"{case}.npz", arrival_min=minutes)
    reached = int(np.isfinite(minutes).sum())
    shutil.rmtree(case_dir, ignore_errors=True)
    return {"case": case, "ok": True, "seconds": round(seconds, 1), "reached_cells": reached,
            "ignition_xy": [x, y], "row": row, "col": col, "wind": wind, "variant": variant,
            "tstop_s": tstop_s or grid["tstop_s"]}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("prepare")
    a.add_argument("--data", type=Path, required=True)
    a.add_argument("--work", type=Path, required=True)
    b = sub.add_parser("run")
    b.add_argument("--work", type=Path, required=True)
    b.add_argument("--case", required=True)
    b.add_argument("--row", type=int, required=True)
    b.add_argument("--col", type=int, required=True)
    b.add_argument("--wind", choices=sorted(WINDS), required=True)
    b.add_argument("--variant", choices=("S", "N", "V", "W", "L"), default="S")
    b.add_argument("--tstop", type=float, default=None, help="simulation stop, seconds")
    b.add_argument("--elmfire", default=str(Path.home() / "elmfire_work/elmfire/build/linux/bin/elmfire_1.1"))
    args = ap.parse_args()
    if args.cmd == "prepare":
        prepare(args.data, args.work)
    else:
        (args.work / "arrivals").mkdir(parents=True, exist_ok=True)
        print(json.dumps(run_case(args.work, args.case, args.row, args.col, args.wind, args.variant, args.elmfire, args.tstop)))


if __name__ == "__main__":
    main()
