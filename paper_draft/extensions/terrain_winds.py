"""Wind fields that follow the terrain, made with WindNinja (USFS Missoula Fire Sciences Laboratory).

    python terrain_winds.py --source ~/wf/work/common --windninja PATH/WindNinja_cli --out DIR [--mesh 90] [--threads 16]

For every wind profile in SOURCE/grid.json (speed in mph at 20 ft, direction the wind comes from) WindNinja's
mass-conserving solver is run on the elevation band of SOURCE/landscape.tif with that speed and direction as the
domain average. The result is resampled to the 30 m grid of the fire model and written to
DIR/wx_<profile>/ws.tif and wd.tif (same units as the uniform files they replace); the fuel moisture files are
linked unchanged. build_urban_inputs.py --winds DIR puts them into a set of fire inputs.
Roughness is WindNinja's "trees" class everywhere (see --vegetation). No diurnal slope winds, no stability
correction: the scenario winds are strong synoptic winds. Needs GDAL python and the WindNinja command line program.
"""
import argparse
import json
import os
from pathlib import Path
import subprocess

import numpy as np
from osgeo import gdal, osr

NODATA = -9999


def write(path, array, gt, nodata=NODATA):
    ds = gdal.GetDriverByName("GTiff").Create(str(path), array.shape[1], array.shape[0], 1, gdal.GDT_Float32,
                                              options=["COMPRESS=DEFLATE", "ZLEVEL=6"])
    ds.SetGeoTransform(gt)
    srs = osr.SpatialReference()
    srs.ImportFromEPSG(26910)
    ds.SetProjection(srs.ExportToWkt())
    band = ds.GetRasterBand(1)
    band.WriteArray(array.astype(np.float32))
    if nodata is not None:
        band.SetNoDataValue(nodata)
    ds.FlushCache()


def to_grid(ascii_path, gt, nx, ny, circular=False):
    """Resample a WindNinja ASCII grid to the fire grid (bilinear; directions through their sine and cosine)."""
    def warp(source):
        target = gdal.GetDriverByName("MEM").Create("", nx, ny, 1, gdal.GDT_Float32)
        target.SetGeoTransform(gt)
        target.SetProjection(source.GetProjection())
        target.GetRasterBand(1).Fill(np.nan)
        gdal.ReprojectImage(source, target, None, None, gdal.GRA_Bilinear)
        return target.GetRasterBand(1).ReadAsArray()

    source = gdal.Open(str(ascii_path))
    srs = osr.SpatialReference()
    srs.ImportFromEPSG(26910)
    if not circular:
        memory = gdal.GetDriverByName("MEM").CreateCopy("", source)
        memory.SetProjection(srs.ExportToWkt())
        return warp(memory)
    values = source.GetRasterBand(1).ReadAsArray().astype(np.float64)
    parts = []
    for function in (np.sin, np.cos):
        memory = gdal.GetDriverByName("MEM").Create("", source.RasterXSize, source.RasterYSize, 1, gdal.GDT_Float32)
        memory.SetGeoTransform(source.GetGeoTransform())
        memory.SetProjection(srs.ExportToWkt())
        memory.GetRasterBand(1).WriteArray(function(np.radians(values)))
        parts.append(warp(memory))
    return np.degrees(np.arctan2(parts[0], parts[1])) % 360.0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--windninja", required=True)
    parser.add_argument("--windninja-data", type=Path, help="WindNinja's share/windninja folder, if it is not found by itself")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--mesh", type=float, default=90.0, help="horizontal mesh resolution, m")
    parser.add_argument("--vegetation", default="trees", choices=("grass", "brush", "trees"))
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--cells", help="name:row:col[,name:row:col ...]: also report the wind in these cells of the fire grid")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    grid = json.loads((args.source / "grid.json").read_text())
    gt, nx, ny = grid["geotransform"], grid["nx"], grid["ny"]
    landscape = gdal.Open(str(args.source / "landscape.tif"))
    elevation = landscape.GetRasterBand(1).ReadAsArray().astype(np.float32)
    dem = args.out / "dem.tif"
    write(dem, elevation, gt, nodata=None)
    receipt = {"windninja": args.windninja, "mesh_m": args.mesh, "vegetation": args.vegetation, "profiles": {}}
    for name, wind in grid["winds"].items():
        work = args.out / f"run_{name}"
        work.mkdir(exist_ok=True)
        command = [args.windninja, "--num_threads", str(args.threads), "--elevation_file", str(dem),
                   "--initialization_method", "domainAverageInitialization",
                   "--input_speed", str(wind["ws"]), "--input_speed_units", "mph", "--input_direction", str(wind["wd"]),
                   "--input_wind_height", "20", "--units_input_wind_height", "ft",
                   "--output_wind_height", "20", "--units_output_wind_height", "ft", "--output_speed_units", "mph",
                   "--vegetation", args.vegetation, "--mesh_resolution", str(args.mesh), "--units_mesh_resolution", "m",
                   "--diurnal_winds", "false", "--write_ascii_output", "true", "--output_path", str(work)]
        # WindNinja uses the system GDAL and PROJ; keep the data paths of the python environment away from it
        env = {k: v for k, v in os.environ.items() if k not in ("PROJ_DATA", "PROJ_LIB", "GDAL_DATA", "GDAL_DRIVER_PATH", "LD_LIBRARY_PATH")}
        if args.windninja_data:
            env["WINDNINJA_DATA"] = str(args.windninja_data)
        if not list(work.glob("*_vel.asc")):          # a finished run is reused
            log = subprocess.run(command, capture_output=True, text=True, env=env)
            (work / "windninja.log").write_text(log.stdout + "\n" + log.stderr)
            if log.returncode != 0:
                raise SystemExit(f"WindNinja failed for {name}: {log.stderr[-500:]}")
        speed = to_grid(next(work.glob("*_vel.asc")), gt, nx, ny)
        direction = to_grid(next(work.glob("*_ang.asc")), gt, nx, ny, circular=True)
        missing = ~np.isfinite(speed) | ~np.isfinite(direction) | (speed < 0)
        speed[missing], direction[missing] = wind["ws"], wind["wd"]
        folder = args.out / f"wx_{name}"
        folder.mkdir(exist_ok=True)
        write(folder / "ws.tif", speed, gt)
        write(folder / "wd.tif", direction, gt)
        for moisture in ("m1", "m10", "m100"):
            link = folder / f"{moisture}.tif"
            if link.is_symlink() or link.exists():
                link.unlink()
            link.symlink_to((args.source / f"wx_{name}" / f"{moisture}.tif").resolve())
        land = elevation > 0
        q = np.percentile(speed[land], [5, 25, 50, 75, 95])
        receipt["profiles"][name] = {"input_speed_mph": wind["ws"], "input_direction": wind["wd"], "cells_filled_with_input": int(missing.sum()),
                                     "speed_mph_land_p5_p25_p50_p75_p95": [round(float(v), 1) for v in q],
                                     "speed_mph_land_mean": round(float(speed[land].mean()), 2), "speed_mph_max": round(float(speed.max()), 1)}
        for item in (args.cells.split(",") if args.cells else []):       # wind in named cells of the fire grid
            cell, row, col = item.split(":")
            receipt["profiles"][name][f"cell_{cell}"] = {"speed_mph": round(float(speed[int(row), int(col)]), 1),
                                                          "direction": round(float(direction[int(row), int(col)]))}
        print(name, receipt["profiles"][name], flush=True)
    (args.out / "terrain_winds_receipt.json").write_text(json.dumps(receipt, indent=1) + "\n")


if __name__ == "__main__":
    main()
