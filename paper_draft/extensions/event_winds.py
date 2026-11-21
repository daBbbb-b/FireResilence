"""Hourly weather rasters for historical Diablo events: terrain winds from WindNinja and dead fuel moisture.

    python event_winds.py --source WORK/common --events OUT/events/diablo_events_top.json \
        --windninja PATH/WindNinja_cli --out WORK_EVENTS/common [--mesh 90] [--threads 16] [--step 10]

For every event of diablo_events.py the hourly KOAK wind (speed, direction it comes from) is taken as the domain
average 20 ft wind. WindNinja's mass-conserving solver is linear in the input speed, so it is run once per
direction (rounded to --step degrees) at 10 mph and scaled by the hourly speed. ELMFIRE reads the bands of the
weather rasters as times DT_METEOROLOGY = 3600 s apart and our build stops when nothing burns, so a fire has to
ignite at t = 0: for every Diablo hour k of an event the series from hour k on (--slice-hours bands) is written to
OUT/wx_<event>_h<k>/ws.tif, wd.tif, m1.tif, m10.tif, m100.tif. All other files of SOURCE are linked into OUT so that OUT works as WORK/common for
run_fires.py. Uses terrain_winds.py for the WindNinja call conventions and the resampling.
"""
import argparse
import json
import os
from pathlib import Path
import subprocess

import numpy as np
from osgeo import gdal, osr

from terrain_winds import to_grid, write

UNIT_MPH = 10.0


def write_bands(path, bands, gt):
    ds = gdal.GetDriverByName("GTiff").Create(str(path), bands[0].shape[1], bands[0].shape[0], len(bands),
                                              gdal.GDT_Float32, options=["COMPRESS=DEFLATE", "ZLEVEL=6"])
    ds.SetGeoTransform(gt)
    srs = osr.SpatialReference()
    srs.ImportFromEPSG(26910)
    ds.SetProjection(srs.ExportToWkt())
    for k, a in enumerate(bands, start=1):
        ds.GetRasterBand(k).WriteArray(a.astype(np.float32))
        ds.GetRasterBand(k).SetNoDataValue(-9999)
    ds.FlushCache()


def unit_field(direction, dem, gt, nx, ny, args):
    work = args.out / "windninja" / f"d{direction:03d}"
    work.mkdir(parents=True, exist_ok=True)
    if not list(work.glob("*_vel.asc")):
        command = [args.windninja, "--num_threads", str(args.threads), "--elevation_file", str(dem),
                   "--initialization_method", "domainAverageInitialization",
                   "--input_speed", str(UNIT_MPH), "--input_speed_units", "mph", "--input_direction", str(direction),
                   "--input_wind_height", "20", "--units_input_wind_height", "ft",
                   "--output_wind_height", "20", "--units_output_wind_height", "ft", "--output_speed_units", "mph",
                   "--vegetation", "trees", "--mesh_resolution", str(args.mesh), "--units_mesh_resolution", "m",
                   "--diurnal_winds", "false", "--write_ascii_output", "true", "--output_path", str(work)]
        env = {k: v for k, v in os.environ.items() if k not in ("PROJ_DATA", "PROJ_LIB", "GDAL_DATA", "GDAL_DRIVER_PATH", "LD_LIBRARY_PATH")}
        if args.windninja_data:
            env["WINDNINJA_DATA"] = str(args.windninja_data)
        log = subprocess.run(command, capture_output=True, text=True, env=env)
        (work / "windninja.log").write_text(log.stdout + "\n" + log.stderr)
        if log.returncode != 0:
            raise SystemExit(f"WindNinja failed for {direction}: {log.stderr[-500:]}")
    speed = to_grid(next(work.glob("*_vel.asc")), gt, nx, ny)
    angle = to_grid(next(work.glob("*_ang.asc")), gt, nx, ny, circular=True)
    missing = ~np.isfinite(speed) | ~np.isfinite(angle) | (speed < 0)
    speed[missing], angle[missing] = UNIT_MPH, direction
    return speed / UNIT_MPH, angle


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, required=True)
    p.add_argument("--events", type=Path, required=True)
    p.add_argument("--windninja", required=True)
    p.add_argument("--windninja-data", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--mesh", type=float, default=90.0)
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--step", type=int, default=10)
    p.add_argument("--speed-factor", type=float, default=1.0, help="multiplies the KOAK speed (sensitivity)")
    p.add_argument("--slice-hours", type=int, default=11, help="hours of weather from each start hour")
    p.add_argument("--extra-starts", type=json.loads, default={"E1991102019": [0]},
                   help="JSON {event: [hours]}: start hours besides the Diablo hours (the Tunnel Fire reignition)")
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for item in args.source.iterdir():
        target = args.out / item.name
        if not target.exists() and not target.is_symlink():
            target.symlink_to(item.resolve())
    grid = json.loads((args.source / "grid.json").read_text())
    gt, nx, ny = grid["geotransform"], grid["nx"], grid["ny"]
    landscape = gdal.Open(str(args.source / "landscape.tif"))
    elevation = landscape.GetRasterBand(1).ReadAsArray().astype(np.float32)
    dem = args.out / "windninja" / "dem.tif"
    dem.parent.mkdir(exist_ok=True)
    write(dem, elevation, gt, nodata=None)
    events = json.loads(args.events.read_text())
    fields, receipt = {}, {"speed_factor": args.speed_factor, "unit_mph": UNIT_MPH, "step_deg": args.step, "events": {}}
    for ev in events:
        s = ev["series"]
        dirs = [int(round(d / args.step) * args.step) % 360 for d in s["dir_filled"]]
        ws, wd = [], []
        for mph, d in zip(s["mph"], dirs):
            if d not in fields:
                fields[d] = unit_field(d, dem, gt, nx, ny, args)
                print(f"[OK] WindNinja direction {d}", flush=True)
            factor, angle = fields[d]
            ws.append(factor * mph * args.speed_factor)
            wd.append(angle)
        moisture = {m: [np.full((ny, nx), v, np.float32) for v in s[m]] for m in ("m1", "m10", "m100")}
        starts = sorted(set(ev["diablo_offsets_h"]) | set(args.extra_starts.get(ev["event"], [])))
        for k in starts:        # ELMFIRE ignites at t = 0, so each start hour gets its own series
            folder = args.out / f"wx_{ev['event']}_h{k:02d}"
            folder.mkdir(exist_ok=True)
            write_bands(folder / "ws.tif", ws[k:k + args.slice_hours], gt)
            write_bands(folder / "wd.tif", wd[k:k + args.slice_hours], gt)
            for m, bands in moisture.items():
                write_bands(folder / f"{m}.tif", bands[k:k + args.slice_hours], gt)
        land = elevation > 0
        peak = int(np.argmax(s["mph"]))
        receipt["events"][ev["event"]] = {"hours": len(s["mph"]), "diablo_offsets_h": ev["diablo_offsets_h"],
                                          "koak_peak_mph": s["mph"][peak],
                                          "land_speed_mph_p50_p95_at_peak": [round(float(np.percentile(ws[peak][land], q)), 1) for q in (50, 95)]}
        print(ev["event"], receipt["events"][ev["event"]], flush=True)
    (args.out / "event_winds_receipt.json").write_text(json.dumps(receipt, indent=1))


if __name__ == "__main__":
    main()
