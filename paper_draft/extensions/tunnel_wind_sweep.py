"""Wind-speed sweep on the 1991 Tunnel ignition cells with the corrected building inputs (north-east wind, 480 min).

One-off driver: the paths are those of the run directory on the simulation host. `report` writes the table that is
stored as paper_draft/corrected_results/tunnel_wind_sweep.csv.

    python tunnel_wind_sweep.py run --speeds 8,12,16,20,25,30,35,40,45,55 --workers 16
    python tunnel_wind_sweep.py report
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path
import sys

import numpy as np

D = Path("/home/suwen02/boxa/runs/c263h-paper/20261118T010744Z-2948fff")
SRC = D / "elm/corrected/common"
PILOT = "/home/suwen02/wf/data"
WORK = D / "elm/wind_sweep"
ELMFIRE = str(D / "elm/elmfire_patched2/build/linux/bin/elmfire_1.1")
sys.path.insert(0, str(D / "repo/paper_draft/extensions"))


def prepare(speeds, direction, moisture):
    from osgeo import gdal
    sys.path.insert(0, PILOT)
    import elm_pilot
    common = WORK / "common"
    common.mkdir(parents=True, exist_ok=True)
    (WORK / "arrivals").mkdir(exist_ok=True)
    for item in SRC.iterdir():
        if not (common / item.name).exists():
            (common / item.name).symlink_to(item.resolve() if item.is_symlink() else item)
    ds = gdal.Open(str(common / "adj.tif"))
    gt, ones = ds.GetGeoTransform(), np.ones((ds.RasterYSize, ds.RasterXSize), dtype=np.float32)
    for speed in speeds:
        folder = common / f"wx_ne{speed:02d}"
        if folder.exists():
            continue
        folder.mkdir()
        values = {"ws": speed, "wd": direction, "m1": moisture[0], "m10": moisture[1], "m100": moisture[2]}
        for key, value in values.items():
            elm_pilot._write(folder / f"{key}.tif", [ones * np.float32(value)], gt, gdal.GDT_Float32)


def one(task):
    row, col, wind, minutes, fluct = task
    sys.path.insert(0, PILOT)
    import elm_pilot
    import corrected_inputs
    case = f"T_{row}_{col}_{wind}" + ("_f" if fluct else "")
    corrected_inputs.apply(elm_pilot, fluct, 4242 + row * 1000 + col)
    r = elm_pilot.run_case(WORK, case, row, col, wind, "W", ELMFIRE, 60.0 * minutes)
    return r


def run(args):
    speeds = [int(s) for s in args.speeds.split(",")]
    prepare(speeds, 45.0, (3.0, 4.0, 6.0))
    manifest = json.loads((D / "elm/regional240/regional_manifest.json").read_text())
    cells = [(int(i["row"]), int(i["col"])) for i in manifest["ignitions"]["TUNNEL"]]
    tasks = [(r, c, f"ne{s:02d}", args.minutes, f) for s in speeds for r, c in cells for f in ((False, True) if args.fluct else (False,))
             if not (WORK / "arrivals" / (f"T_{r}_{c}_ne{s:02d}" + ("_f" if f else "") + ".npz")).is_file()]
    print(json.dumps({"todo": len(tasks)}), flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        for future in as_completed([pool.submit(one, t) for t in tasks]):
            r = future.result()
            print(r.get("case"), "ok", r.get("ok"), "cells", r.get("reached_cells"), "s", r.get("seconds"), (r.get("stderr") or "")[-150:], flush=True)


def report(args):
    from osgeo import gdal
    with np.load(D / "out/historical_fires/FRAP-TUNNEL-1991_r01_diablo_W.npz") as f:
        inside = np.isfinite(f["arrival_min"])
    def read(p, b=1):
        ds = gdal.Open(str(p))
        return ds.GetRasterBand(b).ReadAsArray()
    fuel = read("/home/suwen02/wf/work/common/landscape_wui.tif", 4)
    ff, area = read("/home/suwen02/wf/work/common/ff.tif"), read("/home/suwen02/wf/work/common/baa.tif")
    bldg = fuel == 91
    per_cell = np.where(bldg & (area > 0), np.clip(ff, 0, 1) * 900.0 / np.where(area > 0, area, 1.0), 0.0)
    rows, flat = {}, []
    for path in sorted((WORK / "arrivals").glob("T_*.npz")):
        with np.load(path) as f:
            a = f["arrival_min"]
        parts = path.stem.split("_")
        key = (parts[3], "fluct" if path.stem.endswith("_f") else "steady")
        r0, c0 = int(parts[1]), int(parts[2])
        for t in (60, 120, 240, 480):
            burned = a <= t
            yy, xx = np.nonzero(burned)
            hit = (burned & inside).sum()
            rows.setdefault((key, t), []).append((burned.sum() * 0.0009, hit / inside.sum(), hit / max(burned.sum(), 1),
                                                  per_cell[burned].sum(), 30 * np.hypot(yy - r0, xx - c0).max() if len(yy) else 0.0,
                                                  (burned & bldg).sum()))
            flat.append([path.stem, int(key[0][2:]), key[1], t, int(burned.sum()), int(hit), int(inside.sum()),
                         round(float(per_cell[burned].sum()), 1), int((burned & bldg).sum()),
                         round(float(30 * np.hypot(yy - r0, xx - c0).max()) if len(yy) else 0.0)])
    import csv
    with (WORK / "tunnel_wind_sweep.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["case", "wind_mph", "mode", "minute", "burned_cells", "overlap_cells", "perimeter_cells", "buildings", "building_cells", "reach_m"])
        w.writerows(flat)
    print(f"{'wind':6s} {'mode':7s} {'t':>4s} {'n':>2s} {'km2':>7s} {'recall':>7s} {'prec':>6s} {'bldgs':>7s} {'reach_m':>8s} {'bldgCells':>9s}   medians over ignition cells")
    for (key, t), values in sorted(rows.items()):
        m = np.median(np.array(values), axis=0)
        print(f"{key[0]:6s} {key[1]:7s} {t:4d} {len(values):2d} {m[0]:7.3f} {m[1]:7.3f} {m[2]:6.2f} {m[3]:7.0f} {m[4]:8.0f} {m[5]:9.0f}")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("run")
    a.add_argument("--speeds", default="8,12,16,20,25,30,35,40,45,55")
    a.add_argument("--minutes", type=float, default=480)
    a.add_argument("--workers", type=int, default=16)
    a.add_argument("--fluct", action="store_true")
    sub.add_parser("report")
    args = p.parse_args()
    WORK.mkdir(parents=True, exist_ok=True)
    run(args) if args.cmd == "run" else report(args)
