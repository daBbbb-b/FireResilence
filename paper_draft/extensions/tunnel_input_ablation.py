"""Step-by-step correction of the building inputs, tested on the 1991 Tunnel Fire ignition cells.

One-off driver: the paths are those of the run directory on the simulation host. `report` writes the table that is
stored as paper_draft/corrected_results/tunnel_input_ablation.csv.

    python tunnel_input_ablation.py run --variants pilot,tab,tab_m --minutes 480 --workers 8
    python tunnel_input_ablation.py report --variants pilot,tab,tab_m

Each variant has its own work folder WORK/<variant>/ whose common/ links to the prepared inputs of the
ELMFIRE line and replaces only the rasters that the variant corrects. Nothing outside WORK is written.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import os
from pathlib import Path
import sys
import time

import numpy as np

D = Path("/home/suwen02/boxa/runs/c263h-paper/20261118T010744Z-2948fff")
SRC = Path("/home/suwen02/wf/work/common")
PILOT = "/home/suwen02/wf/data"
WORK = D / "elm/wui_ablation"
ELMFIRE = {"patched": str(D / "elm/elmfire_patched2/build/linux/bin/elmfire_1.1"),
           "orig": str(D / "elm/elmfire_orig/build/linux/bin/elmfire_1.1")}
# building fuel table of the ELMFIRE authors' Tubbs and Camp validation archives (16 columns, all classes alike)
AUTHORS_TABLE = "".join(f"{i},ST{i:02d},300,300,360,5400,1000000,150,10500,11,0.89,10,{0.6 if i < 4 else 0.5},100,1.0,0.0\n"
                        for i in range(0, 14))
VARIANTS = {
    "pilot": {},                                                       # what every fire so far was run with
    "tab": {"table": AUTHORS_TABLE},                                   # + 16-column table of the validation archives
    "tab_m": {"table": AUTHORS_TABLE, "baa": "m"},                     # + building size as plan dimension in metres
    "tab_m_orig": {"table": AUTHORS_TABLE, "baa": "m", "binary": "orig"},  # same, unpatched ELMFIRE build
}


def read_band(path, band=1):
    from osgeo import gdal
    ds = gdal.Open(str(path))
    return ds.GetRasterBand(band).ReadAsArray(), ds.GetGeoTransform()


def prepare(variant):
    spec = VARIANTS[variant]
    work = WORK / variant
    common = work / "common"
    (work / "arrivals").mkdir(parents=True, exist_ok=True)
    if common.exists():
        return
    common.mkdir()
    for item in SRC.iterdir():
        if spec.get("baa") == "m" and item.name == "baa.tif":
            continue
        (common / item.name).symlink_to(item)
    if spec.get("baa") == "m":
        sys.path.insert(0, PILOT)
        import elm_pilot
        from osgeo import gdal
        area, gt = read_band(SRC / "baa.tif")
        side = np.where(area > 0, np.sqrt(np.where(area > 0, area, 1.0)), -9999).astype(np.float32)
        elm_pilot._write(common / "baa.tif", [side], gt, gdal.GDT_Float32)


def one(task):
    variant, row, col, wind, minutes, member = task
    spec = VARIANTS[variant]
    sys.path.insert(0, PILOT)
    import elm_pilot
    if "table" in spec:
        elm_pilot.BUILDING_FUEL_MODEL_ROWS = spec["table"]
    extra = spec.get("simulator", "")
    anchor = "WSMFEFF_LOW_MULT = 0.011364\n"
    assert anchor in elm_pilot.NAMELIST
    namelist = elm_pilot.NAMELIST.replace(anchor, anchor + extra)
    if member:
        namelist = namelist.replace("{spotting}", "&MONTE_CARLO\nSEED = %d\n/\n{spotting}" % (1000 + member))
    elm_pilot.NAMELIST = namelist
    case = f"T_{row}_{col}_{wind}" + (f"_m{member}" if member else "")
    started = time.perf_counter()
    result = elm_pilot.run_case(WORK / variant, case, row, col, wind, "W", ELMFIRE[spec.get("binary", "patched")],
                                60.0 * minutes)
    result["variant"], result["member"], result["wall_s"] = variant, member, round(time.perf_counter() - started, 1)
    return result


def run(args):
    manifest = json.loads((D / "elm/regional240/regional_manifest.json").read_text())
    cells = [(int(i["row"]), int(i["col"])) for i in manifest["ignitions"]["TUNNEL"]]
    if args.cells:
        cells = cells[:args.cells]
    tasks = []
    for variant in args.variants.split(","):
        prepare(variant)
        for member in range(1, VARIANTS[variant].get("members", 0) + 1) or [0]:
            for row, col in cells:
                for wind in args.winds.split(","):
                    case = f"T_{row}_{col}_{wind}" + (f"_m{member}" if member else "")
                    if not (WORK / variant / "arrivals" / f"{case}.npz").is_file():
                        tasks.append((variant, row, col, wind, args.minutes, member))
    print(json.dumps({"todo": len(tasks), "cells": cells}), flush=True)
    with ProcessPoolExecutor(args.workers) as pool, (WORK / "fires.jsonl").open("a") as log:
        for future in as_completed([pool.submit(one, t) for t in tasks]):
            r = future.result()
            log.write(json.dumps(r) + "\n")
            log.flush()
            print(r.get("variant"), r.get("case"), "ok", r.get("ok"), "cells", r.get("reached_cells"), "s", r.get("wall_s"),
                  (r.get("stderr") or "")[-200:], flush=True)


def report(args):
    with np.load(D / "out/historical_fires/FRAP-TUNNEL-1991_r01_diablo_W.npz") as f:
        inside = np.isfinite(f["arrival_min"])
    fuel, _ = read_band(SRC / "landscape_wui.tif", 4)
    ff, _ = read_band(SRC / "ff.tif")
    area, _ = read_band(SRC / "baa.tif")
    bldg = fuel == 91
    per_cell = np.where(bldg & (area > 0), np.clip(ff, 0, 1) * 900.0 / np.where(area > 0, area, 1.0), 0.0)  # buildings per cell
    print(f"perimeter cells {inside.sum()} ({inside.sum() * 0.0009:.2f} km2), building cells inside {int((inside & bldg).sum())}, "
          f"buildings inside (estimate) {per_cell[inside].sum():.0f}")
    rows = []
    for variant in args.variants.split(","):
        for path in sorted((WORK / variant / "arrivals").glob("T_*.npz")):
            with np.load(path) as f:
                a = f["arrival_min"]
            name = path.stem
            wind = "diablo_extreme" if "diablo_extreme" in name else ("diablo" if "diablo" in name else "onshore")
            parts = name.split("_")
            r0, c0 = int(parts[1]), int(parts[2])
            for t in args.times:
                burned = a <= t
                yy, xx = np.nonzero(burned)
                hit = (burned & inside).sum()
                rows.append({"variant": variant, "case": name, "wind": wind, "t": t, "cells": int(burned.sum()),
                             "km2": burned.sum() * 0.0009, "recall": hit / inside.sum(), "precision": hit / max(burned.sum(), 1),
                             "iou": hit / (burned | inside).sum(), "bldg_cells": int((burned & bldg).sum()),
                             "bldgs": float(per_cell[burned].sum()), "reach_m": float(30 * np.hypot(yy - r0, xx - c0).max()) if len(yy) else 0.0})
    import csv
    with (WORK / "ablation_report.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"{'variant':20s} {'wind':15s} {'t':>4s} {'n':>3s} {'km2':>7s} {'recall':>7s} {'prec':>6s} {'IoU':>6s} {'bldgCells':>9s} {'bldgs':>7s} {'reach_m':>8s}   (medians over fires; max recall)")
    keys = sorted({(r["variant"], r["wind"], r["t"]) for r in rows}, key=lambda k: (args.variants.split(",").index(k[0]), k[1], k[2]))
    for variant, wind, t in keys:
        sub = [r for r in rows if (r["variant"], r["wind"], r["t"]) == (variant, wind, t)]
        med = lambda k: float(np.median([r[k] for r in sub]))
        print(f"{variant:20s} {wind:15s} {t:4.0f} {len(sub):3d} {med('km2'):7.3f} {med('recall'):7.3f} {med('precision'):6.2f} {med('iou'):6.3f} "
              f"{med('bldg_cells'):9.0f} {med('bldgs'):7.0f} {med('reach_m'):8.0f}   max recall {max(r['recall'] for r in sub):.3f}")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("run")
    a.add_argument("--variants", required=True)
    a.add_argument("--winds", default="diablo,diablo_extreme")
    a.add_argument("--minutes", type=float, default=480)
    a.add_argument("--workers", type=int, default=8)
    a.add_argument("--cells", type=int, default=0)
    b = sub.add_parser("report")
    b.add_argument("--variants", required=True)
    b.add_argument("--times", type=lambda s: [float(x) for x in s.split(",")], default=[60, 120, 240, 480])
    args = p.parse_args()
    WORK.mkdir(parents=True, exist_ok=True)
    run(args) if args.cmd == "run" else report(args)
