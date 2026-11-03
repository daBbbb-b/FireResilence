"""L5-METHOD-015 fuel-clearing runs: ELMFIRE W on held-out fires with cleared roadside cells.

  python run_treated.py --work DIR --selection selection.json --manifest ignition_manifest.json --workers 13

For each selected square and width (30, 60 m), writes common/treat/<grid>_w<width>.tif: the W
landscape with every burnable wildland cell (FBFM40 101-204) in the selection's treatment cells
set to non-burnable (99) and canopy layers 0. Building cells are unchanged. Then runs the
square's held-out ignitions (ranks 17-32, both reference winds) as cases <grid>_r<rank>_<wind>_W-B<width>.
Resumable: existing arrival files are skipped.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path
import sys
import time

import numpy as np
from osgeo import gdal

sys.path.insert(0, str(Path(__file__).resolve().parent))
import elm_pilot  # noqa: E402

TSTOP_S = 7200.0
WINDS = ("diablo", "onshore")
HELDOUT = range(17, 33)
WIDTHS = (30, 60)
FUEL_BAND, CANOPY_BANDS = 3, (4, 5, 6, 7)


def treat(bands: list[np.ndarray], flat: np.ndarray) -> tuple[list[np.ndarray], int]:
    out = [b.copy() for b in bands]
    fuel = out[FUEL_BAND].ravel()
    cells = flat[(fuel[flat] >= 101) & (fuel[flat] <= 204)]
    fuel[cells] = 99
    for i in CANOPY_BANDS:
        out[i].ravel()[cells] = 0
    return out, int(len(cells))


def one(args: tuple) -> dict:
    work, case, row, col, wind, elmfire, land = args
    try:
        return elm_pilot.run_case(Path(work), case, row, col, wind, "W", elmfire, TSTOP_S, Path(land))
    except Exception as exc:  # noqa: BLE001 - recorded, not retried silently
        return {"case": case, "ok": False, "error": repr(exc)[:300]}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--selection", type=Path, required=True)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=13)
    ap.add_argument("--elmfire", default=str(Path.home() / "elmfire_work/elmfire/build/linux/bin/elmfire_1.1"))
    args = ap.parse_args()
    sel = json.loads(args.selection.read_text())["squares"]
    manifest = json.loads(args.manifest.read_text(encoding="utf-8"))["ignitions"]
    common = args.work / "common"
    ds = gdal.Open(str(common / "landscape_wui.tif"))
    gt = ds.GetGeoTransform()
    bands = [ds.GetRasterBand(i).ReadAsArray() for i in range(1, ds.RasterCount + 1)]
    (common / "treat").mkdir(exist_ok=True)
    receipt, tasks = {}, []
    for g, s in sel.items():
        for w in WIDTHS:
            land = common / "treat" / f"{g}_w{w}.tif"
            flat = np.asarray(s["treatment_cells"][str(w)], dtype=np.int64)
            treated, n = treat(bands, flat)
            if not land.is_file():
                elm_pilot._write(land, treated, gt, gdal.GDT_Int16)
            receipt[f"{g}_w{w}"] = {"cells_in_strip": int(len(flat)), "wildland_cells_cleared": n}
            for r in HELDOUT:
                ign = next((i for i in manifest[g] if i["rank"] == r), None)
                if ign is None:
                    continue
                for wind in WINDS:
                    case = f"{g}_r{r:02d}_{wind}_W-B{w}"
                    if not (args.work / "arrivals" / f"{case}.npz").is_file():
                        tasks.append((str(args.work), case, int(ign["row"]), int(ign["col"]), wind,
                                      args.elmfire, str(land)))
    (args.work / "treat_receipt.json").write_text(json.dumps(receipt, indent=1))
    print(json.dumps({"squares": len(sel), "todo": len(tasks)}), flush=True)
    started, done = time.perf_counter(), 0
    with ProcessPoolExecutor(args.workers) as pool, (args.work / "batch_treated.jsonl").open("a") as log:
        for fut in as_completed([pool.submit(one, t) for t in tasks]):
            res = fut.result()
            log.write(json.dumps(res) + "\n")
            log.flush()
            done += 1
            if done % 50 == 0 or not res.get("ok"):
                print(json.dumps({"done": done, "of": len(tasks), "elapsed_s": round(time.perf_counter() - started),
                                  "last": res.get("case"), "ok": res.get("ok")}), flush=True)
    print(json.dumps({"finished": done, "elapsed_s": round(time.perf_counter() - started)}), flush=True)


if __name__ == "__main__":
    main()
