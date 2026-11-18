"""Simulate ELMFIRE fires for the frozen ignitions with a longer horizon or another wind profile.

Runs on the ELMFIRE host with the ELMFIRE python environment (GDAL). It reuses `elm_pilot.run_case`
from the team's ELMFIRE line (contrib_priority_mitigation/code), so the fire model, landscape and
weather files are the ones behind the 120-minute fires used in experiment_v4.

    python run_fires.py --pilot-dir ~/wf/data --work WORK --manifest ignition_manifest.json \
        --squares experiment_v4/output/strict_local_v2_resampled/ignition_draws.csv \
        --winds diablo,onshore --minutes 360 --workers 8

WORK/common must hold the prepared ELMFIRE inputs. Arrival times (minutes) go to
WORK/arrivals/<square>_r<rank>_<wind>_W.npz, one JSON line per fire to WORK/fires.jsonl.
Existing arrival files are skipped, so an interrupted run can be restarted.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
import json
from pathlib import Path
import subprocess
import sys
import time


class LinkedScratch:
    """Stands in for the `subprocess` module inside elm_pilot.

    ELMFIRE converts every input GeoTIFF to ENVI .bsq at start-up (about 5 of the 12 seconds a small fire
    takes) unless the .bsq/.hdr files are already in its scratch folder. This links the files converted once
    by prepare_bsq_cache() into the scratch folder just before ELMFIRE starts. The inputs are byte-identical,
    so the simulated fires are too."""

    def __init__(self, cache, wind):
        self.folders = (cache / "W", cache / f"wx_{wind}")

    def run(self, command, **kwargs):
        scratch = Path(kwargs["cwd"]) / "scratch"
        for folder in self.folders:
            for source in folder.iterdir():
                (scratch / source.name).symlink_to(source)
        return subprocess.run(command, **kwargs)


def prepare_bsq_cache(common, cache, winds):
    """Convert the prepared GeoTIFFs once, with the command ELMFIRE itself uses."""
    jobs = [(cache / "W", {"landscape": common / "landscape_wui.tif", **{n: common / f"{n}.tif" for n in
                                                                         ("adj", "phi", "baa", "ssd", "ff", "nbf", "bfm")}})]
    jobs += [(cache / f"wx_{w}", {n: common / f"wx_{w}" / f"{n}.tif" for n in ("ws", "wd", "m1", "m10", "m100")})
             for w in winds]
    for folder, rasters in jobs:
        folder.mkdir(parents=True, exist_ok=True)
        for name, tif in rasters.items():
            if not (folder / f"{name}.hdr").is_file():
                subprocess.run(["gdal_translate", "-q", "-of", "ENVI", "-co", "INTERLEAVE=BSQ", str(tif),
                                str(folder / f"{name}.bsq")], check=True)


def one(task):
    pilot_dir, work, case, row, col, wind, elmfire, tstop, cache = task
    sys.path.insert(0, pilot_dir)
    import elm_pilot
    if cache:
        elm_pilot.subprocess = LinkedScratch(Path(cache), wind)
    try:
        return elm_pilot.run_case(Path(work), case, row, col, wind, "W", elmfire, tstop)
    except Exception as error:
        return {"case": case, "ok": False, "error": repr(error)[:300]}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pilot-dir", type=Path, required=True)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--manifest", type=Path, required=True)
    p.add_argument("--squares", type=Path, required=True)
    p.add_argument("--winds", default="diablo,onshore")
    p.add_argument("--minutes", type=float, required=True)
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--only", default="", help="comma-separated square ids (pilot runs)")
    p.add_argument("--max-rank", type=int, default=32)
    p.add_argument("--bsq-cache", type=Path, help="folder for rasters converted once and reused by every fire")
    p.add_argument("--cases", type=Path, help="CSV with a 'case' column: run only these fires (validation)")
    p.add_argument("--elmfire", default=str(Path.home() / "elmfire_work/elmfire/build/linux/bin/elmfire_1.1"))
    args = p.parse_args()
    if args.workers > 8:
        p.error("at most 8 workers on the shared host")
    (args.work / "arrivals").mkdir(parents=True, exist_ok=True)
    ignitions = json.loads(args.manifest.read_text(encoding="utf-8"))["ignitions"]
    with args.squares.open(newline="", encoding="utf-8") as f:
        squares = sorted({row["grid_id"] for row in csv.DictReader(f)})
    if args.only:
        squares = [s for s in squares if s in set(args.only.split(","))]
    winds = args.winds.split(",")
    if args.bsq_cache:
        prepare_bsq_cache(args.work / "common", args.bsq_cache, winds)
    only_cases = None
    if args.cases:
        with args.cases.open(newline="", encoding="utf-8") as f:
            only_cases = {row["case"] for row in csv.DictReader(f)}
    tasks = []
    for wind in winds:
        for square in squares:
            for ignition in ignitions[square]:
                if ignition["rank"] > args.max_rank:
                    continue
                case = f"{square}_r{ignition['rank']:02d}_{wind}_W"
                if only_cases is not None and case not in only_cases:
                    continue
                if not (args.work / "arrivals" / f"{case}.npz").is_file():
                    tasks.append((str(args.pilot_dir), str(args.work), case, int(ignition["row"]),
                                  int(ignition["col"]), wind, args.elmfire, 60 * args.minutes,
                                  str(args.bsq_cache) if args.bsq_cache else ""))
    print(json.dumps({"squares": len(squares), "todo": len(tasks), "minutes": args.minutes}), flush=True)
    started, done, failed = time.perf_counter(), 0, 0
    with ProcessPoolExecutor(args.workers) as pool, (args.work / "fires.jsonl").open("a", encoding="utf-8") as log:
        for future in as_completed([pool.submit(one, t) for t in tasks]):
            result = future.result()
            log.write(json.dumps(result) + "\n")
            log.flush()
            done += 1
            failed += not result.get("ok")
            if done % 50 == 0 or not result.get("ok"):
                print(json.dumps({"done": done, "of": len(tasks), "failed": failed,
                                  "elapsed_s": round(time.perf_counter() - started),
                                  "last": result.get("case"), "ok": result.get("ok")}), flush=True)
    print(json.dumps({"finished": done, "failed": failed, "elapsed_s": round(time.perf_counter() - started)}), flush=True)


if __name__ == "__main__":
    main()
