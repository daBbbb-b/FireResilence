"""Fuel-clearing fires of the intervention experiment, with the corrected building inputs.

Same design as the ELMFIRE line's run_treated.py: for each target square and strip width (30, 60 m) the held-out
ignitions (ranks 17-32, both reference winds) are simulated for 120 minutes on the landscape in which burnable
wildland cells within the strip around the selected corridors are cleared (WORK/common/treat/<square>_w<width>.tif,
written by run_treated.py and reused unchanged). Only the building inputs differ (see corrected_inputs.py).

    python run_treated_fires.py --pilot-dir ~/wf/data --work WORK --manifest ignition_manifest.json \
        --corridors paper_draft/extension_results/corridors.json --workers 8

Arrival times go to WORK/arrivals/<square>_r<rank>_<wind>_W-B<width>.npz. Existing files are skipped.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parent))


def one(task):
    pilot_dir, work, case, row, col, wind, elmfire, land = task
    sys.path.insert(0, pilot_dir)
    import elm_pilot
    import corrected_inputs
    corrected_inputs.apply(elm_pilot)
    try:
        return elm_pilot.run_case(Path(work), case, row, col, wind, "W", elmfire, 7200.0, Path(land))
    except Exception as error:
        return {"case": case, "ok": False, "error": repr(error)[:300]}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pilot-dir", type=Path, required=True)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--manifest", type=Path, required=True)
    p.add_argument("--corridors", type=Path, required=True, help="JSON keyed by the target squares")
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--elmfire", required=True)
    args = p.parse_args()
    (args.work / "arrivals").mkdir(parents=True, exist_ok=True)
    ignitions = json.loads(args.manifest.read_text(encoding="utf-8"))["ignitions"]
    tasks = []
    for square in sorted(json.loads(args.corridors.read_text(encoding="utf-8"))):
        for width in (30, 60):
            land = args.work / "common" / "treat" / f"{square}_w{width}.tif"
            assert land.is_file(), land
            for ignition in ignitions[square]:
                if not 17 <= ignition["rank"] <= 32:
                    continue
                for wind in ("diablo", "onshore"):
                    case = f"{square}_r{ignition['rank']:02d}_{wind}_W-B{width}"
                    if not (args.work / "arrivals" / f"{case}.npz").is_file():
                        tasks.append((str(args.pilot_dir), str(args.work), case, int(ignition["row"]),
                                      int(ignition["col"]), wind, args.elmfire, str(land)))
    print(json.dumps({"todo": len(tasks)}), flush=True)
    started, done, failed = time.perf_counter(), 0, 0
    with ProcessPoolExecutor(args.workers) as pool, (args.work / "fires_treated.jsonl").open("a", encoding="utf-8") as log:
        for future in as_completed([pool.submit(one, t) for t in tasks]):
            result = future.result()
            log.write(json.dumps(result) + "\n")
            log.flush()
            done += 1
            failed += not result.get("ok")
    print(json.dumps({"finished": done, "failed": failed, "elapsed_s": round(time.perf_counter() - started)}), flush=True)


if __name__ == "__main__":
    main()
