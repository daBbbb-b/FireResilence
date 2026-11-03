"""Line C fire batch: ELMFIRE arrivals for Line B's frozen ignitions (L5-METHOD-012).

  python run_batch.py --work DIR --manifest ignition_manifest.json --units unit_summary.csv \
      --variant W --winds diablo,onshore,diablo_extreme --ranks 1-8 --workers 5

Runs on the Linux build host with the ELMFIRE python environment. Each fire is
one ELMFIRE process (120 simulated minutes); arrivals go to work/arrivals/<case>.npz
and one JSON line per finished fire is appended to work/batch_<variant>.jsonl.
Resumable: existing arrival files are skipped.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
import json
from pathlib import Path
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parent))
import elm_pilot  # noqa: E402

TSTOP_S = 7200.0


def parse_ranks(text: str) -> range:
    lo, hi = text.split("-")
    return range(int(lo), int(hi) + 1)


def one(args: tuple) -> dict:
    work, case, row, col, wind, variant, elmfire = args
    try:
        return elm_pilot.run_case(Path(work), case, row, col, wind, variant, elmfire, TSTOP_S)
    except Exception as exc:  # noqa: BLE001 - a failed fire is recorded, not retried silently
        return {"case": case, "ok": False, "error": repr(exc)[:300]}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--units", type=Path, required=True, help="Line B unit_summary.csv (supported squares)")
    ap.add_argument("--variant", choices=("V", "W", "L"), required=True)
    ap.add_argument("--winds", default="diablo,onshore,diablo_extreme")
    ap.add_argument("--ranks", default="1-8")
    ap.add_argument("--workers", type=int, default=5)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--elmfire", default=str(Path.home() / "elmfire_work/elmfire/build/linux/bin/elmfire_1.1"))
    args = ap.parse_args()
    (args.work / "arrivals").mkdir(parents=True, exist_ok=True)
    manifest = json.loads(args.manifest.read_text(encoding="utf-8"))["ignitions"]
    with args.units.open(newline="", encoding="utf-8") as stream:
        supported = sorted(r["grid_id"] for r in csv.DictReader(stream))
    ranks = set(parse_ranks(args.ranks))
    winds = args.winds.split(",")
    tasks = []
    for wind in winds:
        for rank in sorted(ranks):
            for grid_id in supported:
                ign = next((i for i in manifest.get(grid_id, []) if i["rank"] == rank), None)
                if ign is None:
                    continue
                case = f"{grid_id}_r{rank:02d}_{wind}_{args.variant}"
                if (args.work / "arrivals" / f"{case}.npz").is_file():
                    continue
                tasks.append((str(args.work), case, int(ign["row"]), int(ign["col"]), wind,
                              args.variant, args.elmfire))
    if args.limit:
        tasks = tasks[: args.limit]
    log = args.work / f"batch_{args.variant}.jsonl"
    print(json.dumps({"supported_units": len(supported), "todo": len(tasks)}), flush=True)
    started = time.perf_counter()
    done = 0
    with ProcessPoolExecutor(args.workers) as pool, log.open("a", encoding="utf-8") as out:
        futures = [pool.submit(one, t) for t in tasks]
        for fut in as_completed(futures):
            result = fut.result()
            out.write(json.dumps(result) + "\n")
            out.flush()
            done += 1
            if done % 25 == 0 or not result.get("ok"):
                print(json.dumps({"done": done, "of": len(tasks),
                                  "elapsed_s": round(time.perf_counter() - started),
                                  "last": result.get("case"), "ok": result.get("ok")}), flush=True)
    print(json.dumps({"finished": done, "elapsed_s": round(time.perf_counter() - started)}), flush=True)


if __name__ == "__main__":
    main()
