# Acceptance of the 2026-11-20 audit — 2026-11-21

The audit in this directory (branch `validation/continuous-fire-audit-20261120`, Suwen Mei) was run against
`tianche/paper-draft` at `4f7920e` before merging (the next commit, `5538d45`, only adds a contribution line to the
paper). Runs were made on the simulation host (boxA), with the
repository tree at that commit plus this directory, and the raw fire archives read in place.

## What was run

| Check | Command | Result |
| --- | --- | --- |
| Unit tests | `python -m unittest discover -s paper_draft/validation` | 12 tests, OK |
| Stored-output audit on the current tables | `audit_fire_outputs.py` | PASS, 0 failures; every count equals `audit_20261120.json` |
| Raw arrival audit (the P0 "raw continuity" gate of `README.md`) | `audit_raw_arrivals.py --grid .../fp0_veg10_wn/common/grid.json --arrivals .../fp0_veg10_wn/tunnel480/arrivals --study-squares v4data/squares --pattern 'TUNNEL_r*_W.npz' --horizons 0,10,30,60,120,240,480 --sha256` | PASS for all 12 archives (six 1991 ignition cells, 25 and 45 mph): common 1351 x 1085 grid of 30 m cells, finite non-negative arrival times, burned area non-decreasing in time. Output with SHA-256 of each archive: [raw_tunnel_audit_20261121.json](raw_tunnel_audit_20261121.json) |
| Raw archives against the run log | burned cells at 480 min against `reached_cells` in the run's `fires.jsonl` | equal for all 12 |
| Numbers in `historical_benchmark_20261120.md` | against `paper_draft/RESULTS_FACTS.csv` (`bench_terrain_wind_*`) | equal (115 and 3,142 buildings, 5.01 and 14.77 km2, recall 0.525 and 0.673) |

The raw audit was run without `--manifest`, so the ignition location check reads `not_checked`: the six Tunnel
cells are defined by `extensions/tunnel_benchmark.py`, not by a regional manifest. The archives are the fires of
the paper (`fp0_veg10_wn`, final inputs); the 6,276 square fires and the 16,384 event fires were not audited raw.

## Status of the points in `realism_commit_review_20261120.md`

1. Hour-by-hour agreement with 1991 is not established: still true; the paper reports the first hour as too slow.
2. "Zero recorded ignitions in a Diablo hour": out of date. After the ignition-time parsing fix (missing times kept
   as missing, minutes kept) one of the 131 timed records falls in a Diablo hour and four on a Diablo day
   (`urban_results/realism/ignitions/summary.json`). The sample is still thin; the paper says so.
3. Weighted sampling without replacement: resolved in commit 278bb01 by weighting each event fire by density over
   inclusion probability (Hajek); results moved by less than 4%.
4. Onshore yearly rate set from the recorded home losses: still true. The agreement of the onshore loss with the
   record is therefore not an independent check. Now stated in `CAVEATS.md` (item 24) and in the paper's limits.
5. `p_annual` is an expected number of burns per year, used as a probability: still true. With a maximum of 0.0128
   per building cell, 1 - exp(-rate) differs from the rate by less than 1%. Now stated in `CAVEATS.md` (item 24)
   and in the paper's limits.

## Still open

- A rerun of one archived fire from its recorded inputs (same binary, inputs, seed) to show bit-identical arrival
  times. The ELMFIRE patch was checked bit-identical on 48 validation fires when it was introduced, but no archived
  paper fire has been rerun for this audit.
- Calibration of the first-hour pace against time-resolved 1991 records (`HISTORICAL_PACE_NOT_CALIBRATED`).
