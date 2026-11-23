# First independent verification pass — 2026-11-20

**Audit source:** branch `tianche/paper-draft`, base commit
`5165db3e799125770e22960f7def8f141b7abde9`.
**Working branch:** `validation/continuous-fire-audit-20261120`.
**Scope:** read-only audit of versioned CSV and source logic. Neither the
original branch nor the stored results were modified. This is not a fresh fire
simulation, empirical fire-speed calibration, or proof that every fire footprint
is one spatially connected polygon.

## Reproduce

From repository root, using only the Python standard library:

```bash
python3 -m unittest discover -s paper_draft/validation -v
python3 paper_draft/validation/audit_fire_outputs.py --out /tmp/fire-audit.json
python3 paper_draft/paper/check_facts.py
```

Committed result: [audit_20261120.json](audit_20261120.json).
The audit exits nonzero for discrepancies and makes no external network calls.

## Findings with supporting code / data

| Check | Result | Evidence |
| --- | --- | --- |
| Sample structure | PASS: 111 squares, 7,104 samples (6,276 distinct; 828 reused), 92,352 snapshots | `urban_results/snapshots/*.csv`, `ignition_draws.csv` |
| AUC and endpoint replication | PASS: 7,104 x 4 metric integrals and 120-min summary/endpoints agree, excluding one documented undefined Efficiency square | `urban_results/reference120_fires.csv`, `extensions/summarize_fires.py` |
| Snapshot direction | PASS: no S/C/R/E increases within any full 120-min snapshot sequence | `urban_results/snapshots/*.csv` |
| Inter-square fire exposure | 5,999 fire-square records from 3,399 fires reach a square other than their ignition square | `urban_results/spill120_pairs.csv`, `extensions/regional_egress.py` |
| Long-horizon panel | PASS: 7,104 samples each with 120/180/240-min horizons; no anomalous AUC increases | `urban_results/ref240_fires.csv` |
| 120-min lookahead | 71 samples have different **Safety** at 120 min when evaluated with a 240-min horizon; 69 have increased `pop_unsafe`. Other indicators and direct fire-exposure counts agree. | `extensions/extended_egress.py:closure`, `fire_rows`, 120/240 summaries |
| 1991 Tunnel benchmark table | PASS: 432 rows / 108 scenario groups; area, recall, precision, IoU arithmetic agrees; burned cell count never decreases with time | `urban_results/tunnel_benchmark.csv` |
| LaTeX facts | PASS: 325 references to 279 facts resolve; no missing LaTeX bibliography keys | `paper/check_facts.py` |

### Important interpretation

1. **The fire-spread domain is not the 1.5-km routing square.** The
   `regional_egress.py` documentation explicitly states ELMFIRE spreads
   over the study area, while V4 evaluates fire only on the ignition square's
   roads. The cross-square records support that distinction. Do **not** describe
   the fire solver itself as clipped to squares on this evidence.
2. The long-horizon Safety difference follows
   `extended_egress.closure(flat, lookup, horizon)`: closures after the
   selected horizon become infinite, changing the reverse latest-safe-
   departure calculation even at an earlier departure time. It does **not**
   imply that the fire's first 120 minutes were physically inconsistent.
   Comparisons must state which lookahead horizon was used.
3. The paper branch includes substantial input corrections documented in
   `paper_draft/CAVEATS.md` and `urban_results/README.md`:
   16-column building fuel table, building-size units, all-footprint building
   rasterization, urban canopy treatment, and terrain-dependent WindNinja
   wind fields. The notebook defaults to `FIRESET="urban"`. Older paper PDFs
   and numerical claims should not be treated as automatically current.
4. The stored 1991 Tunnel benchmark, terrain-wind / 25-mph Diablo scenario,
   reports **median 115 modeled buildings by 60 min**, and **median
   3,142 modeled buildings by 480 min** for six nearby ignition cells;
   its 480-min median perimeter recall is **0.525**. The corresponding
   45-mph 480-min scenario has median burned area about **14.77 km²**.
   These are archived modeled outputs, not proof of historical timing
   accuracy. `CAVEATS.md` reports that actual first-hour spread was faster.
5. A large moving wildfire need not have a **single connected burned mask**
   when spotting is enabled: ahead-of-front secondary ignitions can be valid.
   The scientific goal is a common georeferenced simulation clock and
   physically credible spread, **not** forcing every burned patch to touch.

## Unverified / next gates (do not call these passed)

- **P0 — raw fire reproducibility:** Obtain the 2026-11-20 input receipts,
  pinned ELMFIRE 1.1 patched binary/source, WindNinja rasters, base landscape,
  ignition manifest, run logs and raw `arrival_min` NPZ archives from the
  team's simulator host (not committed to this repository). Verify checksums
  and one-case rerun (same run name, seed, weather, runtime flags).
- **P0 — continuous geospatial clock:** With raw NPZ and
  `fires/grid.json`, verify each file's CRS, affine transform, 30-m cell
  dimensions, ignition location, common domain, finite/nonnegative arrival
  values, and cross-square burn crossing in the **same fire** at 10-minute
  steps. Distinguish normal main-front connectivity from spotting islands.
- **P0 — physical benchmark:** Compare predicted 0–60-minute front
  displacement, building counts and shape with 1991 historical timing
  records, while keeping final perimeter (FRAP) and time-resolved
  observations distinct. Run 25/45-mph, terrain/uniform wind and
  building/canopy ablations; report calibration uncertainty and overburn.
- **P1 — network integration:** Compare V4's strict-local exits against
  `safe_destination_egress.py`'s full directed network and dynamic safe
  destinations; verify crossing into another square does not spuriously
  mean reaching safety. The 60-m fire/road closure threshold remains
  an uncalibrated geometric proxy.
- **P1 — end-to-end notebook:** Run a clean environment once the external
  geospatial prerequisites and original files are available. `check_facts.py`
  verifies references but does **not** prove every numeric fact regenerated.

This validation branch intentionally adds no invented fire rasters or
artificially connected perimeters.

## Second pass: raw fire-arrival verification (code ready, real data NOT available locally)

The source of truth for physically continuous spreading fire is **one
ELMFIRE run's full-domain** `arrival_min` array, not a stitched set of
`G1500_*.csv` summaries. The original data are reported to live on boxA and
are **not tracked in Git**; this branch cannot certify raw-continuity or
simulation reproducibility until those exact files are mounted or provided.

A targeted verifier is now provided: [audit_raw_arrivals.py](audit_raw_arrivals.py).
Run it on the machine with the **actual** `common/grid.json`, an ignition
manifest, and the original `arrivals/*.npz`:

```sh
# Requires numpy; scipy is optional for 8-neighbour component diagnostics.
python3 paper_draft/validation/audit_raw_arrivals.py \
  --grid /path/to/WORK/common/grid.json \
  --arrivals /path/to/WORK/arrivals \
  --manifest /path/to/WORK/regional_manifest.json \
  --study-squares /path/to/experiment_v4/data/squares \
  --pattern 'TUNNEL_r*_diablo_W.npz' \
  --horizons 0,10,30,60,120,240,480 \
  --sha256 --out /path/to/validation_tunnel_raw.json

# For broader audit, change --pattern and control scope with --max-files.
python3 -m unittest discover -s paper_draft/validation -v
```

It validates common 30-m grid alignment, numeric/no-NaN arrival values,
ignition coordinates and ignition timing, each snapshot's burned area, crossed
1.5-km UTM grid bins, crossed *actual study* bins, and optional 8-neighbour
component counts. It does not force a continuous polygon: isolated spotting
ignitions can be realistic. With `--manifest`, missing/incorrect ignition
records fail; when no archives match, the tool exits nonzero, not `PASS`.
The verifier's own small test arrays are **synthetic test fixtures**, not
experimental evidence.

**Status gate:** until a raw report names the actual archived files and their
hashes, mark `RAW_CONTINUITY_NOT_VERIFIED` in reporting and do not claim that
historical first-hour spread rate has passed calibration.

## Independent historical evidence (2026-11-20)

The primary [NFPA investigation](https://www.caloes.ca.gov/wp-content/uploads/Fire-Rescue/Documents/NFPA-Oakland-Berkeley-Hills-Fire-Report.pdf)
(p. 11–12) documents rapid, multi-directional spread and about 790
structures consumed in the first hour of the 1991 Sunday conflagration.
The archived model comparisons remain too slow early in the incident under
25-mph wind, while stronger constant wind can over-grow the final area.
See [historical_benchmark_20261120.md](historical_benchmark_20261120.md).
The 1991 destruction count and 2026 modeled footprint-intersection counts
are not identical measurement definitions and must not be used as a direct
model-error percentage.

## Updated target branch `a586dd3` (post-sync)

This validation branch also merged the current target branch after PR
creation, including new hourly Diablo wind and annual ignition/burn modules.
The new modules require independent method checks, summarized in
[realism_commit_review_20261120.md](realism_commit_review_20261120.md).
The older stored-output checks remain valid but do **not** verify the new
annual-burn probability or meteorological event simulation physically.
