# Result tables from the final fires behind the paper

All fires were rerun on 2026-11-20 with the final fire inputs. The notebook reads this folder when
`FIRESET = "urban"` (the default). Three updates distinguish these inputs from `../corrected_results/` (building-input
corrections only):

1. Every cell intersecting an Overture footprint is a building cell (previously: at least 10% roof cover).
2. Non-building developed cells carry vegetation where NLCD tree canopy cover is at least 10% (previously: nonburnable).
3. Terrain-following winds (WindNinja, mass-conserving solver) replace uniform winds.

Inputs: `fetch_buildings.py` (Overture Maps buildings, release 2026-10-21.0), `fetch_tree_canopy.py` (USFS / NLCD Tree
Canopy Cover v2025-6, year 2024), `terrain_winds.py` (WindNinja 4.0.0), and `build_urban_inputs.py --canopy ... --winds ...`.
Script receipts are stored in `inputs/`. Fires: `run_fires.py --corrected` on the prepared folder (ELMFIRE 1.1,
commit f4927b7, with `elmfire_stall_check_patch.py`), 240 minutes, using the same ignitions and winds as before.
Arrival rasters are stored outside the repository.

| File | Content | Produced by |
|---|---|---|
| `snapshots/G1500_*.csv` | Four indicators per square, fire sample, and 10-minute snapshot (0-120 min, reference winds) | `extended_egress.py --horizon 120 --resample-missing` |
| `reference120_fires.csv` | Per-square, per-fire summary of the 0-120 min reference runs | `summarize_fires.py` |
| `ref240_fires.csv`, `extreme240_fires.csv`, `fluct240_fires.csv` | Horizons 120, 180, and 240 min: reference winds, 45 mph Diablo wind, and reference winds with wind fluctuations | `extended_egress.py --horizon 240`, `summarize_fires.py` |
| `exposure_*.csv` | Residents inside the burned footprint | `exposure_extended.py` |
| `spill120_*.csv`, `spill240_*.csv` | Cross-boundary impact of every reference fire on every square it reaches | `regional_egress.py`, `summarize_regional.py` |
| `regional120_*.csv`, `regional_fires_log.csv` | 2,048 ignitions per city across Berkeley and Oakland under three winds | `run_fires.py`, `regional_egress.py` |
| `mitigation_*_fires.csv` | Intervention experiment on held-out ignitions across 22 target squares | `run_treated_fires.py` (fuel clearing on `treat/` landscapes from `build_urban_inputs.py --treatment`), `extended_egress.py --protect` |
| `tunnel_overlap.csv` | Fires from the 1991 Tunnel Fire ignition cells scored against the mapped perimeter | `tunnel_overlap.py` |
| `tunnel_benchmark.csv` | Same ignition cells across all input stages (initial run, corrected building inputs, all footprints, 10 / 25 / 50% canopy thresholds, 1990 canopy, terrain wind, gusty wind) against the 1991 record | `tunnel_benchmark.py` |
| `tubbs_validation.csv` | ELMFIRE's 2017 Tubbs Fire validation case run with our build (as shipped, 10% footprint rule, canopy rule) alongside stored ELMFIRE scores | `tubbs_input_test.py`, `tubbs_validation_metrics.py` |
| `ref240_fires_log.csv`, `fluct240_fires_log.csv` | Cells burned and runtime per fire | ELMFIRE run logs |
| `uniformwind_reference120_fires.csv`, `uniformwind_ref240_fires_log.csv` | Reference fires with updates 1 and 2 under uniform wind (stage before terrain wind) | As above |
| `clearance120.csv` | Capacity-limited vehicles exiting each square by each 10-minute step | `clearance.py` |
| `safe_destination_squares.csv`, `safe120_*.csv` | Egress to a node at least 750 / 1,500 / 3,000 m from fire on the full network | `safe_destination_egress.py`, `summarize_regional.py`, `summarize_own.py` |
| `closure30_fires.csv`, `closure90_fires.csv`, `closure120_fires.csv` | Reference fires evaluated at alternate closure distances | `build_contact_index.py`, `extended_egress.py --contacts` |
