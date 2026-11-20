# Result tables from the fires behind the paper

All fires were rerun on 2026-11-20 with the final fire inputs. The notebook reads this folder when
`FIRESET = "urban"` (the default). Three things differ from `../corrected_results/` (building table and building size
corrected only):

1. every cell that holds any part of an Overture footprint is a building cell (before: at least 10% of the cell);
2. developed cells without a building carry vegetation where the NLCD tree canopy cover is at least 10%
   (before: nonburnable);
3. the wind follows the terrain (WindNinja, mass-conserving solver) instead of being uniform.

Inputs: `fetch_buildings.py` (Overture Maps buildings, release 2026-10-21.0), `fetch_tree_canopy.py` (USFS / NLCD Tree
Canopy Cover v2025-6, year 2024), `terrain_winds.py` (WindNinja 4.0.0), `build_urban_inputs.py --canopy ... --winds ...`.
The receipts of these scripts are in `inputs/`. Fires: `run_fires.py --corrected` on the prepared folder (ELMFIRE 1.1,
commit f4927b7, with `elmfire_stall_check_patch.py`), 240 minutes, same ignitions and winds as before. The arrival
rasters are not in the repository.

| File | Content | Produced by |
|---|---|---|
| `snapshots/G1500_*.csv` | four indicators per square, fire sample and 10-minute snapshot, 0-120 min, reference winds | `extended_egress.py --horizon 120 --resample-missing` |
| `reference120_fires.csv` | the same reduced to one row per square and fire sample | `summarize_fires.py` |
| `ref240_fires.csv`, `extreme240_fires.csv`, `fluct240_fires.csv` | horizons 120, 180, 240 min: reference winds, 45 mph Diablo, reference winds with wind fluctuations | `extended_egress.py --horizon 240`, `summarize_fires.py` |
| `exposure_*.csv` | residents inside the burned footprint | `exposure_extended.py` |
| `spill120_*.csv`, `spill240_*.csv` | every reference fire on every square it reaches | `regional_egress.py`, `summarize_regional.py` |
| `regional120_*.csv`, `regional_fires_log.csv` | 2,048 ignitions per city anywhere in the two cities, three winds | `run_fires.py`, `regional_egress.py` |
| `mitigation_*_fires.csv` | intervention experiment on the held-out ignitions of 22 squares | `run_treated_fires.py` (fuel clearing on `treat/` landscapes written by `build_urban_inputs.py --treatment`), `extended_egress.py --protect` |
| `tunnel_overlap.csv` | fires from the 1991 Tunnel Fire ignition cells against the mapped perimeter | `tunnel_overlap.py` |
| `tunnel_benchmark.csv` | the same ignition cells with every set of inputs (as first run, building inputs corrected, all footprints, canopy thresholds 10 / 25 / 50%, canopy of 1990, terrain wind, gusty wind) against the 1991 record | `tunnel_benchmark.py` |
| `tubbs_validation.csv` | ELMFIRE's 2017 Tubbs Fire validation case run with our build: as shipped, with the 12-column building table, with the 10% footprint rule, with the canopy rule; and the scores stored with ELMFIRE | `tubbs_input_test.py`, `tubbs_validation_metrics.py` |
| `ref240_fires_log.csv`, `fluct240_fires_log.csv` | cells burned and run time per fire | ELMFIRE run logs |
| `uniformwind_reference120_fires.csv`, `uniformwind_ref240_fires_log.csv` | reference fires with steps 1 and 2 but a uniform wind (the step before the terrain wind) | as above |
| `clearance120.csv` | vehicles that can leave each square by each 10-minute step, with capacity | `clearance.py` |
| `safe_destination_squares.csv`, `safe120_*.csv` | egress to a node at least 750 / 1,500 / 3,000 m from the fire on the whole network | `safe_destination_egress.py`, `summarize_regional.py`, `summarize_own.py` |
| `closure30_fires.csv`, `closure90_fires.csv`, `closure120_fires.csv` | reference fires with other closure distances | `build_contact_index.py`, `extended_egress.py --contacts` |
