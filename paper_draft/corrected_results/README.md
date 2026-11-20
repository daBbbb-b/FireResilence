# Result tables from the fires with corrected building inputs

All fires were rerun on 2026-11-19 after two errors in the building inputs were found (see
`../extensions/corrected_inputs.py`). The notebook reads this folder when `FIRESET = "corrected"`; the default is now
`"urban"` (`../urban_results/`, final fire inputs), which uses this folder as the second of four input steps.
The tables in `../extension_results/` and `../../experiment_v4/output/` come from the fires before the correction.

Fires: `run_fires.py --corrected` (ELMFIRE 1.1, commit f4927b7, with `elmfire_stall_check_patch.py`), 240 minutes,
same ignitions and winds as before. The arrival rasters (about 300 MB) are not in the repository.

| File | Content | Produced by |
|---|---|---|
| `snapshots/G1500_*.csv`, `snapshots/ignition_draws.csv` | four indicators per square, fire sample and 10-minute snapshot, 0-120 min, reference winds | `extended_egress.py --horizon 120 --resample-missing` |
| `reference120_fires.csv` | the same reduced to one row per square and fire sample | `summarize_fires.py` |
| `ref240_fires.csv`, `extreme240_fires.csv`, `fluct240_fires.csv` | horizons 120, 180, 240 min: reference winds, 45 mph Diablo, reference winds with wind fluctuations (`run_fires.py --corrected --fluctuations`) | `extended_egress.py --horizon 240`, `summarize_fires.py` |
| `exposure_ref240.csv`, `exposure_extreme240.csv` | residents inside the burned footprint | `exposure_extended.py` |
| `spill120_*.csv`, `spill240_*.csv` | every reference fire on every square it reaches | `regional_egress.py`, `summarize_regional.py` |
| `regional120_*.csv`, `regional_fires_log.csv` | 2,048 ignitions per city anywhere in the two cities, three winds | `build_regional_manifest.py`, `run_fires.py`, `regional_egress.py` |
| `mitigation_*_fires.csv` | intervention experiment on the held-out ignitions of 22 squares | `run_treated_fires.py` (fuel clearing), `extended_egress.py --protect` |
| `tunnel_overlap.csv` | fires from the 1991 Tunnel Fire ignition cells against the mapped perimeter | `tunnel_overlap.py` |
| `tunnel_input_ablation.csv` | the same ignition cells with the inputs as before, with the 16-column table, and with the building size in metres | `tunnel_input_ablation.py` |
| `tunnel_wind_sweep.csv` | the same cells under north-east winds of 8 to 55 mph, steady and with fluctuations, 480 min | `tunnel_wind_sweep.py` |
| `ref240_fires_log.csv`, `fluct240_fires_log.csv` | cells burned and run time per fire | ELMFIRE run logs |
| `clearance120.csv` | vehicles that can leave each square by each 10-minute step, with capacity | `clearance.py` |
| `safe_destination_squares.csv`, `safe120_*.csv` | egress to a node at least 750 / 1,500 / 3,000 m from the fire on the whole network | `safe_destination_egress.py`, `summarize_regional.py`, `summarize_own.py` |
| `closure30_fires.csv`, `closure90_fires.csv`, `closure120_fires.csv` | reference fires with other closure distances | `build_contact_index.py`, `extended_egress.py --contacts` |

`tunnel_input_ablation.py` and `tunnel_wind_sweep.py` are one-off drivers with the paths of the run directory on
the simulation host written into them.
