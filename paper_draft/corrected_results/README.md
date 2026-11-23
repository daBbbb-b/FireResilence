# Result tables from fires with corrected building inputs

All fires were rerun on 2026-11-19 after correcting two errors in the building inputs (see
`../extensions/corrected_inputs.py`). The notebook reads this folder when `FIRESET = "corrected"`; the default is
`"urban"` (`../urban_results/`, final fire inputs), which uses this folder as the second of four input stages.
Tables in `../extension_results/` and `../../experiment_v4/output/` come from the initial fire runs.

Fires: `run_fires.py --corrected` (ELMFIRE 1.1, commit f4927b7, with `elmfire_stall_check_patch.py`), 240 minutes,
using the same ignitions and winds as before. Arrival rasters (about 300 MB) are stored outside the repository.

| File | Content | Produced by |
|---|---|---|
| `snapshots/G1500_*.csv`, `snapshots/ignition_draws.csv` | Four indicators per square, fire sample, and 10-minute snapshot (0-120 min, reference winds) | `extended_egress.py --horizon 120 --resample-missing` |
| `reference120_fires.csv` | Per-square, per-fire summary of the 0-120 min reference runs | `summarize_fires.py` |
| `ref240_fires.csv`, `extreme240_fires.csv`, `fluct240_fires.csv` | Horizons 120, 180, and 240 min: reference winds, 45 mph Diablo wind, and reference winds with wind fluctuations (`run_fires.py --corrected --fluctuations`) | `extended_egress.py --horizon 240`, `summarize_fires.py` |
| `exposure_ref240.csv`, `exposure_extreme240.csv` | Residents inside the burned footprint | `exposure_extended.py` |
| `spill120_*.csv`, `spill240_*.csv` | Cross-boundary impact of every reference fire on every square it reaches | `regional_egress.py`, `summarize_regional.py` |
| `regional120_*.csv`, `regional_fires_log.csv` | 2,048 ignitions per city across Berkeley and Oakland under three winds | `build_regional_manifest.py`, `run_fires.py`, `regional_egress.py` |
| `mitigation_*_fires.csv` | Intervention experiment on held-out ignitions across 22 target squares | `run_treated_fires.py` (fuel clearing), `extended_egress.py --protect` |
| `tunnel_overlap.csv` | Fires from the 1991 Tunnel Fire ignition cells scored against the mapped perimeter | `tunnel_overlap.py` |
| `tunnel_input_ablation.csv` | Same ignition cells under initial inputs, 16-column building table, and building size in metres | `tunnel_input_ablation.py` |
| `tunnel_wind_sweep.csv` | Same ignition cells under north-east winds of 8 to 55 mph, steady and gusty, 480 min | `tunnel_wind_sweep.py` |
| `ref240_fires_log.csv`, `fluct240_fires_log.csv` | Cells burned and runtime per fire | ELMFIRE run logs |
| `clearance120.csv` | Capacity-limited vehicles exiting each square by each 10-minute step | `clearance.py` |
| `safe_destination_squares.csv`, `safe120_*.csv` | Egress to a node at least 750 / 1,500 / 3,000 m from fire on the full network | `safe_destination_egress.py`, `summarize_regional.py`, `summarize_own.py` |
| `closure30_fires.csv`, `closure90_fires.csv`, `closure120_fires.csv` | Reference fires evaluated at alternate closure distances | `build_contact_index.py`, `extended_egress.py --contacts` |

`tunnel_input_ablation.py` and `tunnel_wind_sweep.py` are standalone drivers configured with paths from the simulation
host.
