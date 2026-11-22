# Historical first-hour fire behavior: independent evidence check

**Date:** 2026-11-20. **Model source:** committed
`paper_draft/urban_results/tunnel_benchmark.csv`, `inputs=terrain_wind`,
six nearby `TUNNEL_r*` ignition cells per wind profile. These are archived
simulator results, **not a fresh simulation or a calibrated forecast**.

**Historical primary source:** National Fire Protection Association,
*The Oakland/Berkeley Hills Fire: Investigation Report* (report p. 11–12),
[California Office of Emergency Services PDF](https://www.caloes.ca.gov/wp-content/uploads/Fire-Rescue/Documents/NFPA-Oakland-Berkeley-Hills-Fire-Report.pdf).
The report describes the fire passing into multiple directions, embers
igniting separated fire fronts, ~790 **structures consumed in the first hour**,
and an estimated spread of roughly 1.67 m/s for the event. Its map contrasts
fire spread at 11:30 a.m. and 1:00 p.m. The historical first hour is the
rapid Sunday spread, not the start of the small Saturday fire.

## Archived simulation, medians across six nearby ignitions

| Wind profile | 60-min modeled buildings in burned cells | 480-min modeled buildings | 480-min modeled burned area | 480-min final-perimeter recall |
| --- | ---: | ---: | ---: | ---: |
| Terrain-dependent 25 mph Diablo | 115 | 3,142 | 5.01 km² | 0.525 |
| Terrain-dependent 45 mph Diablo | 322 | 19,928 | 14.77 km² | 0.673 |
| 25 mph + wind fluctuations | 128 | 3,847 | 6.02 km² | 0.579 |
| 45 mph + wind fluctuations | 366 | 22,014 | 16.14 km² | 0.712 |

**Interpretation:** Model counts are **current Overture building locations in
burned raster cells**, not observed structures actually destroyed in 1991.
The historical count of 790 structures consumed is therefore a contextual
pace benchmark, not a directly equivalent error statistic. The recorded
comparison does support the qualitative concern: boosting a constant wind
scenario improves early spread but can greatly overshoot the end-state fire
extent and building exposure. Replacing a 25-mph run by a 45-mph run is not
sufficient validation or a recommended artificial scale factor.

**First-hour caution:** The NFPA's quoted 1.67 m/s is a reported propagation
rate. The script's `reach_m` is **maximum distance to a burned cell** (including
spotting), so dividing `reach_m` by time and equating it to head-fire rate
would misinterpret both metrics.

## Calibration tasks that remain

1. Compare 0–60 min modeled perimeter evolution to georeferenced historical
   11:30 a.m. and 1:00 p.m. maps if their accuracy permits. Do not treat
   the final CAL FIRE FRAP perimeter as a time-resolved observation.
2. Replace constant whole-episode wind assumptions with defensible
   time-dependent meteorology; independently test spotting / ember transport
   and building/fuel/vegetation interactions against historical evidence.
3. Preserve every fire's original `arrival_min` raster; run
   `audit_raw_arrivals.py` on actual NPZs for a single common time-space grid.
4. Report **both** early-time propagation and final-area overlap for each
   candidate parameterization. Avoid selecting parameters solely to
   match one of them.
5. Report unresolved historical fuel and building-inventory differences;
   the modern 2024/2026 landscape is not an exact reconstruction of 1991.

**Status:** `HISTORICAL_PACE_NOT_CALIBRATED`, `RAW_CONTINUITY_NOT_VERIFIED`.
This report does not assert a newly observed fire rate or an empirical
prediction accuracy. Scientific provenance claims require the original
raw rasters, weather files, and run records.
