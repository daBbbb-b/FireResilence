# Follow-up review of `tianche/paper-draft` HEAD a586dd3

This review covers the **newest target-branch commit** (not just the older
baseline 5165db3). Reviewed source modules:
`extensions/ignition_density.py`, `diablo_events.py`, `event_winds.py`,
`annual_burn.py`, updated `run_fires.py` and committed
`urban_results/realism/**` output tables.

## Confirmed scope change

The target branch now includes a new separate scenario pipeline with 1973–2025
KOAK weather records, hour-indexed Diablo event wind inputs, incident-location
spatial weighting, and annual burned-cell estimates. This is **in addition**
to the existing fixed 12/25/45-mph comparison figures. Earlier validation
comments that all current scenarios use *only fixed* wind are outdated.

## Findings requiring explicit scientific review

1. **Real time-series input does not mean the outputs are historically
   validated.** `event_winds.py` constructs hourly raster bands using
   spatialized KOAK observations, but the repository still lacks the
   corresponding original `arrival_min` raw event archives and output
   checksums. The existing CSVs do not establish hour-by-hour fire-front
   agreement with the 1991 incident. **Status: pending raw audit.**
2. **Recorded ignition sample is thin for event-specific validation.** The
   committed `realism/ignitions/summary.json` records 153 ignition points in
   the candidate-domain vicinity, and *zero* detected in classified Diablo
   hours; four were on a Diablo day. The source uses a pooled location KDE,
   not a separately validated Diablo-ignition spatial distribution. If
   benchmarking fire initiation under Diablo winds, this limitation must be
   disclosed. This does not by itself prove the KDE incorrect.
3. **Unequal-draw sampling needs a distribution check.** In
   `ignition_density.py`, the event starting cells are sampled with
   `rng.choice(..., replace=False, p=pr)`; `annual_burn.py` later assigns
   each event/city archive an equal weight (within its city/event). Weighted
   sampling *without replacement* can change the expected marginal sampling
   distribution compared with drawing IID from `pr`, especially when the
   sample fraction is large. The Berkeley candidates number 7,856 and the
   event sample is 1,024, i.e. ~13% of the candidate population. Check the
   empirical inclusion frequencies against intended density or use an
   explicitly documented inclusion-weighted estimator. **Status: open
   methodology check; not yet demonstrated to change published results.**
4. **Onshore rate is calibrated against the historical outcome it might be
   compared with.** `annual_burn.py` sets the onshore annual event rate to
   the lower of a large-fire frequency estimate and a rate that matches
   historical structure loss. The committed `annual_burn.json` reports
   `onshore_fires_from_large_fires = 0.08284838` per year and
   `onshore_fires_from_homes = 0.00035440` per year (about 234-fold lower).
   Consequently, agreement of the fitted onshore building-loss total with
   historical homes cannot serve as independent validation. A holdout or
   sensitivity report is required.
5. **Annual probability interpretation is approximate.** `annual_burn.py`
   computes `r_d * p_diablo + r_n * p_onshore` (expected annual burn events at
   a cell, and a first-order approximation to its chance of at least one
   burn in a year under rare independent-event assumptions). The code labels
   the result `p_annual`. Report it explicitly as a rate-based approximation,
   or use an exact probability model with stated assumptions. The committed
   maximum building-cell value is about 0.0127, so the linear approximation
   may be numerically close, but it remains an assumption.

## Confirmed stored-source facts (not raw reruns)

- The target-branch output includes 8 modeled historical Diablo event
  selections drawn across 57 September–December event records, spanning
  1973–2025 hourly weather inputs.
- `annual_burn.json` reports 103 years in the historical-fire scaling,
  7 recorded large Diablo events and 6 large other-wind events;
  modeled mean Diablo fire building exposure is ~1,190 buildings per
  selected fire and modeled annual building loss ~96 after rate scaling.
- `urban_results/realism/annual/annual_burn.json` does not contain raw
  fire-arrival rasters, and annual estimates cannot be independently
  reproduced from committed CSV/JSON alone.

**Suggested acceptance gate:** annotate methodology, disclose in-sample
calibration, quantify sensitivity to weighted-without-replacement sampling,
then run the raw ELMFIRE event-archive audit. This is a code review with
scientific caveats, not a claim that the new implementation is broken.
