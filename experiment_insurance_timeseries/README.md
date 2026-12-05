# ZIP-level residential insurance trends

## Final figure

The final Berkeley-area figure and its caption are in `output/zip_map_relief_bold/`. It covers ZIP codes 94703, 94704, 94705, 94707, 94708 and 94709. To regenerate it from the repository root, run the following with Matplotlib 3.8 or newer, Shapely 2, Pillow, NumPy, pyproj and SciPy installed.

```powershell
python experiment_insurance_timeseries/src/plot_zip_insurance_paper.py --relief-bold
```

The source tables, map boundaries and 30 m USGS elevation grid used by the scripts are included under `inputs/`. The elevation grid and its original source record are in `inputs/terrain/`. Earlier plotting commands below document the analysis and can regenerate the exploratory figures.

## Exploratory analysis

Six figures cover ZIP codes 94709, 94707, 94708, 94720, 94705 and 94703. Each metric uses the same axes across all ZIPs. Market rates are proportions on a 0–1 scale. Premiums and losses are in nominal dollars, with the same dollar limits across ZIPs. Blank years are missing or have an undefined denominator.

## Data and definitions

| Metric | Calculation | Observed period |
|---|---|---|
| Voluntary-market new policy rate | New policies divided by new plus renewed policies | 2015–2023 |
| Voluntary-market non-renewal rate | Non-renewed policies divided by renewed plus non-renewed policies. The numerator includes reporting from both the policyholder and insurer sides when present. | 2015–2023 |
| Homeowners premium per $1,000 of Coverage A | Earned premium divided by the exposure-weighted total of dwelling coverage, multiplied by 1,000 | 2018–2023 |
| Reported fire and smoke loss | Incurred fire and smoke losses divided by earned homeowners exposure. The numerator sums catastrophe and non-catastrophe losses for Coverage A and C. The CSV also includes total incurred dollars. | 2018–2023 |
| FAIR Plan annual residential policy growth | Change in in-force policy count divided by the larger of this year's and last year's counts. This signed measure is in −1 to 1, without clipping. The CSV also provides conventional year-over-year growth (change divided by last year's count) when the prior count is positive. | Sept. 30 snapshots in 2020–2026, giving annual comparisons for 2021–2026 |

### Voluntary market

The [CDI annual policy-count page](https://www.insurance.ca.gov/01-consumers/200-wrr/DataAnalysisOnWildfiresAndInsurance.cfm) lists ZIP workbooks for 2015–2021 and 2020–2023. The earlier workbook was read from the [public mirror at a pinned commit](https://github.com/Abhay-Chaudhary/Climate-Insurance-Redlining/blob/2b37593b3c62b9dc2a1b5417561cf1b5c837868a/raw_data/Residential-Property-Voluntary-Market-New-Renew-NonRenew-by-ZIP-2015-2021.xlsx). The later release was transcribed from the six ZIP pages of the [CA Home Insurance Tracker](https://cainsurancetracker.com/), which identify CDI as their source.

The 2020 and 2021 counts differ between releases. The plot uses the earlier release through 2019 and the newer release from 2020. The dashed marker identifies that break. CDI reports that some non-renewals and cancellations were removed from the counts starting in 2020. Our non-renewal rate uses the renewal-outcome denominator stated above. The CDI fact sheet's ratio uses new plus renewed policies as its denominator.

### SB 824

The [CDI wildfire risk reporting page](https://www.insurance.ca.gov/01-consumers/200-wrr/WildfireRiskInfoRpt.cfm) links the workbook. The retained 36 ZIP-year rows were extracted from the `All Companies` and `HO` pivot-cache slice of the [public workbook mirror at a pinned commit](https://github.com/Abhay-Chaudhary/Climate-Insurance-Redlining/blob/2b37593b3c62b9dc2a1b5417561cf1b5c837868a/raw_data/Residential-Property-Coverage-Amounts-Wildfire-Risk-and-Losses.xlsx). Both XML entries matched the CRC and size recorded in that workbook's ZIP directory. Loss fields blank in a reported row contribute zero to the sum, following the original project calculation.

Replicating the original pooled calculations with the mirror produces some different values. For example, 94705 gives $2.68 per $1,000 of Coverage A and $253.73 in fire and smoke loss per policy-year, versus $2.71 and $275.32 in the original project table. The cause of the differences between the two copies was not verified. The new figures use the same workbook version across all ZIPs and years. The original values are retained in `inputs/sb824_pooled_reference.csv` for comparison.

### FAIR Plan

The [2024 official report](https://www.cfpnet.com/wp-content/uploads/2024/11/CFP5yearPIFGrowthbyzipcodethrough09302024%28Residential%20line%2920241112v001.pdf) supplies the 2020–2021 counts and the [2026 official report](https://www.cfpnet.com/wp-content/uploads/2026/10/CFP-5-yr-PIF-Zip-FY26-DWE-261020.pdf#page=23) supplies 2022–2026. Counts agree across both reports in 2022–2024. The source CSV also preserves the June 2026 snapshot used as context in the previous analysis. Only September snapshots enter annual growth. For 94720, both counts are zero for some years, so the bounded measure is undefined in those years. This ZIP has very small counts in both markets.

## Reproduce

Run this command from the project root with Python and Pillow installed.

```powershell
python experiment_insurance_timeseries/src/plot_insurance_timeseries.py
```

Inputs are in `inputs/`. The script writes the six PNGs and `insurance_timeseries.csv` to `output/`. Use `--sb824 path/to/workbook.xlsx` to recompute from a local SB 824 workbook, and `--output path/to/folder` to generate a separate set of outputs.

Run `python experiment_insurance_timeseries/src/plot_zip_insurance_paper.py --summits` to render the paper figure with summit locations in `output/zip_map_summits/`. Triangles mark [Wildcat Peak](https://peakbagger.com/peak.aspx?pid=30976), [Grizzly Peak](https://en.wikipedia.org/wiki/Grizzly_Peak_%28Berkeley_Hills%29), and [Vollmer Peak](https://www.anyplaceamerica.com/directory/ca/contra-costa-county-06013/summits/vollmer-peak-255204/). They identify terrain landmarks. The insurance series uses the same data as the base paper figure.

Run `python experiment_insurance_timeseries/src/plot_zip_insurance_paper.py --hills` for the hill-area symbol version in `output/zip_map_hills/`. This option also uses NumPy, pyproj and the [USGS 3DEP](https://www.usgs.gov/tools/national-map-viewer) grid at `inputs/terrain/berkeley_oakland_dem_slope_30m.npz`. Symbols are sampled 1.65 km apart on land. A site qualifies when its 510 m square has at least 90% valid cells, median elevation of at least 120 m, a 90th-to-10th percentile elevation difference of at least 60 m, and slopes of at least 12° in at least 30% of valid cells. These thresholds are for map annotation.

Run `python experiment_insurance_timeseries/src/plot_zip_insurance_paper.py --hatch-hills` for the white diagonal hatch version in `output/zip_map_hatched/`. It uses the same terrain grid and also requires SciPy. Land at or above 220 m qualifies regardless of slope. Below 220 m, the moving 510 m square must have complete terrain data and meet the elevation, relief and slope criteria above. Connected patches smaller than 5 ha are omitted at figure scale.

Use `--hatch-legend` for finer white hatching and a terrain legend at the lower right of the local map. This version is written to `output/zip_map_hatched_legend/`.

Use `--hatch-dense` for closer hatch spacing at the original line width and the same terrain legend. This version is written to `output/zip_map_hatched_dense/`.

Use `--relief` for a land-only shaded relief layer on the local map, using the same 30 m USGS 3DEP elevation model and northwest illumination. This version is written to `output/zip_map_relief/`.

Use `--relief-strong` for higher contrast in the same shaded relief layer. This version is written to `output/zip_map_relief_strong/`.

Use `--relief-bold` for deeper shadows and brighter highlights in `output/zip_map_relief_bold/`.

The Berkeley detail uses [2020 Census ZCTA boundaries from TIGER/Line 2023](https://github.com/rossby-info/_rossby_usa_zcta_geojson), extracted from the Alameda and Contra Costa files (source blobs `df27f0266d713ec57651ea5d5ae498cf98ac4d76` and `9520d41c2cfc6d2557dc55c059ac95eb307dc279`). ZIP boundaries retain the source vertices, with bay polygons from TIGER/Line 2024 Area Water masked for display. Each ZIP has one chart with the two signed year-over-year policy count changes on the left axis and premium percentage growth on the right axis. The axes align at zero, and both scales are held fixed across ZIPs.

Run `python experiment_insurance_timeseries/src/plot_zip_insurance_paper.py` with Matplotlib, Shapely and Pillow installed to reproduce the full-width paper figure in `output/zip_map_paper/`. It covers the original five ZIPs plus 94704 and uses the paper's DejaVu Sans typography and blue-orange palette. The figure begins in 2021, with 2020 retained only as the calculation baseline. The East Bay overview uses [county boundaries mirrored by Plotly](https://github.com/plotly/datasets/blob/master/geojson-counties-fips.json). The 94704 market counts are transcribed from the [CDI table reproduced by CA Home Insurance Tracker](https://cainsurancetracker.com/zip/94704), the FAIR Plan counts come from the official 2024 and 2026 reports, and the premium records were extracted from the same SB 824 pivot-cache slice as the other ZIPs.

Run `python experiment_insurance_timeseries/src/plot_zip_insurance_map.py` to render the five ZIPs 94703, 94705, 94707, 94708 and 94709 around a central map. The boundary input is the [project's ZCTA geometry](https://github.com/daBbbb-b/FireResilence/blob/4b3c9c0/paper_draft/inputs/insurance/zip_zones.geojson). Voluntary-policy decline is (prior new-plus-renewed minus current new-plus-renewed) divided by the prior total. Average-premium growth is current SB 824 earned premium per earned policy-year divided by the prior year's average minus one. These two series use the left percent axis. FAIR Plan change is the difference in September 30 in-force counts on the right axis. Negative and zero observations stay on the chart. Dollar levels for average annual premium appear below. The common scales apply across all ZIPs. The figure and calculated CSV go to `output/zip_map/`.

Run `python experiment_insurance_timeseries/src/plot_insurance_timeseries.py --policy-growth` for the average-premium figures with voluntary-market policy growth on the upper right axis. The growth rate is the year-over-year change in new plus renewed policies divided by the prior year's total. Comparable observations span 2021–2023. The left axis shows the two policy count changes, and the lower panel shows average annual premium in dollars. The figures and derived CSV go to `output/policy_growth/`.

Run `python experiment_insurance_timeseries/src/plot_insurance_timeseries.py --average-premium` to add a dollar-valued average annual homeowners premium panel below each annual-changes chart. The equivalent of an annual premium per policy is total SB 824 earned premium divided by earned policy-years, using the same `All Companies` and `HO` slice as the premium-per-$1,000 series. This is the average for the reported homeowners policies, whose product coverage is narrower than that of the voluntary-market policy-count series. The shared dollar axis covers observations for 2020–2023. Results are in `output/average_premium/`.

Run `python experiment_insurance_timeseries/src/plot_insurance_timeseries.py --annual-changes` to overlay three series in one chart per ZIP in `output/annual_changes/`. The left axis shows year-over-year changes in new plus renewed voluntary-market policies and in September 30 FAIR Plan policies in force, both in policy counts. The right axis shows the year-over-year percent change in premium per $1,000 of Coverage A. Axis limits are fixed across all six charts. The displayed period starts in 2020. Voluntary-market changes are available for 2021–2023 because the 2020 change crosses the CDI reporting break. Premium growth uses the 2019 premium as the baseline for 2020 and ends in 2023. The FAIR Plan series uses 2020 as its baseline and continues through 2026.

To render policy counts, run `python experiment_insurance_timeseries/src/plot_insurance_timeseries.py --counts`. The six figures go to `output/counts/`. Panels 01 and 02 show the counts of new and non-renewed voluntary-market policies per calendar year. Panel 05 shows the number of active FAIR Plan residential policies on September 30 of each year. The three count columns are already included in `output/insurance_timeseries.csv`.

To compare market volumes, run `python experiment_insurance_timeseries/src/plot_insurance_timeseries.py --market-totals`. The six figures and their CSV go to `output/market_totals/`. Panel 01 follows the [CDI annual count of new and renewed policies](https://www.insurance.ca.gov/01-consumers/200-wrr/upload/CDI-Fact-Sheet-Summary-on-Residential-Insurance-Policies-and-the-FAIR-Plan-v-011325-2.pdf#page=2) and sums the two calendar-year counts. Panel 05 is a September 30 snapshot of active FAIR Plan residential policies. Both panels share a policy-count scale for all ZIP codes. Their time bases and product coverage differ, so these series should not be added to calculate a market share. The two series overlap in 2020–2023.
