# Community Vulnerability under Wildfire Scenarios in Berkeley Hills

> This document supports research discussion and collaboration by recording specific methods, simplifying assumptions, implementation details, and operating instructions. The current study units are **1.5 × 1.5 km regular grid cells**; Census block groups provide population and income attributes. See the [project overview](README.md) for the research approach and next steps, and Section 8 of this document for commands and implementation details.

Reading order:

- Research question and current study scope.
- Data, spatial units, and static attributes.
- Fire scenarios, road failures, and dynamic metrics.
- Current simplifications and their implications for interpretation.
- Future refinements and interim validation objectives.
- Existing outputs and review of research claims.

## 1. Research Question

### 1.1 Research Motivation

This study investigates how different 1.5 km × 1.5 km units are affected by wildfires. It combines socioeconomic attributes with dynamic road network attributes during fires to analyze differences in community vulnerability and uses clustering to explore community types and their protection needs.

The overarching research question remains consistent with the proposal: **How do wildfire hazard exposure and road network structure jointly influence community vulnerability in Berkeley Hills?**

The current Berkeley–Oakland example is used to validate the data and computational workflow. A specific analytical boundary around Berkeley Hills must be established in subsequent work. The current results for the entire study area are not directly equivalent to conclusions about Berkeley Hills.

Two main research directions are explored:

1. **Use dynamic evolution trajectories as unit attributes.** Some units rapidly lose connectivity early in a fire, while others deteriorate gradually. Disconnection timing, degradation rate, and the process of retaining functionality can distinguish units that have similar values at a particular post-disaster time but experience different impacts over time.
2. **Incorporate socioeconomic attributes to understand vulnerability.** Combine dynamic features with population density and income. Subsequently, use building area, height, and residential information to improve spatial population allocation and estimates of affected populations, and analyze exposure and resource conditions across communities.

Subsequent joint analysis and clustering will examine whether community types with distinct exposure, dynamic road degradation, and socioeconomic characteristics exist, helping identify communities with greater protection needs. Community classifications and priority protection lists have not yet been established.

### 1.2 Current Stage of Development

The current version is a minimum viable example implementing the workflow of data integration, regular grids, random ignition, road failures, dynamic metrics, and result storage and visualization. The current focus is ensuring consistent integration of data, spatial relationships, and metric calculations.

**What is currently measured directly is the degree of road functionality retained within grid cells under fire scenarios and estimated population exposure.** The system does not yet simulate resident evacuation, traffic congestion, shelter destinations, or recovery. Therefore, the results cannot be interpreted directly as actual evacuation capability, evacuation success rates, or comprehensive post-disaster resilience.

Socioeconomic attributes are currently stored as static descriptive variables. They do not yet affect ignition probabilities, travel demand, route choice, or road failure rules, and have not been combined with road metrics into a composite vulnerability score. Community classification and K-means have not yet been implemented.

### 1.3 Relationship to Reference Studies

This project draws on the following two papers for approaches to wildfire scenarios, road functionality, and multi-metric assessment:

- *Dynamic thresholds for the resilience assessment of road traffic networks to wildfires*, 2023, DOI: [10.1016/j.ress.2023.109407](https://doi.org/10.1016/j.ress.2023.109407).
- *Improving wildfire resilience of road networks through generative models*, 2025, DOI: [10.1016/j.ress.2025.111429](https://doi.org/10.1016/j.ress.2025.111429).

This study focuses on using road network evolution trajectories during wildfire spread as spatial unit attributes, combined with socioeconomic information for community vulnerability analysis and classification. A literature comparison should specifically examine whether previous studies use dynamic trajectories to characterize communities and jointly consider socioeconomic information. The reference studies already involve dynamic or multi-scenario assessment, so it would be inaccurate to claim broadly that previous work only calculates static metrics. These two directions are proposed research characteristics whose novelty still requires systematic literature comparison. Currently, only Connectivity and a distance-retention version of Efficiency are implemented, rather than a full reproduction of the four metrics in the papers.

## 2. Data and Study Units

### 2.1 Data Sources

| Data | Current inputs | Research purpose |
|---|---|---|
| Census geographic boundaries | City and block group boundaries corresponding to 2024 ACS, and TIGER2024 water areas | Define study coverage, land area, and source units for population attributes |
| ACS 2024 5-year | Population B01003, median household income B19013, and original margins of error | Construct static grid attributes |
| CAL FIRE FHSZ | LRA 2025 and SRA 2024 effective versions | Label static hazard levels and construct illustrative ignition sampling weights |
| OpenStreetMap | Directed driving network | Construct a transportation network of intersections and roads |

ACS 2024 5-year represents the 2020–2024 survey window, not a single census conducted in 2024. ACS, FHSZ, and OSM also differ in their temporal characteristics. They are currently used together as static inputs without strict historical time alignment.

FHSZ is referred to here as **Fire Hazard Severity Zones**. Its categories do not directly represent actual ignition probabilities or the composite risk estimated by this study.

### 2.2 Regular Grids

Use the metric projection `EPSG:26910` to establish a regular grid aligned to the projected coordinate origin (0,0), with a cell side length of 1500 m and a full cell area of 2.25 km². Include cells with a positive-area intersection with land in Berkeley or Oakland. The implementation uses an intersection area threshold greater than 1 m² to prevent small numerical artifacts in water geometries from entering the study.

Boundary cells remain complete squares rather than being clipped into irregular units along city boundaries. Consequently, some cells include land outside the cities, and their static attributes and road networks cover the entire cell. Source data from Alameda and Contra Costa counties are included for this purpose. Subsequent comparisons should account for the proportion of city coverage in these boundary cells.

Cells are identified as `G1500_<column>_<row>` using `grid_id`. In some outputs, `GEOID` is a compatibility field with the same value, not a Census GEOID; source Census identifiers are stored as `source_geoid`.

The term “community” is a concept in the research question. Regular grids currently serve as spatial analytical proxies and **do not represent official community or administrative boundaries**. Census block groups and study grids are distinct spatial divisions.

### 2.3 Area-Weighted Population Density and Income

Let the source block group be $b$ and the study grid be $g$. Let $P_b$ denote source population, $A_b$ source land area, and $a_{gb}$ the intersection area of the block group's land and the grid cell. All areas below are in km²:

$$
\rho_b=\frac{P_b}{A_b},\qquad
w_{gb}=\frac{a_{gb}}{\sum_b a_{gb}},\qquad
\rho_g=\sum_b w_{gb}\rho_b.
$$

Estimated grid population is:

$$
\widehat P_g=\sum_b a_{gb}\rho_b.
$$

Population density is expressed in persons/km². Area weights use land intersection areas; water is excluded from the density denominator. This calculation assumes that the source block group's population is uniformly distributed across its land area. Intersection areas, source populations, and weights are all retained for independent recalculation.

The income attribute is an area-weighted proxy for the source block groups' median household incomes, with the valid income coverage ratio also retained. **A true combined median household income cannot be obtained simply by averaging regional medians by area.** Missing income values are not set to zero, and source ACS margins of error are not directly treated as exact margins of error for grid attributes.

## 3. Current Methodology

### 3.1 Workflow Overview

```mermaid
flowchart LR
    A[ACS and Census boundaries] --> B[1.5 km grids and area-weighted attributes]
    C[OSM driving network] --> D[Strictly internal roads and baseline OD]
    B --> D
    E[FHSZ hazard zones] --> F[10 random ignitions per cell]
    B --> F
    F --> G[Fire expansion over time and road failures]
    D --> G
    G --> H[Connectivity and Efficiency time series]
    B --> I[Affected area and population exposure estimates]
    G --> I
    H --> J[Storage, statistical summaries, and interactive maps]
    I --> J
```

### 3.2 Intersection Network and Baseline OD

Represent the driving network as a directed graph $G_g(0)=(V_g,E_g)$. Evaluation nodes are intersections within a grid cell; edges are complete road segments between intersections. Remove intermediate nodes that only describe road curvature, while retaining one-way directions, parallel roads, actual road geometries, and lengths. Nearby intersections are consolidated with topological constraints; the current OSMnx node buffer radius is 5 m, corresponding approximately to consolidation of intersections within a 10 m range.

**The current study considers only paths strictly within each grid cell.** The entire road geometry must lie within the square, and vehicles cannot detour through external roads. Roads whose endpoints are inside but whose intermediate sections leave the cell are also excluded. No new intersections are created on grid boundaries. Existing internal intersections are retained even if isolated as a result. Auxiliary nodes such as road endpoints may support connectivity but are not used as evaluation OD points.

Intersections within the grid serve as both origins and destinations. A→B and B→A are evaluated separately, excluding self-to-self OD pairs. Define the candidate directed OD set as:

$$
\mathcal P_g=\{(p,q):p,q\text{ are intersections within grid }g,\ p\ne q\}.
$$

Let $d_g^0(p,q)$ be the shortest road distance strictly within the cell under normal conditions. The fixed evaluation set retains only baseline-reachable OD pairs:

$$
M_g=\{(p,q)\in\mathcal P_g:d_g^0(p,q)<\infty\}.
$$

All scenarios and time points for a given cell share $M_g$. Origins and destinations affected or disconnected after the fire are not removed from the evaluation set, preventing functionality losses from being concealed by a shrinking denominator. The total number of candidate OD pairs and the number of baseline-unreachable pairs are also retained to document initial connectivity.

Shortest paths are calculated using SciPy directed Dijkstra. When constructing sparse matrices, parallel edges use the minimum available length to avoid summing duplicate edge lengths; road failures are still evaluated separately for each edge. OD intersections on shared boundaries are assigned using half-open coordinate intervals.

### 3.3 Ten Independent Ignition Scenarios

Create a 50 × 50 m candidate grid over land within each study cell and use its centers as candidate ignition locations. Assign relative weights according to the FHSZ category at each center:

| Candidate point category | Sampling weight |
|---|---:|
| High, Very High | 2 |
| Moderate | 1 |
| NonWildland | 0.1 |
| Outside FHSZ coverage | 0.1, separately marked as uncovered |

For candidate point $i$, the ignition sampling probability is $p_i=w_i/\sum_jw_j$. Each study cell is sampled independently ten times with replacement, allowing different scenarios to select the same candidate cell. Each scenario has only one ignition point and begins with the complete baseline road network.

Random seeds are derived from the master seed, grid ID, and scenario number for reproducibility. **The only current source of Monte Carlo randomness is ignition location**; weather, spread rate, and traffic behavior do not vary randomly. Each grid experiences its own fire rather than being affected simultaneously by a single regional fire.

### 3.4 Fire Spread and Road Failures

The current fire model uses simple circular expansion and does not yet incorporate an existing fire simulator. After ignition, fire spreads uniformly in all directions at 10 m/minute. The cumulative fire footprint can extend beyond the study grid boundary:

$$
F_{g,s}(t)=\operatorname{Buffer}(x_{g,s},10t),\quad t>0,
$$

where $x_{g,s}$ is the ignition point for scenario $s$, and the buffer radius is in meters. The time $t=0$ is defined separately as a no-fire baseline, followed immediately by ignition.

| Observation time (minutes) | State or cumulative spread radius |
|---:|---|
| 0 | No-fire baseline |
| 30 | 300 m |
| 60 | 600 m |
| 90 | 900 m |
| 120 | 1200 m |

When a fire footprint covers a node, that node and its associated roads fail. If the fire footprint intersects any part of a road geometry, the entire edge becomes disconnected. Thus, a road fails even when both endpoints remain unaffected but the fire crosses its middle section. Shortest paths are recalculated over the remaining roads at each time point.

This is a **road network snapshot assessment** as the fire evolves, not an evacuation simulation coupling vehicle movement along routes with wildfire propagation. Roads currently have only two states, available or failed, and do not recover after failure.

### 3.5 Two Road Network Metrics

Let $d_{g,s}^t(p,q)$ denote the post-fire shortest road distance for scenario $s$ at time $t$. Disconnected pairs have infinite distance.

**Connectivity: the proportion of baseline-reachable OD pairs that remain reachable.**

$$
C_{g,s}(t)=\frac{1}{|M_g|}
\sum_{(p,q)\in M_g}\mathbf 1[d_{g,s}^t(p,q)<\infty].
$$

It measures how many initially traversable internal OD connections are retained.

**Efficiency: the mean retention ratio of baseline shortest road distance relative to post-fire shortest road distance.**

$$
E_{g,s}(t)=\frac{1}{|M_g|}
\sum_{(p,q)\in M_g}\frac{d_g^0(p,q)}{d_{g,s}^t(p,q)}.
$$

Disconnected OD pairs contribute zero; pairs that remain reachable but require detours contribute between zero and one. All OD pairs are equally weighted, without population or traffic-flow weighting. The metric uses road distance rather than travel time and is not the demand-weighted efficiency in the reference papers.

Both metrics range from 0 to 1 for valid cells, with higher values indicating greater functionality retention; both equal 1 at the no-fire baseline. Baseline-unreachable OD pairs are excluded from the denominator, so these metrics measure **relative degradation** and cannot independently indicate whether the initial network is good. When no valid baseline OD pairs exist, metrics are recorded as missing rather than zero.

### 3.6 Affected Area and Population Exposure

Let $L_g$ denote land within the grid cell. The affected area is:

$$
B_{g,s}(t)=\operatorname{Area}(F_{g,s}(t)\cap L_g).
$$

After converting area to km², estimated population exposure is:

$$
\widehat N_{g,s}(t)=\min\{\widehat P_g,\rho_g B_{g,s}(t)\}.
$$

The affected area proportion and estimated exposed population proportion are also retained. This step assumes population is uniformly distributed across the cell's land area and does not subtract people who have already evacuated. The result should be called an area-level population exposure estimate, not the actual number of injuries, fatalities, or people still trapped.

The affected area is also not a measure of building losses, number of homes, or affected households. Building- and household-level impacts require additional data and damage models.

### 3.7 Summarization and Visualization

Store raw results for every grid cell, scenario, and time point, and calculate means, sample standard deviations, and minima/maxima across the ten scenarios. The minimum–maximum range in plots is not a confidence interval, and ten samples do not imply convergence.

The left panel of the interactive map displays grid metrics, static FHSZ, and muted Census boundaries. The right panel shows only the selected cell's simulated fire footprint, internal roads, and nodes. Static hazard zones and blue simulated fire footprints are displayed separately. Grid cells being compared come from independent ignition scenarios and should not be interpreted as a citywide impact map for a single fire.

## 4. Current Simplifications and Their Implications

| Current simplification | Implications for interpreting results |
|---|---|
| Regular grids represent communities; boundary cells include areas outside city limits | Results depend on scale and grid placement and cannot be directly equated with official community-level conclusions |
| Population is allocated by block group land area and then distributed uniformly within study cells | May misestimate exposure in residential areas, campuses, parks, and other land uses |
| Income is an area-weighted proxy of source medians | Cannot represent the true combined median household income; missing coverage may also affect comparisons |
| FHSZ uses manually assigned weights of 2/1/0.1 | Illustrative conditional sampling, not calibrated ignition probabilities; High and Very High are not yet distinguished |
| Circular, constant-rate spread without wind, slope, fuels, water barriers, or suppression | Fire footprint shape and arrival times cannot serve as actual fire predictions |
| Only ten ignitions per cell, with randomness limited to location | Means, extrema, and rankings may be unstable and do not support adequate probabilistic risk inference |
| Paths restricted strictly to cell interiors | Creates boundary effects and cannot represent cross-area detours or evacuation to shelters |
| All baseline-reachable OD pairs equally weighted; unreachable pairs excluded | Assumes equal travel demand; a normalized baseline of 1 alone cannot indicate initial network quality |
| Any intersection of a road and fire footprint causes complete failure | Does not represent smoke, heat exposure, road width, partial lane losses, or traffic restrictions |
| Static distance-based shortest paths without capacity, congestion, or vehicle movement | Distance retention cannot be converted into evacuation time, completion rate, or traffic casualties |
| Only 0–120 minutes of damage simulated, without recovery | Assesses functionality degradation during disturbance, not full recovery resilience |
| Socioeconomic variables not yet included in assessment or classification | Cannot claim to have identified adverse impacts on low-income communities or environmental inequity |

These simplifications are intended to establish a verifiable baseline model. They also define the scope of current conclusions. Future refinements should validate each assumption rather than simply add input variables.

## 5. Future Refinement Directions

### Objective 1: Integrate a Real Fire Simulator and Multi-Source Data

Prioritize exploring the professor-recommended [wildland–urban fire spread model](https://engineering.berkeley.edu/news/2024/09/new-model-sheds-light-on-how-wildfires-spread-through-communities/). The Berkeley Engineering report describes coupling urban propagation mechanisms with ELMFIRE, which could be a candidate approach for this project. First confirm the availability of relevant code, urban spread modules, and input data, then complete a small-area simulation.

Collect multi-source data on terrain, vegetation/fuels, weather, building distribution, and relevant building attributes according to simulator requirements. Integrate evolving fire footprints or fire arrival times into road failure calculations. Concurrently examine the coverage and representation of hazard data in urban areas, and subsequently test simulation results against available observations or historical fires.

### Objective 2: Explore Additional Road Network Metrics and Data

Building on current Connectivity and simplified Efficiency metrics, explore other metrics and data that may explain wildfire impacts. Compare whether new information improves the interpretation of differences among study units, rather than merely adding redundant metrics.

Socioeconomic and exposure data may also be expanded gradually. For example, use building area and height to construct building volume information, calibrate population allocation using residential use and population or occupancy data, and estimate the affected population in buildings covered by fire footprints. Building area multiplied by height is only a volume proxy and cannot directly represent population. Record coverage and uncertainty for added data.

### Objective 3: Refine Dynamic Attributes of the Fire Process

Metric design focuses on how study units lose road functionality as a fire advances. Key topics include time of first substantial disconnection, connectivity degradation rate, duration of retained functionality, degradation curve shape, and relationships between fire arrival at roads and loss of connections. For evacuation-related attributes, fire arrival times, travel times, and their constraints must also be explicitly defined.

Combine these dynamic features with socioeconomic attributes for association analysis, community type exploration, and clustering. Examine feature scaling, redundancy, clustering stability, and category interpretation. Additional ignition scenarios and changes in grids and parameters can help determine whether community differences are stable. The above feature design, clustering, and protection priority assessment have not yet been completed.

## 6. Current Outputs and Collaboration Entry Points

The current workflow has processed **121 complete study cells**. Each cell contains ten fires and five observation times, for a total of **6,050 dynamic records**. Of these, 110 cells have valid road metrics; the other 11 are explicitly recorded as missing due to insufficient internal intersections. This does not mean these areas experience no wildfire impacts.

Eleven algorithm tests and 25 full-dataset acceptance checks have passed, and population area weighting and shortest paths have been independently reviewed. These results demonstrate consistency between implementation and definitions, **not empirical validation against real fires or evacuation behavior**.

| Output | Contents |
|---|---|
| `data/processed/grid1500/units/` | Complete grids, static attributes, source Census units, and area weights |
| `data/processed/grid1500/baseline_od/` | Internal origins and destinations, baseline distances, and fixed reachable OD masks |
| `output/grid1500/simulations/` | Metrics, ignition points, fire footprints, and failed roads by cell and scenario |
| `output/grid1500/summaries/monte_carlo_summary.csv` | Time-grouped statistics across ten scenarios |
| `output/grid1500/maps/explorer.html` | Offline interactive map |
| `notebooks/grid1500_results.ipynb` | Executed results inspection notebook |

The main implementation files are `src/study_grid.py` (spatial units and attributes), `src/network.py` (internal network and baseline OD), and `src/simulate.py` (fires and metrics). Computational parameters are in `configs/default.json`; data sources and operating instructions appear in Section 8.

## 7. Research Claims and Evidence Review

| Claim | Current evidence | Status |
|---|---|---|
| The workflow integrating static attributes, fire scenarios, and dynamic road metrics has been implemented | Raw scenario data, summaries, maps, and implementation checks | Supported |
| The two metrics reflect internal connectivity and distance retention under the current definitions | Fixed OD definitions, independent path recalculation, and full-dataset acceptance checks | Supported within the simplified model |
| Certain socioeconomic areas have higher composite vulnerability | Joint disparity analysis and classification have not yet been performed | Pending research |
| The current model accurately predicts actual evacuation capability or losses | No corresponding demand or behavioral models or real-world validation | Not claimed |
| This study has established an independent methodological contribution compared with existing approaches | Systematic literature comparison, baselines, and robustness experiments are still needed | Pending validation |

<details>
<summary>Collaborative review: five questions to revisit continuously</summary>

1. **Is the research contribution clear?** The focus is on representing study units using road network evolution trajectories during fires and combining them with socioeconomic information. Specific novelty requires literature comparison; classification and protection-needs analysis remain pending.
2. **Is terminology consistent?** Grids are analytical units, and Census block groups are attribute sources. Hazard zones, simulated fire footprints, population exposure, and composite vulnerability are distinct concepts and should not be conflated.
3. **What do the experiments support?** Current evidence supports implementation correctness and reproducibility. Scenario counts, parameter robustness, historical fires, and actual traffic behavior require further validation.
4. **Is the assessment complete?** It currently contains two road functionality retention metrics and area/population exposure estimates, but no actual evacuation times, household losses, composite rankings, or recovery assessment.
5. **Which methodological choices most need testing?** Strict grid boundaries, uniform population, manual ignition weights, circular spread, and normalization by baseline-reachable OD. Subsequent work should examine whether these assumptions dominate spatial differences.

</details>

## 8. Implementation, Operation, and Data Sources

### 8.1 Files and Operation

The current workflow uses 1.5 km grids. Key data and outputs are:

- `data/processed/grid1500/units/`: complete cells, land areas, static attributes, source Census data, and area weights.
- `data/processed/grid1500/networks/<grid_id>/`: strictly internal nodes, edges, and OD definitions.
- `data/processed/grid1500/baseline_od/`: internal baseline distance matrices and fixed reachable OD masks.
- `data/processed/grid1500/grids/`: 50 m candidate ignition points and sampling weights.
- `output/grid1500/simulations/`: fire footprints and raw metrics by cell and scenario.
- `output/grid1500/summaries/`: Monte Carlo summaries, long-format tables, run reports, and acceptance reports.
- `output/grid1500/figures/`, `output/grid1500/maps/explorer.html`: English figures and offline interactive map.
- `notebooks/grid1500_results.ipynb`: results inspection notebook.
- `data/raw/` reuses and supplements public raw data; `temp/` stores caches, logs, and temporary files. All task files reside within the project.

```powershell
.\run.ps1                                # Full workflow, with reuse of completed results
.\run.ps1 -Stage all -Limit 1            # Trial run for one cell
.\run.ps1 -Stage all -UnitId G1500_378_2788
.\run.ps1 -Stage data
.\run.ps1 -Stage network
.\run.ps1 -Stage simulate
.\run.ps1 -Stage visualize
.\run.ps1 -Stage validate
python -B -m unittest src.test_pipeline -v
```

The default environment is society; use `-Python` to specify a different Python interpreter. Dependencies are listed in requirements.txt. Scripts locate files relative to the project root. Open the map directly in a browser and retain the adjacent assets folder. After data preparation, computation, summarization, and viewing can all be performed offline.

### 8.2 Cross-Computer Reproduction and Collaboration

Use Python 3.11 or newer, preferably in a separate environment. From the repository root:

```powershell
python -m pip install -r requirements.txt
python -B -m unittest src.test_pipeline -v
python -B -m src.run all --limit 1
```

After checking one square, run all squares with `python -B -m src.run all`.
The first run downloads public data and requires internet access. Raw data, processed networks, and simulation intermediates are excluded from Git and are recreated under `data/`, `output/`, and `temp/`. Download availability and upstream changes can affect reproduction; the committed configuration and source document the current method, but this repository is not an archived copy of all inputs.

`run.ps1` defaults to the original author's local Python environment. On another computer, use the commands above or explicitly pass your interpreter with `-Python`.

#### Collaboration Workflow

Create a branch for changes and open a pull request for discussion. Keep simulation settings in `configs/default.json` and explain any methodological changes in the research documentation. When results change, regenerate summaries, figures, and the offline map package before committing updated outputs.

Raw source data retain their providers' terms. OSM-derived content is attributed to OpenStreetMap contributors under ODbL; Census and CAL FIRE sources are linked in README.md. No software license is selected yet.

For a private GitHub repository, the owner can invite a collaborator through the repository's access settings using their GitHub username. Sharing a repository link alone does not grant access.

### 8.3 Sharing the Interactive Map

Sharing file: `output/grid1500/share/wildfire_grid1500_map.zip`. After sending the ZIP to a collaborator, they should extract it completely and open `explorer.html` in a desktop browser. Python, API keys, and internet access are not required. Do not send only the HTML; retain the adjacent `assets/` folder. The package also contains bilingual instructions, a static attribute table, and a Monte Carlo summary table.

The overview on the left allows users to toggle thin light-gray Census block group boundaries and FHSZ fire hazard zones and adjust result-fill opacity. The enlarged map on the right does not display these two background layers. No full-region road basemap is loaded; the right panel retains internal roads to display available/affected states. Static FHSZ and blue simulated fire footprints use separate coloring. This does not change the strictly internal OD calculation rules.

After results are updated, regenerate the sharing package:

```powershell
python -B -m src.share_map
```

This command refreshes the map page and offline basemap, then packages the required viewing files without recalculating fires. The package is intended for viewing and discussing results, not for complete reproduction; it does not include all code and raw data.

### 8.4 Official Data Sources

- [Census ACS 2024 tables](https://www2.census.gov/programs-surveys/acs/summary_file/2024/table-based-SF/data/5YRData/)
- [Census TIGERweb ACS 2024](https://tigerweb.geo.census.gov/arcgis/rest/services/TIGERweb/tigerWMS_ACS2024/MapServer)
- [Census TIGER2024 water areas](https://www2.census.gov/geo/tiger/TIGER2024/AREAWATER/)
- [CAL FIRE LRA 2025](https://services1.arcgis.com/jUJYIo9tSA7EHvfZ/arcgis/rest/services/FHSALRA25_v1_All/FeatureServer)
- [CAL FIRE SRA 2024](https://services1.arcgis.com/jUJYIo9tSA7EHvfZ/arcgis/rest/services/FHSZSRA_23_3/FeatureServer)
- [OpenStreetMap](https://www.openstreetmap.org/copyright)

Completion markers combine fingerprints of configurations, computational code, and key inputs to support cache reuse and resuming interrupted runs. All computational data, results, and temporary files are stored within the project directory.

---

# Berkeley Hills 火灾情景下的社区脆弱性研究

> 本文面向研究讨论与协作，记录具体方法、简化假设、实现细节和运行方式。当前研究单元为 **1.5×1.5 km 规则网格**；Census block group 用于提供人口与收入属性。研究思路与下一步目标见 [项目概览](README.md)，运行命令与实现细节见本文第 8 节。

阅读顺序：

- 研究问题与当前研究范围。
- 数据、空间单元与静态属性。
- 火灾情景、道路失效与动态指标。
- 当前简化及其对结果解释的影响。
- 后续细化方向与阶段性验证目标。
- 已有输出与研究主张核对。

## 1. 研究问题

### 1.1 研究动机

本研究探究不同 1.5 km × 1.5 km 单元在火灾中的受灾特性，将社会经济属性与受灾期间的路网动态属性结合，分析社区脆弱性的差异，并通过聚类探索社区类型及其保护需求。

总体研究问题与 proposal 保持一致：**How do wildfire hazard exposure and road network structure jointly influence community vulnerability in Berkeley Hills?** 即野火危险暴露与道路网络结构如何共同影响 Berkeley Hills 的社区脆弱性。

当前 Berkeley–Oakland 示例用于验证数据与计算流程；后续需要围绕 Berkeley Hills 确定具体分析边界。现有全域结果不直接等同于 Berkeley Hills 的研究结论。

重点探索两个方向：

1. **把动态演化轨迹作为单元属性。** 例如，有的单元在火灾初期迅速断连，有的单元连通性逐步下降。将断连时机、退化速度及功能保持过程作为社区特征，可以区分灾后某一时刻数值相近、但受灾过程不同的单元。
2. **结合社会经济属性理解脆弱性。** 将动态特征与人口密度、收入等信息结合；后续利用建筑面积、高度和居住信息改进人口空间分配及受影响人口估计，分析不同社区的暴露与资源条件。

后续通过联合分析和聚类，检验是否存在具有不同暴露、动态道路退化和社会经济特征的社区类型，从而识别更需要保护的社区。目前尚未形成社区分类或优先保护名单。

### 1.2 当前完成到哪一步

当前版本是一个最小可运行示例，已完成“数据整合—规则网格—随机起火—道路失效—动态指标—结果保存与可视化”的流程。当前重点是确认数据、空间对应关系和指标计算能够一致地衔接。

**目前直接衡量的是火灾情景下网格内部的道路功能保持程度和人口暴露估计。** 系统尚未模拟居民撤离、交通拥堵、避难目的地或恢复过程，因此不能把当前结果直接解释为真实疏散能力、撤离成功率或完整的灾后韧性。

社会经济属性目前作为静态描述变量保存，还没有改变起火概率、出行需求、路径选择或道路失效规则，也尚未与道路指标合成为综合脆弱性分数。社区分类与 K-means 尚未实施。

### 1.3 与参考研究的关系

本项目借鉴以下两篇论文关于火灾情景、道路功能和多指标评估的思路：

- *Dynamic thresholds for the resilience assessment of road traffic networks to wildfires*，2023，DOI：[10.1016/j.ress.2023.109407](https://doi.org/10.1016/j.ress.2023.109407)。
- *Improving wildfire resilience of road networks through generative models*，2025，DOI：[10.1016/j.ress.2025.111429](https://doi.org/10.1016/j.ress.2025.111429)。

本研究重点探索将路网随火灾蔓延的演化轨迹作为空间单元属性，并与社会经济属性结合，用于社区脆弱性分析与分类。文献对照应具体检查既有研究是否使用动态轨迹进行社区表征，以及是否联合考虑社会经济信息。参考研究已涉及动态或多情景评估，不能笼统表述为既有研究都只计算静态指标。这两点目前作为拟发展的研究特色，具体新颖性仍需系统文献对照确认。当前仅实现 Connectivity 和距离保持率版本的 Efficiency，并非完整复现论文的四项指标。

## 2. 数据与研究单元

### 2.1 数据来源

| 数据 | 当前使用内容 | 研究用途 |
|---|---|---|
| Census 地理边界 | 与 2024 ACS 对应的城市和 block group 边界，以及 TIGER2024 水域 | 定义研究覆盖范围、陆地及人口属性的来源单元 |
| ACS 2024 5-year | 人口 B01003、家庭收入中位数 B19013，以及原始误差范围 | 构建网格静态属性 |
| CAL FIRE FHSZ | LRA 2025 与 SRA 2024 生效版本 | 标记静态危险等级，并构造演示性的起火抽样权重 |
| OpenStreetMap | driving 有向路网 | 构建交叉口与道路组成的交通网络 |

ACS 2024 5-year 反映 2020–2024 年的调查窗口，不是单独 2024 年的一次人口普查。ACS、FHSZ 和 OSM 的时间属性也不同，当前将其作为一组静态输入组合使用，尚未完成严格的历史时点匹配。

FHSZ 在本文中称为**火灾危险性分区**。其类别不直接等于实际起火概率，也不是本研究已经估计出的综合风险。

### 2.2 规则网格

采用 `EPSG:26910` 米制投影，以投影坐标原点 (0,0) 对齐建立边长 1500 m 的规则网格，每个完整方格面积为 2.25 km²。纳入与 Berkeley 或 Oakland 陆地具有正面积交集的方格，具体实现使用大于 1 m² 的相交面积阈值，避免水域几何中的微小数值碎片进入研究。

边缘方格保留完整正方形，不按市界裁成不规则单元。因此，部分方格包含市界外陆地，其静态属性与路网也覆盖整个方格。为此补充使用 Alameda 和 Contra Costa 两县的来源数据。后续比较时需要留意这些边缘方格的城市覆盖比例。

方格标识为 `G1500_<列>_<行>`，使用 `grid_id` 标识。部分输出的 `GEOID` 为同值兼容字段，不是 Census GEOID；来源 Census 编码为 `source_geoid`。

这里的“社区”是研究问题中的概念，当前以规则网格作为空间分析代理，**不表示这些方格就是正式社区或行政边界**。Census block group 与研究网格是两套不同的空间划分。

### 2.3 面积加权的人口密度与收入

设来源 block group 为 $b$，研究网格为 $g$。令 $P_b$ 为来源人口，$A_b$ 为来源陆地面积，$a_{gb}$ 为该 block group 陆地与网格的相交面积。以下面积统一使用 km²：

$$
\rho_b=\frac{P_b}{A_b},\qquad
w_{gb}=\frac{a_{gb}}{\sum_b a_{gb}},\qquad
\rho_g=\sum_b w_{gb}\rho_b.
$$

网格估计人口为：

$$
\widehat P_g=\sum_b a_{gb}\rho_b.
$$

人口密度单位为人/km²，面积权重使用陆地相交面积，水面不计入密度分母。这一计算假设来源 block group 的人口在其陆地内均匀分布。相交面积、来源人口和权重均保存，支持独立复算。

收入属性为来源 block group 家庭收入中位数的面积加权代理值，并保存有效收入覆盖比例。**不同地区的中位数不能仅通过面积平均得到合并后的真实家庭收入中位数。** 当前不将收入缺失值填为零，也未把来源 ACS 误差范围直接当作网格属性的精确误差范围。

## 3. 当前方法

### 3.1 流程概览

```mermaid
flowchart LR
    A[ACS 与 Census 边界] --> B[1.5 km 网格与面积加权属性]
    C[OSM driving 路网] --> D[严格网格内道路与基线 OD]
    B --> D
    E[FHSZ 危险分区] --> F[每网格 10 次随机起火]
    B --> F
    F --> G[火场逐时扩大与道路失效]
    D --> G
    G --> H[Connectivity 与 Efficiency 时间序列]
    B --> I[受灾面积与暴露人口估计]
    G --> I
    H --> J[保存、统计汇总与交互地图]
    I --> J
```

### 3.2 交叉口路网与基线 OD

将 driving 路网表示为有向图 $G_g(0)=(V_g,E_g)$。评估节点为网格内交叉口，边为交叉口之间的完整道路段。删除仅描述道路弯曲的中间节点，保留单行方向、平行道路、真实道路几何与长度；相近路口进行拓扑约束合并，当前 OSMnx 节点缓冲半径为 5 m，大致对应 10 m 范围的路口合并。

**当前只研究严格网格内的路径。** 道路完整几何必须位于方格内，车辆不能经外部道路绕行；两端在内部但中段出界的道路也排除。不在方格边界制造新的交叉口，原有内部交叉口即使因此孤立，也保留其记录。道路端点等辅助节点可以用于连接，但不作为评估 OD。

网格内交叉口同时作为起点与终点，A→B 和 B→A 分别评估，不计自身到自身的 OD。设候选有向 OD 集合为：

$$
\mathcal P_g=\{(p,q):p,q\text{ 为网格内交叉口},\ p\ne q\}.
$$

令 $d_g^0(p,q)$ 为正常情况下、严格网格内的最短道路距离。固定评价集合只保留基线可达 OD：

$$
M_g=\{(p,q)\in\mathcal P_g:d_g^0(p,q)<\infty\}.
$$

同一网格的所有情景和时刻共用 $M_g$。灾后受灾或断连的起终点不会被移出评价集合，避免通过缩小分母掩盖功能损失。同时保存候选 OD 总数与基线不可达 OD 数，以记录原有连通状况。

最短路径使用 SciPy 有向 Dijkstra。构建稀疏矩阵时，平行边采用最小可用长度，避免重复边长度相加；道路失效仍按各条边分别判定。共享边界上的 OD 交叉口按半开坐标区间分配。

### 3.3 十次独立起火情景

在每个研究网格的陆地内建立 50×50 m 的候选网格，以其中心作为候选起火位置。根据中心位置对应的 FHSZ 类别赋予相对权重：

| 候选点类别 | 抽样权重 |
|---|---:|
| High、Very High | 2 |
| Moderate | 1 |
| NonWildland | 0.1 |
| FHSZ 图层外 | 0.1，但单独标记为未覆盖 |

对候选点 $i$，起火位置的抽样概率为 $p_i=w_i/\sum_jw_j$。每个研究网格独立有放回抽样 10 次，允许不同情景抽到同一格子。每次情景只有一个起火点，并从完整基线路网重新开始。

随机种子由总种子、网格 ID 和情景编号派生，便于复现。**当前蒙特卡洛随机性只有起火位置**，天气、蔓延速度和交通行为没有随机变化。各网格分别经历自己的火灾，并非在同一场区域火灾中同时受灾。

### 3.4 火灾蔓延与道路失效

当前火灾由简单圆形扩散生成，还没有接入现成火灾模拟器。点火后以 10 m/分钟向所有方向等速扩散，累计火场可越过研究网格边界：

$$
F_{g,s}(t)=\operatorname{Buffer}(x_{g,s},10t),\quad t>0,
$$

其中 $x_{g,s}$ 是情景 $s$ 的起火点，缓冲半径以米计。$t=0$ 单独设为无火基线，随后立即点火。

| 观测时刻（分钟） | 状态或累计蔓延半径 |
|---:|---|
| 0 | 无火基线 |
| 30 | 300 m |
| 60 | 600 m |
| 90 | 900 m |
| 120 | 1200 m |

火场覆盖节点时，该节点及相关道路失效；只要火场与道路几何任意位置相交，整条边即断连。因此，道路两端未受灾但中段被火场穿过时，也会失效。各时刻在剩余道路上重新计算最短路径。

这个过程是随火场变化的**路网快照评估**，不是车辆沿路径移动过程中与火灾传播耦合的疏散模拟。道路当前仅有可用/失效两个状态，失效后不恢复。

### 3.5 两项道路指标

令 $d_{g,s}^t(p,q)$ 为情景 $s$、时刻 $t$ 的灾后最短道路距离。断连时记为无穷大。

**Connectivity：基线可达 OD 中仍可达的比例。**

$$
C_{g,s}(t)=\frac{1}{|M_g|}
\sum_{(p,q)\in M_g}\mathbf 1[d_{g,s}^t(p,q)<\infty].
$$

它反映原本可通行的内部 OD 还保留多少连通关系。

**Efficiency：基线最短道路距离相对灾后最短道路距离的平均保持率。**

$$
E_{g,s}(t)=\frac{1}{|M_g|}
\sum_{(p,q)\in M_g}\frac{d_g^0(p,q)}{d_{g,s}^t(p,q)}.
$$

当灾后断连时，该 OD 贡献为 0；仍可达但需要绕行时，贡献介于 0 和 1 之间。所有 OD 等权，不按人口或交通流量加权。这里使用道路距离，不是行驶时间，也不是参考论文中的需求加权效率。

有效网格的两项指标均在 0–1 之间，越高表示功能保持程度越高，无火基线均为 1。基线已经不可达的 OD 不进入分母，因此这两项指标衡量的是**相对退化**，不能单独说明初始路网是否良好。没有有效基线 OD 时，指标记录为缺失，而不是 0。

### 3.6 受灾面积与人口暴露

令 $L_g$ 为方格陆地，受灾面积为：

$$
B_{g,s}(t)=\operatorname{Area}(F_{g,s}(t)\cap L_g).
$$

面积换为 km² 后，人口暴露估计为：

$$
\widehat N_{g,s}(t)=\min\{\widehat P_g,\rho_g B_{g,s}(t)\}.
$$

同时保存受灾面积比例和估计暴露人口比例。这一步把人口视为在网格陆地内均匀分布，也没有扣除已经撤离的人口。其结果应称为区域人口暴露估计，不能解释为实际受伤人数、死亡人数或仍被困人数。

当前受灾面积也不是建筑损失、住宅栋数或受影响家庭数。建筑和家庭层面的影响需要后续数据与损坏模型支持。

### 3.7 汇总与可视化

分别保存每个网格、每次情景、每个时刻的原始结果，并对十次情景计算均值、样本标准差和最小/最大值。曲线中的最小—最大范围不是置信区间，十次抽样也不代表结果已经收敛。

交互地图左侧展示网格指标、静态 FHSZ 和弱化的 Census 边界；右侧只展示所选网格的模拟火场、内部道路与节点。静态危险分区与蓝色模拟火场分开显示。地图比较的各网格来自各自独立起火情景，需要避免解读为同一次火灾的城市影响图。

## 4. 当前简化及其解释影响

| 当前简化 | 对结果含义的影响 |
|---|---|
| 规则网格代表社区，边缘方格保留市界外部分 | 结果受尺度和网格位置影响；不能直接等同于正式社区结论 |
| 人口按 block group 陆地面积分配，再在研究网格内均匀分布 | 可能错估住宅、校园、公园等不同用地中的人口暴露 |
| 收入为来源中位数的面积加权代理 | 不能作为真实合并家庭中位收入；缺失覆盖也可能影响地区比较 |
| FHSZ 使用手工设定的 2/1/0.1 权重 | 是条件化演示抽样，不是经过标定的起火概率；High 与 Very High 暂未区分权重 |
| 圆形、等速蔓延，不考虑风、坡度、燃料、水体阻隔和灭火 | 火场形状和到达时间不能作为真实火势预测 |
| 每网格仅十次起火，随机性仅来自位置 | 均值、极值和排序可能不稳定，不支持充分的概率风险推断 |
| 严格限制内部路径 | 会产生边界效应，不能描述跨区绕行或到避难点的疏散能力 |
| 全部基线可达 OD 等权，基线不可达 OD 排除 | 隐含均等出行需求；不能仅凭归一化基线为 1 判断网络初始质量 |
| 道路与火场相交即完全失效 | 未描述烟雾、热暴露、道路宽度、部分车道损失或通行管制 |
| 使用静态距离最短路径，不模拟容量、拥堵和车辆移动 | 距离保持率不能换算成撤离时间、疏散完成率或交通伤亡 |
| 只模拟 0–120 分钟损坏过程，不包含恢复 | 当前属于扰动阶段的功能退化评估，不是完整恢复韧性分析 |
| 社会经济变量尚未进入评价或分类 | 当前不能宣称已识别低收入社区的不利影响或环境不平等 |

上述简化旨在形成可检查的基线模型。它们也界定了当前结论的适用范围，后续细化需要针对这些假设逐项验证，而不是仅增加输入变量。

## 5. 后续细化方向

### 目标一：接入实际火灾模拟器与多源数据

优先尝试教授推荐的[野地—城区火灾传播模型](https://engineering.berkeley.edu/news/2024/09/new-model-sheds-light-on-how-wildfires-spread-through-communities/)。Berkeley Engineering 的报道介绍了将城区传播机制与 ELMFIRE 耦合的方法，可作为本项目的候选方向。先确认相关代码、城区传播模块及输入数据的获取条件，再完成一个小区域的模拟。

根据模拟器需求收集地形、植被/燃料、天气、建筑分布及相关建筑属性等多源数据，并将随时间发展的火场或火灾到达时间接入道路失效计算。同步检查危险性数据对城区的覆盖与表达能力，后续用可获取的观测或历史火灾检验模拟结果。

### 目标二：探索更多路网指标和数据

在当前 Connectivity 与简化 Efficiency 基础上，探索有助于解释火灾影响的其他指标与数据。比较新增信息是否改善对单元受灾差异的解释，避免仅增加彼此重复的指标。

社会经济与暴露数据也可逐步扩展。例如利用建筑面积与高度构造建筑体量信息，结合住宅用途、人口或居住数据校准人口分配，进而估计火场覆盖建筑中的受影响人口。建筑面积乘高度本身是体量代理，不能直接等同于人数。新增数据需要记录覆盖与不确定性。

### 目标三：细化针对火灾过程的动态属性

指标设计围绕火灾推进时单元如何失去道路功能展开。重点研究首次明显断连的时间、连通性下降速度、功能保持时长、退化曲线形态，以及火灾到达道路与连通关系丧失之间的对应关系。若考虑疏散相关性质，还需要明确火灾到达时间、通行时间及其约束。

将这些动态特征与社会经济属性结合，开展关联分析和社区类型探索，并尝试聚类。特征尺度、冗余、聚类稳定性及类别解释需要检验；增加起火情景、改变网格和参数设置，可帮助判断社区差异是否稳定。当前尚未完成上述特征设计、聚类或保护优先级评估。

## 6. 当前输出与协作入口

当前已处理 **121 个完整研究方格**。每个方格包含 10 次火灾、5 个观测时刻，共 **6,050 条动态记录**。其中 110 个方格有有效道路指标，另外 11 个因内部交叉口不足而明确记录为缺失；这不是认定这些地区没有火灾影响。

已有 11 项算法测试及 25 项全量验收检查通过，并进行了人口面积加权和最短路径的独立复核。这些结果证明的是实现与定义相符，**不构成真实火灾或疏散行为的实证验证**。

| 输出 | 内容 |
|---|---|
| `data/processed/grid1500/units/` | 完整网格、静态属性、来源 Census 单元和面积权重 |
| `data/processed/grid1500/baseline_od/` | 内部起终点、基线距离与固定可达 OD 掩码 |
| `output/grid1500/simulations/` | 逐方格逐情景的指标、起火点、火场和失效道路 |
| `output/grid1500/summaries/monte_carlo_summary.csv` | 十次情景的时间分组统计 |
| `output/grid1500/maps/explorer.html` | 离线交互地图 |
| `notebooks/grid1500_results.ipynb` | 已执行的结果检查入口 |

代码实现主要对应 `src/study_grid.py`（空间单元与属性）、`src/network.py`（内部路网与基线 OD）、`src/simulate.py`（火灾与指标）。计算参数见 `configs/default.json`，数据来源与运行方法见本文第 8 节。

## 7. 研究主张与证据核对

| 主张 | 当前证据 | 状态 |
|---|---|---|
| 已打通静态属性、火灾情景和动态道路指标流程 | 原始情景、汇总文件、地图及实现检查 | 已支持 |
| 两个指标反映当前定义下的内部连通与距离保持程度 | 固定 OD 定义、独立路径复算与全量验收 | 在简化模型内支持 |
| 某类社会经济地区具有更高综合脆弱性 | 尚未开展联合差异分析或分类 | 待研究 |
| 当前模型能准确预测真实撤离能力或损失 | 尚无对应需求、行为模型及现实验证 | 不作此主张 |
| 本研究相较既有方法已形成独立方法贡献 | 尚需系统文献对照、基线与稳健性实验 | 待验证 |

<details>
<summary>协作审查：五个需要持续回答的问题</summary>

1. **研究贡献是否明确？** 重点是将火灾过程中的路网演化轨迹作为单元属性，并结合社会经济信息；具体新颖性需文献对照，分类与保护需求分析仍待开展。
2. **术语是否一致？** 网格是分析单元，Census block group 是属性来源；危险分区、模拟火场、人口暴露和综合脆弱性分别使用，避免混称。
3. **实验支撑到哪里？** 当前支持实现正确和结果可复现；情景数量、参数稳健性、历史火灾与实际交通验证仍需补充。
4. **评价是否完整？** 当前有两项道路保持指标及面积/人口暴露估计；没有真实疏散时间、家庭损失、综合排序和恢复评价。
5. **方法设计最需检验什么？** 严格网格边界、均匀人口、人工起火权重、圆形传播及基线可达 OD 归一化；后续应逐项检查它们是否主导空间差异。

</details>

## 8. 实现、运行与数据来源

### 8.1 文件与运行

当前使用 1.5 km 网格研究流程，主要数据与结果如下：

- `data/processed/grid1500/units/`：完整方格、陆地、静态属性、来源 Census 数据和面积权重。
- `data/processed/grid1500/networks/<grid_id>/`：严格内部节点、边及 OD 定义。
- `data/processed/grid1500/baseline_od/`：内部基线距离矩阵及固定可达 OD 掩码。
- `data/processed/grid1500/grids/`：50 m 起火候选点和抽样权重。
- `output/grid1500/simulations/`：逐方格、逐情景的火场和原始指标。
- `output/grid1500/summaries/`：蒙特卡洛汇总、长表、运行及验收报告。
- `output/grid1500/figures/`、`output/grid1500/maps/explorer.html`：英文图表和离线交互地图。
- `notebooks/grid1500_results.ipynb`：结果检查入口。
- `data/raw/` 复用及补充公开原始数据；`temp/` 保存缓存、日志和临时文件。所有任务文件均在项目内。


```powershell
.\run.ps1                                # 全流程，支持复用完成结果
.\run.ps1 -Stage all -Limit 1            # 一个方格试运行
.\run.ps1 -Stage all -UnitId G1500_378_2788
.\run.ps1 -Stage data
.\run.ps1 -Stage network
.\run.ps1 -Stage simulate
.\run.ps1 -Stage visualize
.\run.ps1 -Stage validate
python -B -m unittest src.test_pipeline -v
```

默认使用 society 环境，可通过 `-Python` 指定其他 Python。依赖见 requirements.txt。脚本按项目根目录定位文件。地图直接在浏览器打开，必须保留同级 assets 文件夹；数据准备后，计算、汇总和查看均可离线完成。


### 8.2 跨电脑复现与协作

Use Python 3.11 or newer, preferably in a separate environment. From the repository root:

```powershell
python -m pip install -r requirements.txt
python -B -m unittest src.test_pipeline -v
python -B -m src.run all --limit 1
```

After checking one square, run all squares with `python -B -m src.run all`.
The first run downloads public data and requires internet access. Raw data, processed networks, and simulation intermediates are excluded from Git and are recreated under `data/`, `output/`, and `temp/`. Download availability and upstream changes can affect reproduction; the committed configuration and source document the current method, but this repository is not an archived copy of all inputs.

`run.ps1` defaults to the original author's local Python environment. On another computer, use the commands above or explicitly pass your interpreter with `-Python`.

#### 协作方式

Create a branch for changes and open a pull request for discussion. Keep simulation settings in `configs/default.json` and explain any methodological changes in the research documentation. When results change, regenerate summaries, figures, and the offline map package before committing updated outputs.

Raw source data retain their providers' terms. OSM-derived content is attributed to OpenStreetMap contributors under ODbL; Census and CAL FIRE sources are linked in README.md. No software license is selected yet.

For a private GitHub repository, the owner can invite a collaborator through the repository's access settings using their GitHub username. Sharing a repository link alone does not grant access.

### 8.3 分享交互地图

分享文件：`output/grid1500/share/wildfire_grid1500_map.zip`。将 ZIP 发给 collaborator 后，对方先完整解压，再用桌面浏览器打开包内 `explorer.html`。无需 Python、API 密钥或网络连接；不要只发送 HTML，必须保留同级 `assets/`。包内另附双语说明、静态属性表和蒙特卡洛汇总表。

左侧概览可切换浅灰细线 Census block group 边界与 FHSZ 火灾危险分区，并调节结果填色透明度；右侧放大图不显示这两类底图。不加载全区域道路底图；右图保留用于展示可用/受灾状态的内部道路。静态 FHSZ 与蓝色模拟火场分开着色；不改变严格网格内 OD 的计算规则。

后续更新结果后，可重新生成分享包：

```powershell
python -B -m src.share_map
```

该命令刷新地图页面和离线底图，再打包查看所需文件，不重新计算火灾。此包用于结果查看与讨论，不包含完整复现代码及原始数据。


### 8.4 官方数据来源

- [Census ACS 2024 表格](https://www2.census.gov/programs-surveys/acs/summary_file/2024/table-based-SF/data/5YRData/)
- [Census TIGERweb ACS 2024](https://tigerweb.geo.census.gov/arcgis/rest/services/TIGERweb/tigerWMS_ACS2024/MapServer)
- [Census TIGER2024 水域](https://www2.census.gov/geo/tiger/TIGER2024/AREAWATER/)
- [CAL FIRE LRA 2025](https://services1.arcgis.com/jUJYIo9tSA7EHvfZ/arcgis/rest/services/FHSALRA25_v1_All/FeatureServer)
- [CAL FIRE SRA 2024](https://services1.arcgis.com/jUJYIo9tSA7EHvfZ/arcgis/rest/services/FHSZSRA_23_3/FeatureServer)
- [OpenStreetMap](https://www.openstreetmap.org/copyright)

完成标记结合配置、计算代码及主要输入指纹支持缓存复用和中断续跑。所有计算数据、结果和临时文件均保存在项目目录内。
