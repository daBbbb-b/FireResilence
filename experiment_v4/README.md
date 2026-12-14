# V4 · Community vulnerability to wildfire in Berkeley–Oakland

This version reuses the previous fire results, aligns the indicators more closely with the paper, tests additional indicators, and introduces a new classification method.

1. The previous exits were not entirely suitable; see the visualizations. Here, intersections between square boundaries and roads serve as exits, and indicator calculations do not extend the network outside the square. For example, a node traveling to exit A cannot detour outside the square after a fire closes a road.
2. Safety, Connectivity, Reliability, and Efficiency largely follow *Improving wildfire resilience of road networks through generative models*. We use each indicator's AUC rather than its final value to reflect dynamic resilience. Final vulnerability is one minus their mean. Over 120 minutes, most areas experience only limited burning, although burned coverage can reach 70% in hill areas. Longer horizons or more extreme weather could be considered. Under current conditions, indicators such as Safety fall at most from 1 to about 0.8; the paper reports similar values, although its settings differ.
3. Additional indicators for analysis include road-flow Gini (unequal network use during evacuation), network robustness (a pure network indicator), and Exposed_population (the loss previously defined by Tianche).
4. A composite score is defined, though currently of limited use. Classification instead uses Vulnerability, Exposed_population, and Fire Risk in a 2×2×2 scheme. Differences from other classifications can be explored later; this is a preliminary classification idea.
5. Ranking stability has been checked; 64 scenarios are relatively stable. Results appear below.
6. Future work could compare indicators under different fire conditions, including extreme wind speeds. Current conditions are relatively moderate. This version does not include road protection; see Tianche's previous version. Strategy analysis is a worthwhile next step after the indicator analysis is sufficiently developed.

## Revised exit selection

Actual boundary intersections where directed OSM roads leave a square are exits, regardless of road class. Vehicles may reroute within the square and finish at a boundary exit. Green dots mark exits.

![Example square exits](visualizations/square_boundary_gateways/02_G1500_377_2794.png)

- Previous exits

The previous version selected outward-crossing major roads at a boundary 2 km beyond the combined city boundary. Red dots mark 41 shared regional candidate exits; gray lines show OSM roads.

![Collaborator's previous regional exits](visualizations/other/original_regional_gateways.png)

## Fire spread

The 120-minute simulations burn only a small fraction of most areas, but coverage can reach 70% in hill areas. Longer simulations or more extreme weather could be used later; the current setup is also usable. Under these conditions, indicators such as Safety fall at most from 1 to about 0.8, similar to values in the paper despite different study settings.

![Fire arrival times by square](visualizations/final_result/fire_arrival_by_square.png)

## Additional data

The [EPA EnviroAtlas 2020 v1.1 30 m population raster](https://catalog.data.gov/dataset/enviroatlas-2020-dasymetric-population-for-the-conterminous-united-states-v1-1) provides 30×30 m population estimates based on the 2020 five-year ACS. It is used for Efficiency, affected population, weighted Gini, and weighted robustness.

## Indicator calculations

### Dynamic evacuation indicators

Each fire is evaluated at 0, 10, …, 120 minutes; minute 0 is the no-fire baseline. A road or node closes when fire reaches within 60 m. Vehicles can reroute within the square and finish at a boundary exit. Segment travel time is estimated as length divided by speed limit.

Let $I$ be the origins within the square and $B$ the origin–exit pairs reachable without fire. $T_{ij}(t)$ is the shortest travel time from origin $i$ to exit $j$ in the network snapshot at minute $t$, or $\infty$ if unreachable.

#### 1. Safety: can a departure now reach an exit in time?

Evaluate each origin once. Reaching any exit in time counts as 1, even if multiple exits are available.

```math
s_i(t)=\mathbf{1}\{\text{safe route exists}\}
```

```math
S(t)=\frac{\sum_{i\in I}s_i(t)}{\lvert I\rvert}.
```

For example, a road is open at minute 40, but a vehicle would finish traversing it at minute 45 and it closes at minute 44. That route fails Safety. If another route reaches an exit in time, the origin still counts as 1. Journeys beyond 120 minutes use the road conditions known at simulation end. Origins unable to leave even without fire remain in the denominator.

#### 2. Connectivity: how many originally reachable exits remain reachable?

Each origin–exit combination is a pair. Each pair checks only connectivity in the current snapshot; future closures along a journey are handled separately by Safety.

```math
c_{ij}(t)=\mathbf{1}\{T_{ij}(t)<\infty\}
```

```math
C(t)=\frac{\sum_{(i,j)\in B}c_{ij}(t)}{\lvert B\rvert}.
```

For example, if an origin could reach three exits and now reaches only one, one pair remains. Exits unreachable at baseline are excluded from the denominator.

#### 3. Reliability: how much slower is reaching the fastest exit?

For each origin able to leave at baseline, find the fastest exit without fire and in the current snapshot; switching exits is allowed. A change from four to eight minutes scores 0.5; complete disconnection scores 0. Let $T_i(t)=\min_j T_{ij}(t)$ and $I_0$ be the origins able to leave at baseline:

```math
R(t)=\frac{1}{|I_0|}\sum_{i\in I_0}\frac{T_i(0)}{T_i(t)}.
```

#### 4. Efficiency: how much population-weighted evacuation efficiency remains?

Allocate origin population $P_i$ among exits reachable without fire, giving more demand to exits with shorter baseline travel times. Keep this demand $D_{ij}$ fixed over time. Longer current travel times reduce a pair's contribution; disconnected pairs contribute zero.

```math
D_{ij}=P_i\frac{1/T_{ij}(0)}{\sum_{k:(i,k)\in B}1/T_{ik}(0)}.
```

```math
E(t)=\frac{\sum_{(i,j)\in B}D_{ij}/T_{ij}(t)}{\sum_{(i,j)\in B}D_{ij}/T_{ij}(0)}.
```

#### 5. Vulnerability

Calculate the AUCs of the four indicators evaluated at 0, 10, 20, …, 120 minutes.

```math
V=1-\frac{\mathrm{AUC}_S+\mathrm{AUC}_C+\mathrm{AUC}_R+\mathrm{AUC}_E}{4}.
```

### Baseline network and exposure indicators

**Road Gini:** calculated directly from the road network without fire. Node populations come from the 30 m population estimates. Each origin's population contributes to the shortest-time route to the nearest exit. Let $b_e$ be accumulated route contribution on each directed edge, including zeros for unused roads, and $m$ the number of directed edges.

```math
G=\frac{\sum_{e,f}\lvert b_e-b_f\rvert}{2m\sum_e b_e}.
```

**Edge-removal robustness:** calculated directly without fire. Remove edges by population-weighted edge betweenness, randomly, or by edge-endpoint degree, retaining nodes. For removed-edge fraction $c$, $S(c)$ is the population of the most populous strongly connected component divided by initial total node population in the square. Robustness is the AUC of the edge-betweenness removal curve.

**Exposed population P:** Exposed_population is population inside the burned footprint at the final time (120 minutes), estimated using EPA's 30 m raster. Displayed values are normalized. Results average 64 fire simulations.

**Fire risk H**

```math
H=\frac{\sum_k w_k A_k}{A}
```

CAL FIRE Very High, High, Moderate, and other classes receive weights of 1, 0.67, 0.33, and 0. The denominator is the full square area, giving an area-weighted hazard measure.

## Composite score and classification

**Composite score:** $Q=H\,P\,V$

**Classification:** eight classes split $H$, $P$, and $V$ at their respective means; equality is assigned to high. Thresholds are **0.181, 0.170, and 0.0261**.

| Risk | Exposure | Low vulnerability | High vulnerability |
|---|---|---:|---:|
| Low | Low | 43 | 14 |
| Low | High | 23 | 2 |
| High | Low | 8 | 7 |
| High | High | 3 | 10 |

One square has undefined baseline Efficiency, so its vulnerability, composite score, and class are blank. [Results by square](output/strict_local_v2_resampled/square_profile/square_composite_scores.csv)

![Composite map of 12 indicators, including eight classes](visualizations/final_result/all_twelve_indicators_map.png)

## Stability

Following Tianche's approach, use the first 8, 10, 16, 32, and 64 fires per square, bootstrap within each square 2,000 times, and compare against the original ranking at the same sample size. Wind scenarios are sampled as pairs; 64 fires represent 32 pairs. Evacuation AUCs use the lowest 23 squares; exposure, vulnerability, and composite score use the highest 23 (top 20%).

At 64 fires, all continuous indicators affected by resampling pass. The 10th-percentile Spearman correlation is **0.951–0.999**, and top-23 Jaccard overlap is **0.769–0.917**, exceeding **0.90** and **0.75** respectively. Eight-class classification uses fixed thresholds; its 10th-percentile class retention is **90.9%**. Gini, baseline robustness, population density, and CAL FIRE hazard are fixed attributes.

![Stability curves](visualizations/final_result/bootstrap_indicator_stability.png) · [Values by sample size](output/strict_local_v2_resampled/square_profile/bootstrap_indicator_stability.csv) · [Class retention](output/strict_local_v2_resampled/square_profile/bootstrap_class_stability.csv)

## File structure

- `data/` stores downloaded inputs; see the next section.
- `output/` stores exits, population allocation, baseline network indicators, and dynamic indicators after resampling.
- `visualizations/` stores maps and curves organized by output module.
- `temp/` is used for population-raster calculations.
- `src/` stores V4 calculations and plotting code. Copies of data shared with the collaborator's original experiment are retained here; their original locations remain available.

## Download data from the shared drive

`experiment_v4/data/` is ignored by Git. Download inputs from the team drive and place them at the paths below, relative to `experiment_v4/data/`. In the team Drive folder CEE263H, the `fires/` files and `roads/fire_contacts_60m.npz` are under `old_versions/data/`, and the other inputs are under `data/`. The fire set used by the final paper is in `final_fires_fp0_veg10_wn/`.

| Path | Contents |
|---|---|
| `fires/arrivals/` | 6,276 ELMFIRE arrival-time files covering Diablo and onshore winds |
| `fires/grid.json` | Fire-grid coordinates, resolution, and dimensions |
| `roads/fire_contacts_60m.npz` | 60 m fire-contact index for roads and nodes |
| `fires/scenarios_120min.csv` | Per-fire summaries identifying the 111 analyzed squares |
| `squares/` | Boundaries of the 1.5 km study squares |
| `roads/osm_drive_5km.gpkg` | Directed OSM driving network and nodes |
| `hazard/cal_fire_fhsz.gpkg` | CAL FIRE hazard zones, including LRA 2025 and SRA 2024 |
| `population/berkeley_oakland_population_2020.tif` | Local EPA 30 m population raster added in V4 |

Resampling reuses existing fire files; scripts write the scenario mapping to `output/`.

## Reproduce

Run the following from `experiment_v4`. Requires its data package, GeoPandas, NumPy, SciPy, Pandas, Matplotlib, and GDAL's `gdalinfo` and `gdal_translate`. The GDAL argument points to the tools' directory.

```powershell
python -m src.build_square_gateways --out output/square_boundary_gateways
python -m src.allocate_origin_population --gateways output/square_boundary_gateways/gateways.json --gdal-bin <GDAL_DIRECTORY> --out output/square_origin_population
python -m src.run_dynamic_egress --baseline-gini-only --gateways output/square_boundary_gateways/gateways.json --population output/square_origin_population/node_population.csv --out output/strict_local_v2/gini
python -m src.run_dynamic_egress --baseline-robustness-only --population output/square_origin_population/node_population.csv --out output/strict_local_v2/robustness
python -m src.run_dynamic_egress --resample-missing --gateways output/square_boundary_gateways/gateways.json --population output/square_origin_population/node_population.csv --out output/strict_local_v2_resampled
python -m src.analyze_egress_auc
python -m src.build_square_profiles --gdal-bin <GDAL_DIRECTORY>
python -m src.analyze_square_profiles
```

Dynamic calculations skip existing per-square CSVs. For a full recalculation, first move the old per-square CSVs to a separate directory. See the [ELMFIRE code directory](../contrib_priority_mitigation/code/README.md) for the input package and collaborator's original experiment instructions.

# V4 · Berkeley–Oakland 野火社区脆弱性

使用上一版的火灾结果，根据论文规范了一下指标，多试了几个指标，用新的方法分了个类、

1. 上一版出口设置不太合理，见可视化结果。这里直接选择方格和路网的交点作为出口，同时在计算各种指标时路网不外延。比如网格内节点到出口A，不允许由于火灾断路而从格子外面绕。
2. 整理了指标。Safety Connectivity,Reliability, Efficiency采取几乎和论文一致的做法（Improving wildfire resilience of road networks through generative models）。但是各项指标最终我们都计算AUC，而不是最终时刻的指标值，希望能反映动态韧性。最终vulnerability使用1-这四个的均值。这里也发现，120分钟火灾模拟在大部分区域只少了一点点区域，在山区可能烧到70%的区域，后面也可以延长模拟时间/使用更极端气候条件。目前看这些指标比如Safety最多从1下降到0.8（看了下论文，论文里面也就下降到类似的值，虽然我们研究的条件设置不一样）
3. 增加了多个指标，可能分析用到：路网流量的基尼系数（衡量撤离时路网流量的不均衡性）以及路网鲁棒性（纯network指标）。此外还有 受影响人数Exposed_population（就是Tianche之前定义的损失）
4. 最后综合定义了一个指标计算分数（目前用处不大），最后还是选择 Vulnerability, Exposed_population, Fire Risk做了2*2*2的分类。后面可进一步对比和其他分类的区别。目前这个只是我大概想的分类方法。
5. 排名稳定性已经检验，64已经比较稳，结果在后面
6. 后面可能考虑不同火灾情况下的这些指标：当前考虑的是比较moderate的，那如果是极端情况呢（比如极端风速下）。这个版本没有关于道路保护部分的内容，见Tianche的上一版本，是一个值得做的方向，指标分析部分如果差不多搞定后可以继续策略分析部分。

## 出口选择修改

沿 OSM 道路的行车方向，把从格内驶到格外的实际边界交点设为出口。道路等级不限。车辆可在格内改道，到边界出口即结束。图中绿点是出口。

![方格出口示例](visualizations/square_boundary_gateways/02_G1500_377_2794.png)

- 旧版出口

旧版在两市合并边界外扩 2 km 处筛选向外跨界的主要道路。红点是 41 个区域共用候选出口，灰线是 OSM 路网。

![合作者的旧版区域出口](visualizations/other/original_regional_gateways.png)

## 火灾蔓延
120分钟火灾模拟在大部分区域只少了一点点区域，在山区可能烧到70%的区域，后面也可以延长模拟时间/使用更极端气候条件，现在这样也行。这种条件下最终损失/脆弱性指标比如Safety最多从1下降到0.8（看了下论文，论文里面也就下降到类似的值，虽然我们研究的条件设置不一样）

![逐方格火灾到达时间](visualizations/final_result/fire_arrival_by_square.png)

## 新增数据

新增 [EPA EnviroAtlas 2020 v1.1 的 30 m 人口栅格](https://catalog.data.gov/dataset/enviroatlas-2020-dasymetric-population-for-the-conterminous-united-states-v1-1)。有30m*30m人口密度估计，基于2020 5year ACS。用于计算Efficiency，Effected population, Weighted Gini, Weighted Robustness. 

## 指标计算

### 动态疏散指标

每场火在 0、10、…、120 分钟各算一次，0 分钟是无火基线。火到道路或节点 60 m 内时，就把它判为封闭。车辆可以在格内换路，到边界出口即结束。每段路的用时按路长除以限速估算。

设 $I$ 是格内起点集合，$B$ 是无火时能走通的起点–出口对。$T_{ij}(t)$ 表示在第 $t$ 分钟的路网快照里，从起点 $i$ 到出口 $j$ 的最短用时。走不通时记为 $\infty$。

#### 1. Safety：现在出发，来得及出去吗？

对每个起点判一次。能及时到任意一个出口就计 1，能到多个也只计一次。

```math
s_i(t)=\mathbf{1}\{\text{safe route exists}\}
```

```math
S(t)=\frac{\sum_{i\in I}s_i(t)}{\lvert I\rvert}.
```

比如第 40 分钟一条路还开着，但车辆要到第 45 分钟才能驶完，而这段路第 44 分钟就会封闭。这条路线通不过 Safety。若还有其他路线能及时出格，起点仍计 1。超过 120 分钟的行程沿用模拟结束时已知的路况。无火时也出不去的起点保留在分母中。

#### 2. Connectivity：原来能到的出口，还能到几个？

把每个起点到每个出口分别记作一对。每对只看当前快照里有没有路，途中未来的封闭由 Safety 另行判断。

```math
c_{ij}(t)=\mathbf{1}\{T_{ij}(t)<\infty\}
```

```math
C(t)=\frac{\sum_{(i,j)\in B}c_{ij}(t)}{\lvert B\rvert}.
```

比如一个起点原来能到 3 个出口，现在只剩 1 个，就保留了 1 对，原来就走不通的出口不计入分母。

#### 3. Reliability：去最快出口比原来慢了多少？

每个基线能出格的起点，各找一次无火时和当前快照里最快的出口。允许换出口。原来用 4 分钟，现在用 8 分钟，就得 0.5。完全出不去得 0。令 $T_i(t)=\min_j T_{ij}(t)$，$I_0$ 为基线能出格的起点集合，则

```math
R(t)=\frac{1}{|I_0|}\sum_{i\in I_0}\frac{T_i(0)}{T_i(t)}.
```

#### 4. Efficiency：考虑人口后，还保留了多少疏散效率？

先把起点人口 $P_i$ 分给无火时能到的出口。基线用时越短，分到的人越多。这份需求 $D_{ij}$ 固定下来，每个时刻都用同一份。当前用时越长，该对的贡献越小，断连贡献为 0。

```math
D_{ij}=P_i\frac{1/T_{ij}(0)}{\sum_{k:(i,k)\in B}1/T_{ik}(0)}.
```

```math
E(t)=\frac{\sum_{(i,j)\in B}D_{ij}/T_{ij}(t)}{\sum_{(i,j)\in B}D_{ij}/T_{ij}(0)}.
```


#### 5. Vulnerability:
获得上述四个指标在火灾蔓延0,10,20...,120的值，计算其AUC。

```math
V=1-\frac{\mathrm{AUC}_S+\mathrm{AUC}_C+\mathrm{AUC}_R+\mathrm{AUC}_E}{4}.
```


### 基线网络与暴露指标

**道路 Gini** ：直接对路网计算，不考虑火灾。每个节点的人口用30m人口估计得到。每个起点的人口分给去最近出口的最短时间路径。将各有向边的累计路径贡献记为 $b_e$，含未使用道路的零值。$m$ 是有向边数。

```math
G=\frac{\sum_{e,f}\lvert b_e-b_f\rvert}{2m\sum_e b_e}.
```

**删边鲁棒性** ：直接对路网计算，不考虑火灾。分别按人口加权边介数、随机、边端点度数删边，保留节点。删边比例为 $c$，$S(c)$ 为人口最多的强连通分量占全格初始节点人口的比例。鲁棒性用根据edge betweeness得到曲线，计算AUC得到。

**受影响人口 P**：Exposed_population计算最终时刻（120min）时处于火灾范围内的人口，人口使用EPA 30m栅格人口估计）。展示时作了归一化处理。取64场火灾模拟结果的平均。

**火灾风险 H**

```math
H=\frac{\sum_k w_k A_k}{A}
```

CAL FIRE 极高、高、中、其他分别计 1、0.67、0.33、0，分母为整格面积。相当于是根据风险面积加权。


## 综合得分和分类

**综合得分**: $Q=H\,P\,V$


**分类** 八类按 $H$、$P$、$V$ 各自均值分高低，达到均值即归高。阈值依次为 **0.181、0.170、0.0261**。

| 风险 | 暴露 | 脆弱性低 | 脆弱性高 |
|---|---|---:|---:|
| 低 | 低 | 43 | 14 |
| 低 | 高 | 23 | 2 |
| 高 | 低 | 8 | 7 |
| 高 | 高 | 3 | 10 |

一格因基线 Efficiency 无定义，脆弱性、综合分及类别留空。[逐格结果](output/strict_local_v2_resampled/square_profile/square_composite_scores.csv)

![12 项指标综合地图，含八类分区](visualizations/final_result/all_twelve_indicators_map.png)



## 稳定性

沿用Tianche的方法，分别取每格前 8、10、16、32、64 场，格内有放回重抽 2,000 次，与同档原始排名比较。两种风况整对抽取，64 场对应 32 对。疏散 AUC 取最低 23 格，暴露、脆弱性和综合分取最高 23 格(前20%)。

64 场时，受重抽影响的连续指标均达标。Spearman 第 10 百分位为 **0.951–0.999**，前 23 格 Jaccard 第 10 百分位为 **0.769–0.917**，分别超过 **0.90** 和 **0.75**。八类分区沿用固定阈值，类别保持率第 10 百分位为 **90.9%**。Gini、基线鲁棒性、人口密度和 CAL FIRE 风险是固定属性。

![稳定性曲线](visualizations/final_result/bootstrap_indicator_stability.png) · [各档数值](output/strict_local_v2_resampled/square_profile/bootstrap_indicator_stability.csv) · [类别保持率](output/strict_local_v2_resampled/square_profile/bootstrap_class_stability.csv)

## 文件结构

- `data/` 保存网盘下载的输入，目录内容见下节。
- `output/` 保存出口、人口分配、基线网络指标和补抽后的动态指标。
- `visualizations/` 保存地图和曲线图，按输出模块分目录。
- `temp/` 供人口栅格计算使用。
- `src/` 保存 V4 计算和制图代码。与合作者原实验共用的数据在此保留副本，原位置也仍可用。

## 从网盘下载数据

`experiment_v4/data/` 由 Git 忽略。合作者从小组网盘下载输入后，把下面的文件放到对应路径。路径均相对于 `experiment_v4/data/`。在小组网盘 CEE263H 文件夹里，`fires/` 下的文件和 `roads/fire_contacts_60m.npz` 在 `old_versions/data/`，其余输入在 `data/`。最终论文用的火场在 `final_fires_fp0_veg10_wn/`。

| 路径 | 内容 |
|---|---|
| `fires/arrivals/` | 6,276 份 ELMFIRE 火到达时间文件，含 Diablo 和 onshore 两种风况 |
| `fires/grid.json` | 火场栅格的坐标、分辨率和尺寸 |
| `roads/fire_contacts_60m.npz` | 道路和节点的 60 m 火场接触索引 |
| `fires/scenarios_120min.csv` | 的逐场汇总，用于确定参与分析的 111 个方格 |
| `squares/` | 1.5 km 研究方格边界 |
| `roads/osm_drive_5km.gpkg` | OSM 有向驾车路网与节点 |
| `hazard/cal_fire_fhsz.gpkg` | CAL FIRE 火灾危险分区，含 LRA 2025 和 SRA 2024 |
| `population/berkeley_oakland_population_2020.tif` | V4 新增的 EPA 30 m 局部人口栅格 |

补抽复用已有火场文件，场次对照表由脚本写到 `output/`。

## 复跑

从 `experiment_v4` 运行下面的命令。需要该目录下的数据包、GeoPandas、NumPy、SciPy、Pandas、Matplotlib，以及 GDAL 的 `gdalinfo` 和 `gdal_translate`。GDAL 参数指向工具所在目录。

```powershell
python -m src.build_square_gateways --out output/square_boundary_gateways
python -m src.allocate_origin_population --gateways output/square_boundary_gateways/gateways.json --gdal-bin <GDAL目录> --out output/square_origin_population
python -m src.run_dynamic_egress --baseline-gini-only --gateways output/square_boundary_gateways/gateways.json --population output/square_origin_population/node_population.csv --out output/strict_local_v2/gini
python -m src.run_dynamic_egress --baseline-robustness-only --population output/square_origin_population/node_population.csv --out output/strict_local_v2/robustness
python -m src.run_dynamic_egress --resample-missing --gateways output/square_boundary_gateways/gateways.json --population output/square_origin_population/node_population.csv --out output/strict_local_v2_resampled
python -m src.analyze_egress_auc
python -m src.build_square_profiles --gdal-bin <GDAL目录>
python -m src.analyze_square_profiles
```

动态计算会跳过已有的逐格 CSV。完全重算时先将旧的逐格 CSV 移到独立目录。输入数据包及合作者原始实验说明见 [ELMFIRE 代码目录](../contrib_priority_mitigation/code/README.md)。


