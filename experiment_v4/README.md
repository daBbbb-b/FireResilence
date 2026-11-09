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

$$
s_i(t)=
\begin{cases}
1 & \text{safe route exists}, \\
0 & \text{otherwise}.
\end{cases}


$$
S(t)=\frac{\sum_{i\in I}s_i(t)}{\lvert I\rvert}.
$$

比如第 40 分钟一条路还开着，但车辆要到第 45 分钟才能驶完，而这段路第 44 分钟就会封闭。这条路线通不过 Safety。若还有其他路线能及时出格，起点仍计 1。超过 120 分钟的行程沿用模拟结束时已知的路况。无火时也出不去的起点保留在分母中。

#### 2. Connectivity：原来能到的出口，还能到几个？

把每个起点到每个出口分别记作一对。每对只看当前快照里有没有路，途中未来的封闭由 Safety 另行判断。

$$
c_{ij}(t)=
\begin{cases}
1 & T_{ij}(t)<\infty \\
0 & T_{ij}(t)=\infty
\end{cases}


$$
C(t)=\frac{\sum_{(i,j)\in B}c_{ij}(t)}{\lvert B\rvert}.
$$

比如一个起点原来能到 3 个出口，现在只剩 1 个，就保留了 1 对，原来就走不通的出口不计入分母。

#### 3. Reliability：去最快出口比原来慢了多少？

每个基线能出格的起点，各找一次无火时和当前快照里最快的出口。允许换出口。原来用 4 分钟，现在用 8 分钟，就得 0.5。完全出不去得 0。令 $T_i(t)=\min_j T_{ij}(t)$，$I_0$ 为基线能出格的起点集合，则

$$
R(t)=\frac{1}{|I_0|}\sum_{i\in I_0}\frac{T_i(0)}{T_i(t)}.
$$

#### 4. Efficiency：考虑人口后，还保留了多少疏散效率？

先把起点人口 $P_i$ 分给无火时能到的出口。基线用时越短，分到的人越多。这份需求 $D_{ij}$ 固定下来，每个时刻都用同一份。当前用时越长，该对的贡献越小，断连贡献为 0。

$$
D_{ij}=P_i\frac{1/T_{ij}(0)}{\sum_{k:(i,k)\in B}1/T_{ik}(0)}.
$$

$$
E(t)=\frac{\sum_{(i,j)\in B}D_{ij}/T_{ij}(t)}{\sum_{(i,j)\in B}D_{ij}/T_{ij}(0)}.
$$


#### 5. Vulnerability:
获得上述四个指标在火灾蔓延0,10,20...,120的值，计算其AUC。

$$
V=1-\frac{\mathrm{AUC}_S+\mathrm{AUC}_C+\mathrm{AUC}_R+\mathrm{AUC}_E}{4}.
$$


### 基线网络与暴露指标

**道路 Gini** ：直接对路网计算，不考虑火灾。每个节点的人口用30m人口估计得到。每个起点的人口分给去最近出口的最短时间路径。将各有向边的累计路径贡献记为 $b_e$，含未使用道路的零值。$m$ 是有向边数。

$$
G=\frac{\sum_{e,f}\lvert b_e-b_f\rvert}{2m\sum_e b_e}.
$$

**删边鲁棒性** ：直接对路网计算，不考虑火灾。分别按人口加权边介数、随机、边端点度数删边，保留节点。删边比例为 $c$，$S(c)$ 为人口最多的强连通分量占全格初始节点人口的比例。鲁棒性用根据edge betweeness得到曲线，计算AUC得到。

**受影响人口 P**：Exposed_population计算最终时刻（120min）时处于火灾范围内的人口，人口使用EPA 30m栅格人口估计）。展示时作了归一化处理。取64场火灾模拟结果的平均。

**火灾风险 H**：$H=\sum_k w_k A_k/A$。CAL FIRE 极高、高、中、其他分别计 1、0.67、0.33、0，分母为整格面积。相当于是根据风险面积加权。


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

`experiment_v4/data/` 由 Git 忽略。合作者从小组网盘下载输入后，把下面的文件放到对应路径。路径均相对于 `experiment_v4/data/`。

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

