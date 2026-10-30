# Berkeley–Oakland：1.5 km 网格内道路火灾脆弱性

研究思路见 [精简版研究说明](README_RESEARCH.md)，完整方法、简化假设和后续方向见 [详细版研究说明](README_RESEARCH_DETAILED.md)。本文侧重实现和运行。

与合作者共享和首次运行见 [Collaborator quick start](COLLABORATION.md)。仓库保留代码、配置、当前汇总和离线地图包；原始数据及大型中间文件按需重新生成。

研究围绕 proposal 中的问题展开：**How do wildfire hazard exposure and road network structure jointly influence community vulnerability in Berkeley Hills?** 重点探索将火灾过程中的路网演化轨迹作为单元属性，并结合社会经济数据，分析社区脆弱性及可能的社区类型。当前 Berkeley–Oakland 范围的结果是流程验证示例，后续将围绕 Berkeley Hills 确定分析边界。

当前研究单元为 **1.5×1.5 km 完整方格**。人口密度由 Census block group 面积加权得到，Connectivity 与简化 Efficiency 均计算方格内部交叉口之间的有向 OD，**道路路径也必须完全位于方格内**。

## 文件与运行

新版数据与结果单独保存，旧版 block-group 结果不覆盖：

- `data/processed/grid1500/units/`：完整方格、陆地、静态属性、来源 Census 数据和面积权重。
- `data/processed/grid1500/networks/<grid_id>/`：严格内部节点、边及 OD 定义。
- `data/processed/grid1500/baseline_od/`：内部基线距离矩阵及固定可达 OD 掩码。
- `data/processed/grid1500/grids/`：50 m 起火候选点和抽样权重。
- `output/grid1500/simulations/`：逐方格、逐情景的火场和原始指标。
- `output/grid1500/summaries/`：蒙特卡洛汇总、长表、运行及验收报告。
- `output/grid1500/figures/`、`output/grid1500/maps/explorer.html`：英文图表和离线交互地图。
- `notebooks/grid1500_results.ipynb`：新版结果检查入口。
- `data/raw/` 复用及补充公开原始数据；`temp/` 保存缓存、日志和临时文件。所有任务文件均在项目内。

旧版结果仍位于原来的 `output/simulations/`、`output/summaries/`、`output/maps/` 等目录。旧版说明存于 `output/summaries/README_block_group_v1.md`。默认命令现在运行新版，不能混合两版统计。

```powershell
.\run.ps1                                # 全流程，支持复用完成结果
.\run.ps1 -Stage all -Limit 1            # 一个方格试运行
.\run.ps1 -Stage all -UnitId G1500_378_2788
.\run.ps1 -Stage data
.\run.ps1 -Stage network
.\run.ps1 -Stage simulate
.\run.ps1 -Stage visualize
.\run.ps1 -Stage validate
& 'E:/anaconda3/envs/society/python.exe' -B -m unittest src.test_pipeline -v
```

默认使用 society 环境，可通过 `-Python` 指定其他 Python。依赖见 requirements.txt。脚本按项目根目录定位文件。地图直接在浏览器打开，必须保留同级 assets 文件夹；数据准备后，计算、汇总和查看均可离线完成。

## 研究方格和面积加权人口密度

`src/study_grid.py` 在 `EPSG:26910` 米制投影中，以坐标原点 (0,0) 对齐建立 1500 m 网格。纳入与 Berkeley/Oakland 陆地相交面积大于 1 m² 的方格；该阈值排除水域几何的微小数值碎片。**边缘方格不按市界裁剪，面积始终为 2.25 km²。**

方格 ID 为 `G1500_<列>_<行>`，`grid_id` 是新版标识。部分文件保留同值 `GEOID` 列兼容旧代码，它不再是 Census GEOID。真实来源 Census 编码为 `source_geoid`。

人口来自 2024 ACS 5-year（2020–2024）B01003。令 A_gb 为方格 g 与 block group b 的陆地相交面积，rho_b 为该 block group 的人口除以陆地面积：

```text
w_gb = A_gb / sum_b A_gb
grid_density_g = sum_b(w_gb × rho_b)
grid_population_est_g = sum_b(A_gb × rho_b)
```

密度单位为人/km²，加权分母为方格内 Census 覆盖的**陆地面积**，水面不计入密度分母。使用 Census AREAWATER 扣除水域。边缘完整方格涵盖市界外部分，因此补充 Alameda、Contra Costa 两县数据，属性涵盖整个方格内陆地。人口数据不完整时不把缺失当作零。

`units/census_area_weights.parquet` 保存每个方格—来源 block group 的相交面积、权重、来源人口、密度、收入及原始误差范围；`census_sources.parquet` 保存来源单元几何和属性，可独立复算。

收入保留为 **ACS block-group 家庭收入中位数的面积加权代理值**，不是合并家庭后的真实中位数。仅在有效收入覆盖区加权，另存 income_coverage，不将缺失收入补零。最高收入档编码不能解释为精确到美元的收入。不将来源 MOE 冒充网格估计的精确 MOE。

## 严格内部道路与 OD

`src/network.py` 复用已下载并简化的 OSM driving 有向主路网，检查其覆盖所有新方格。道路形状中间点不作为节点，继续按拓扑约束合并约 10 m 内交叉口（OSMnx 节点缓冲半径 5 m），保留单行方向、平行边与完整道路几何。

每个方格仅保留**完整道路几何被方格覆盖**的边：即使两端都在内部，中间出界再返回的道路也排除。没有外部出口或 3 km 绕行缓冲区，不在方格切割边界制造新交叉口。原始内部交叉口即使变成孤立点也保留；共享边界交叉口按半开坐标区间分配，避免重复。

内部交叉口同时作为起点和终点。A→B 和 B→A 分别计算，排除自身到自身的 OD。按用户确认，固定评价集合 M_g **只包含正常情况下可达的内部 OD**。另外保存所有可能 OD 数和基线不可达 OD 数。十次火灾及全部时刻的分母均固定，灾后受灾、断连的起终点不从评价集合中移除。

```text
Connectivity_g(t) = 灾后可达的基线内部 OD 数 / |M_g|
Efficiency_g(t) = mean_[OD in M_g](正常最短道路距离 / 灾后最短道路距离)
```

断连 OD 的灾后距离为无穷大，效率贡献为 0。有效网格无火基线两个指标均为 1。Efficiency 是简化的最短路径距离保持率，不是旅行时间指标或论文需求加权效率。

路径使用 SciPy 有向 Dijkstra。平行边按最小可用长度构造稀疏矩阵，避免重复边长度相加。火灾对每条平行边独立判定。少于两个内部交叉口或没有基线可达 OD 的方格，指标保存缺失及原因，不填零。

## 火灾与保存

沿用每研究单元 10 次独立火灾、固定子种子、有放回起火抽样。候选点为方格陆地内 50×50 m 网格中心。High/Very High 权重 2，Moderate 为 1，NonWildland/图层外为 0.1；图层外独立标记，数据下载失败不能当作低风险。

时刻为 0、30、60、90、120 分钟。0 是无火基线，随后起火并以 10 m/分钟径向扩散。火场可越界，但所评估的路径不得越界。火覆盖节点、穿过道路中段时，相关道路失效。每次情景均从完整内部基线路网开始。

受灾面积为火场与方格陆地的交集；估计受影响人口为该面积乘面积加权人口密度，上限为方格估计人口。保存基线距离、固定 OD 掩码、十次起火点、累计火场、失效节点和边、每起点和每时刻指标。完成标记结合配置、计算代码及主要输入指纹支持中断续跑。

## 验收与解释范围

检查完整方格尺寸、人口面积权重、OD 端点与自身 OD 排除、道路几何不越界、正常值为 1、断连贡献为 0、随机复现、每方格 10×5 记录、汇总一致及随火场扩大指标不增加。测试同时覆盖单行、平行边、绕行、完全断连和道路中段受灾。

地图展示完整方格和严格内部路网。每个方格均有自己的独立火灾，不能解释为同一场区域火灾。曲线阴影为十次最小—最大范围，不是置信区间。十次抽样用于流程验证，不代表蒙特卡洛收敛；不模拟拥堵、人员实际移动、风向、地形或燃料差异；暂不计算 Safety、Reliability、聚类和综合排名。

## 分享交互地图

分享文件：`output/grid1500/share/wildfire_grid1500_map.zip`。将 ZIP 发给 collaborator 后，对方先完整解压，再用桌面浏览器打开包内 `explorer.html`。无需 Python、API 密钥或网络连接；不要只发送 HTML，必须保留同级 `assets/`。包内另附双语说明、静态属性表和蒙特卡洛汇总表。

左侧概览可切换浅灰细线 Census block group 边界与 FHSZ 火灾危险分区，并调节结果填色透明度；右侧放大图不显示这两类底图。不加载全区域道路底图；右图保留用于展示可用/受灾状态的内部道路。静态 FHSZ 与蓝色模拟火场分开着色；不改变严格网格内 OD 的计算规则。

后续更新结果后，可重新生成分享包：

```powershell
& 'E:/anaconda3/envs/society/python.exe' -B -m src.share_map
```

该命令刷新地图页面和离线底图，再打包查看所需文件，不重新计算火灾。此包用于结果查看与讨论，不包含完整复现代码及原始数据。

## 官方来源

- [Census ACS 2024 表格](https://www2.census.gov/programs-surveys/acs/summary_file/2024/table-based-SF/data/5YRData/)
- [Census TIGERweb ACS 2024](https://tigerweb.geo.census.gov/arcgis/rest/services/TIGERweb/tigerWMS_ACS2024/MapServer)
- [Census TIGER2024 水域](https://www2.census.gov/geo/tiger/TIGER2024/AREAWATER/)
- [CAL FIRE LRA 2025](https://services1.arcgis.com/jUJYIo9tSA7EHvfZ/arcgis/rest/services/FHSALRA25_v1_All/FeatureServer)
- [CAL FIRE SRA 2024](https://services1.arcgis.com/jUJYIo9tSA7EHvfZ/arcgis/rest/services/FHSZSRA_23_3/FeatureServer)
- [OpenStreetMap](https://www.openstreetmap.org/copyright)
