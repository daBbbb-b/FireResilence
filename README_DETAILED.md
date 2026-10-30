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
