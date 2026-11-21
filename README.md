# Berkeley Hills 火灾情景下的社区脆弱性研究

## 研究问题与思路

**How do wildfire hazard exposure and road network structure jointly influence community vulnerability in Berkeley Hills?**

以 1.5 km × 1.5 km 网格为研究单元，结合社会经济属性与火灾期间的路网动态属性，比较不同单元的受灾特性，并通过联合分析与聚类识别高脆弱社区。

研究范围为 Berkeley–Oakland 的 111 个 1.5 km 方格。论文初稿（Assignment 5）在分支 `tianche/paper-draft`：

- 论文：[`paper_draft/paper/main.pdf`](paper_draft/paper/main.pdf)（源文件 `main.tex`，文中数字全部由 notebook 生成）
- 可复现 notebook：[`notebooks/paper_draft_results.ipynb`](notebooks/paper_draft_results.ipynb)（由 `paper_draft/notebook_source.py` 经 `paper_draft/build_notebook.py` 生成）
- 局限说明与数据来源：[`paper_draft/CAVEATS.md`](paper_draft/CAVEATS.md)
- 论文图：`paper_figures/fig1`–`fig12`

## 重点探索的方向

- **以路网随火灾蔓延的动态变化刻画单元属性。** 不同单元在火灾中呈现差异化的断连轨迹——部分单元在初期迅速断连，另一些单元的连通性则逐步下降。利用这类演化轨迹刻画社区疏散脆弱性。
- **结合社会经济属性。** 将动态路网特征与人口密度、收入等指标结合，并利用建筑轮廓与居住数据改进人口空间分配，估计受影响人口。

## 当前进展（2026-11-20）

10 月 30 日列出的三个目标的完成情况：

1. **接入实际火灾模拟器：已完成。** 简化的径向火已替换为 ELMFIRE 1.1（开启 WUI 建筑模块），输入包括 LANDFIRE 地形与燃料、NLCD 树冠覆盖、Overture 建筑轮廓与 WindNinja 地形风。基准检验采用两场真实火灾：1991 年 Tunnel 火（25 mph、8 小时覆盖实际范围的 53%，波及 3,142 栋建筑，实际 3,354 栋；第一小时蔓延偏慢）以及 ELMFIRE 自带的 2017 年 Tubbs 火验证算例（Jaccard 0.55，与程序自带结果一致）。基于基准比对，火场输入分三步完成更新（修正建筑燃料表与尺寸栅格、补全全部建筑轮廓与城区树冠、引入地形风）并重跑全部火场，各步均未针对 1991 年火灾调参。
2. **更多路网指标与数据：大部分完成。** 对 V4 的四个动态指标（Safety、Connectivity、Reliability、Efficiency）取 AUC 合成脆弱性 V，与 CAL FIRE 危险度 H、暴露人口 P 组成 2×2×2 分类；同时新增道路容量清空时间（时间扩展最大流）、全路网安全目的地疏散、按道路节点受火触及定义的暴露人口 P、邻格火外溢以及全城随机点火。主要结论：H 与 V 仅呈中度相关（Spearman 约 0.5），P 与两者几乎无关；各方格呈连续分布，无自然离散类型。
3. **火灾过程指标：部分完成。** 指标按每 10 分钟快照取时间平均，反映过程而非终态；另完成 120 / 180 / 240 分钟时长、25 / 45 mph 风速与 30–120 m 封路距离的敏感性分析。断连时机、退化速度与功能保持时长尚未拆分为独立指标。

此外完成了保护优先级的干预实验（22 个目标方格，每格 10 条走廊，采用未参与选线的火灾评估）：在失去安全路线的居民中，仅保护路段可使 2% 恢复路线，连同端点路口一起保护为 18%，清理走廊两侧 60 m 内燃料为 54%。

## 下一步目标

1. 在全路网上开展考虑道路容量与出发时间分散的疏散流模拟，刻画出山干道的排队瓶颈。
2. 在火场中加入随时间变化的风场与建筑格树冠，并与 1991 年官方报告的火势推进图进行非调参比对。
3. 在具备城区蔓延时间记录的真实火灾（2018 Camp Fire，NIST 报告）上重复验证。
4. 将封路规则改为基于火强度阈值、缩短快照间隔，并在四个指标下补充随机路段对照。
5. 将断连时机、退化速度与功能保持时长构建为独立的过程指标。

## 项目结构与查看入口

```text
project/
├── README.md              # 研究思路、当前进展与下一步目标
├── README_DETAILED.md     # V2 网格研究的方法、假设、实现与运行说明
├── experiment_v4/         # V4：出口、四个动态指标、AUC 与八类分区
├── paper_draft/           # 论文初稿：paper/、notebook 源、扩展分析脚本 extensions/、结果表
├── paper_figures/         # 论文图
├── configs/               # 模拟配置
├── src/                   # 数据处理、模拟与可视化代码
├── notebooks/             # 结果检查与分析
├── data/                  # 原始数据与处理后数据
├── output/grid1500/       # V2 网格研究的结果（简化径向火）
│   ├── simulations/       # 各单元的火灾情景结果
│   ├── summaries/         # 动态指标与蒙特卡洛汇总
│   ├── figures/           # 图表
│   ├── maps/              # 交互地图
│   └── share/             # 离线地图分享包
└── temp/                  # 下载缓存与临时文件
```

查看地图：下载 [离线地图包](output/grid1500/share/wildfire_grid1500_map.zip)，完整解压后打开 `explorer.html`，无需安装 Python。

具体方法、数据来源、假设及运行方式见 [详细说明](README_DETAILED.md)。仓库包含代码、配置及主要展示结果；原始数据和大型中间文件在运行时获取或生成。
