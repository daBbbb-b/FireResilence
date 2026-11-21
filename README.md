# Berkeley Hills 火灾情景下的社区脆弱性研究

## 研究问题与思路

**How do wildfire hazard exposure and road network structure jointly influence community vulnerability in Berkeley Hills?**

以 1.5 km × 1.5 km 网格为研究单元，结合社会经济属性与火灾期间的路网动态属性，比较不同单元的受灾特性。后续通过联合分析及聚类探索社区脆弱性类型，识别更需要保护的社区。

研究范围为 Berkeley–Oakland 的 111 个 1.5 km 方格。论文初稿（Assignment 5）在分支 `tianche/paper-draft`：

- 论文：[`paper_draft/paper/main.pdf`](paper_draft/paper/main.pdf)（源文件 `main.tex`，文中数字全部由 notebook 生成）
- 可复现 notebook：[`notebooks/paper_draft_results.ipynb`](notebooks/paper_draft_results.ipynb)（由 `paper_draft/notebook_source.py` 经 `paper_draft/build_notebook.py` 生成）
- 已知弱点与各项数字的来源：[`paper_draft/CAVEATS.md`](paper_draft/CAVEATS.md)（写论文和答辩前先看）
- 论文图：`paper_figures/fig1`–`fig12`

## 重点探索的方向

- **把路网随火灾蔓延的动态变化作为单元属性。** 例如，一些单元在火灾初期就迅速断连，另一些单元的连通性则逐渐下降。希望利用这类演化轨迹描述社区特性，进一步分析其脆弱性。
- **结合社会经济属性。** 将动态路网特征与人口密度、收入等信息结合；后续利用建筑面积、高度及居住相关数据改进人口空间分配，估计受影响人口。

这两点是拟重点发展的研究特色；其与既有研究的具体区别还需通过系统文献对照确认。

## 当前进展（2026-11-20）

10 月 30 日列出的三个目标的完成情况：

1. **接入实际火灾模拟器：已完成。** 简化的径向火已换成 ELMFIRE 1.1，开启 WUI 建筑模块。输入：LANDFIRE 地形与燃料、NLCD 树冠覆盖、Overture 建筑轮廓、WindNinja 地形风。用两场真实火检验：1991 年 Tunnel 火（25 mph、8 小时覆盖实际范围的 53%，烧到 3,142 栋建筑，实际 3,354 栋；但第一小时明显太慢），以及 ELMFIRE 自带的 2017 年 Tubbs 火验证算例（Jaccard 0.55，与程序自带结果一致）。检验过程中发现原来的建筑燃料表读取失败（V4 的火里房屋从不放热），火场输入因此改了三步，每步都全部重跑；没有一步是对着 1991 年的火调参数。
2. **更多路网指标与数据：大部分完成。** V4 的四个动态指标（Safety、Connectivity、Reliability、Efficiency）取 AUC，合成脆弱性 V，再与 CAL FIRE 危险度 H、暴露人口 P 组成 2×2×2 分类。之后又加了：按道路容量算的清空时间（时间扩展最大流）、在整张路网上通往安全目的地的疏散、按"道路节点被火触及"重新定义的 P、邻格火的外溢、全城随机点火。主要结论：H 与 V 只中度相关（Spearman 约 0.5），P 与两者几乎无关；方格之间是连续分布，没有自然类型。
3. **火灾过程指标：部分完成。** 指标按每 10 分钟的快照取时间平均，反映的是过程而不是终态；另做了 120 / 180 / 240 分钟时长、25 / 45 mph 风速、封路距离 30–120 m 的敏感性分析。断连出现的时机、退化速度、功能保持时长还没有作为单独的指标。

另做了保护优先级的干预实验（22 个目标方格，每格 10 条走廊，用未参与选线的火评估）：在没有安全路线的居民里，只保护路段能让 2% 恢复路线，连同端点路口一起保护 18%，清理走廊两侧 60 m 内的燃料 54%。

## 下一步目标

1. 在整张路网上做考虑容量、出发时间分散的疏散流，排队发生在出山的路上，方格内部容量不构成约束。
2. 火场加入随时间变化的风和建筑格的树冠，再与 1991 年官方报告的火势推进图对比（不对着它调参）。
3. 在有城区蔓延时间记录的火上重复检验（2018 Camp Fire，NIST 报告）。
4. 封路改为由火强度决定，不再用固定距离；缩短快照间隔；在四个指标下加随机路段对照。
5. 把断连时机、退化速度、功能保持时长做成单独的过程指标（上面目标 3 未完成的部分）。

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

具体方法、数据来源、简化假设及运行方式见 [详细说明](README_DETAILED.md)。仓库包含代码、配置及主要展示结果；原始数据和大型中间文件在运行时获取或生成。
