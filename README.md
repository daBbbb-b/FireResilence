# Berkeley Hills 火灾情景下的社区脆弱性研究

## 研究问题与思路

**How do wildfire hazard exposure and road network structure jointly influence community vulnerability in Berkeley Hills?**

以 1.5 km × 1.5 km 网格为研究单元，结合社会经济属性与火灾期间的路网动态属性，比较不同单元的受灾特性，并通过联合分析与聚类识别高脆弱社区。

研究范围为 Berkeley–Oakland 的 111 个 1.5 km 方格。论文初稿（Assignment 5）：

- 论文：[`paper_draft/paper/main.pdf`](paper_draft/paper/main.pdf)（源文件 `main.tex`，文中数字全部由 notebook 生成）
- 可复现 notebook：[`notebooks/paper_draft_results.ipynb`](notebooks/paper_draft_results.ipynb)（由 `paper_draft/notebook_source.py` 经 `paper_draft/build_notebook.py` 生成）
- 局限说明与数据来源：[`paper_draft/CAVEATS.md`](paper_draft/CAVEATS.md)
- 论文图：`paper_figures/fig1`–`fig12`
- 11/24 展示用 slide：[`paper_draft/slide/REKINDLE_slide.pdf`](paper_draft/slide/REKINDLE_slide.pdf)（一页；附备用图的版本 `REKINDLE_slide_with_backup.pdf`，可编辑的 PowerPoint 版 `REKINDLE_slide.pptx`（主页加 4 页备用图，讲稿在备注里），讲稿 `speaker_notes.md`）

## 重点探索的方向

- **以路网随火灾蔓延的动态变化刻画单元属性。** 不同单元在火灾中呈现差异化的断连轨迹——部分单元在初期迅速断连，另一些单元的连通性则逐步下降。利用这类演化轨迹刻画社区疏散脆弱性。
- **结合社会经济属性。** 将动态路网特征与人口密度、收入等指标结合，并利用建筑轮廓与居住数据改进人口空间分配，估计受影响人口。

## 当前进展

- **火灾模拟。** 用 ELMFIRE 1.1（含 WUI 建筑模块）替换简化的径向火，输入为 LANDFIRE 地形与燃料、NLCD 树冠、Overture 建筑轮廓和 WindNinja 地形风。用两场真实火灾检验：1991 年 Tunnel 火 8 小时覆盖实际范围的 53%（第一小时蔓延偏慢）；ELMFIRE 自带的 2017 年 Tubbs 火算例 Jaccard 0.55，与程序自带结果一致。
- **脆弱性分析。** 由四个动态指标（Safety、Connectivity、Reliability、Efficiency）的 AUC 合成脆弱性 V，与 CAL FIRE 危险度 H、暴露人口 P 组成八类分区。H 与 V 仅中度相关（Spearman 约 0.5），P 与两者几乎无关；各方格呈连续分布，没有天然的类型划分。
- **敏感性与扩展。** 120 / 180 / 240 分钟时长、25 / 45 mph 风速、30–120 m 封路距离；道路容量清空时间、全路网安全目的地、邻格火外溢、全城随机点火。
- **保护措施。** 22 个目标方格、每格最多 10 条走廊（共 210 条），用未参与选线的火灾评估：在失去安全路线的居民中，只保护路段可恢复 2%，连同端点路口一起保护为 18%，清理走廊两侧 60 m 内燃料为 54%。
- **真实化火场与保险。** 按历史起火点密度和 8 次历史 Diablo 风事件的逐小时风场模拟 16,384 场火，按 1923–2025 年山区大火记录算出每栋建筑的年燃烧概率，并与按 ZIP 的房屋保费和 FAIR Plan 增长对比（`paper_draft/urban_results/realism/`）。

## 下一步目标

1. Diablo 情景的风速敏感性，包括把机场 10 m 测风换算到模型使用的 20 英尺高度，并给粗燃料湿度加入时间滞后。
2. 在全路网上开展考虑道路容量与出发时间分散的疏散流模拟，刻画出山干道的排队瓶颈。
3. 在火场中加入随时间变化的风场与建筑格树冠，并与 1991 年官方报告的火势推进图进行非调参比对。
4. 在具备城区蔓延时间记录的真实火灾（2018 Camp Fire，NIST 报告）上重复验证。
5. 将封路规则改为基于火强度阈值、缩短快照间隔，并在四个指标下补充随机路段对照。
6. 将断连时机、退化速度与功能保持时长构建为独立的过程指标。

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
