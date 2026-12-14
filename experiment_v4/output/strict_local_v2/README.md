# Network indicators for the no-fire baseline

Covers 111 squares, calculated once per square.

- [Population-weighted road Gini](gini/baseline_population_exit_gini.csv). Each origin contributes its population to the shortest-time route to its nearest boundary exit. Tied routes share the contribution; unused roads with zero contribution are included in Gini.
- [Population-weighted edge-removal robustness AUC](robustness/baseline_edge_robustness_auc.csv). Edges in the strictly internal directed network are removed in three orders: population-weighted edge betweenness, random, and edge-endpoint degree. The vertical axis is the population of the largest strongly connected component divided by initial total population. AUC is integrated over the removed-edge fraction and does not depend on exits. Each square's compressed CSV stores the full curve; the random variant includes 20 permutations and their mean.

# 无火基线网络指标

覆盖 111 格。每格计算一次。

- [人口加权道路 Gini](gini/baseline_population_exit_gini.csv)。每个起点按人口贡献给去最近边界出口的最短时间路径。并列路线分摊贡献，道路零值计入 Gini。
- [人口加权删边鲁棒性 AUC](robustness/baseline_edge_robustness_auc.csv)。在严格格内有向路网按人口加权边介数、随机、边端点度数三种顺序删边。纵轴为最大人口强连通分量占初始总人口的比例。AUC 沿删边比例积分，计算不依赖出口。每格的压缩 CSV 保存逐点曲线，随机版含 20 次排列和均值。

