# 无火基线网络指标

覆盖 111 格。每格计算一次。

- [人口加权道路 Gini](gini/baseline_population_exit_gini.csv)。每个起点按人口贡献给去最近边界出口的最短时间路径。并列路线分摊贡献，道路零值计入 Gini。
- [人口加权删边鲁棒性 AUC](robustness/baseline_edge_robustness_auc.csv)。在严格格内有向路网按人口加权边介数、随机、边端点度数三种顺序删边。纵轴为最大人口强连通分量占初始总人口的比例。AUC 沿删边比例积分，计算不依赖出口。每格的压缩 CSV 保存逐点曲线，随机版含 20 次排列和均值。
