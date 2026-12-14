# Dynamic evacuation indicators

Each `G1500_*.csv` contains 832 rows per square. Each fire is recorded at 0, 10, …, 120 minutes. Vehicles reroute only within the square and finish upon reaching a virtual boundary exit along directed roads. Roads and nodes use the 60 m contact criterion; exit prefixes inherit their original edge's closure time.

- Safety is the fraction of origins that can depart now and reach any exit before closures along the route.
- Connectivity is the fraction of origin–exit pairs reachable without fire that remain connected.
- Reliability averages, across origins, the ratio of baseline fastest-exit travel time to current fastest-exit travel time; disconnected origins contribute zero.
- Efficiency fixes OD demand allocated using origin population and baseline travel times, and expresses the current sum of demand divided by travel time relative to the no-fire baseline.

`ignition_draws.csv` records each sample's original ignition ID; Diablo and onshore scenarios are reused as pairs. `missing_fires.csv` records the 828 fire files missing before resampling. `square_auc.csv` first averages 64 fires at each time within each square, then applies trapezoidal integration divided by 120. Efficiency is blank for one square because its baseline denominator is zero.

# 动态疏散指标

`G1500_*.csv` 每格 832 行。每场火在 0、10、…、120 分钟记录一次。车辆只在格内换路，沿有向道路驶到虚拟边界出口即结束。道路和节点沿用 60 m 接触判据，出口前缀继承原边封闭时刻。

- Safety 是当前出发能赶在途中封闭前抵达任一出口的起点比例。
- Connectivity 是无火时可达的起点–出口对中当前仍连通的比例。
- Reliability 是基线最快出口用时与当前最快用时之比的起点平均，断连记零。
- Efficiency 固定按起点人口和基线用时分配的 OD 需求，计算当前需求除以用时之和相对无火基线的比值。

`ignition_draws.csv` 记录各样本使用的原始点火编号，Diablo 与 onshore 整对复用。`missing_fires.csv` 记录补抽前缺少的 828 份火场文件。`square_auc.csv` 先在格内逐时刻平均 64 场，再用梯形积分除以 120。Efficiency 有一格因基线分母为零留空。

