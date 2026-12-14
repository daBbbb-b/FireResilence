# EPA population allocation

`node_population.csv` allocates EPA 30 m raster population by the overlap between pixels and nearest-node regions. `grid_population_audit.csv` records total population and conservation errors for each square. Allocation covers 111 squares. The baseline-unreachable diagnostics in the table use earlier regional routing to identify isolated roads. Final dynamic indicators recalculate reachability using strictly internal road networks.

# EPA 人口分配

`node_population.csv` 为 EPA 30 m 栅格人口按像素与最近节点区域交叠面积分配的结果。`grid_population_audit.csv` 逐格记录人口总量与守恒误差。分配覆盖 111 格。表中的基线不可达诊断使用早期区域寻路，用于检查孤立道路。最终动态指标重新按严格格内路网判断可达性。

