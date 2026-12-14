# Population, fire hazard, and exposure

EPA EnviroAtlas 2020 v1.1 provides the 30 m population raster; the project stores a local Berkeley–Oakland GeoTIFF. Square population density is the raster population clipped by overlap area divided by square area. Node population is assigned using nearest-road-node regions within each square, splitting pixels by overlap area when they cross regions.

CAL FIRE uses LRA 2025 and SRA 2024. Very High, High, Moderate, and other classes receive weights of 1, 0.67, 0.33, and 0. Overlaps use the higher class, then weights are averaged over the full square area.

Exposed population uses the overlap between the burned footprint within the square at minute 120 and EPA population pixels. Maps show the mean of 64 scenario samples. Here, exposure means residential locations covered by the simulated fire footprint.

- [Population checks and node population by square](../square_origin_population)
- [Exposed population and burned area by fire](square_profile/exposed_population_by_fire.csv)
- [Square attributes and AUC](square_profile/square_indicators.csv)

# 人口、火灾危险与暴露

EPA EnviroAtlas 2020 v1.1 提供 30 m 人口栅格，项目保存 Berkeley–Oakland 局部 GeoTIFF。方格人口密度为按面积裁入本格的栅格人口除以格面积。节点人口按本格最近道路节点的区域分配，像素跨区域时按交叠面积拆分。

CAL FIRE 使用 LRA 2025 和 SRA 2024。极高、高、中、其他分别计 1、0.67、0.33、0。重叠处取较高等级，再按整格面积加权。

暴露人口取第 120 分钟本格内已烧到的范围与 EPA 人口像素的交叠面积。地图使用 64 个场次样本的平均值。此处表示居住位置被模拟火场覆盖。

- [逐格人口核对与节点人口](../square_origin_population)
- [逐场暴露人口与烧到面积](square_profile/exposed_population_by_fire.csv)
- [逐格属性和 AUC](square_profile/square_indicators.csv)

