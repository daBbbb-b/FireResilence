# Where to prioritize and which measures to use

**ELMFIRE simulations place the highest-risk squares in the sparsely populated hills, while most affected residents are in densely populated foothill squares. In these squares, protecting 10 road segments selected using fire simulations, or clearing vegetation within 60 m of both sides, reduces simulated loss by about half; selecting roads performs more than twice as well as random selection.** These are model results and have not been validated against real fires.

## 1. Three tiers give stable groups

With too few ignitions, the highest-risk 20% list changes with ignition locations; even 32 ELMFIRE ignitions are insufficient (see `../contrib_ignition_count/`). Three loss tiers—below 1%, 1%–5%, and above 5%—are stable with 10 simplified-fire ignitions or 32 ELMFIRE ignitions per square. The following uses ELMFIRE with 32 ignitions per square.

## 2. Risk times population: prioritize the foothills

Population is allocated to squares by the area of census block groups in the two cities. The median (2,366 residents) separates high and low population. Of the 15 squares with losses above 5%, 14 have low population.

| Group | Squares | Residents | Share of expected affected population |
|---|---|---|---|
| P1 High risk, high population | 1 | 2,655 | 2% |
| P2 High risk and low population, or medium risk and high population | 31 | 135,000 | 56% |
| P3 Medium risk, low population | 25 | 18,000 | 6% |
| P4 Low risk | 54 | 404,000 | 36% |

Expected affected population equals square loss times population. The two hill squares with the highest loss have losses of 16%–17% but only about 1,500 residents each. Foothill squares have losses of 1.6%–3% but about 10,000 residents each, so they account for more affected people. Under ignition resampling, 88% of squares retain their group in over 80% of resamples. Simplified fires give the same qualitative conclusion. See `priority_groups_map.png`; dashed outlines mark squares prone to changing groups.

## 3. Mitigation: protect selected roads or clear 60 m along roadsides

We selected 22 target squares: the 12 with highest risk and the 12 with most expected affected residents, with two overlapping. The budget is 10 segments per square. Selection uses the first 16 ignitions; evaluation uses the other 16 held-out ignitions.

| Measure | 12 high-risk squares (baseline loss 14.7%) | 12 most-affected-population squares (baseline loss 4.5%) | Fewer affected residents across 22 squares |
|---|---|---|---|
| Protect 10 selected segments | Reduction of 10.0 percentage points | Reduction of 2.3 | 2,014 (of 2,947) |
| Select 10 segments at random | 7.9 | 1.0 | 1,232 |
| Clear 60 m on both sides of these 10 segments | 8.8 | 2.5 | 1,877 |
| Clear 30 m on both sides | 0.4 | 0.5 | 214 |

- Densely populated squares have many roads, so choosing the right segments matters. Hill squares have few roads: 10 segments cover almost all roads exposed to fire, so random selection performs similarly.
- Clearing 30 m has little effect mainly because of our rule: a burning cell within 60 m closes a road, and the 30–60 m band can still burn. This does not show that 30 m clearance is ineffective in reality.
- Both measures are compared using 10 segments, without comparing costs. Clearing 60 m in one hill square requires treating 59 hectares; most populous squares require less than 6 hectares because roadsides are already occupied by buildings.

Vegetation area explains only about half of the square ranking. The remaining component is stable under resampling and consistent across the two fire models. Whether it reflects the road network itself or vegetation locations relative to roads remains unresolved.

## Limitations

- No validation against real fires. ELMFIRE is uncalibrated, wind speed and direction are fixed, and the horizon is two hours.
- Road closure means fire within 60 m, rather than observed passability or evacuation duration.
- Both measures are idealized: protected roads never close, and cleared cells never burn.

## Reproduce

Run `python priority_and_mitigation.py` (a few seconds; requires only numpy and pandas) and `python -m pytest -q` in this folder. Data in `fire_results/`:

- `squares.csv`: population, loss, risk tier, and group for each square;
- `mitigation_heldout.csv`: loss under each measure for each held-out fire;
- `targets.csv`: target squares and selected segments, identified by OSM junction IDs.

Full code from downloading data through road selection and ELMFIRE reruns is in `code/`; see `code/README.md` for the execution order. Its data—processed inputs and outputs from over 10,000 ELMFIRE fires—are in the team's Drive CEE263H folder, under `old_versions/`: `rekindle_elmfire_line_data_2026-11-03.zip` (59 MB, https://drive.google.com/file/d/1laTVBRLAZHdf_oIZes10tkUqwksFQUsy/view).

# 该优先哪里，用什么办法

**用 ELMFIRE 的模拟结果算下来，风险最高的方格在山上，但那里人很少；受影响的人主要在山脚人多的方格。在这些方格里，按火的模拟结果挑出 10 段路去保护，或者清理这些路两侧 60 米内的植被，模拟损失能降一半左右；挑路的效果比随便选好一倍多。** 这些都是模型结果，还没有用真实火灾验证过。

## 1. 分 3 档才稳

每格点火次数不够时，"最危险前 20%"的名单会跟着点火位置变，ELMFIRE 点到 32 次也不稳（见 `../contrib_ignition_count/`）。改成按损失分 3 档（低于 1%、1% 到 5%、5% 以上）就稳了：简化火每格 10 次，ELMFIRE 每格 32 次。下面都用 ELMFIRE、每格 32 次。

## 2. 风险乘人口：优先山脚

人口按两市普查小区的面积分到方格，以中位数（2,366 人）分成"人多"和"人少"。损失在 5% 以上的 15 个方格里，有 14 个人少。

| 分组 | 方格数 | 居民 | 预计受影响人数占比 |
|---|---|---|---|
| P1 高风险、人多 | 1 | 2,655 | 2% |
| P2 高风险人少，或中风险人多 | 31 | 13.5 万 | 56% |
| P3 中风险、人少 | 25 | 1.8 万 | 6% |
| P4 低风险 | 54 | 40.4 万 | 36% |

预计受影响人数等于方格损失乘以人口。按这个算，损失最高的两个山上方格损失 16% 到 17%，但每格只住 1,500 人左右；山脚方格损失只有 1.6% 到 3%，但每格住一万人上下，所以后者占大头。重抽点火时，88% 的方格在八成以上的重抽里留在原组。简化火的结论方向相同。地图见 `priority_groups_map.png`，虚线框是重抽后容易换组的方格。

## 3. 减灾：保护挑出的路，或清理路边 60 米

选了 22 个目标方格：风险最高的 12 个，加上预计受影响人数最多的 12 个，有 2 个重合。每格预算 10 段路。挑路只用每格前 16 次点火，效果用没参与挑路的后 16 次点火来量。

| 方案 | 高风险 12 格（原损失 14.7%） | 人最多 12 格（原损失 4.5%） | 22 格合计少受影响 |
|---|---|---|---|
| 保护挑出的 10 段路 | 减少 10.0 个百分点 | 减少 2.3 | 2,014 人（共 2,947） |
| 随便选 10 段路 | 7.9 | 1.0 | 1,232 |
| 清理这 10 段路两侧 60 米 | 8.8 | 2.5 | 1,877 |
| 清理两侧 30 米 | 0.4 | 0.5 | 214 |

- 人多的方格路多，挑对路段很关键。山上方格路少，10 段几乎就是全部会被火波及的路，所以随便选也差不多。
- 清理 30 米几乎没用，主要是因为我们的判断规则：道路 60 米内有格子着火就算断，30 到 60 米那一圈照样能烧。这不说明现实中清理 30 米没用。
- 两种方案都按"10 段路"比，没有比成本。在一个山上方格，清理 60 米要清 59 公顷；在人多的方格，大多不到 6 公顷，因为路边本来就是房子。

另外，方格的排序只有一半左右能用植被面积解释，剩下的部分重抽后也稳，两种火模型一致。但它是路网本身的作用，还是植被相对道路位置的作用，目前还分不清。

## 限制

- 没有用真实火灾验证。ELMFIRE 没有校准，风向风速固定，只看 2 小时。
- "道路断了"是按 60 米内着火判断的，不是实际能不能通行或疏散要多久。
- 两种方案都是理想化的：保护的路永远不断，清理过的格子永远不着火。

## 复跑

在本文件夹里运行 `python priority_and_mitigation.py`（几秒钟，只需要 numpy 和 pandas）和 `python -m pytest -q`。数据在 `fire_results/`：

- `squares.csv`：每个方格的人口、损失、风险档和分组；
- `mitigation_heldout.csv`：每场留出火在各方案下的损失；
- `targets.csv`：目标方格，以及挑出的路段（用 OSM 路口编号表示）。

从下载数据到挑路、重跑 ELMFIRE 的完整代码在 `code/`，运行顺序见 `code/README.md`。它要用的数据（处理后的输入、1 万多场 ELMFIRE 火的结果）在小组 Drive 的 CEE263H 文件夹的 `old_versions/` 里：`rekindle_elmfire_line_data_2026-11-03.zip`（59 MB，https://drive.google.com/file/d/1laTVBRLAZHdf_oIZes10tkUqwksFQUsy/view ）。

