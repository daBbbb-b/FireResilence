# Corrected text for `contrib_priority_mitigation/README.md`

Purpose: replace the opening conclusion and Section 3 in the pushed `contrib_priority_mitigation/README.md`. Sections 1 and 2 and “Reproduce” remain unchanged. This file proposes replacement text; it does not directly modify the original.

Reason: the original states that protecting 10 selected road segments reduces loss by about half. Subsequent checks (L5-SENS-016, 2026-11-03) show that most of this effect comes from also protecting the residential origin junctions at segment endpoints. Protecting only segments while allowing junctions to burn produces about one quarter of that effect. Source: `paper_draft/inputs/mitigation/heldout_fires_by_radius.csv`, recalculated in Section 5 of `notebooks/paper_draft_results.ipynb`.

---

## Replacement opening conclusion

**ELMFIRE simulations place the highest-risk squares in the sparsely populated hills, while most affected residents are in densely populated foothill areas. Across 22 target squares, clearing vegetation within 60 m of both sides of 10 road segments reduces simulated loss by more than half. Protecting only those segments reduces loss by about one fifth, because most losses result from fire directly reaching residential origin junctions.**

## Replacement Section 3

## 3. Mitigation: 60 m roadside clearance works; road-only protection has limited effects

The study selects 22 target squares (12 with highest risk and 12 with most expected affected residents, with two overlapping), with a budget of 10 segments per square. Selection uses the first 16 ignitions; evaluation uses the other 16 held-out ignitions. Loss is the proportion of road nodes within a square burned or disconnected from all exits.

“Protecting a road” has two implementations with substantially different results:

- **Including junctions:** the segment and both endpoint junctions cannot close due to fire, also protecting some residential origins.
- **Road only:** the segment remains passable, but its endpoint junctions can still close due to fire, representing road reinforcement alone.

| Measure | 12 high-risk squares (baseline loss 14.7%) | 12 most-affected-population squares (baseline loss 4.5%) | All 22 squares (baseline loss 8.9%) | Fewer affected residents across 22 squares |
|---|---|---|---|---|
| Protect 10 selected segments, including junctions | Reduction of 10.0 percentage points | 2.3 | 6.2 (4.9–7.4) | 2,014 (of 2,947) |
| Protect 10 selected segments, roads only | 3.0 | 0.5 | 1.7 (1.0–2.6) | 314 |
| Protect 10 random segments, including junctions | 7.9 | 1.0 | 4.7 (3.5–5.9) | 1,232 |
| Protect 10 random segments, roads only | 2.5 | 0.2 | 1.4 (0.7–2.2) | 179 |
| Clear 60 m on both sides of these 10 segments | 8.8 | 2.5 | 5.4 (4.3–6.6) | 1,877 |
| Clear 30 m on both sides | 0.4 | 0.5 | 0.3 (0.0–0.6) | 214 |

Parentheses show 95% intervals from 2,000 ignition bootstrap resamples within each square.

- **Junction protection accounts for 72% of the effect of the junction-inclusive measure** (84% by affected residents). Road-only protection reduces total loss across 22 squares by about one fifth, because most loss comes from burned origins rather than severed road segments.
- Selected corridors still outperform random roads, particularly in populated squares (0.5 versus 0.2 percentage points for road-only protection).
- Clearing 60 m performs similarly to junction-inclusive protection and works by reducing the burned footprint, without assuming immune junctions.
- Clearing 30 m has limited effects because roads close when fire reaches within 60 m, leaving the 30–60 m band combustible. With a 30 m closure rule, 30 m clearance reduces loss by 3.5 percentage points. Effective clearance width therefore depends on the closure-contact distance.
- Both measures compare 10 road segments without costing: 60 m clearance requires treating 59 hectares in one hill square, versus mostly less than 6 hectares in populated squares.

Reevaluation using V4's four evacuation indicators (square-boundary exits and EPA population) yields the same conclusion: across 22 squares, junction-inclusive protection reduces vulnerability by 63%, road-only protection by 28%, 60 m clearance by 55%, and 30 m clearance by 4%. See `paper_draft/extension_results/mitigation_*_fires.csv`.

Vegetation area explains about half of the square ranking. The remainder is stable under resampling and across both fire models, but attribution to network structure versus vegetation locations relative to roads remains unresolved.

## Add to “Limitations”

- The two definitions of road protection differ substantially. State which is used when citing results; junction-inclusive protection cannot be interpreted directly as road reinforcement.

# `contrib_priority_mitigation/README.md` 的修正文本

用途：替换已推送的 `contrib_priority_mitigation/README.md` 中的开头结论和第 3 节。第 1、2 节和“复跑”保持不变。本文件为建议替换文本，未直接改动原文件。

修正原因：原文表述为“保护挑出的 10 段路能把损失降一半左右”。后续核查（L5-SENS-016，2026-11-03）表明，该效果主要来自同时保护了路段两端的居民出发路口；仅保护路段、允许路口燃烧时，效果约为四分之一。数据来源：`paper_draft/inputs/mitigation/heldout_fires_by_radius.csv`，由 `notebooks/paper_draft_results.ipynb` 第 5 节复算。

---

## 替换开头的结论段

**基于 ELMFIRE 模拟结果，火灾风险最高的方格集中在山上，人口较少；受影响居民主要分布在山脚人口密集区。在 22 个目标方格中，清理 10 段路两侧 60 米内的植被可将模拟损失降低一半以上；仅保护这 10 段路本身只能降低约五分之一，因为多数损失来自火势直接烧到居民出发路口。**

## 替换第 3 节

## 3. 减灾：清理路边 60 米有效，仅保护道路效果有限

研究选取 22 个目标方格（风险最高 12 格与预计受影响人数最多 12 格，重合 2 格），每格预算 10 段路。选线使用每格前 16 次点火，评估使用未参与选线的后 16 次点火。损失定义为方格内被烧到或与全部出口断开的道路节点比例。

“保护一段路”包含两种实现口径，结果差异显著：

- **连路口一起保护**：路段及其两端路口均不会被火关闭，相当于同时保护了部分居民出发点。
- **只保护道路**：路段保持通行，但两端路口仍可被火关闭，反映道路加固本身的效果。

| 方案 | 高风险 12 格（原损失 14.7%） | 人最多 12 格（原损失 4.5%） | 22 格合计（原损失 8.9%） | 22 格合计少受影响 |
|---|---|---|---|---|
| 保护挑出的 10 段路，连路口 | 减少 10.0 个百分点 | 2.3 | 6.2（4.9 到 7.4） | 2,014 人（共 2,947） |
| 保护挑出的 10 段路，只保护道路 | 3.0 | 0.5 | 1.7（1.0 到 2.6） | 314 人 |
| 随便选 10 段路，连路口 | 7.9 | 1.0 | 4.7（3.5 到 5.9） | 1,232 人 |
| 随便选 10 段路，只保护道路 | 2.5 | 0.2 | 1.4（0.7 到 2.2） | 179 人 |
| 清理这 10 段路两侧 60 米 | 8.8 | 2.5 | 5.4（4.3 到 6.6） | 1,877 人 |
| 清理两侧 30 米 | 0.4 | 0.5 | 0.3（0.0 到 0.6） | 214 人 |

括号内为每格点火重抽 2,000 次得到的 95% 区间。

- **“连路口”方案的效果有 72% 来自路口**（按人数计为 84%）。仅保护道路时，22 格合计减少约五分之一损失，因为多数损失源于火势烧到出发点而非路段切断。
- 优选走廊仍优于随机选路，在人口密集方格更明显（仅保护道路时为 0.5 对 0.2 个百分点）。
- 清理 60 米植被的效果接近“连路口”方案，且通过实际缩减过火范围生效，不依赖路口免疫假设。
- 清理 30 米效果有限，是因为封路规则设定为道路 60 米内着火即断路，30 到 60 米带仍可燃烧；将封路规则改为 30 米时，清理 30 米可减少 3.5 个百分点。因此有效清理宽度取决于封路接触距离参数。
- 两种方案均按“10 段路”对比，未纳入成本核算：山地单格清理 60 米需处理 59 公顷，人口密集方格大多不足 6 公顷。

采用 V4 四个疏散指标（方格边界出口、EPA 人口）复评同类方案，结论一致：22 格合计中，连路口保护降低 63% 脆弱性，仅保护道路降低 28%，清理 60 米降低 55%，清理 30 米降低 4%。结果表见 `paper_draft/extension_results/mitigation_*_fires.csv`。

此外，方格排序约一半可由植被面积解释，其余部分在重抽样与两种火模型下均保持稳定，但其归因于路网结构还是植被相对道路的位置尚待进一步区分。

## 在“限制”里增加一条

- “保护道路”的两种口径差异显著，引用结果时需明确区分，连路口保护的数值不可直接视作道路加固效果。

