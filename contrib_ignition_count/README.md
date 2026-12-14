# How many ignitions per square are enough?

**V2 uses 10 ignitions per square. We tested 8, 10, 16, and 32 on the same 111 squares: 10 are enough for a rough ranking, but at least 16 are needed to consistently select the highest-risk 20% (23 squares); 10 are insufficient.** This demonstrates reproducibility, not that the selected squares truly face the greatest danger.

Method: score each square by the mean loss of its first K existing ignitions, bootstrap those K fires thousands of times, and check the ranking and top 23. The table reports the lower 10th percentile: overall ranking uses Spearman correlation (stable ≥0.90), and the top 23 use Jaccard overlap (stable ≥0.75).

| Ignitions per square K | Simplified fire: overall ranking | Simplified fire: top 23 | ELMFIRE: overall ranking | ELMFIRE: top 23 |
|---|---|---|---|---|
| 8 | 0.917 stable | 0.643 unstable | 0.843 unstable | 0.586 unstable |
| 10 (current V2) | 0.933 stable | 0.704 unstable | 0.871 unstable | 0.643 unstable |
| 16 | 0.964 stable | **0.769 stable** | 0.919 stable | 0.704 unstable |
| 32 | 0.985 stable | 0.840 stable | 0.958 stable | 0.704 unstable |

The simplified fire uses our fire model (6 m/min) and road network, rather than V2's circular fire. ELMFIRE uses the same ignitions with the uncalibrated ELMFIRE model. Loss is the proportion of a square's road nodes burned or disconnected at 120 minutes.

To reproduce: `pip install numpy pandas scipy pytest`, then run `python ignition_count_stability.py` (about 10 seconds) and `python -m pytest -q` in this folder. `fire_results/fires_120min.csv` contains one row per fire, with square IDs matching V2's `G1500_row_column`.

# 每个方格点火几次才够？

**V2 每格点 10 次火。我们在同一批 111 个方格上试了每格 8、10、16、32 次：只要把方格大致排个顺序，10 次够了；但要稳定选出最危险的前 20%（23 个方格），每格至少要 16 次，10 次不够。** 这说明结果可复现，不说明排出来的方格真的最危险。

方法：每个方格用已有的前 K 次点火的平均损失当得分，把这 K 次火随机重抽几千次，看排序和前 23 名变不变。下表是最差 10% 情形的数值：整体顺序用 Spearman 相关（稳 = 不低于 0.90），前 23 名名单用 Jaccard 重合度（稳 = 不低于 0.75）。

| 每格点火数 K | 简化火：整体顺序 | 简化火：前 23 名 | ELMFIRE：整体顺序 | ELMFIRE：前 23 名 |
|---|---|---|---|---|
| 8 | 0.917 稳 | 0.643 不稳 | 0.843 不稳 | 0.586 不稳 |
| 10（V2 现在） | 0.933 稳 | 0.704 不稳 | 0.871 不稳 | 0.643 不稳 |
| 16 | 0.964 稳 | **0.769 稳** | 0.919 稳 | 0.704 不稳 |
| 32 | 0.985 稳 | 0.840 稳 | 0.958 稳 | 0.704 不稳 |

简化火是我们自己的火模型（每分钟蔓延 6 米）加我们的路网，不是 V2 的圆形火；ELMFIRE 是同样的点火换成 ELMFIRE（未校准）。损失是方格自己的道路节点里被烧到或被切断的比例，取 120 分钟。

复跑：`pip install numpy pandas scipy pytest`，然后在本文件夹里 `python ignition_count_stability.py`（约 10 秒）和 `python -m pytest -q`。`fire_results/fires_120min.csv` 是每场火一行的结果（方格编号与 V2 的 `G1500_行_列` 一致）。

