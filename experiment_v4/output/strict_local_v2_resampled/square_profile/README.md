# Composite maps and stability

The [composite map](../../../visualizations/final_result/all_twelve_indicators_map.png) shows four dynamic AUCs, four baseline or external attributes, exposed population, vulnerability, the composite score, and eight classes.

Vulnerability is one minus the equally weighted mean of the four AUCs. Exposed population is divided by the sample maximum. The composite score multiplies CAL FIRE hazard, normalized exposure, and vulnerability; displayed map values are additionally divided by the maximum composite score. The eight classes split each of the three dimensions at its mean, with equality assigned to the high group. One square is blank wherever Efficiency is required.

Stability follows the collaborator's paired bootstrap approach. The first 8, 10, 16, 32, and 64 fires per square correspond to 4, 5, 8, 16, and 32 wind-scenario pairs. Each level is resampled 2,000 times and compared with its original ranking. The reported statistics are the 10th percentiles of Spearman correlation and top-23 Jaccard overlap, with thresholds of 0.90 and 0.75. Evacuation AUCs use the lowest 23 squares; other continuous risk results use the highest 23. Classification uses fixed full-sample mean thresholds and reports class retention. Repeated scenarios provide no new independent fire information.

- [Scores and classes by square](square_composite_scores.csv)
- [Mean thresholds](composite_thresholds.csv)
- [Ranking stability](bootstrap_indicator_stability.csv)
- [Class retention](bootstrap_class_stability.csv)
- [Stability curves](../../../visualizations/final_result/bootstrap_indicator_stability.png)

# 综合地图和稳定性

[综合地图](../../../visualizations/final_result/all_twelve_indicators_map.png) 使用四项动态 AUC、四项基线或外部属性、暴露人口、脆弱性、综合分和八类分区。

脆弱性为 1 减四项 AUC 的等权平均。暴露人口除以全样本最大值。综合分为 CAL FIRE 风险、归一化暴露和脆弱性的乘积，地图展示值再除以综合分最大值。八类按三维均值分高低，等于阈值归高。涉及 Efficiency 时有一格留空。

稳定性沿用合作者的配对重抽思路。每格前 8、10、16、32、64 场分别对应 4、5、8、16、32 对风况。每档重抽 2,000 次并与同档原始排序比较。报告 Spearman 和前 23 名 Jaccard 的第 10 百分位，阈值分别为 0.90 和 0.75。疏散 AUC 取最低 23 格，其他连续风险结果取最高 23 格。分类使用固定的全样本均值阈值，报告类别保持率。重复场次不能提供新的独立火灾信息。

- [逐格得分和类别](square_composite_scores.csv)
- [均值阈值](composite_thresholds.csv)
- [排序稳定性](bootstrap_indicator_stability.csv)
- [类别保持率](bootstrap_class_stability.csv)
- [稳定性曲线](../../../visualizations/final_result/bootstrap_indicator_stability.png)

