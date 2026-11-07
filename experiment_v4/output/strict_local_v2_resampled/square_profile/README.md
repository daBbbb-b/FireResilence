# 综合地图和稳定性

[综合地图](../../../visualizations/final_result/all_twelve_indicators_map.png) 使用四项动态 AUC、四项基线或外部属性、暴露人口、脆弱性、综合分和八类分区。

脆弱性为 1 减四项 AUC 的等权平均。暴露人口除以全样本最大值。综合分为 CAL FIRE 风险、归一化暴露和脆弱性的乘积，地图展示值再除以综合分最大值。八类按三维均值分高低，等于阈值归高。涉及 Efficiency 时有一格留空。

稳定性沿用合作者的配对重抽思路。每格前 8、10、16、32、64 场分别对应 4、5、8、16、32 对风况。每档重抽 2,000 次并与同档原始排序比较。报告 Spearman 和前 23 名 Jaccard 的第 10 百分位，阈值分别为 0.90 和 0.75。疏散 AUC 取最低 23 格，其他连续风险结果取最高 23 格。分类使用固定的全样本均值阈值，报告类别保持率。重复场次不能提供新的独立火灾信息。

- [逐格得分和类别](square_composite_scores.csv)
- [均值阈值](composite_thresholds.csv)
- [排序稳定性](bootstrap_indicator_stability.csv)
- [类别保持率](bootstrap_class_stability.csv)
- [稳定性曲线](../../../visualizations/final_result/bootstrap_indicator_stability.png)
