# NHANES n-6/n-3 Fatty Acid Ratio and All-Cause Mortality

使用 NHANES 2003-2004 数据分析膳食 omega-6 / omega-3 比例与长期全因死亡风险的关系。

### 项目目标
- 探索膳食 n-6:n-3 脂肪酸比例是否影响全因死亡率
- 使用 Cox 比例风险模型和 Kaplan-Meier 生存曲线
- 符合流行病学研究标准流程

### 数据来源
- NHANES 2003-2004 (膳食 + 人口学)
- CDC Linked Mortality File (2019 release)

### 技术栈
- R + haven + dplyr + survival + survminer

### 如何运行
```r
# 在 RStudio 中直接运行
source("analysis.R")
