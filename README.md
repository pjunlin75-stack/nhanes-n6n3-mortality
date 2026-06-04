# NHANES n-6/n-3 Fatty Acid Ratio and All-Cause Mortality

使用 NHANES 2003-2004 数据分析膳食 **omega-6 / omega-3** 比例与长期全因死亡风险的关系。

![Survival Curves by n-6/n-3 Ratio](mortality_survival_result.png)

### 项目目标
- 探究膳食 omega-6 与 omega-3 脂肪酸的比例是否影响长期全因死亡率
- 使用生存分析方法（Cox 回归 + Kaplan-Meier 曲线）

### 数据来源
- **NHANES 2003-2004**（膳食摄入 + 人口学信息）
- **CDC Linked Mortality File**（2019 版，随访至 2019 年）

### 主要方法
- 数据处理：`haven` + `dplyr`
- 生存分析：`survival` 包（Cox 比例风险模型）
- 可视化：`survminer`（发表级 Kaplan-Meier 曲线）

### 如何复现
```r
# 在 RStudio 中直接运行
source("nhanes_dietary_mortality_survival.R")
