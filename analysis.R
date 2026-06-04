# =============================================================
# nhanes_dietary_mortality_survival.R
# =============================================================
# 研究问题：膳食 omega-6:omega-3 比例能否预测长期全因死亡？
# 数据来源：NHANES 2003-2004 + CDC Linked Mortality (2019 release)
# 
# 这是 R 版本 —— 用的是你目标 PI (Koh/Chong/Falk) 实验室的标准工具：
#   haven     → 读 .xpt 文件
#   dplyr     → 数据清洗（相当于 Python 的 pandas）
#   survival  → Cox 回归（R 的王牌生存分析包）
#   survminer → 画 Kaplan-Meier 曲线（漂亮的发表级图）
# =============================================================

# --- 第 0 步：安装 + 加载包 ---
# 第一次跑需要安装（去掉注释运行一次）：
# install.packages(c("haven", "dplyr", "survival", "survminer"))

library(haven)       # 读 SAS .xpt 文件
library(dplyr)       # 数据操作（管道符 %>%）
library(survival)    # Cox 回归 + 生存对象
library(survminer)   # 画 KM 曲线

# --- 第 1 步：下载数据 ---
# NHANES 2003-2004 数据文件
nhanes_base <- "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2003/DataFiles/"
if (!file.exists("DEMO_C.xpt")) download.file(paste0(nhanes_base, "DEMO_C.xpt"), "DEMO_C.xpt", mode = "wb")
if (!file.exists("DR1TOT_C.xpt")) download.file(paste0(nhanes_base, "DR1TOT_C.xpt"), "DR1TOT_C.xpt", mode = "wb")

# 死亡随访数据
mort_url <- "https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/NHANES_2003_2004_MORT_2019_PUBLIC.dat"
if (!file.exists("MORT_2003_2004.dat")) download.file(mort_url, "MORT_2003_2004.dat")

cat("✅ 数据就绪\n")

# --- 第 2 步：读取数据 ---
demo <- read_xpt("DEMO_C.xpt") %>% select(SEQN, RIDAGEYR, RIAGENDR)
diet <- read_xpt("DR1TOT_C.xpt") %>% select(SEQN, DR1TP182, DR1TP183, DR1TP184, DR1TP204, DR1TP205, DR1TP225, DR1TP226)

# 死亡数据 = 固定宽度格式
mort <- read.fwf("MORT_2003_2004.dat",
                 widths = c(14, 1, 1, 3, 1, 1, 1, 4, 8, 8, 3, 3),
                 col.names = c("SEQN", "ELIGSTAT", "MORTSTAT", "UCOD_LEADING",
                               "DIABETES", "HYPER_FL", "DODQTR", "DODYEAR",
                               "WGT_NEW", "SA_WGT_NEW", "PERMTH_INT", "PERMTH_EXM"),
                 na.strings = c(".", "..", "..."))

# --- 第 3 步：合并 + 计算变量 ---
df <- demo %>%
  inner_join(diet, by = "SEQN") %>%
  inner_join(mort, by = "SEQN") %>%
  filter(RIDAGEYR >= 18, ELIGSTAT == 1, !is.na(PERMTH_INT)) %>%
  mutate(
    omega3 = DR1TP183 + DR1TP184 + DR1TP205 + DR1TP225 + DR1TP226,
    omega6 = DR1TP182 + DR1TP204,
    n6n3 = ifelse(omega3 > 0, omega6 / omega3, NA),
    died = as.integer(MORTSTAT == 1),
    followup_yrs = PERMTH_INT / 12,
    female = as.integer(RIAGENDR == 2),
    age = RIDAGEYR
  ) %>%
  filter(!is.na(n6n3), n6n3 > 0, n6n3 < 50, followup_yrs > 0)

cat(sprintf("分析样本: n = %d\n", nrow(df)))
cat(sprintf("死亡人数: %d (%.1f%%)\n", sum(df$died), mean(df$died) * 100))
cat(sprintf("中位随访: %.1f 年\n", median(df$followup_yrs)))

# --- 第 4 步：Cox 比例风险模型 ---
# Surv(time, event) 创建生存对象
# coxph() 拟合 Cox 回归
cox_model <- coxph(Surv(followup_yrs, died) ~ n6n3 + age + female, data = df)
cat("\n===== Cox 比例风险模型 =====\n")
print(summary(cox_model))

# --- 第 5 步：Kaplan-Meier 生存曲线 ---
# 按 n6:n3 比例分三组
df$ratio_group <- cut(df$n6n3,
                      breaks = quantile(df$n6n3, probs = c(0, 1/3, 2/3, 1)),
                      labels = c("Low (most omega-3)", "Medium", "High (most omega-6)"),
                      include.lowest = TRUE)

# 拟合 KM 模型
km_fit <- survfit(Surv(followup_yrs, died) ~ ratio_group, data = df)

# 画图 —— survminer 的 ggsurvplot 出发表级图
p <- ggsurvplot(
  km_fit,
  data = df,
  palette = c("#2ecc71", "#f39c12", "#e74c3c"),
  pval = TRUE,              # 显示 log-rank p 值
  conf.int = TRUE,          # 显示置信区间
  risk.table = TRUE,        # 底部显示风险表
  xlab = "Years of Follow-up",
  ylab = "Survival Probability",
  title = "Kaplan-Meier Survival by Dietary n-6/n-3 Ratio\nNHANES 2003-2004, ~16-year follow-up",
  legend.title = "Dietary n-6/n-3 Ratio",
  ggtheme = theme_minimal()
)

# 保存图片
ggsave("mortality_survival_result_R.png", print(p), width = 10, height = 7, dpi = 150)
cat("\n✅ 图表已保存: mortality_survival_result_R.png\n")

cat("
====================================
🎯 R 版生存分析完成！
====================================
这个脚本用了你目标 PI 实验室的标准工具：
  survival::coxph()     → Cox 回归
  survminer::ggsurvplot → KM 曲线（发表级）
  haven::read_xpt()     → 读 NHANES .xpt

船长看到你的 GitHub 上有 R + survival + survminer = '自己人'
")
