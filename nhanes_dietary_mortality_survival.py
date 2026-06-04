"""
nhanes_dietary_mortality_survival.py
=====================================
研究问题：膳食 omega-6:omega-3 比例能否预测长期全因死亡？
数据来源：NHANES 2003-2004 + CDC Linked Mortality (2019 release, ~16年随访)
方法：Cox 比例风险模型 + Kaplan-Meier 生存曲线

=== 这是你的 L2 升级 ===
  从"横截面关联"升级到"纵向生存分析"
  从"某时间点的相关"升级到"预测谁会死"
================================
"""

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test
import urllib.request, ssl, os

# ============================================================
# 第 1 步：下载数据
# ============================================================
ssl._create_default_https_context = ssl._create_unverified_context
req = lambda u: urllib.request.Request(u, headers={"User-Agent": "Mozilla/5.0"})

# NHANES 2003-2004 (cycle C)
nhanes_base = "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2003/DataFiles/"
for f in ["DEMO_C.xpt", "DR1TOT_C.xpt"]:
    if not os.path.exists(f):
        print(f"下载 {f} ...")
        with urllib.request.urlopen(req(nhanes_base + f), timeout=60) as r, open(f, "wb") as out:
            out.write(r.read())

# 死亡随访数据（CDC 公开链接）
mort_url = "https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/NHANES_2003_2004_MORT_2019_PUBLIC.dat"
if not os.path.exists("MORT_2003_2004.dat"):
    print("下载死亡随访数据 ...")
    with urllib.request.urlopen(req(mort_url), timeout=60) as r, open("MORT_2003_2004.dat", "wb") as out:
        out.write(r.read())

print("✅ 数据就绪")

# ============================================================
# 第 2 步：读取 + 解析
# ============================================================
# 人口学
demo = pd.read_sas("DEMO_C.xpt")[["SEQN", "RIDAGEYR", "RIAGENDR"]]

# 膳食（脂肪酸）
diet = pd.read_sas("DR1TOT_C.xpt")[[
    "SEQN", "DR1TP182", "DR1TP183", "DR1TP184",
    "DR1TP204", "DR1TP205", "DR1TP225", "DR1TP226"
]]

# 死亡随访（固定宽度格式 — CDC 特有）
mort_colspecs = [
    (0, 14), (14, 15), (15, 16), (16, 19), (19, 20),
    (20, 21), (21, 22), (22, 26), (26, 34), (34, 42),
    (42, 45), (45, 48)
]
mort_names = [
    "SEQN", "ELIGSTAT", "MORTSTAT", "UCOD_LEADING", "DIABETES",
    "HYPER_FL", "DODQTR", "DODYEAR", "WGT_NEW", "SA_WGT_NEW",
    "PERMTH_INT", "PERMTH_EXM"
]
mort = pd.read_fwf(
    "MORT_2003_2004.dat",
    colspecs=mort_colspecs,
    names=mort_names,
    na_values=['.', '..', '...']
)

# ============================================================
# 第 3 步：合并 + 计算变量
# ============================================================
df = demo.merge(diet, on="SEQN").merge(mort, on="SEQN")

# 筛选：成年 + 有随访资格 + 有随访时间
df = df[(df.RIDAGEYR >= 18) & (df.ELIGSTAT == 1) & df.PERMTH_INT.notna()].copy()

# omega-3 / omega-6 总量
df["omega3"] = df[["DR1TP183", "DR1TP184", "DR1TP205", "DR1TP225", "DR1TP226"]].sum(axis=1)
df["omega6"] = df[["DR1TP182", "DR1TP204"]].sum(axis=1)
df["n6n3"] = np.where(df.omega3 > 0, df.omega6 / df.omega3, np.nan)

# 生存分析变量
df["died"] = (df.MORTSTAT == 1).astype(int)          # 事件：是否死亡
df["followup_yrs"] = df.PERMTH_INT / 12              # 时间：随访年数
df["female"] = (df.RIAGENDR == 2).astype(int)
df["age"] = df.RIDAGEYR

# 清洗
df = df.dropna(subset=["n6n3", "followup_yrs", "age"])
df = df[(df.n6n3 > 0) & (df.n6n3 < 50) & (df.followup_yrs > 0)]

print(f"分析样本: n = {len(df)}")
print(f"死亡人数: {df.died.sum()} ({df.died.mean()*100:.1f}%)")
print(f"中位随访: {df.followup_yrs.median():.1f} 年")

# ============================================================
# 第 4 步：Cox 比例风险模型
# ============================================================
# Cox 模型 = "在控制其他因素后，某个变量是否影响死亡风险(hazard)"
# HR > 1 = 风险增加, HR < 1 = 风险降低, HR = 1 = 无影响

cox_df = df[["followup_yrs", "died", "n6n3", "age", "female"]].copy()
cph = CoxPHFitter()
cph.fit(cox_df, duration_col="followup_yrs", event_col="died")

print("\n" + "=" * 55)
print("Cox 比例风险模型: 全因死亡 ~ n6:n3 + age + sex")
print("=" * 55)
cph.print_summary(columns=["coef", "exp(coef)", "se(coef)", "p"])
print(f"Concordance index: {cph.concordance_index_:.3f}")

# ============================================================
# 第 5 步：Kaplan-Meier 生存曲线
# ============================================================
df["ratio_group"] = pd.qcut(
    df.n6n3, 3,
    labels=["Low n6:n3\n(most omega-3)", "Medium", "High n6:n3\n(most omega-6)"]
)

fig, axes = plt.subplots(1, 2, figsize=(14, 5.5))

# 左图：KM 生存曲线
kmf = KaplanMeierFitter()
colors_km = ['#2ecc71', '#f39c12', '#e74c3c']
for i, (grp, grp_df) in enumerate(df.groupby("ratio_group", observed=True)):
    kmf.fit(grp_df.followup_yrs, grp_df.died, label=str(grp))
    kmf.plot_survival_function(ax=axes[0], ci_show=True, color=colors_km[i], linewidth=2)

axes[0].set_xlabel("Years of Follow-up", fontsize=11)
axes[0].set_ylabel("Survival Probability", fontsize=11)
axes[0].set_title(
    "Kaplan-Meier Survival by Dietary n-6/n-3 Ratio\n"
    "NHANES 2003-2004, 15.8-year follow-up",
    fontsize=12, fontweight='bold'
)
axes[0].legend(fontsize=9, loc='lower left')
axes[0].set_ylim(0.5, 1.02)

# Log-rank 检验
g_low = df[df.ratio_group == "Low n6:n3\n(most omega-3)"]
g_high = df[df.ratio_group == "High n6:n3\n(most omega-6)"]
lr = logrank_test(g_low.followup_yrs, g_high.followup_yrs, g_low.died, g_high.died)
axes[0].text(
    0.98, 0.55, f"Log-rank (Low vs High):\np = {lr.p_value:.4f}",
    transform=axes[0].transAxes, fontsize=9, ha='right',
    bbox=dict(boxstyle='round,pad=0.3', facecolor='#f0f0f0', alpha=0.8)
)

# 右图：Cox 系数
summary = cph.summary[["coef", "se(coef)", "p"]].copy()
summary["label"] = ["n6:n3 ratio", "Age (years)", "Female"]
summary = summary.iloc[::-1]
y_pos = range(len(summary))
axes[1].errorbar(
    summary.coef, y_pos, xerr=1.96 * summary["se(coef)"],
    fmt='o', color='#2c3e50', markersize=8, capsize=5, linewidth=2
)
axes[1].axvline(x=0, color='#bbb', linestyle='--', linewidth=1)
axes[1].set_yticks(list(y_pos))
axes[1].set_yticklabels(summary.label, fontsize=11)
axes[1].set_xlabel("Cox Coefficient (log-hazard ratio)", fontsize=11)
axes[1].set_title(
    "Cox PH Model: Predictors of All-Cause Mortality\n"
    "Adjusted for age and sex",
    fontsize=12, fontweight='bold'
)
for i, (_, row) in enumerate(summary.iterrows()):
    sig = "***" if row.p < 0.001 else "**" if row.p < 0.01 else "*" if row.p < 0.05 else "ns"
    axes[1].text(
        row.coef + 1.96 * row["se(coef)"] + 0.003, i,
        f"HR={np.exp(row.coef):.2f} {sig}", va='center', fontsize=9
    )

plt.tight_layout(w_pad=3)
plt.savefig("mortality_survival_result.png", dpi=150, bbox_inches='tight')
print("\n✅ 图表已保存: mortality_survival_result.png")

print("""
====================================
🎯 L2 解锁：生存分析！
====================================
你刚刚完成了:
  ✅ 下载真实死亡随访数据 (NHANES Linked Mortality)
  ✅ 解析 CDC 固定宽度格式 (pd.read_fwf)
  ✅ Cox 比例风险回归 (lifelines CoxPHFitter)
  ✅ Kaplan-Meier 生存曲线 + log-rank 检验
  ✅ 森林图展示 hazard ratio

下一步:
  → 加 BMI、吸烟、体力活动作为混杂因素
  → 用膳食模式评分(HEI/AHEI)替代单一 n6:n3 比例
  → 加 survey weights (WTDRD1) 做正确的全国代表性推断
  → 用 R 的 survival + survminer 包重写（PI 们的标准工具）
""")
