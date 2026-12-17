from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter
from lifelines.plotting import add_at_risk_counts
from lifelines.statistics import logrank_test

# Run this from the project folder:  python src/02_survival.py
data_dir = Path("data/processed")
fig_dir = Path("figures")
fig_dir.mkdir(parents=True, exist_ok=True)

# ---------- Load the cleaned cohort ----------
cohort = pd.read_csv(data_dir / "cohort_clinical_clean.csv")

# Drop ONLY patients with no survival time or no survival status
has_survival = cohort["OS_MONTHS_NUM"].notna() & cohort["OS_EVENT"].notna()
dropped = cohort[~has_survival]
surv_df = cohort[has_survival].copy()
surv_df["OS_EVENT"] = surv_df["OS_EVENT"].astype(int)

print("Total cleaned cohort rows:", len(cohort))
print("Dropped (no survival data):", dropped["SAMPLE_ID"].tolist())
print("Survival analysis rows:", len(surv_df))

# ---------- Split into the two groups ----------
mut_df = surv_df[surv_df["IDH_STATUS"] == "IDH-Mutant"]
wt_df = surv_df[surv_df["IDH_STATUS"] == "IDH-Wildtype"]

print("\n=== Events and censoring ===")
for name, g in [("IDH-Mutant", mut_df), ("IDH-Wildtype", wt_df)]:
    deaths = int((g["OS_EVENT"] == 1).sum())
    censored = int((g["OS_EVENT"] == 0).sum())
    print(f"{name:13}| n={len(g)} | deaths={deaths} | censored={censored}")

# ---------- Checks: zero-month patients and follow-up range ----------
print("\n=== Patients with 0 months of follow-up ===")
print(surv_df[surv_df["OS_MONTHS_NUM"] == 0][["SAMPLE_ID", "IDH_STATUS", "OS_EVENT"]])

print("\n=== Follow-up range (months) ===")
print(surv_df.groupby("IDH_STATUS")["OS_MONTHS_NUM"].agg(["min", "max"]))

# ---------- Patients still at risk (used to choose the x-axis limit) ----------
print("\n=== Patients still at risk ===")
for t in range(0, 217, 12):
    n_mut = int((mut_df["OS_MONTHS_NUM"] >= t).sum())
    n_wt = int((wt_df["OS_MONTHS_NUM"] >= t).sum())
    print(f"{t:>4} mo | Mutant: {n_mut:>3} | Wildtype: {n_wt:>3}")

# ---------- Kaplan-Meier fits (one per group) ----------
km_mut = KaplanMeierFitter()
km_mut.fit(mut_df["OS_MONTHS_NUM"], event_observed=mut_df["OS_EVENT"],
           label=f"IDH-Mutant (n={len(mut_df)})")

km_wt = KaplanMeierFitter()
km_wt.fit(wt_df["OS_MONTHS_NUM"], event_observed=wt_df["OS_EVENT"],
          label=f"IDH-Wildtype (n={len(wt_df)})")

# ---------- Results ----------
def median_text(km):
    m = km.median_survival_time_
    return "not reached" if np.isinf(m) else f"{m:.1f} months"

lr = logrank_test(
    mut_df["OS_MONTHS_NUM"], wt_df["OS_MONTHS_NUM"],
    event_observed_A=mut_df["OS_EVENT"],
    event_observed_B=wt_df["OS_EVENT"],
)

print("\n=== Kaplan-Meier and log-rank results (unadjusted) ===")
for name, km, g in [("IDH-Mutant", km_mut, mut_df), ("IDH-Wildtype", km_wt, wt_df)]:
    s60 = float(km.predict(60))
    at_risk_60 = int((g["OS_MONTHS_NUM"] >= 60).sum())
    print(f"{name:13}| median survival: {median_text(km)} "
          f"| 5-year survival: {s60 * 100:.1f}% | patients still at risk at 60 mo: {at_risk_60}")
print(f"Log-rank test | statistic: {lr.test_statistic:.2f} | p-value: {lr.p_value:.2e}")
print("Caution: Wildtype has few patients at risk after about 36 months, so its 5-year number is uncertain.")

# ---------- Plot ----------
xmax = 132   # last 12-month mark where the larger group (Mutant) still has 10 or more at risk

if lr.p_value < 0.0001:
    p_text = "Log-rank p < 0.0001"
else:
    p_text = f"Log-rank p = {lr.p_value:.4f}"

fig, ax = plt.subplots(figsize=(8, 6))

km_mut.plot_survival_function(ax=ax, ci_show=False, show_censors=True,
                              censor_styles={"marker": "+", "ms": 6})
km_wt.plot_survival_function(ax=ax, ci_show=False, show_censors=True,
                             censor_styles={"marker": "+", "ms": 6})

ax.set_xlim(0, xmax)
ax.set_xticks(list(range(0, xmax + 1, 24)) + [xmax])
ax.set_ylim(0.0, 1.05)
ax.axvline(60, color="gray", linestyle="--", linewidth=1, label="60 mo (5 yr)")
ax.set_title("Overall survival by IDH status (TCGA LGG)")
ax.set_xlabel("Time (months)")
ax.set_ylabel("Survival probability")
ax.legend(loc="lower left")
ax.text(0.97, 0.95, p_text, transform=ax.transAxes, ha="right", va="top")

add_at_risk_counts(km_mut, km_wt, ax=ax)

plt.tight_layout()
plt.savefig(fig_dir / "km_overall.png", dpi=300)
plt.show()
plt.close(fig)

print("Saved figures/km_overall.png")