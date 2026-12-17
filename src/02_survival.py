from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter
from lifelines.plotting import add_at_risk_counts
from lifelines.statistics import logrank_test

# Run this from the project folder:  python src/02_survival.py
data_dir = Path("data/processed")
fig_dir = Path("figures")
fig_dir.mkdir(parents=True, exist_ok=True)

# Load cleaned cohort clinical data (513 rows: 415 IDH-Mutant, 98 IDH-Wildtype)
cohort = pd.read_csv(data_dir / "cohort_clinical_clean.csv")

# Explicitly drop rows missing survival time or event status (drops 1 row: TCGA-R8-A6YH-01 -> 512 rows)
surv_df = cohort.dropna(subset=["OS_MONTHS_NUM", "OS_EVENT"]).copy()
surv_df["OS_EVENT"] = surv_df["OS_EVENT"].astype(int)

print("Total cleaned cohort rows:", len(cohort))
print("Survival analysis cohort rows (after explicit dropna):", len(surv_df))
print(surv_df.groupby("IDH_STATUS")[["OS_MONTHS_NUM", "OS_EVENT"]].agg(
    n=("OS_MONTHS_NUM", "count"),
    events=("OS_EVENT", "sum"),
# Count how many rows in each group are censored (OS_EVENT == 0)
    censored=("OS_EVENT", lambda s: int((s == 0).sum())),
))

# Split survival cohort into the two IDH groups
mut_df = surv_df[surv_df["IDH_STATUS"] == "IDH-Mutant"]
wt_df = surv_df[surv_df["IDH_STATUS"] == "IDH-Wildtype"]

print("\n=== Patients still at risk ===")
for t in range(0, 217, 12):
    n_mut = int((mut_df["OS_MONTHS_NUM"] >= t).sum())
    n_wt = int((wt_df["OS_MONTHS_NUM"] >= t).sum())
    print(f"{t:>4} mo | Mutant: {n_mut:>3} | Wildtype: {n_wt:>3}")


# Fit Kaplan-Meier survival curves for each group
km_mut = KaplanMeierFitter()
km_wt = KaplanMeierFitter()

km_mut.fit(
    durations=mut_df["OS_MONTHS_NUM"],
    event_observed=mut_df["OS_EVENT"],
    label="IDH-Mutant",
)
km_wt.fit(
    durations=wt_df["OS_MONTHS_NUM"],
    event_observed=wt_df["OS_EVENT"],
    label="IDH-Wildtype",
)

# 5-year (60-month) survival probability estimates
surv_60_mut = float(km_mut.predict(60))
surv_60_wt = float(km_wt.predict(60))

# Log-rank test comparing overall survival between IDH-Mutant and IDH-Wildtype
lr = logrank_test(
    durations_A=mut_df["OS_MONTHS_NUM"],
    durations_B=wt_df["OS_MONTHS_NUM"],
    event_observed_A=mut_df["OS_EVENT"],
    event_observed_B=wt_df["OS_EVENT"],
)

print("\n=== Kaplan-Meier & Log-Rank Results ===")
print(
    f"IDH-Mutant  | Median survival: {km_mut.median_survival_time_:.2f} mo "
    f"| 60-mo (5-yr) survival: {surv_60_mut:.3f} ({surv_60_mut * 100:.1f}%)"
)
print(
    f"IDH-Wildtype| Median survival: {km_wt.median_survival_time_:.2f} mo "
    f"| 60-mo (5-yr) survival: {surv_60_wt:.3f} ({surv_60_wt * 100:.1f}%)"
)
print(
    f"Log-rank test | test statistic: {lr.test_statistic:.4f} "
    f"| p-value: {lr.p_value:.4e}"
)

# ---------- Kaplan-Meier curves plot ----------
kmf_mut = KaplanMeierFitter()
kmf_mut.fit(
    mut_df["OS_MONTHS_NUM"],
    event_observed=mut_df["OS_EVENT"],
    label=f"IDH-Mutant (n={len(mut_df)})",
)

kmf_wt = KaplanMeierFitter()
kmf_wt.fit(
    wt_df["OS_MONTHS_NUM"],
    event_observed=wt_df["OS_EVENT"],
    label=f"IDH-Wildtype (n={len(wt_df)})",
)

p_text = (
    "Log-rank p < 0.0001"
    if lr.p_value < 0.0001
    else f"Log-rank p = {round(lr.p_value, 4)}"
)

for xmax in [150, 220]:
    fig, ax = plt.subplots(figsize=(8, 6))

    kmf_mut.plot_survival_function(
        ax=ax,
        ci_show=False,
        show_censors=True,
        censor_styles={"marker": "+", "ms": 6},
    )
    kmf_wt.plot_survival_function(
        ax=ax,
        ci_show=False,
        show_censors=True,
        censor_styles={"marker": "+", "ms": 6},
    )

    ax.set_xlim(0, xmax)
    ax.set_xticks(range(0, xmax + 1, 24))
    ax.set_ylim(0.0, 1.05)
    ax.axvline(60, color="gray", linestyle="--", linewidth=1, label="60 mo (5 yr)")
    ax.set_title(f"Overall survival by IDH status (TCGA LGG, 0-{xmax} mo)")
    ax.set_xlabel("Time (months)")
    ax.set_ylabel("Survival probability")
    ax.legend(loc="lower left")
    ax.text(0.97, 0.95, p_text, transform=ax.transAxes, ha="right", va="top")

    add_at_risk_counts(kmf_mut, kmf_wt, ax=ax)

    plt.tight_layout()
    #plt.savefig(fig_dir / f"km_test_{xmax}.png", dpi=300)
    plt.show()
    plt.close(fig)

print("Saved km_test_150.png and km_test_220.png")