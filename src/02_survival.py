from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.plotting import add_at_risk_counts
from lifelines.statistics import logrank_test

# Run this from the project folder:  python src/02_survival.py
data_dir = Path("data/processed")
fig_dir = Path("figures")
fig_dir.mkdir(parents=True, exist_ok=True)

MUT = "IDH-Mutant"
WT = "IDH-Wildtype"


# ---------- Helper functions (used by every plot below) ----------
def median_text(km):
    m = km.median_survival_time_
    return "not reached" if np.isinf(m) else f"{m:.1f} months"


def find_xmax(mut_df, min_at_risk=10):
    """Last 12-month mark where the Mutant group still has at least 10 patients at risk."""
    xmax = 0
    for t in range(0, 217, 12):
        if int((mut_df["OS_MONTHS_NUM"] >= t).sum()) >= min_at_risk:
            xmax = t
    return xmax


def print_counts(df, label):
    """Print patients, deaths, and censored patients for each IDH group."""
    for name in [MUT, WT]:
        g = df[df["IDH_STATUS"] == name]
        deaths = int((g["OS_EVENT"] == 1).sum())
        print(f"{label:18} | {name:13} | n={len(g):>3} | deaths={deaths:>3} | censored={len(g) - deaths:>3}")


def km_compare(df, heading, title_suffix, file_name, show_ci=True, mark_5yr=False, xmax=None):
    """Kaplan-Meier curves for Mutant vs Wildtype, log-rank test, plot, and printed results."""
    mut = df[df["IDH_STATUS"] == MUT]
    wt = df[df["IDH_STATUS"] == WT]
    if xmax is None:
        xmax = find_xmax(mut)
        

    km_mut = KaplanMeierFitter()
    km_mut.fit(mut["OS_MONTHS_NUM"], event_observed=mut["OS_EVENT"],
               label=f"{MUT} (n={len(mut)})")
    km_wt = KaplanMeierFitter()
    km_wt.fit(wt["OS_MONTHS_NUM"], event_observed=wt["OS_EVENT"],
              label=f"{WT} (n={len(wt)})")

    lr = logrank_test(
        mut["OS_MONTHS_NUM"], wt["OS_MONTHS_NUM"],
        event_observed_A=mut["OS_EVENT"], event_observed_B=wt["OS_EVENT"],
    )
    if lr.p_value < 0.0001:
        p_text = "Log-rank p < 0.0001"
    else:
        p_text = f"Log-rank p = {lr.p_value:.4f}"

    fig, ax = plt.subplots(figsize=(8, 6))
    km_mut.plot_survival_function(ax=ax, ci_show=show_ci, show_censors=True,
                                  censor_styles={"marker": "+", "ms": 6})
    km_wt.plot_survival_function(ax=ax, ci_show=show_ci, show_censors=True,
                                 censor_styles={"marker": "+", "ms": 6})
    ax.set_xlim(0, xmax)
    ax.set_xticks(sorted(set(list(range(0, xmax + 1, 24)) + [xmax])))
    ax.set_ylim(0.0, 1.05)
    if mark_5yr:
        ax.axvline(60, color="gray", linestyle="--", linewidth=1, label="60 mo (5 yr)")
    ax.set_title(f"Overall survival by IDH status{title_suffix} (TCGA LGG)")
    ax.set_xlabel("Time (months)")
    ax.set_ylabel("Survival probability")
    ax.legend(loc="lower left")
    ax.text(0.97, 0.95, p_text, transform=ax.transAxes, ha="right", va="top")
    add_at_risk_counts(km_mut, km_wt, ax=ax)
    plt.tight_layout()
    plt.savefig(fig_dir / file_name, dpi=300)
    plt.close(fig)

    print(f"\n{heading}")
    print(f"Plot x-axis: 0 to {xmax} months")
    for name, km, g in [(MUT, km_mut, mut), (WT, km_wt, wt)]:
        at_risk_60 = int((g["OS_MONTHS_NUM"] >= 60).sum())
        print(f"{name:13}| median survival: {median_text(km)} "
              f"| 5-year survival: {float(km.predict(60)) * 100:.1f}% "
              f"| still at risk at 60 mo: {at_risk_60}")
    print(f"Log-rank test | statistic: {lr.test_statistic:.2f} | p-value: {lr.p_value:.2e}")
    print(f"Saved figures/{file_name}")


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

print("\n=== Events and censoring ===")
print_counts(surv_df, "All grades and ages")

# ---------- Checks: zero-month patients and follow-up range ----------
print("\n=== Patients with 0 months of follow-up ===")
print(surv_df[surv_df["OS_MONTHS_NUM"] == 0][["SAMPLE_ID", "IDH_STATUS", "OS_EVENT"]])

print("\n=== Follow-up range (months) ===")
print(surv_df.groupby("IDH_STATUS")["OS_MONTHS_NUM"].agg(["min", "max"]))

# ---------- Patients still at risk (used to choose the x-axis limit) ----------
mut_all = surv_df[surv_df["IDH_STATUS"] == MUT]
wt_all = surv_df[surv_df["IDH_STATUS"] == WT]

print("\n=== Patients still at risk ===")
for t in range(0, 217, 12):
    n_mut = int((mut_all["OS_MONTHS_NUM"] >= t).sum())
    n_wt = int((wt_all["OS_MONTHS_NUM"] >= t).sum())
    print(f"{t:>4} mo | Mutant: {n_mut:>3} | Wildtype: {n_wt:>3}")

# ---------- Overall Kaplan-Meier (unadjusted) ----------
km_compare(surv_df, "=== Kaplan-Meier and log-rank results (unadjusted) ===",
           "", "km_overall.png", show_ci=False, mark_5yr=True)
print("Caution: Wildtype has few patients at risk after about 36 months, so its 5-year number is uncertain.")

# ---------- Grade split ----------
print("\n=== Grade split: patients and deaths ===")
for grade in ["G2", "G3"]:
    print_counts(surv_df[surv_df["GRADE"] == grade], grade)
print("Patients with missing grade:", int(surv_df["GRADE"].isna().sum()))

for grade in ["G2", "G3"]:
    km_compare(surv_df[surv_df["GRADE"] == grade], f"--- Grade {grade[1]} ---",
               f", grade {grade[1]}", f"km_grade_{grade}.png", xmax=72)

# ---------- Age split (at the median age of the survival cohort) ----------
age_valid = surv_df[surv_df["AGE_NUM"].notna()].copy()
median_age = float(age_valid["AGE_NUM"].median())
younger = age_valid[age_valid["AGE_NUM"] < median_age]
older = age_valid[age_valid["AGE_NUM"] >= median_age]

print(f"\n=== Age split (median age of survival cohort = {median_age:.1f} years) ===")
print("Patients with missing age:", int(surv_df["AGE_NUM"].isna().sum()))
print_counts(younger, "Younger (< median)")
print_counts(older, "Older (>= median)")

km_compare(younger, f"--- age < {median_age:.1f} yr ---",
           f", age < {median_age:.1f} yr", "km_age_younger.png", xmax=72)
km_compare(older, f"--- age >= {median_age:.1f} yr ---",
           f", age >= {median_age:.1f} yr", "km_age_older.png", xmax=72)

print("\n=== Age group vs grade (survival cohort) ===")
tmp = surv_df.copy()
tmp["AGE_GROUP"] = np.where(tmp["AGE_NUM"] < median_age, "Younger", "Older")
print(pd.crosstab([tmp["IDH_STATUS"], tmp["AGE_GROUP"]], tmp["GRADE"].fillna("Missing")))

# ---------- Cox model: IDH, age, and grade together ----------
cox_df = surv_df[["OS_MONTHS_NUM", "OS_EVENT", "IDH_STATUS", "AGE_NUM", "GRADE"]].dropna().copy()
cox_df["idh_wildtype"] = (cox_df["IDH_STATUS"] == WT).astype(int)   # 1 = Wildtype, 0 = Mutant
cox_df["grade3"] = (cox_df["GRADE"] == "G3").astype(int)            # 1 = G3, 0 = G2
cox_df["age_10yr"] = cox_df["AGE_NUM"] / 10                         # effect per 10 years of age

cox_df = cox_df[["OS_MONTHS_NUM", "OS_EVENT", "idh_wildtype", "age_10yr", "grade3"]]

cph = CoxPHFitter()
cph.fit(cox_df, duration_col="OS_MONTHS_NUM", event_col="OS_EVENT")

print("\n=== Cox model: IDH, age, and grade together ===")
print("Patients used:", len(cox_df), "| deaths:", int(cox_df["OS_EVENT"].sum()))
print(cph.summary[["exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]].round(4))
print("Concordance:", round(cph.concordance_index_, 3))
cph.check_assumptions(cox_df, p_value_threshold=0.05, show_plots=False)

cph.summary.to_csv(data_dir / "cox_summary.csv")
print("Saved data/processed/cox_summary.csv")

# ---------- Cox model in two time windows (does the IDH effect change over time?) ----------
cut = 24  # months. Chosen after looking at the Kaplan-Meier plots (exploratory).

# Early window: follow every patient only up to 24 months
early = cox_df.copy()
early["OS_EVENT"] = ((early["OS_MONTHS_NUM"] <= cut) & (early["OS_EVENT"] == 1)).astype(int)
early["OS_MONTHS_NUM"] = early["OS_MONTHS_NUM"].clip(upper=cut)

# Late window: only patients still followed after 24 months, counted from month 24 on
late = cox_df[cox_df["OS_MONTHS_NUM"] > cut].copy()
late["entry"] = cut

print("\n=== Cox model by time window (IDH effect, adjusted for age and grade) ===")

m_early = CoxPHFitter()
m_early.fit(early, duration_col="OS_MONTHS_NUM", event_col="OS_EVENT")

m_late = CoxPHFitter()
m_late.fit(late, duration_col="OS_MONTHS_NUM", event_col="OS_EVENT", entry_col="entry")

for name, d, m in [("Early (0 to 24 months)", early, m_early), ("Late (after 24 months)", late, m_late)]:
    s = m.summary.loc["idh_wildtype"]
    print(f"{name}: patients={len(d)} | deaths={int(d['OS_EVENT'].sum())} | Wildtype patients={int(d['idh_wildtype'].sum())}")
    print(f"   IDH-Wildtype hazard ratio {s['exp(coef)']:.2f} "
          f"(95% range {s['exp(coef) lower 95%']:.2f} to {s['exp(coef) upper 95%']:.2f}), p = {s['p']:.2e}")