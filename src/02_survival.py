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

# ---------- Grade split: patients and deaths in each group ----------
print("\n=== Grade split: patients and deaths ===")
for grade in ["G2", "G3"]:
    for name in ["IDH-Mutant", "IDH-Wildtype"]:
        g = surv_df[(surv_df["GRADE"] == grade) & (surv_df["IDH_STATUS"] == name)]
        deaths = int((g["OS_EVENT"] == 1).sum())
        print(f"{grade} | {name:13} | n={len(g):>3} | deaths={deaths:>3} | censored={len(g) - deaths:>3}")

print("Patients with missing grade:", int(surv_df["GRADE"].isna().sum()))

# ---------- Grade split: Kaplan-Meier plots ----------
def km_by_grade(grade):
    gdf = surv_df[surv_df["GRADE"] == grade]
    g_mut = gdf[gdf["IDH_STATUS"] == "IDH-Mutant"]
    g_wt = gdf[gdf["IDH_STATUS"] == "IDH-Wildtype"]

    # Same rule as before: last 12-month mark where Mutant has 10 or more at risk
    g_xmax = 0
    for t in range(0, 217, 12):
        if int((g_mut["OS_MONTHS_NUM"] >= t).sum()) >= 10:
            g_xmax = t

    km_m = KaplanMeierFitter()
    km_m.fit(g_mut["OS_MONTHS_NUM"], event_observed=g_mut["OS_EVENT"],
             label=f"IDH-Mutant (n={len(g_mut)})")
    km_w = KaplanMeierFitter()
    km_w.fit(g_wt["OS_MONTHS_NUM"], event_observed=g_wt["OS_EVENT"],
             label=f"IDH-Wildtype (n={len(g_wt)})")

    lr_g = logrank_test(
        g_mut["OS_MONTHS_NUM"], g_wt["OS_MONTHS_NUM"],
        event_observed_A=g_mut["OS_EVENT"], event_observed_B=g_wt["OS_EVENT"],
    )
    if lr_g.p_value < 0.0001:
        p_txt = "Log-rank p < 0.0001"
    else:
        p_txt = f"Log-rank p = {lr_g.p_value:.4f}"

    fig, ax = plt.subplots(figsize=(8, 6))
    km_m.plot_survival_function(ax=ax, ci_show=True, show_censors=True,
                                censor_styles={"marker": "+", "ms": 6})
    km_w.plot_survival_function(ax=ax, ci_show=True, show_censors=True,
                                censor_styles={"marker": "+", "ms": 6})
    ax.set_xlim(0, g_xmax)
    ax.set_xticks(sorted(set(list(range(0, g_xmax + 1, 24)) + [g_xmax])))
    ax.set_ylim(0.0, 1.05)
    ax.set_title(f"Overall survival by IDH status, grade {grade[1]} (TCGA LGG)")
    ax.set_xlabel("Time (months)")
    ax.set_ylabel("Survival probability")
    ax.legend(loc="lower left")
    ax.text(0.97, 0.95, p_txt, transform=ax.transAxes, ha="right", va="top")
    add_at_risk_counts(km_m, km_w, ax=ax)
    plt.tight_layout()
    plt.savefig(fig_dir / f"km_grade_{grade}.png", dpi=300)
    plt.close(fig)

    print(f"\n--- Grade {grade[1]} ---")
    print(f"Plot x-axis: 0 to {g_xmax} months")
    for name, km, g in [("IDH-Mutant", km_m, g_mut), ("IDH-Wildtype", km_w, g_wt)]:
        at_risk_60 = int((g["OS_MONTHS_NUM"] >= 60).sum())
        print(f"{name:13}| median survival: {median_text(km)} "
              f"| 5-year survival: {float(km.predict(60)) * 100:.1f}% "
              f"| still at risk at 60 mo: {at_risk_60}")
    print(f"Log-rank test | statistic: {lr_g.test_statistic:.2f} | p-value: {lr_g.p_value:.2e}")
    print(f"Saved figures/km_grade_{grade}.png")


km_by_grade("G2")
km_by_grade("G3")


# ---------- Age split (at survival cohort median age) ----------
age_col = "AGE_NUM"
age_valid = surv_df[surv_df[age_col].notna()].copy()
median_age = float(age_valid[age_col].median())

print(f"\n=== Age split (median age of survival cohort = {median_age:.1f} years) ===")
print("Patients with missing age:", int(surv_df[age_col].isna().sum()))

for label, mask in [
    ("Younger (< median)", age_valid[age_col] < median_age),
    ("Older (>= median)", age_valid[age_col] >= median_age),
]:
    sub = age_valid[mask]
    for name in ["IDH-Mutant", "IDH-Wildtype"]:
        g = sub[sub["IDH_STATUS"] == name]
        deaths = int((g["OS_EVENT"] == 1).sum())
        print(f"{label:18} | {name:13} | n={len(g):>3} | deaths={deaths:>3} | censored={len(g) - deaths:>3}")


def km_by_age(group_label, mask, file_tag):
    adf = age_valid[mask]
    a_mut = adf[adf["IDH_STATUS"] == "IDH-Mutant"]
    a_wt = adf[adf["IDH_STATUS"] == "IDH-Wildtype"]

    # Same rule: last 12-month mark where Mutant has 10 or more at risk
    a_xmax = 0
    for t in range(0, 217, 12):
        if int((a_mut["OS_MONTHS_NUM"] >= t).sum()) >= 10:
            a_xmax = t

    km_m = KaplanMeierFitter()
    km_m.fit(a_mut["OS_MONTHS_NUM"], event_observed=a_mut["OS_EVENT"],
             label=f"IDH-Mutant (n={len(a_mut)})")
    km_w = KaplanMeierFitter()
    km_w.fit(a_wt["OS_MONTHS_NUM"], event_observed=a_wt["OS_EVENT"],
             label=f"IDH-Wildtype (n={len(a_wt)})")

    lr_a = logrank_test(
        a_mut["OS_MONTHS_NUM"], a_wt["OS_MONTHS_NUM"],
        event_observed_A=a_mut["OS_EVENT"], event_observed_B=a_wt["OS_EVENT"],
    )
    p_txt = "Log-rank p < 0.0001" if lr_a.p_value < 0.0001 else f"Log-rank p = {lr_a.p_value:.4f}"

    fig, ax = plt.subplots(figsize=(8, 6))
    km_m.plot_survival_function(ax=ax, ci_show=True, show_censors=True,
                                censor_styles={"marker": "+", "ms": 6})
    km_w.plot_survival_function(ax=ax, ci_show=True, show_censors=True,
                                censor_styles={"marker": "+", "ms": 6})
    ax.set_xlim(0, a_xmax)
    ax.set_xticks(sorted(set(list(range(0, a_xmax + 1, 24)) + [a_xmax])))
    ax.set_ylim(0.0, 1.05)
    ax.set_title(f"Overall survival by IDH status, {group_label} (TCGA LGG)")
    ax.set_xlabel("Time (months)")
    ax.set_ylabel("Survival probability")
    ax.legend(loc="lower left")
    ax.text(0.97, 0.95, p_txt, transform=ax.transAxes, ha="right", va="top")
    add_at_risk_counts(km_m, km_w, ax=ax)
    plt.tight_layout()
    out_file = fig_dir / f"km_age_{file_tag}.png"
    plt.savefig(out_file, dpi=300)
    plt.close(fig)

    print(f"\n--- {group_label} ---")
    print(f"Plot x-axis: 0 to {a_xmax} months")
    for name, km, g in [("IDH-Mutant", km_m, a_mut), ("IDH-Wildtype", km_w, a_wt)]:
        at_risk_60 = int((g["OS_MONTHS_NUM"] >= 60).sum())
        print(f"{name:13}| median survival: {median_text(km)} "
              f"| 5-year survival: {float(km.predict(60)) * 100:.1f}% "
              f"| still at risk at 60 mo: {at_risk_60}")
    print(f"Log-rank test | statistic: {lr_a.test_statistic:.2f} | p-value: {lr_a.p_value:.2e}")
    print(f"Saved {out_file}")


km_by_age(f"age < {median_age:.1f} yr", age_valid[age_col] < median_age, "younger")
km_by_age(f"age >= {median_age:.1f} yr", age_valid[age_col] >= median_age, "older")

print("\n=== Age group vs grade (survival cohort) ===")
tmp = surv_df.copy()
tmp["AGE_GROUP"] = np.where(tmp["AGE_NUM"] < median_age, "Younger", "Older")
print(pd.crosstab([tmp["IDH_STATUS"], tmp["AGE_GROUP"]], tmp["GRADE"].fillna("Missing")))

# ---------- Cox model: IDH, age, and grade together ----------
from lifelines import CoxPHFitter

cox_df = surv_df[["OS_MONTHS_NUM", "OS_EVENT", "IDH_STATUS", "AGE_NUM", "GRADE"]].dropna().copy()
cox_df["idh_wildtype"] = (cox_df["IDH_STATUS"] == "IDH-Wildtype").astype(int)  # 1 = Wildtype, 0 = Mutant
cox_df["grade3"] = (cox_df["GRADE"] == "G3").astype(int)                       # 1 = G3, 0 = G2
cox_df["age_10yr"] = cox_df["AGE_NUM"] / 10                                    # effect per 10 years of age

cox_df = cox_df[["OS_MONTHS_NUM", "OS_EVENT", "idh_wildtype", "age_10yr", "grade3"]]

cph = CoxPHFitter()
cph.fit(cox_df, duration_col="OS_MONTHS_NUM", event_col="OS_EVENT")

print("\n=== Cox model: IDH, age, and grade together ===")
print("Patients used:", len(cox_df), "| deaths:", int(cox_df["OS_EVENT"].sum()))
print(cph.summary[["exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]].round(4))
print("Concordance:", round(cph.concordance_index_, 3))
cph.check_assumptions(cox_df, p_value_threshold=0.05, show_plots=False)
cph.summary.to_csv(Path("data/processed") / "cox_summary.csv")
print("Saved data/processed/cox_summary.csv")

# ---------- Cox model in two time windows (does the IDH effect change over time?) ----------
cut = 24  # months. Chosen after looking at the Kaplan-Meier plots, where Wildtype falls fastest before about 27 months.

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