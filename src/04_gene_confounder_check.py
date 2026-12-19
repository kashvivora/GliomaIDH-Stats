from pathlib import Path
import numpy as np
import pandas as pd

# Run this from the project folder:  python src/04_gene_confounder_check.py
data_dir = Path("data/processed")

MUT = "IDH-Mutant"
WT = "IDH-Wildtype"

# Genes chosen by rule before looking (see notes.md): the most significant gene in each direction
GENES = ["AQP5", "MIR9-3HG"]
SMALL_CELL = 20   # cells with fewer samples than this (in either IDH group) are flagged

# ---------- Load ----------
expr = pd.read_csv(data_dir / "expression_clean.csv.gz", index_col=0)
cohort = pd.read_csv(data_dir / "cohort_clinical_clean.csv")
phase5 = pd.read_csv(data_dir / "diff_expr_results.csv", index_col=0)

for gene in GENES:
    if gene not in expr.index:
        raise SystemExit(f"{gene} not found in the expression table")

# ---------- Sample information: IDH status, grade, and age group ----------
info = cohort[["SAMPLE_ID", "IDH_STATUS", "GRADE", "AGE_NUM"]].copy()
median_age = float(info["AGE_NUM"].median())
print(f"Median age used for the age split: {median_age:.1f} years (should be 41.0)")
print("Samples:", len(info), "| missing grade:", int(info["GRADE"].isna().sum()),
      "| missing age:", int(info["AGE_NUM"].isna().sum()))

info["AGE_GROUP"] = np.where(info["AGE_NUM"] < median_age, "Younger", "Older")
info.loc[info["AGE_NUM"].isna(), "AGE_GROUP"] = np.nan


def compare(df, strata_cols):
    """Mutant vs Wildtype inside each group defined by strata_cols."""
    rows = []
    if strata_cols:
        groups = df.dropna(subset=strata_cols).groupby(strata_cols)
    else:
        groups = [("All samples", df)]
    for key, g in groups:
        if not isinstance(key, tuple):
            key = (key,)
        m = g.loc[g["IDH_STATUS"] == MUT, "value"]
        w = g.loc[g["IDH_STATUS"] == WT, "value"]
        rows.append({
            "group": " / ".join(str(k) for k in key),
            "n_mut": len(m),
            "n_wt": len(w),
            "mean_mut": m.mean(),
            "mean_wt": w.mean(),
            "diff_mean": m.mean() - w.mean(),
            "median_mut": m.median(),
            "median_wt": w.median(),
            "small_cell": "SMALL" if min(len(m), len(w)) < SMALL_CELL else "",
        })
    return pd.DataFrame(rows)


tables = [
    ("Pooled (all samples)", []),
    ("1. IDH by grade", ["GRADE"]),
    ("2. IDH by age group", ["AGE_GROUP"]),
    ("3. IDH by grade and age group", ["GRADE", "AGE_GROUP"]),
]

all_rows = []
for gene in GENES:
    # log2(value + 1), the same transform as Phase 5
    values = np.log2(expr.loc[gene] + 1).rename("value")
    d = info.merge(values, left_on="SAMPLE_ID", right_index=True, how="left")
    if d["value"].isna().any():
        print("WARNING: some samples have no expression value for", gene)

    ref_fc = phase5.loc[gene, "log2_fc"]
    print("\n" + "=" * 70)
    print(f"GENE: {gene}   (Phase 5 log2_fc = {ref_fc:.2f}, Mutant minus Wildtype)")
    print("=" * 70)

    for title, cols in tables:
        res = compare(d, cols)
        res.insert(0, "table", title)
        res.insert(0, "gene", gene)
        all_rows.append(res)

        show = res.drop(columns=["gene", "table"]).round(2)
        print(f"\n{title}")
        print(show.to_string(index=False))

# ---------- Sanity check and save ----------
out = pd.concat(all_rows, ignore_index=True)
for gene in GENES:
    pooled = out[(out["gene"] == gene) & (out["table"] == "Pooled (all samples)")]["diff_mean"].iloc[0]
    ref_fc = phase5.loc[gene, "log2_fc"]
    print(f"\nCheck {gene}: pooled difference {pooled:.3f} vs Phase 5 log2_fc {ref_fc:.3f}",
          "(match)" if abs(pooled - ref_fc) < 0.01 else "(DIFFERENT, look into this)")

out.to_csv(data_dir / "gene_confounder_check.csv", index=False)
print("\nSaved data/processed/gene_confounder_check.csv")