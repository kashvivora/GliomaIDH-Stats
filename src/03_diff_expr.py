from pathlib import Path
import numpy as np
import pandas as pd

# Run this from the project folder:  python src/03_diff_expr.py
data_dir = Path("data/processed")

# ---------- Load ----------
expr = pd.read_csv(data_dir / "expression_clean.csv.gz", index_col=0)
cohort = pd.read_csv(data_dir / "cohort_clinical_clean.csv")

print("Expression (genes x samples):", expr.shape)
print("Cohort rows:", len(cohort))

# ---------- Sample groups ----------
mut_ids = cohort.loc[cohort["IDH_STATUS"] == "IDH-Mutant", "SAMPLE_ID"].tolist()
wt_ids = cohort.loc[cohort["IDH_STATUS"] == "IDH-Wildtype", "SAMPLE_ID"].tolist()

print("IDH-Mutant samples found in expression:", sum(s in expr.columns for s in mut_ids), "of", len(mut_ids))
print("IDH-Wildtype samples found in expression:", sum(s in expr.columns for s in wt_ids), "of", len(wt_ids))

# ---------- Sanity checks on the values ----------
print("\nMissing values:", int(expr.isna().sum().sum()))
print("Smallest value:", float(expr.min().min()))

# ---------- Low-expression filter (rule from notes.md: mean raw expression >= 1) ----------
gene_means = expr.mean(axis=1)
keep = gene_means >= 1

print("\n=== Low-expression filter ===")
print("Genes before filter:", len(expr))
print("Genes removed (mean < 1):", int((~keep).sum()))
print("Genes kept:", int(keep.sum()))

expr_f = expr[keep]

# ---------- Log2 transform ----------
expr_log = np.log2(expr_f + 1)

# ---------- Log2 fold change (Mutant minus Wildtype) ----------
mean_mut = expr_log[mut_ids].mean(axis=1)
mean_wt = expr_log[wt_ids].mean(axis=1)
log2fc = mean_mut - mean_wt

results = pd.DataFrame({
    "mean_log2_mutant": mean_mut,
    "mean_log2_wildtype": mean_wt,
    "log2_fc": log2fc,
})

print("\n=== Log2 fold change ===")
print("Genes:", len(results))
print("Higher in IDH-Mutant (log2_fc > 0):", int((results["log2_fc"] > 0).sum()))
print("Higher in IDH-Wildtype (log2_fc < 0):", int((results["log2_fc"] < 0).sum()))
print("Genes with |log2_fc| >= 1:", int((results["log2_fc"].abs() >= 1).sum()))

print("\nLargest log2_fc (higher in Mutant):")
print(results.sort_values("log2_fc", ascending=False).head(5).round(2))

print("\nSmallest log2_fc (higher in Wildtype):")
print(results.sort_values("log2_fc").head(5).round(2))

# ---------- Mann-Whitney U test for every gene ----------
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

test = mannwhitneyu(expr_log[mut_ids].values, expr_log[wt_ids].values,
                    axis=1, alternative="two-sided")
results["p_value"] = test.pvalue

# ---------- Benjamini-Hochberg FDR across all tested genes ----------
results["fdr_q_value"] = multipletests(results["p_value"], method="fdr_bh")[1]

# ---------- Significant genes (rule from notes.md: FDR < 0.05 and |log2_fc| >= 1) ----------
results["significant"] = (results["fdr_q_value"] < 0.05) & (results["log2_fc"].abs() >= 1)

results = results.sort_values("p_value")
results.to_csv(data_dir / "diff_expr_results.csv")

sig = results[results["significant"]]
print("\n=== Differential expression results ===")
print("Genes tested:", len(results))
print("Raw p-value < 0.05:", int((results["p_value"] < 0.05).sum()))
print("FDR < 0.05 (any fold change):", int((results["fdr_q_value"] < 0.05).sum()))
print("Significant (FDR < 0.05 and |log2_fc| >= 1):", len(sig))
print("   higher in IDH-Mutant:", int((sig["log2_fc"] > 0).sum()))
print("   higher in IDH-Wildtype:", int((sig["log2_fc"] < 0).sum()))

top = results.head(10)[["log2_fc", "p_value", "fdr_q_value"]].copy()
top["log2_fc"] = top["log2_fc"].round(2)
top["p_value"] = top["p_value"].map(lambda x: f"{x:.1e}")
top["fdr_q_value"] = top["fdr_q_value"].map(lambda x: f"{x:.1e}")
print("\nTop 10 genes by p-value:")
print(top)

print("\nSaved data/processed/diff_expr_results.csv")