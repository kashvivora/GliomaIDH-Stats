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

# ---------- Volcano plot ----------
import matplotlib.pyplot as plt

fig_dir = Path("figures")
fig_dir.mkdir(parents=True, exist_ok=True)

plot_df = results.copy()
plot_df["neg_log10_fdr"] = -np.log10(plot_df["fdr_q_value"])

up_mut = plot_df[plot_df["significant"] & (plot_df["log2_fc"] > 0)]
up_wt = plot_df[plot_df["significant"] & (plot_df["log2_fc"] < 0)]
not_sig = plot_df[~plot_df["significant"]]

fig, ax = plt.subplots(figsize=(9, 7))
ax.scatter(not_sig["log2_fc"], not_sig["neg_log10_fdr"], s=6, color="lightgray",
           label=f"Did not pass both cutoffs ({len(not_sig):,})")
ax.scatter(up_wt["log2_fc"], up_wt["neg_log10_fdr"], s=8, color="tab:orange",
           label=f"Higher in IDH-Wildtype ({len(up_wt):,})")
ax.scatter(up_mut["log2_fc"], up_mut["neg_log10_fdr"], s=8, color="tab:blue",
           label=f"Higher in IDH-Mutant ({len(up_mut):,})")

# Cutoff lines (the same cutoffs as the rule in notes.md)
ax.axhline(-np.log10(0.05), color="gray", linestyle="--", linewidth=0.8)
ax.axvline(1, color="gray", linestyle="--", linewidth=0.8)
ax.axvline(-1, color="gray", linestyle="--", linewidth=0.8)

# Labels: the 5 most significant genes (smallest p-value) in each direction.
# Offsets are staggered (up and sideways) so the labels do not touch.

# Pick the 5 most significant genes in each direction (smallest p-value first)
top_mutant = up_mut.sort_values("p_value").head(5)
top_wildtype = up_wt.sort_values("p_value").head(5)

# How far each label sits from its dot, in points.
# We alternate two sideways distances (20 and 50) so neighbouring labels do not touch.
side_distances = [20, 50, 20, 50, 20]
height_step = 26   # each next label sits 26 points higher than the one before

# Labels for genes higher in IDH-Mutant (the labels go to the right)
step = 0
for gene in top_mutant.index:
    x = top_mutant.loc[gene, "log2_fc"]
    y = top_mutant.loc[gene, "neg_log10_fdr"]
    ax.annotate(gene, (x, y),
                xytext=(side_distances[step], 14 + height_step * step),
                textcoords="offset points", fontsize=8,
                arrowprops=dict(arrowstyle="-", color="gray", linewidth=0.5))
    step = step + 1

# Labels for genes higher in IDH-Wildtype (the labels go to the left)
step = 0
for gene in top_wildtype.index:
    x = top_wildtype.loc[gene, "log2_fc"]
    y = top_wildtype.loc[gene, "neg_log10_fdr"]
    ax.annotate(gene, (x, y),
                xytext=(-side_distances[step], 14 + height_step * step),
                textcoords="offset points", fontsize=8, ha="right",
                arrowprops=dict(arrowstyle="-", color="gray", linewidth=0.5))
    step = step + 1

ax.set_ylim(top=ax.get_ylim()[1] * 1.4)
ax.set_xlabel("log2 fold change (IDH-Mutant minus IDH-Wildtype)")
ax.set_ylabel("-log10 FDR q-value")
ax.set_title("Differential expression: IDH-Mutant vs IDH-Wildtype (TCGA LGG)")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=3, fontsize=10, markerscale=2.5, frameon=False)
plt.tight_layout()
plt.savefig(fig_dir / "volcano.png", dpi=300, bbox_inches="tight")
plt.close(fig)

print("\nSaved figures/volcano.png")
print("Labelled genes (up in Mutant):", up_mut.sort_values("p_value").head(5).index.tolist())
print("Labelled genes (up in Wildtype):", up_wt.sort_values("p_value").head(5).index.tolist())

# ---------- P-value histogram (sanity check) ----------
fig, ax = plt.subplots(figsize=(7, 5))
counts_h, edges_h, bars = ax.hist(results["p_value"], bins=20, range=(0, 1),
                                  color="lightsteelblue", edgecolor="white")
bars[0].set_facecolor("tab:blue")
ax.set_xlabel("Raw p-value (Mann-Whitney U)")
ax.set_ylabel("Number of genes")
ax.set_title("Distribution of raw p-values (17,552 genes)")
plt.tight_layout()
plt.savefig(fig_dir / "p_value_histogram.png", dpi=300)
plt.close(fig)

# Count the genes in each of the 20 slices, so the numbers can be checked
counts, edges = np.histogram(results["p_value"], bins=20, range=(0, 1))
print("\n=== P-value histogram (20 slices of width 0.05) ===")
for i in range(20):
    print(f"{edges[i]:.2f} to {edges[i + 1]:.2f}: {counts[i]}")

print("\nSaved figures/p_value_histogram.png")