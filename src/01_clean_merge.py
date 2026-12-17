from pathlib import Path
import pandas as pd

# Run this from the project folder:  python src/01_clean_merge.py-
raw_dir = Path("data/raw")
out_dir = Path("data/processed")
out_dir.mkdir(parents=True, exist_ok=True)

# ---------- Load raw tables ----------
patient = pd.read_csv(raw_dir / "data_clinical_patient.txt", sep="\t", comment="#", low_memory=False)
sample = pd.read_csv(raw_dir / "data_clinical_sample.txt", sep="\t", comment="#", low_memory=False)
mut = pd.read_csv(raw_dir / "data_mutations.txt", sep="\t", comment="#", low_memory=False)
expr = pd.read_csv(raw_dir / "data_mrna_seq_v2_rsem.txt", sep="\t", comment="#", low_memory=False)

# Reads cases_sequenced.txt as text and loops line by line.
seq_ids = []
for line in (raw_dir / "cases_sequenced.txt").read_text(encoding="utf-8", errors="ignore").splitlines():
# Finds the line starting with "case_list_ids:", splits at the first colon (split(":", 1)), splits the ID list on tabs ("\t"), strips whitespace, and drops empty strings.
    if line.startswith("case_list_ids:"):
        seq_ids = [x.strip() for x in line.split(":", 1)[1].strip().split("\t") if x.strip()]
seq_set = set(seq_ids)

# ---------- Part 1: IDH hotspot labels & odd-sample check ----------

# Filters mut to rows where Hugo_Symbol is "IDH1" or "IDH2", and makes a .copy()
idh_all = mut[mut["Hugo_Symbol"].isin(["IDH1", "IDH2"])].copy()

#
is_hotspot = (
    ((idh_all["Hugo_Symbol"] == "IDH1") & idh_all["HGVSp_Short"].astype(str).str.startswith("p.R132"))
    | ((idh_all["Hugo_Symbol"] == "IDH2") & idh_all["HGVSp_Short"].astype(str).str.startswith("p.R172"))
)
non_hotspot_samples = set(idh_all.loc[~is_hotspot, "Tumor_Sample_Barcode"].dropna().astype(str))
hotspot_samples = set(idh_all.loc[is_hotspot, "Tumor_Sample_Barcode"].dropna().astype(str))

# Prints any non-hotspot samples (TCGA-P5-A72U-01) and checks whether any sample appears in both sets (hotspot_samples & non_hotspot_samples).
print("Non-hotspot IDH samples:", sorted(non_hotspot_samples))
print("Overlap between hotspot and non-hotspot samples:", sorted(hotspot_samples & non_hotspot_samples))

sample_df = sample.copy()
sample_df["SEQUENCED"] = sample_df["SAMPLE_ID"].isin(seq_set)

def label_idh(row):
    sid = row["SAMPLE_ID"]
    if not row["SEQUENCED"]:
        return "Not_Sequenced"
    if sid in hotspot_samples:          # a real hotspot mutation always counts as mutant
        return "IDH-Mutant"
    if sid in non_hotspot_samples:      # only a non-hotspot change: leave out
        return "Exclude_NonHotspot"
    return "IDH-Wildtype"

sample_df["IDH_STATUS"] = sample_df.apply(label_idh, axis=1)
print("\nSample IDH_STATUS counts:")
print(sample_df["IDH_STATUS"].value_counts(dropna=False))

# ---------- Part 2: Clinical cleaning, merge & expression cleaning ----------
patient_df = patient.copy()
status_map = {"0:LIVING": 0, "1:DECEASED": 1}
patient_df["OS_EVENT"] = patient_df["OS_STATUS"].map(status_map)
patient_df["OS_MONTHS_NUM"] = pd.to_numeric(patient_df["OS_MONTHS"], errors="coerce")
patient_df["AGE_NUM"] = pd.to_numeric(patient_df["AGE"], errors="coerce")

# Inner-joins sample_df and patient_df on PATIENT_ID so only patients present in both clinical tables are kept, carrying over the selected sample and patient columns.
merged_df = pd.merge(
    sample_df[["PATIENT_ID", "SAMPLE_ID", "GRADE", "SEQUENCED", "IDH_STATUS"]],
    patient_df[["PATIENT_ID", "AGE_NUM", "OS_MONTHS_NUM", "OS_STATUS", "OS_EVENT"]],
    on="PATIENT_ID",
    how="inner",
)

# Keep only sequenced samples that are clearly Mutant or Wildtype
cohort_df = merged_df[merged_df["IDH_STATUS"].isin(["IDH-Mutant", "IDH-Wildtype"])].copy()


# Clean expression matrix: drop missing gene names, keep the highest-mean row for repeated names

expr_clean = expr.dropna(subset=["Hugo_Symbol"]).copy()  # Remove rows with missing gene symbols
expr_sample_cols = [c for c in expr_clean.columns if c not in ("Hugo_Symbol", "Entrez_Gene_Id")]   # List all cols except Hugo_Symbol and Entrez_Gene_Id
expr_clean[expr_sample_cols] = expr_clean[expr_sample_cols].apply(pd.to_numeric, errors="coerce")
expr_clean = expr_clean.copy()
expr_clean["_mean_expr"] = expr_clean[expr_sample_cols].mean(axis=1, skipna=True) # Mean expression across samples per row
expr_clean = (
    expr_clean.sort_values("_mean_expr", ascending=False)
    .drop_duplicates(subset=["Hugo_Symbol"], keep="first")
    .drop(columns=["_mean_expr"])
    .set_index("Hugo_Symbol")
    .sort_index()
)
expr_cohort_cols = [c for c in cohort_df["SAMPLE_ID"] if c in expr_clean.columns]
expr_out = expr_clean[expr_cohort_cols]

# ---------- Save ----------
cohort_df.to_csv(out_dir / "cohort_clinical_clean.csv", index=False)
expr_out.to_csv(out_dir / "expression_clean.csv.gz")   # .gz keeps the file small

# ---------- Print final counts ----------
print("\n=== Final Cohort Summary ===")
print("Total cohort rows (IDH-Mutant + IDH-Wildtype):", len(cohort_df))
print(cohort_df["IDH_STATUS"].value_counts())
print("\nOS_EVENT counts (0=LIVING, 1=DECEASED):")
print(cohort_df["OS_EVENT"].value_counts(dropna=False))
print("\nGRADE counts in cohort:")
print(cohort_df["GRADE"].value_counts(dropna=False))
print("\nExpression clean shape (genes x matched samples):", expr_out.shape)

# ---------- Checks ----------
if not cohort_df["SAMPLE_ID"].is_unique:
    print("PROBLEM: some samples are repeated")

if not cohort_df["PATIENT_ID"].is_unique:
    print("PROBLEM: a patient has more than one sample")

if not expr_out.index.is_unique:
    print("PROBLEM: some gene names are repeated")

print("Cohort samples missing from expression:", len(cohort_df) - expr_out.shape[1])
print("Missing survival (OS_EVENT or OS_MONTHS_NUM):",
      int((cohort_df["OS_EVENT"].isna() | cohort_df["OS_MONTHS_NUM"].isna()).sum()))
print("Missing age:", int(cohort_df["AGE_NUM"].isna().sum()))

# ---------- Cohort summary table ----------
summary = cohort_df.groupby("IDH_STATUS").agg(
    n=("SAMPLE_ID", "count"),
    median_age=("AGE_NUM", "median"),
    grade2=("GRADE", lambda g: int((g == "G2").sum())),
    grade3=("GRADE", lambda g: int((g == "G3").sum())),
    living=("OS_EVENT", lambda e: int((e == 0).sum())),
    deceased=("OS_EVENT", lambda e: int((e == 1).sum())),
)
summary.to_csv(out_dir / "cohort_summary.csv")
print("\n=== Cohort summary table ===")
print(summary)