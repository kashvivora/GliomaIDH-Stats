# GliomaIDH-Stats — Research & Pipeline Notes

## Phase 1: Key Concepts & Brat et al. (2015) Summary
- - Kept in a separate Word file

## Phase 2: Raw Data Inspection & Cohort Counts
- **Survival columns & age column:** `OS_MONTHS`, `OS_STATUS`, and `AGE` in `data_clinical_patient.txt` (513 patients with non-missing survival and age; 1 missing `OS_MONTHS`/`OS_STATUS`, 1 missing `AGE`)
- **Tumor grade file & column:** `GRADE` in `data_clinical_sample.txt` (264 `G3`, 248 `G2`, 2 `NaN`)
- **Patient ID vs. Sample ID linking rule:** First 12 characters (`TCGA-XX-XXXX`) link `PATIENT_ID` to `SAMPLE_ID` (`TCGA-XX-XXXX-01`)
- **Patients with survival data:** 513 with non-missing `OS_MONTHS` and `OS_STATUS` (388 `0:LIVING`, 125 `1:DECEASED`, 1 `NaN`)
- **Samples with mutation data (sequenced):** 514 sequenced samples (all 514 in `data_clinical_sample.txt`); 415 unique hotspot-mutant samples (`p.R132*` / `p.R172*` out of 416 `IDH1`/`IDH2` rows; 1 non-hotspot `p.V217delinsEGM`)
- **Samples with expression data:** 514 sample columns across 20,531 rows (13 missing `Hugo_Symbol`; 7 duplicate `Hugo_Symbol` after dropping missing)
- **Patients with all three:** 513 patients with survival + sequenced + expression
- **Mutation file columns:** `Hugo_Symbol` (gene), `HGVSp_Short` (protein change), `Tumor_Sample_Barcode` (sample ID)
- **Expression file columns:** `Hugo_Symbol`, `Entrez_Gene_Id`, then one column per sample (514)
- **Age range:** 14 to 87 (median 41), so the cohort is not limited to adults. The README says "lower-grade gliomas" and lists this in limitations.
- **Expression histogram:** 2,160 genes have a mean expression below 0.3 (the tall bar at the far left of the histogram), and 2,960 have a mean below 1. Low-expression genes will be filtered out before the gene analysis. The exact cutoff will be chosen and written down in Phase 5.
- **Exploration notebook:** `notebooks/01_eda_exploration.ipynb` is done (7 parts, all numbers match this file).


## Phase 3: Cleaning & Merging (`src/01_clean_merge.py`)

- **Excluded non-hotspot sample:** `TCGA-P5-A72U-01` (`IDH2 p.V217delinsEGM`, excluded so only canonical `IDH1 R132` and `IDH2 R172` hotspots are compared against sequenced wildtype samples).
- **Final cohort counts:** 513 matched samples total — **415 `IDH-Mutant`** and **98 `IDH-Wildtype`** (0 cohort samples missing from expression).
- **Subgroup breakdown (`cohort_summary.csv`):**
  - **IDH-Mutant (`n = 415`):** Median age `39.0` | Grade: `224` G2, `189` G3 (2 missing) | Survival: `341` living (`OS_EVENT = 0`), `73` deceased (`OS_EVENT = 1`), `1` missing survival/age.
  - **IDH-Wildtype (`n = 98`):** Median age `55.5` | Grade: `24` G2, `74` G3 | Survival: `46` living (`OS_EVENT = 0`), `52` deceased (`OS_EVENT = 1`).
- **Expression matrix (`expression_clean.csv.gz`):** `20,511` unique genes by `513` matched samples (after dropping 13 missing `Hugo_Symbol` rows and keeping the highest-mean expression row for the 7 duplicate gene symbols).
- **Processed outputs saved to `data/processed/`:** `cohort_clinical_clean.csv`, `expression_clean.csv.gz` (gitignored), and `cohort_summary.csv`.
- **Label order check:** hotspot is checked first. Overlap between hotspot and non-hotspot samples: `[]` (none)
- **Repeated samples or patients:** none. Each patient has one sample (514 samples, 514 patients in the sample file). The script printed no "PROBLEM" lines.

## Phase 4: Survival Analysis (`src/02_survival.py`)

- **Patients used:** 512 with survival data (414 IDH-Mutant, 98 IDH-Wildtype). 1 IDH-Mutant patient (`TCGA-R8-A6YH-01`) has no survival data and is left out of the survival analysis only.
- **Events:** 125 deaths (73 Mutant, 52 Wildtype) and 387 censored (341 Mutant, 46 Wildtype). Living patients are kept as censored.
- **Patients at 0 months:** 3 IDH-Mutant patients (`TCGA-P5-A5ET-01`, `TCGA-P5-A5EU-01`, `TCGA-TQ-A7RS-01`) have follow-up of 0 months and are censored (`OS_EVENT = 0`). They stay in the analysis as valid censored cases and do not create a drop in the curve.
- **Follow-up range:** IDH-Mutant 0.00 to 182.33 months, IDH-Wildtype 0.10 to 211.16 months.
- **Groups differ in age and grade:** median age 39.0 (Mutant) vs 55.5 (Wildtype). Grade 3: 189 of 415 (Mutant) vs 74 of 98 (Wildtype). So the grade and age split and the Cox model are needed. The first Kaplan-Meier curve is unadjusted.
- **At-risk table:** Mutant 414 at 0 mo, 62 at 60 mo, 10 at 132 mo. Wildtype 98 at 0 mo, 11 at 36 mo, 8 at 48 mo, 4 at 60 mo.
- **X-axis limit:** 0 to 132 months. I drew 150 and 220 first, then chose 132 by a rule: the last 12-month mark where the larger group (Mutant) still has at least 10 patients at risk.
- **Caution:** Wildtype has fewer than 10 patients at risk after 36 months, so its curve after that, and its 5-year survival (4 at risk), are very uncertain.
- **Log-rank test (unadjusted, Dec 17):** statistic 108.84, p = 1.76e-25.
- **Median survival (unadjusted):** Mutant 95.6 months (only 21 at risk at 96 months, so rough), Wildtype 23.7 months.
- **5-year survival (unadjusted):** Mutant 72.4% (62 at risk at 60 months), Wildtype 18.1% (only 4 at risk at 60 months, very uncertain).
- **Figure:** `figures/km_overall.png`. X-axis 0 to 132 months, ticks every 24 months plus 132, number-at-risk table under the plot.
- **Reading:** this is an unadjusted comparison. IDH-Mutant survival is higher. The grade and age split and the Cox model are still needed, because the groups differ in age and grade.

## Decisions & Rules Log

- **Non-hotspot `p.V217delinsEGM` sample:** Exclude this sample from the main hotspot-mutant vs. wildtype comparison and note it in limitations so non-canonical IDH2 variants do not blur the core R132/R172 grouping.
- **Duplicate `Hugo_Symbol` rows in expression:** After dropping missing `Hugo_Symbol` rows first, keep the single row with the highest mean expression across samples for any repeated gene symbol.
- **Missing clinical values:** Do not drop a patient from every analysis just because one field is missing; only require the columns needed for that specific test (for example, keep patients with missing `GRADE` in overall survival).
- **Cohort heterogeneity:** Note that IDH-wildtype LGG is biologically mixed and can include tumours with glioblastoma-like behaviour.
- **IDH label:** IDH1 R132 or IDH2 R172 counts as mutant. Hotspot is checked first. A sample that is not sequenced is never called wildtype.
- **Survival:** `OS_STATUS` becomes 0 (living, censored) and 1 (deceased). Living patients stay in.
- **Names used in every script:** `IDH-Mutant`, `IDH-Wildtype`, `IDH_STATUS`, `OS_EVENT`, `OS_MONTHS_NUM`, `AGE_NUM`, `GRADE`.
- **Survival plot:** X-axis ticks every 24 months, with 60 months (5 years) marked. A "number at risk" row goes under the plot, because the right end of the curve has few patients.
- **Missing survival:** The 1 patient with no survival data is dropped with `dropna` in the script, not left to the model.
- **Median observed time:** The median of all observed times (deaths and censored) is not the median survival. Report median survival from the Kaplan-Meier curve instead.
