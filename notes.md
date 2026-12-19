# GliomaIDH-Stats — Research & Pipeline Notes

## Phase 1: Key Concepts & Brat et al. (2015) Summary
- Kept in a separate Word file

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

### Overall (unadjusted)
- **At-risk table:** Mutant 414 at 0 mo, 62 at 60 mo, 10 at 132 mo. Wildtype 98 at 0 mo, 11 at 36 mo, 8 at 48 mo, 4 at 60 mo.
- **X-axis limit:** 0 to 132 months. I drew 150 and 220 first, then chose 132 by a rule: the last 12-month mark where the larger group (Mutant) still has at least 10 patients at risk.
- **Caution:** Wildtype has fewer than 10 patients at risk after 36 months, so its curve after that, and its 5-year survival (4 at risk), are very uncertain.
- **Log-rank test (Dec 17):** statistic 108.84, p = 1.76e-25.
- **Median survival:** Mutant 95.6 months (only 21 at risk at 96 months, so rough), Wildtype 23.7 months.
- **5-year survival:** Mutant 72.4% (62 at risk at 60 months), Wildtype 18.1% (only 4 at risk at 60 months, very uncertain).
- **Figure:** `figures/km_overall.png`. X-axis 0 to 132 months, ticks every 24 months plus 132, number-at-risk table under the plot.
- **Reading:** this is an unadjusted comparison. IDH-Mutant survival is higher. The grade and age split and the Cox model are still needed, because the groups differ in age and grade.

### Grade split (unadjusted for age)
- **Patients / deaths:** G2 Mutant 224 / 30, G2 Wildtype 24 / 7, G3 Mutant 189 / 43, G3 Wildtype 74 / 45. 1 patient (Mutant, censored) has no grade and is left out of this split only.
- **Reading:** in both grades the Mutant curve stays above the Wildtype curve, so grade alone does not explain the overall gap.
- **Grade 2 results (Dec 17):** log-rank statistic 13.21, p = 2.79e-04. 5-year survival: Mutant 83.6% (40 at risk at 60 mo), Wildtype 58.7% (only 2 at risk). The printed medians (Mutant 130.8, Wildtype 117.4 months) are not reliable and are not quoted: the Wildtype median comes from a single patient, and the Mutant median is past the plot end where fewer than 10 are at risk.
- **Grade 2 caution:** Wildtype has only 24 patients and 7 deaths (5 in the first 24 months), and the confidence bands overlap after about 50 months. The drop to zero at about 117 months, seen in the first version of the plot that ran to 120 months, is a single patient and is no longer in the 0 to 72 month figure.
- **Grade 3 results (Dec 17):** log-rank statistic 63.22, p = 1.85e-15. Median survival: Mutant 75.0 months (past the plot end at 72 months, with few at risk, so rough), Wildtype 20.0 months. 5-year survival: Mutant 58.9% (22 at risk), Wildtype 8.2% (only 2 at risk, very uncertain).
- **Grade 3 is the clearest comparison:** 74 Wildtype with 45 deaths and 189 Mutant with 43 deaths. The confidence bands separate after about the first year (read from the plot).
- **Grade matters on its own:** within Mutant, 5-year survival is 83.6% (G2) vs 58.9% (G3). So grade has to be taken into account in the Cox model.
- **Grade plot axes:** both grade plots use 0 to 72 months, the same axis as the age plots (see the Subgroup plot axis rule in the Decisions & Rules Log). The first version of the G2 plot ran to 120 months.
- **Figures:** `figures/km_grade_G2.png`, `figures/km_grade_G3.png`

### Age split (unadjusted for grade)
- **Rule (written before drawing it):** split at the median age of the survival cohort (41.0 years). Younger = below 41.0, Older = 41.0 and above. No patient has missing age in this cohort.
- **Patients / deaths:** Younger Mutant 230 / 39, Younger Wildtype 24 / 7, Older Mutant 184 / 34, Older Wildtype 74 / 45.
- **Older group (Dec 18):** log-rank statistic 83.33, p = 6.94e-20. Median survival: Mutant 78.2 months (past the plot end at 72 months, so rough), Wildtype 19.5 months. 5-year survival: Mutant 65.6% (20 at risk). The Wildtype 5-year number (6.5%) rests on 1 patient and is not quoted.
- **Younger group (Dec 18):** log-rank statistic 2.37, p = 0.124. 5-year survival: Mutant 77.4% (42 at risk). Wildtype has only 24 patients and 7 deaths, with 3 at risk at 60 months, so its 5-year number (53.2%) and median (133.7 months, one patient) are not quoted. The confidence bands overlap heavily, so this means too little data to tell, not no effect.
- **Figures:** `figures/km_age_younger.png` and `figures/km_age_older.png`, both 0 to 72 months.
- **Caution:** subgroup p-values are descriptive and are not corrected for multiple testing.
- **Age vs grade check (Dec 18):** Wildtype Older: 12 G2 / 62 G3. Wildtype Younger: 12 G2 / 12 G3. Mutant Older: 93 / 91. Mutant Younger: 131 / 98 (1 missing grade). Age and grade are related (older Wildtype is mostly G3) but are not the same split. The equal Wildtype sizes and death counts in the age and grade splits (24 / 7 and 74 / 45) are different patients.

### Cox model (IDH, age, and grade together)
- **Model (Dec 18):** 511 patients (the 1 patient with no grade is left out) and 125 deaths. Factors: IDH-Wildtype (vs Mutant), age per 10 years, grade 3 (vs grade 2).
- **Hazard ratios (95% range):** IDH-Wildtype 3.46 (2.34 to 5.11), age per 10 years 1.56 (1.34 to 1.81), grade 3 2.45 (1.64 to 3.65). All p < 0.0001 (the printed table rounds this to 0.0; exact values are in `data/processed/cox_summary.csv`). Concordance 0.823.
- - **Reading:** after age and grade are taken into account, IDH-Wildtype patients have about 3.5 times the risk of death compared with IDH-Mutant patients, on average over follow-up. The effect is not constant over time (see the assumption check and the time windows below). This is an association, not a cause.
- **Assumption check:** failed for IDH (p = 0.0001) and borderline for age (p = 0.0491). Grade was not flagged. The IDH effect is not constant over time (the Wildtype curve falls fastest in the first 30 months, read from the plot), so 3.46 is an average over follow-up. Do not quote it without this caution.
- **Time windows (Dec 18, exploratory):** cut at 24 months, chosen after looking at the Kaplan-Meier plots. Adjusted for age and grade. Early (0 to 24 months): 511 patients, 56 deaths, IDH-Wildtype hazard ratio 5.57 (95% range 3.01 to 10.31), p = 4.4e-08. Late (after 24 months): 240 patients, 69 deaths, only 25 Wildtype patients, hazard ratio 1.81 (95% range 0.96 to 3.41), p = 0.068.
- **Reading:** the IDH effect is much larger in the first 2 years than later, which fits the failed assumption check. The late result is not significant but its range is wide, so it does not show that the effect vanishes. The late group only includes patients who survived 24 months, which may make the effect look smaller. In the README, report the overall 3.46 as an average over time, with this window result beside it.
- **Check against cBioPortal (Dec 18):** the cBioPortal overall survival curve (all patients mixed) sits between my Mutant and Wildtype curves and nearer the Mutant one. By eye it crosses 50% at roughly 70 to 80 months, and it ends at about 210 months, which matches my longest follow-up (211.16 months). Mixing my two groups by size gives about 62% at 60 months, and the cBioPortal curve looks to be around 60 to 65% there. This is a rough visual check only.

## Phase 5: Differential Expression (`src/03_diff_expr.py`)
### Rules (written before running anything)
- **Input:** `data/processed/expression_clean.csv.gz` (20,511 genes by 513 samples) and `cohort_clinical_clean.csv`. All 513 samples are used (415 IDH-Mutant, 98 IDH-Wildtype). Survival data is not needed here, so the patient with missing survival stays in.
- **Low-expression filter:** keep a gene only if its mean raw expression across all 513 samples is at least 1.
- **Transform:** log2(value + 1) on the raw values.
- **Log2 fold change:** mean of log2 expression in IDH-Mutant minus mean in IDH-Wildtype. Positive means higher in IDH-Mutant.
- **Test:** Mann-Whitney U (two-sided) for each gene, then Benjamini-Hochberg FDR across all genes that pass the filter.
- **Significant gene:** FDR below 0.05 and absolute log2 fold change of at least 1. These are common cutoffs, chosen before looking at the results.
- **Known limit:** the groups differ a lot in age and grade (see Phase 3), and this analysis is not adjusted for either. Some of the genes may reflect age, grade, or the mix of cells in the tumour, not IDH itself. This goes in the README limitations.

### Results so far
- **Input check (Dec 18):** expression matrix 20,511 genes by 513 samples, all 415 IDH-Mutant and 98 IDH-Wildtype samples found, no missing values, smallest value 0.0.
- **Low-expression filter:** 2,959 genes removed (mean raw expression below 1), 17,552 kept. The notebook count of 2,960 was made on the raw table before repeated gene names were handled, so the 1-gene difference is probably from that (not checked).
- **Log2 fold change (Dec 18):** 17,552 genes. 8,142 are higher in IDH-Mutant (log2_fc > 0) and 9,410 are higher in IDH-Wildtype (log2_fc < 0). 2,249 genes have |log2_fc| >= 1. These are effect sizes only, not yet tested.
- **Largest fold changes, higher in Mutant:** PRLHR 4.42, KLRC2 4.16, HMX1 3.76, FERMT1 3.56, SFRP2 3.49.
- **Largest fold changes, higher in Wildtype:** CHI3L1 -5.67, AQP5 -5.01, MOXD1 -4.83, POSTN -4.69, MEOX2 -4.46.
- **Differential expression (Dec 18):** 17,552 genes tested (Mann-Whitney U, two-sided, then Benjamini-Hochberg FDR). 13,007 genes have raw p < 0.05 and 12,716 have FDR < 0.05. So FDR alone selects most genes (72%), and the fold change cutoff is what narrows the list.
- **Significant genes (FDR < 0.05 and |log2_fc| >= 1):** 2,248 in total. 712 are higher in IDH-Mutant and 1,536 are higher in IDH-Wildtype.
- **Top 10 by p-value:** AQP5, FKBP9, TOM1L1, EMP3, KIAA0495, C6orf15, RAB34, FBXO17, MIR9-3HG, BMP2 (p from 1.9e-48 to 2.0e-45). AQP5 is also in the top 5 by fold change (-5.01). The ranking by p-value is not a ranking by effect size.
- **Caution:** not adjusted for age, grade, or tumour cell mix. Many genes change together, so the significant genes are not independent findings.
- **Output file:** `data/processed/diff_expr_results.csv` (gene, mean log2 in each group, log2_fc, p_value, fdr_q_value, significant).
- **To do (validation):** compare my top genes and the direction of the survival gap with Brat 2015 and Ceccarelli 2016, and write down what matches and what doesn't. Not done yet.
- **Volcano plot (Dec 19):** `figures/volcano.png`. X-axis is log2 fold change (Mutant minus Wildtype), y-axis is -log10 FDR q-value. Dashed lines at FDR 0.05 and |log2_fc| = 1 (the same cutoffs as the rule). Blue = higher in IDH-Mutant (712), orange = higher in IDH-Wildtype (1,536), gray = did not pass both cutoffs (15,304).
- **Labels (rule set before looking):** the 5 most significant genes (smallest p-value) in each direction. Higher in Mutant: MIR9-3HG, BMP2, FERMT1, RCOR2, ASB13. Higher in Wildtype: AQP5, FKBP9, TOM1L1, EMP3, KIAA0495. These are not the genes with the largest fold changes.
- **How the counts fit together:** 17,552 tested; 12,716 have FDR < 0.05; 2,248 of those also have |log2_fc| >= 1 (the significant genes). So 10,468 genes have FDR < 0.05 but a fold change under 2-fold, and 4,836 have FDR >= 0.05. The gray dots are not "no evidence": most of them are statistically significant with a small effect. The legend says "Did not pass both cutoffs" for this reason.
- **Why 2,248 and not 2,249:** 2,249 genes have |log2_fc| >= 1, and 1 of them has FDR >= 0.05.
- **P-value histogram (Dec 19):** `figures/p_value_histogram.png`. 20 slices of width 0.05; the 20 counts add up to 17,552. First slice (0 to 0.05) has 13,007 genes, the same as the count with raw p < 0.05. The other slices fall from 669 to about 150 to 170 and then stay flat up to 1.0, with no hump in the middle and no spike near 1. So the test behaved as expected. The tall first bar is expected too, because 513 samples give the test a lot of power.
- **Direction check (Dec 19):** done in the confounder check. For AQP5 the Mutant mean is 1.41 and the Wildtype mean is 6.42 (log2_fc -5.01). For MIR9-3HG the Mutant mean is 11.23 and the Wildtype mean is 8.67 (log2_fc +2.56). So positive means higher in IDH-Mutant, as written in the rule.

### Confounder check on top genes (rule written Dec 18, before running)
- **Why:** the IDH groups differ in age and grade, and bulk RNA mixes cell types. A gene can look tied to IDH when it follows grade or age instead. The Phase 5 results are not adjusted for any of this.
- **Genes checked, by rule:** the gene with the smallest p-value in each direction among the significant genes. Higher in Wildtype: AQP5. Higher in Mutant: MIR9-3HG.
- **What will be printed:** mean log2 expression, median log2 expression, and the number of samples for (1) IDH status by grade (G2, G3), (2) IDH status by age group (below or above the median age of 41.0), and (3) IDH status by grade and age group together. Samples with missing grade are left out of the tables that use grade. Any cell with fewer than 20 samples is flagged as small.
- **How it will be read:** by comparing the Mutant minus Wildtype difference inside each grade, inside each age group, and inside each grade-and-age cell with the pooled difference. If the direction is the same everywhere and the size is similar, the gap is not explained by grade or age. If it shrinks or flips, they explain part of it. There is no formal test here, and small cells are not over-read. A model that adjusts for grade and age together is possible later but is not part of this step.
- **Limits:** only 2 genes, descriptive only. It says nothing about the other significant genes, or about cell mix, because bulk RNA cannot separate cancer, immune, and normal cells without a separate method.
- **Results (Dec 18):** median age used 41.0 (missing grade = 2, missing age = 1). The pooled difference matched Phase 5 for both genes (AQP5 -5.01, MIR9-3HG 2.56). Differences are Mutant minus Wildtype in log2(value + 1).
- **AQP5 (higher in Wildtype):** -4.60 in G2 and -5.24 in G3; -4.10 in the younger group and -5.31 in the older group. In the four grade-and-age cells it ranges from -4.08 to -5.44, and three of the four cells have only 12 Wildtype samples.
- **MIR9-3HG (higher in Mutant):** +2.46 in G2 and +2.55 in G3; +2.17 in the younger group and +2.66 in the older group. In the four grade-and-age cells it ranges from +1.55 to +2.78, and three of the four cells have only 12 Wildtype samples (the smallest value, G3 younger, is one of them).
- **Reading:** for both genes the gap keeps its direction and stays large inside every grade, age group, and grade-and-age cell, so for these two genes grade and age do not explain it. The gap is somewhat smaller in the younger groups, mostly in cells with 12 to 24 Wildtype samples, and I do not read that as a pattern.
- **Limits:** two genes only, descriptive only, no confidence ranges, no test. It says nothing about cell mix or about the other significant genes. Output file: `data/processed/gene_confounder_check.csv`.


## Decisions & Rules Log
- **Non-hotspot `p.V217delinsEGM` sample:** Exclude this sample from the main hotspot-mutant vs. wildtype comparison and note it in limitations so non-canonical IDH2 variants do not blur the core R132/R172 grouping.
- **Duplicate `Hugo_Symbol` rows in expression:** After dropping missing `Hugo_Symbol` rows first, keep the single row with the highest mean expression across samples for any repeated gene symbol.
- **Missing clinical values:** Do not drop a patient from every analysis just because one field is missing; only require the columns needed for that specific test (for example, keep patients with missing `GRADE` in overall survival).
- **Cohort heterogeneity:** Note that IDH-wildtype LGG is biologically mixed and can include tumours with glioblastoma-like behaviour.
- **IDH label:** IDH1 R132 or IDH2 R172 counts as mutant. Hotspot is checked first. A sample that is not sequenced is never called wildtype.
- **Survival:** `OS_STATUS` becomes 0 (living, censored) and 1 (deceased). Living patients stay in.
- **Names used in every script:** `IDH-Mutant`, `IDH-Wildtype`, `IDH_STATUS`, `OS_EVENT`, `OS_MONTHS_NUM`, `AGE_NUM`, `GRADE`.
- **Survival plot:** x-axis ticks every 24 months, with 60 months (5 years) marked and a number-at-risk table under the plot. Only patients with survival data are used (the one patient without it is dropped in the script with `dropna`, not left to the model).
- **X-axis limit rule:** stop at the last 12-month mark where the larger group (Mutant) still has at least 10 patients at risk. For the overall plot this gives 132 months.
- **Subgroup plot axis (changed Dec 18):** the four subgroup plots (grade 2, grade 3, younger, older) all use 0 to 72 months, so they can be compared side by side. 72 months is the last 12-month mark where every subgroup still has at least 10 Mutant patients at risk (the grade 3 and older groups limit it). Only the pictures are cut: medians, 5-year survival, and p-values use all patients.
- **When to trust a survival number:** quote a median or 5-year survival without a caution only if at least 10 patients are at risk at that time. Otherwise write the at-risk count next to it and mark it uncertain, or do not quote it.
- **Median survival:** take it from the Kaplan-Meier curve, not from the median of all observed times, which mixes deaths and censored patients.
- **Grade plots:** show 95% confidence bands, so the uncertainty in small groups is visible.
- **Unadjusted vs adjusted:** Kaplan-Meier curves and log-rank tests do not account for other factors. Only the Cox model (IDH, age, and grade together) gives an adjusted result.
