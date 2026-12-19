# GliomaIDH-Stats

IDH mutation, gene expression, and survival in lower-grade gliomas (TCGA), analysed in Python.

**Status:** in progress

## Questions

1. Do IDH-mutant patients live longer than IDH-wildtype patients, even within the same grade and age group?
2. Which genes go up or down in IDH-mutant tumours?

## Data

Public TCGA Brain Lower Grade Glioma (PanCancer Atlas) from cBioPortal. The data is not stored in this repo. Download it and put these files in `data/raw/`:

- `data_clinical_patient.txt`
- `data_clinical_sample.txt`
- `data_mutations.txt`
- `data_mrna_seq_v2_rsem.txt`
- `cases_sequenced.txt` (from the `case_lists` folder)

## Repository structure

GliomaIDH-Stats/
├── data/
│   ├── raw/                  # downloaded TCGA files (gitignored)
│   └── processed/            # cleaned tables and results (the large expression file is gitignored)
├── notebooks/
│   └── 01_eda_exploration.ipynb
├── src/
│   ├── 01_clean_merge.py
│   ├── 02_survival.py
│   ├── 03_diff_expr.py
│   └── 04_gene_confounder_check.py
├── figures/                  # generated plots
├── requirements.txt
├── .gitignore
├── notes.md                  # working notes, decisions, and rules log
└── README.md

## Setup

1. Create and activate the virtual environment.

   **Windows (PowerShell):**
   ```powershell
   python -m venv .venv
   .\.venv\Scripts\Activate.ps1
   ```

   **macOS / Linux:**
   ```bash
   python3 -m venv .venv
   source .venv/bin/activate
   ```

2. Install the packages:
   ```bash
   pip install -r requirements.txt
   ```

3. (Optional) Register the Jupyter kernel for the notebook:
   ```bash
   python -m ipykernel install --user --name=gliomaidh-stats
   ```

## Pipeline (run in order)

1. **`src/01_clean_merge.py`**: labels IDH status only for sequenced samples (IDH1 R132, IDH2 R172). Missing data is never called wildtype. One sample with only a non-hotspot IDH2 change is excluded. Censored patients are kept. Repeated gene names keep the row with the highest mean expression. Saves `cohort_clinical_clean.csv`, `cohort_summary.csv`, and `expression_clean.csv.gz` to `data/processed/` (the expression file is not pushed to GitHub, so run the script to recreate it).
2. **`notebooks/01_eda_exploration.ipynb`**: looks at sample counts, missing values, clinical columns, IDH mutation counts, expression distributions, and the final cohort.
3. **`src/02_survival.py`**: Kaplan-Meier curves with log-rank tests (overall, within grade 2 and grade 3, and within the younger and older half of the cohort), median and 5-year survival, and a Cox model with IDH, age, and grade together, including an assumption check and an exploratory two-time-window version. Saves the figures to `figures/` and `cox_summary.csv` to `data/processed/`.
4. **`src/03_diff_expr.py`**: removes low-expression genes, then computes log2 fold change, Mann-Whitney U p-values, and Benjamini-Hochberg FDR. Draws a volcano plot and a p-value histogram, and saves `diff_expr_results.csv` to `data/processed/`.
5. **`src/04_gene_confounder_check.py`**: a descriptive check of the two most significant genes (AQP5, MIR9-3HG) inside each grade and age group, to see whether the IDH gap holds. Saves `gene_confounder_check.csv`. It needs the output of step 4.

## Results (preliminary)

**Status:** analysis in progress. The results have not yet been compared with the published papers (Brat 2015, Ceccarelli 2016).

**Cohort:** 513 TCGA lower-grade glioma samples (415 IDH-Mutant, 98 IDH-Wildtype). 512 have survival data.

**Survival** (`src/02_survival.py`)
- Unadjusted: median survival is 95.6 months for IDH-Mutant (rough, only 21 patients at risk at that time) and 23.7 months for IDH-Wildtype. 5-year survival is 72.4% vs 18.1%. The Wildtype number rests on 4 patients at risk and is very uncertain. Log-rank p = 1.76e-25.
- Within grade 2 and within grade 3, the Mutant curve stays above the Wildtype curve (log-rank p = 2.79e-04 and 1.85e-15). Grade 2 Wildtype has only 24 patients and 7 deaths, so that result is weak.
- Within the older half of the cohort the gap is large (p < 0.0001). In the younger half it is not significant (p = 0.124), but Wildtype has only 24 patients there, so this means too little data, not no effect.
- Cox model (IDH, age, and grade together): IDH-Wildtype hazard ratio 3.46 (95% range 2.34 to 5.11), on average over follow-up. The effect is not constant over time: exploratory hazard ratios are 5.57 in the first 24 months and 1.81 (0.96 to 3.41) after that.

**Differential expression** (`src/03_diff_expr.py`)
- 17,552 genes were tested after removing low-expression genes. 2,248 pass FDR < 0.05 and |log2 fold change| >= 1: 712 are higher in IDH-Mutant and 1,536 are higher in IDH-Wildtype.
- These results are not adjusted for age, grade, or tumour cell mix. A check on the two genes with the smallest p-values (AQP5, MIR9-3HG) found that the direction of the gap holds inside each grade and age group, but several of those subgroups are small (`src/04_gene_confounder_check.py`).

![Overall survival by IDH status](figures/km_overall.png)

*Overall survival. The x-axis stops at 132 months, where the larger group still has 10 patients at risk. The table under the plot shows how many patients remain.*

![Volcano plot](figures/volcano.png)

*Volcano plot of 17,552 genes. Labelled: the 5 most significant genes (smallest p-value) in each direction.*

## Limitations

**Data and design**
- Public TCGA data only, with no new experiments.
- Observational, so it shows association, not cause. Treatment details are limited.
- Uses IDH status only, not fuller panels such as 1p/19q.
- One cohort, unless a second one (such as CGGA) is added.
- The cohort includes patients aged 14 to 87, so it is not limited to adults.
- One sample with a non-hotspot IDH2 change (`p.V217delinsEGM`) was excluded from the main comparison.

**Group sizes**
- The IDH-Wildtype group is small (98 samples) and mixed, and can include tumours that behave like glioblastoma.
- Subgroups are small after splitting by grade and age. For example, grade 2 Wildtype has 24 patients and 7 deaths.
- Wildtype survival curves rest on few patients after about 36 months, so Wildtype 5-year survival (4 patients at risk) is very uncertain.

**Survival analysis**
- Kaplan-Meier curves and log-rank tests are not adjusted for other factors. Subgroup p-values are descriptive and are not corrected for multiple testing.
- The proportional hazards check failed for IDH (p = 0.0001), so the hazard ratio of 3.46 is an average over follow-up. The two-time-window result is exploratory, and its 24-month cut was chosen after looking at the survival plots.

**Gene expression analysis**
- The gene comparison is not adjusted for age, grade, or tumour cell mix. Bulk RNA mixes cancer, immune, and normal brain cells, and separating them needs a different method.
- Many genes change together, so the 2,248 significant genes are not independent findings.
- With 513 samples, most genes reach FDR < 0.05 (12,716 of 17,552). The fold change cutoff is what narrows the list, and the cutoffs are conventional values, not taken from a specific paper.
- The check inside grades and age groups covers only two genes and is descriptive.
- The results have not yet been compared with the genes reported in the published papers.

## References

- Brat et al. 2015. Comprehensive, Integrative Genomic Analysis of Diffuse Lower-Grade Gliomas. *NEJM*.
- Ceccarelli et al. 2016. Molecular Profiling Reveals Biologically Discrete Subsets and Pathways of Progression in Diffuse Glioma. *Cell*.