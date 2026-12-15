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

```text
GliomaIDH-Stats/
├── data/
│   ├── raw/                # downloaded TCGA files (gitignored)
│   └── processed/          # cleaned and merged tables
├── notebooks/
│   └── 01_eda_exploration.ipynb
├── src/
│   ├── 01_clean_merge.py
│   ├── 02_survival.py
│   └── 03_diff_expr.py
├── figures/                # generated plots
├── requirements.txt
├── .gitignore
└── README.md
```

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
2. **`notebooks/01_eda_exploration.ipynb`**: looks at sample counts, missing values, clinical columns, and expression distributions.
3. **`src/02_survival.py`**: Kaplan-Meier curves with log-rank tests, median and 5-year survival, survival by grade and age band, and a Cox model with IDH, age, and grade together.
4. **`src/03_diff_expr.py`**: log2 fold change on log-transformed values, Mann-Whitney U with Benjamini-Hochberg FDR, a volcano plot, and a heatmap of the top genes.

## Results

To be added after the analysis is finished (summary tables, key findings, and figures from `figures/`).

## Limitations

- Public TCGA data only, with no new experiments.
- Observational, so it shows association, not cause. Treatment details are limited.
- Uses IDH status only, not fuller panels such as 1p/19q.
- Small subgroups after splitting by grade and age.
- Bulk RNA mixes many cell types.
- One cohort, unless a second one (such as CGGA) is added.
- The IDH-wildtype group is small (98 samples) and mixed, and can include tumours that behave like glioblastoma.
- One sample with a non-hotspot IDH2 change (`p.V217delinsEGM`) was excluded from the main comparison.
- The cohort includes patients aged 14 to 87, so it is not limited to adults.

## References

- Brat et al. 2015. Comprehensive, Integrative Genomic Analysis of Diffuse Lower-Grade Gliomas. *NEJM*.
- Ceccarelli et al. 2016. Molecular Profiling Reveals Biologically Discrete Subsets and Pathways of Progression in Diffuse Glioma. *Cell*.