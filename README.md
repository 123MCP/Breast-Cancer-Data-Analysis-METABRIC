# Breast Cancer Molecular Subtypes, Genomics, and Survival in METABRIC

An end-to-end clinical and genomic survival analysis of the **METABRIC** (*Molecular Taxonomy of Breast Cancer International Consortium*) breast cancer cohort (**1,904 patients**; 31 clinical attributes, 489 mRNA expression z-scores, and 173 somatic mutation profiles).

## Executive Summary

Molecular subtypes in breast cancer reflect fundamentally distinct tumor biology, driver mutations, and long-term outcomes. Using the METABRIC cohort, this study evaluates survival stratification across PAM50 + claudin-low subtypes under both **Overall Survival (OS)** and **Breast Cancer-Specific Survival (BCSS)**, characterizes subtype-specific somatic mutations and transcriptional modules, and benchmarks whether molecular and genomic features improve survival prediction over routine clinical pathology in leakage-free cross-validation.

### Key Findings
- **Competing non-cancer mortality reshapes subtype rankings:** Overall survival separates strongly across subtypes ($\chi^2 = 52.68$, $p = 3.92 \times 10^{-10}$), but censoring the **478 non-cancer deaths** nearly doubles subtype separation in BCSS ($\chi^2 = 94.41$, $p = 7.95 \times 10^{-19}$) and reveals **LumA** as having the highest 5-year (92.9%) and 10-year (83.4%) cancer-specific survival.
- **Sharp genomic partitioning:** Canonical drivers split starkly by subtype—*TP53* is mutated in **88.4%** of Basal and **70.0%** of Her2 tumors vs. **11.8%** of LumA ($q = 3.09 \times 10^{-124}$), whereas *PIK3CA* (**57.4%**), *GATA3* (**19.6%**), and *MAP3K1* (**16.2%**) are strongly enriched in LumA. In contrast, the long gene *AHNAK2* shows no significant subtype enrichment ($q = 0.309$), consistent with background passenger mutation rates.
- **Clinical staging carries the primary prognostic signal:** Under leakage-free 5-fold stratified cross-validation ($n = 1,843$), a Random Forest trained on routine clinical and pathology variables achieves **0.760 ± 0.033** ROC-AUC. Adding PAM50 subtype (**0.764 ± 0.028**) or full gene-level genomics (**0.764 ± 0.018**) yields a small, statistically non-significant gain ($\Delta\text{AUC} = +0.005$, 95% CI $[-0.013, +0.022]$, paired bootstrap $p = 0.589$), mirrored by full-cohort Cox Proportional Hazards modeling (C-index **0.671** → **0.676** across all 1,897 patients).

---

## 1. Cohort & Methodology

- **Cohort quality control ($n = 1,897$):** Vital status was verified directly against `death_from_cancer` (`622` died of disease, `480` died of other causes, `801` living, `1` missing). Excluding the `6` unclassified (`NC`) tumors and `1` patient with missing vital status yields a primary cohort of **1,897 patients** (median age 61.7 years; median living follow-up 157.9 months; `619` breast cancer deaths and `478` non-cancer deaths).
- **Survival endpoints:** Kaplan–Meier curves and multivariate log-rank tests (`lifelines`) were computed for both **Overall Survival** (all-cause mortality) and **Breast Cancer-Specific Survival** (non-cancer deaths right-censored).
- **Genomic landscapes:** All 173 mutation columns were parsed into binary indicators (`mutated` vs. `wild-type`) and tested for subtype enrichment via $\chi^2$ contingency tests with Benjamini–Hochberg FDR correction. The top 15 subtype-distinguishing mRNA genes were selected via one-way ANOVA $F$-statistics across subtypes and grouped by peak-subtype expression.
- **Leakage-free 5-year classification ($n = 1,843$):** Patients censored alive before 60 months were excluded to preserve unbiased 5-year labels (**77.6%** 5-year OS). To avoid leaking molecular information into the clinical baseline, `pam50_+_claudin-low_subtype` and `mutation_count` were separated from routine clinical/pathology features into three tiers:
  1. **Clinical Only:** Age, tumor size, stage, positive lymph nodes, Nottingham Prognostic Index (NPI), grade, therapies, and IHC receptor status (`ER`, `PR`, `HER2`).
  2. **Clinical + PAM50:** Tier 1 + PAM50/claudin-low subtype + total mutation count.
  3. **Clinical + Full Genomic:** Tier 2 + all 489 mRNA z-scores and 173 binary mutation flags, with in-fold `SelectKBest(f_classif, k=60)`, imputation, and scaling strictly inside a `scikit-learn` pipeline.
  - Both **Random Forest** (300 trees, `max_depth=8`, `min_samples_leaf=5`) and **L2 Logistic Regression** (`C=0.05`) were benchmarked via **5-fold stratified CV**, paired bootstrap significance testing (2,000 resamples on out-of-fold probabilities), and **grouped out-of-fold permutation importance**.
- **Full-cohort Cox Proportional Hazards ($n = 1,897$):** To retain all censored patients without dichotomizing follow-up at 60 months, a penalized Cox PH model (`lifelines.CoxPHFitter`) was evaluated via 5-fold CV (Harrell's C-index) alongside multivariable Hazard Ratios.

---

## 2. Results

### 2.1 Overall vs. Breast Cancer-Specific Survival by Subtype

Overall survival differed substantially across subtypes ($\chi^2 = 52.68$, $p = 3.92 \times 10^{-10}$), with median OS spanning **104.0 months** in Her2-enriched patients to **219.2 months** in claudin-low. However, because **LumA** patients are older at diagnosis (median 63.2 vs. 58.4 years in claudin-low and 54.5 in Basal), they experience a higher burden of non-cancer mortality over long follow-up. Censoring non-cancer deaths in the BCSS analysis nearly doubles subtype separation ($\chi^2 = 94.41$, $p = 7.95 \times 10^{-19}$) and confirms **LumA** as the most favorable cancer-specific prognosis (**92.9%** 5-year and **83.4%** 10-year BCSS).

| Subtype | $n$ | Median Age (yr) | Median OS (mo) | 5-Yr OS (%) | 10-Yr OS (%) | 5-Yr BCSS (%) | 10-Yr BCSS (%) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **claudin-low** | 199 | 58.4 | 219.2 | 80.7 | 66.4 | 82.2 | 74.5 |
| **LumA** | 678 | 63.2 | 186.4 | 87.5 | 68.7 | **92.9** | **83.4** |
| **Normal** | 140 | 57.8 | 158.5 | 79.0 | 59.7 | 84.2 | 72.1 |
| **Basal** | 199 | 54.5 | 130.9 | 61.2 | 50.3 | 63.8 | 60.0 |
| **LumB** | 461 | 66.2 | 123.0 | 76.0 | 50.9 | 80.6 | 63.6 |
| **Her2** | 220 | 58.8 | 104.0 | 64.4 | 46.7 | 67.3 | 53.4 |

<img src="figures/km_survival_by_subtype.png" alt="Kaplan-Meier overall survival and breast cancer-specific survival curves across six PAM50 and claudin-low subtypes" width="900">

---

### 2.2 Somatic Mutation & mRNA Expression Landscapes

Somatic alterations separate luminal and aggressive non-luminal disease:
- **Basal & Her2** tumors are heavily dominated by *TP53* mutations (**88.4%** in Basal, **70.0%** in Her2, vs. **11.8%** in LumA; $q = 3.09 \times 10^{-124}$).
- **LumA** tumors show strong enrichment of canonical luminal drivers—*PIK3CA* (**57.4%** vs. **16.1%** in Basal), *GATA3* (**19.6%** vs. **0.0%** in Basal), and *MAP3K1* (**16.2%** vs. **4.5%** in Basal), all $q < 10^{-7}$.
- **Driver vs. passenger-prone genes:** Very large genes such as *MUC16*, *AHNAK2*, and *SYNE1* frequently accumulate background passenger mutations; notably, *AHNAK2* shows uniform mutation prevalence (14.1%–20.5%) with no significant subtype enrichment ($q = 0.309$).

<img src="figures/mutation_rates_by_subtype.png" alt="Heatmap of somatic mutation frequencies across molecular subtypes for the top 8 mutated genes with Benjamini-Hochberg FDR significance" width="800">

One-way ANOVA across the 489 mRNA genes highlights two opposing transcriptional programs:
- **Luminal / hormone-responsive module (`LumA` & `LumB`):** Elevated expression of *MAPT*, *GATA3*, *APH1B*, *BCL2*, *ERBB3*, and *IGF1R* (strongly repressed in Basal and claudin-low tumors).
- **Cell-cycle & proliferation module (`Basal`, with partial elevation in `Her2` / `LumB`):** High expression of *CCNE1* (+1.61 z-score), *CHEK1* (+1.48), *E2F3* (+1.47), *CDC25A* (+1.36), *EGFR* (+1.35), *CDK6* (+1.31), *E2F2* (+1.15), *AURKA* (+1.05), and *CDK1* (+0.93).

<img src="figures/mrna_expression_heatmap.png" alt="Heatmap of top 15 ANOVA-selected mRNA expression signatures grouped by peak molecular subtype" width="780">

---

### 2.3 Leakage-Free 5-Year Survival Prediction

Across 5-fold stratified cross-validation ($n = 1,843$; 77.6% 5-year OS), routine clinical and pathology variables already capture virtually all discriminative signal for 5-year all-cause survival. Adding PAM50 subtype or 60 in-fold selected genomic features yields a small, non-significant improvement for Random Forest ($\Delta\text{AUC} = +0.005$, paired bootstrap $p = 0.143$ for +PAM50 and $p = 0.589$ for +Full Genomic) while slightly reducing fold-to-fold variance and nudging PR-AUC from `0.903` to `0.910`. For L2 Logistic Regression, adding high-dimensional genomic features slightly degrades generalization (`0.760` → `0.753`).

| Model | Feature Tier | 5-Fold CV ROC-AUC | OOF ROC-AUC | 5-Fold CV PR-AUC | 5-Fold CV Brier | Paired Bootstrap $\Delta\text{AUC}$ (vs. Clinical) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **Random Forest** | Clinical Only | 0.760 ± 0.033 | 0.758 | 0.903 ± 0.012 | 0.145 ± 0.007 | *Reference* |
| **Random Forest** | Clinical + PAM50 | 0.764 ± 0.028 | 0.762 | 0.906 ± 0.012 | 0.145 ± 0.006 | +0.005 ([-0.002, +0.011], $p = 0.143$) |
| **Random Forest** | Clinical + Full Genomic | **0.764 ± 0.018** | **0.762** | **0.910 ± 0.011** | 0.147 ± 0.004 | +0.005 ([-0.013, +0.022], $p = 0.589$) |
| **L2 Logistic Regression** | Clinical Only | 0.760 ± 0.028 | 0.757 | 0.907 ± 0.010 | 0.146 ± 0.007 | *Reference* |
| **L2 Logistic Regression** | Clinical + PAM50 | 0.762 ± 0.028 | 0.760 | 0.907 ± 0.010 | 0.146 ± 0.006 | +0.003 ([-0.003, +0.009], $p = 0.330$) |
| **L2 Logistic Regression** | Clinical + Full Genomic | 0.753 ± 0.030 | 0.752 | 0.906 ± 0.014 | 0.150 ± 0.009 | -0.006 ([-0.022, +0.011], $p = 0.519$) |

<img src="figures/ml_roc_curve_comparison.png" alt="5-fold cross-validated ROC curves and model benchmark across Clinical Only, Clinical + PAM50, and Clinical + Full Genomic feature tiers" width="900">

**Grouped out-of-fold permutation importance** confirms why clinical features dominate without the continuous-variable bias of Gini impurity:
- **Top 4 predictors** are all clinical/pathology variables: **Age at Diagnosis** (mean AUC drop `0.0206`), **Nottingham Prognostic Index** (`0.0198`), **Positive Lymph Nodes** (`0.0156`), and **Tumor Size** (`0.0125`).
- Among genomic features, **`TP53` somatic mutation** ranks **#5 overall** (`0.0027 ± 0.0010`), ahead of tumor stage (`0.0024`) and individual mRNA transcripts such as *FLT3*, *MAPT*, *APH1B*, *E2F2*, and *GATA3*.

<img src="figures/ml_feature_importance.png" alt="Top 15 predictors of 5-year overall survival ranked by out-of-fold permutation importance and color-coded by feature modality" width="800">

---

### 2.4 Full-Cohort Time-to-Event Modeling (Penalized Cox PH)

Modeling continuous survival across **all 1,897 classified patients** via 5-fold cross-validated penalized Cox Proportional Hazards yields the same pattern:
- **Clinical & Pathology Only:** C-index = `0.671 ± 0.013`
- **Clinical + PAM50 Subtype:** C-index = `0.675 ± 0.013`
- **Clinical + Top 30 In-Fold mRNA:** C-index = `0.676 ± 0.013`

In the multivariable model, the strongest independent predictors of higher all-cause mortality are **positive lymph nodes** ($\text{HR} = 1.50$, $p < 0.001$), **age at diagnosis** ($\text{HR} = 1.48$ per decade, $p < 0.001$), **HER2-positive status** ($\text{HR} = 1.29$, $p = 0.014$), **LumB subtype vs. LumA** ($\text{HR} = 1.26$, $p = 0.004$), **histologic grade** ($\text{HR} = 1.12$, $p = 0.035$), and **tumor size** ($\text{HR} = 1.09$ per 10 mm, $p < 0.001$). **Radiotherapy** is associated with lower mortality ($\text{HR} = 0.76$, $p < 0.001$).

<img src="figures/cox_hazard_ratios.png" alt="Forest plot of multivariable Cox proportional hazards ratios with 95% confidence intervals across all 1,897 patients" width="820">

---

## 3. Clinical Context & Limitations

- **Historical treatment era:** Her2-enriched patients exhibit the worst median OS (`104.0` months) largely because METABRIC enrolled patients prior to routine adoption of HER2-targeted therapies (e.g., trastuzumab). Modern HER2+ outcomes are substantially improved.
- **Confounding by indication:** Because METABRIC is observational, treatment covariates (such as chemotherapy $\text{HR} = 1.20$, $p = 0.095$) reflect clinical selection of higher-risk tumors rather than causal treatment harm.
- **Competing risks & endpoint specificity:** Nearly 44% of all-cause deaths are non-cancer deaths, making age a dominant predictor of OS. Extending the Cox model to **Fine–Gray subdistribution hazards** for BCSS and training survival models specifically on cancer-specific mortality is a natural next step.
- **External validation:** Although 5-fold stratified CV eliminates train/test leakage and quantifies variance within METABRIC, validating gene-level signatures on an independent cohort such as **TCGA-BRCA** is required to establish cross-cohort transportability.

---

## 4. Repository Structure & Reproducibility

```text
Breast-Cancer-Data-Analysis-METABRIC/
├── METABRIC_Analysis.ipynb       # Modular, executed end-to-end analysis notebook
├── requirements.txt              # Python dependencies
├── figures/                      # Publication-grade 300 DPI figures
│   ├── km_survival_by_subtype.png
│   ├── mutation_rates_by_subtype.png
│   ├── mrna_expression_heatmap.png
│   ├── ml_roc_curve_comparison.png
│   ├── ml_feature_importance.png
│   └── cox_hazard_ratios.png
└── data/                         # (Git-ignored) Place METABRIC_RNA_Mutation.csv.zip here
```

### How to Reproduce Locally
1. Download `METABRIC_RNA_Mutation.csv.zip` from the [Kaggle METABRIC dataset](https://www.kaggle.com/datasets/raghadalharbi/breast-cancer-gene-expression-profiles-metabric/data) and place it in `data/`.
2. Install dependencies and run the notebook:
   ```bash
   python -m venv .venv
   # Activate virtual environment, then:
   pip install -r requirements.txt
   jupyter notebook METABRIC_Analysis.ipynb
   ```
   *(The notebook automatically detects the dataset in `./data/`, the repo root, or `/content/` on Google Colab.)*

### Data & Literature Citations
- Curtis, C. et al. *The genomic and transcriptomic architecture of 2,000 breast tumours reveals novel subgroups.* **Nature** 486, 346–352 (2012).
- Pereira, B. et al. *The somatic mutation profiles of 2,433 breast cancers refine their genomic and transcriptomic landscapes.* **Nature Communications** 7, 11479 (2016).
- Dataset mirror: [Kaggle / cBioPortal METABRIC Breast Cancer Clinical & Genomic Dataset](https://www.kaggle.com/datasets/raghadalharbi/breast-cancer-gene-expression-profiles-metabric/data).
