# Breast Cancer Data Science & Computational Oncology Portfolio

Two exploratory Python analyses investigating breast cancer pathology, genomics, and patient survival using public clinical datasets.

## Part 1: METABRIC Molecular Subtypes, Genomics & Survival Analysis

An exploratory biostatistics and machine learning study of the [METABRIC Breast Cancer Clinical & Genomic Dataset](https://www.kaggle.com/datasets/raghadalharbi/breast-cancer-gene-expression-profiles-metabric/data) (1,904 patients; 31 clinical attributes, 489 mRNA expression z-score genes, and 173 mutation columns, originally from cBioPortal / Pereira et al., *Nature Communications*).

### 1. Survival Analysis by PAM50 Molecular Subtype
Using `lifelines`, overall survival was evaluated after verifying event encoding against `death_from_cancer` (`1 = Died`, `0 = Censored/Living`) and excluding the tiny unclassified (`NC`) group. A multivariate **log-rank test** confirmed a highly significant survival difference across subtypes ($\chi^2 = 52.68$, $p = 3.92 \times 10^{-10}$).

| PAM50 Subtype | Median Overall Survival (Months) |
| :--- | :---: |
| **claudin-low** | 219.2 |
| **LumA** | 186.4 |
| **Normal** | 158.5 |
| **Basal** | 130.9 |
| **LumB** | 123.0 |
| **Her2** | 104.0 |

*Clinical note:* **Her2-enriched** patients showed the shortest median survival (104.0 months—nearly 7 years shorter than **LumA** at 186.4 months), reflecting the historical METABRIC cohort period prior to universal HER2-targeted therapies such as trastuzumab.

<img src="km_survival_by_subtype.png" width="750">

### 2. Genomic Mutations & mRNA Expression Signatures
Converting the 173 mutation columns into binary indicators revealed stark subtype-specific mutation patterns matching established breast cancer biology:
- **TP53** mutations dominate aggressive subtypes (**88.4%** in Basal, **70.0%** in Her2) compared to only **11.9%** in LumA.
- **PIK3CA** (**57.4%** vs. **16.1%** in Basal), **GATA3** (**19.6%** vs. **0.0%** in Basal), and **MAP3K1** (**16.2%** vs. **4.5%** in Basal) are heavily enriched in **LumA** tumors.

<img src="mutation_rates_by_subtype.png" width="750">

To capture transcriptional differences, the top 15 highest-variance mRNA genes across subtypes were profiled by mean z-score:

<img src="mrna_expression_heatmap.png" width="750">

### 3. Machine Learning: 5-Year Survival Prediction
To prevent censoring bias, patients still alive with less than 60 months of follow-up were excluded from the binary 5-year survival endpoint. Two regularized **Random Forest** pipelines (median/most-frequent imputation + one-hot encoding inside an 80/20 stratified train/test split to prevent data leakage) were compared:

- **Clinical Features Only (Test ROC-AUC):** `[paste Clinical AUC]`
- **Clinical + Top 50 mRNA + Top 20 Mutations (Test ROC-AUC):** `[paste Clinical + Genomic AUC]`

<img src="ml_roc_curve_comparison.png" width="650">

<img src="ml_feature_importance.png" width="700">

### Limitations & Next Steps
- **Censoring in ML:** Binary 5-year classification drops patients censored before 60 months; a future iteration will use a **Cox Proportional Hazards** or **Random Survival Forest** model to retain all 1,904 patients.
- **Historical Cohort:** Treatment standards (especially for HER2+ and triple-negative breast cancer) have evolved significantly since METABRIC enrollment, so survival rates should not be generalized directly to modern clinical prognosis.
- **Validation:** Adding 5-fold cross-validation and external validation on **TCGA-BRCA** would better measure generalizability.

## Part 2: Breast Cancer Wisconsin Tumor Feature Analysis

An exploratory Python analysis of the [Breast Cancer Wisconsin (Diagnostic) dataset](https://www.kaggle.com/datasets/uciml/breast-cancer-wisconsin-data) (569 fine-needle aspirate samples: 357 benign, 212 malignant) examining which cell nucleus measurements most strongly distinguish malignant from benign tumors.

### Data Cleaning
- Loaded the raw Kaggle CSV in `pandas` and identified an empty 33rd column (`Unnamed: 32`) caused by a trailing comma in the header row.
- Dropped the empty column (`569 × 32`) and excluded the non-predictive `id` column before computing correlations.

### Key Findings
- **Benign vs. Malignant Breakdown:** 62.7% benign (`357`) and 37.3% malignant (`212`).
- **Tumor Size & Shape:** Malignant tumors showed a notably higher average radius (`[paste M radius_mean]` vs. `[paste B radius_mean]`) and concavity (`[paste M concavity_mean]` vs. `[paste B concavity_mean]`).
- **Strongest Predictors:** The "worst" (largest) measurements—such as `concave points_worst`, `perimeter_worst`, and `radius_worst`—had the highest Pearson correlations with malignancy.

### Benign vs. Malignant Feature Distributions
<img src="tumor_features_comparison.png" width="700">

### Top 10 Features Correlated with Malignancy
<img src="top_malignancy_predictors.png" width="700">

## Code & Tools
- **Wisconsin Analysis Notebook:** [BreastCancer.ipynb](BreastCancer.ipynb)
- **METABRIC Analysis Notebook:** [METABRIC_Analysis.ipynb](METABRIC_Analysis.ipynb)
- **Libraries:** `pandas`, `matplotlib`, `seaborn`, `lifelines`, `scikit-learn`
