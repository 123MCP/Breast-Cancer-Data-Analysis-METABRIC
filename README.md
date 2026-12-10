# METABRIC Breast Cancer: Molecular Subtypes, Genomics & Survival Analysis

An exploratory biostatistics and machine learning study of the [METABRIC Breast Cancer Clinical & Genomic Dataset](https://www.kaggle.com/datasets/raghadalharbi/breast-cancer-gene-expression-profiles-metabric/data) (1,904 patients; 31 clinical attributes, 489 mRNA expression z-score genes, and 173 mutation columns, originally from cBioPortal / Pereira et al., *Nature Communications*).

This project investigates three core questions:
1. How significantly does overall survival differ across **PAM50 molecular subtypes**?
2. Which **gene mutations and mRNA expression signatures** distinguish aggressive subtypes (Basal, Her2) from slower-growing ones (LumA)?
3. Does adding **genomic features** improve 5-year survival prediction over clinical variables alone?

---

## 1. Survival Analysis by PAM50 Molecular Subtype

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

<img src="https://raw.githubusercontent.com/123MCP/YOUR-REPO-NAME/main/km_survival_by_subtype.png" width="750">

---

## 2. Genomic Mutations & mRNA Expression Signatures

Converting the 173 mutation columns into binary indicators revealed stark subtype-specific mutation patterns matching established breast cancer biology:
- **TP53** mutations dominate aggressive subtypes (**88.4%** in Basal, **70.0%** in Her2) compared to only **11.9%** in LumA.
- **PIK3CA** (**57.4%** vs. **16.1%** in Basal), **GATA3** (**19.6%** vs. **0.0%** in Basal), and **MAP3K1** (**16.2%** vs. **4.5%** in Basal) are heavily enriched in **LumA** tumors.

<img src="https://raw.githubusercontent.com/123MCP/YOUR-REPO-NAME/main/mutation_rates_by_subtype.png" width="750">

To capture transcriptional differences, the top 15 highest-variance mRNA genes across subtypes were profiled by mean z-score:

<img src="https://raw.githubusercontent.com/123MCP/YOUR-REPO-NAME/main/mrna_expression_heatmap.png" width="750">

---

## 3. Machine Learning: 5-Year Survival Prediction

To prevent censoring bias, patients still alive with less than 60 months of follow-up were excluded from the binary 5-year survival endpoint. Two regularized **Random Forest** pipelines (median/most-frequent imputation + one-hot encoding inside an 80/20 stratified train/test split to prevent data leakage) were compared:

- **Clinical Features Only (Test ROC-AUC):** `[paste Clinical AUC]`
- **Clinical + Top 50 mRNA + Top 20 Mutations (Test ROC-AUC):** `[paste Clinical + Genomic AUC]`

<img src="https://raw.githubusercontent.com/123MCP/YOUR-REPO-NAME/main/ml_roc_curve_comparison.png" width="650">

<img src="https://raw.githubusercontent.com/123MCP/YOUR-REPO-NAME/main/ml_feature_importance.png" width="700">

---

## Limitations & Next Steps
- **Censoring in ML:** Binary 5-year classification drops patients censored before 60 months; a future iteration will use a **Cox Proportional Hazards** or **Random Survival Forest** model to retain all 1,904 patients.
- **Historical Cohort:** Treatment standards (especially for HER2+ and triple-negative breast cancer) have evolved significantly since METABRIC enrollment, so survival rates should not be generalized directly to modern clinical prognosis.
- **Single Split Evaluation:** Adding 5-fold cross-validation and external validation on **TCGA-BRCA** would better measure generalizability.

## Code & Tools
- **Notebook:** [YOUR-NOTEBOOK.ipynb](YOUR-NOTEBOOK.ipynb)
- **Libraries:** `pandas`, `matplotlib`, `seaborn`, `lifelines`, `scikit-learn`
