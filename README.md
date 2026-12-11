# Breast Cancer Subtypes, Genomics, and Survival in the METABRIC Cohort

## Abstract

**Background:** Breast cancer behaves very differently depending on its molecular subtype, which affects both how tumors grow and how patients respond to treatment. This project looks at how clinical history, gene mutations, and mRNA expression relate to long-term survival in the [METABRIC dataset](https://www.kaggle.com/datasets/raghadalharbi/breast-cancer-gene-expression-profiles-metabric/data) (1,904 patients; originally published via cBioPortal / Pereira et al., *Nature Communications*).

**Methods:** I analyzed 31 clinical variables, 489 mRNA expression genes (z-scores), and 173 gene mutation columns in Python. First, I plotted Kaplan-Meier survival curves across PAM50 + claudin-low subtypes and tested whether the differences were statistically significant using a multivariate log-rank test. Next, I compared the most common gene mutations and the highest-variance mRNA genes across subtypes. Finally, I trained two Random Forest models to predict 5-year survival (excluding patients still alive with less than 60 months of follow-up, leaving 1,843 patients) to see whether adding genomic data improves on clinical features alone.

**Results:** Survival varied sharply across subtypes ($\chi^2 = 52.68$, $p = 3.92 \times 10^{-10}$), from a median of 104.0 months in Her2-enriched patients to 186.4 months in LumA and 219.2 months in claudin-low. Mutation patterns split cleanly by subtype: *TP53* was mutated in 88.4% of Basal and 70.0% of Her2 tumors compared to only 11.9% of LumA, while *PIK3CA* (57.4%), *GATA3* (19.6%), and *MAP3K1* (16.2%) were much more common in LumA. On the held-out test set, adding genomic features gave a small bump over clinical data alone (**0.788** vs. **0.782** ROC-AUC).

**Takeaway:** Molecular subtypes clearly separate both survival outcomes and underlying gene mutations in METABRIC. For predicting 5-year survival, clinical features still do most of the heavy lifting, with genomic data adding a modest boost.

## 1. Methods

- **Data cleaning:** I checked the survival labels directly against `death_from_cancer` so that `1` always meant deceased and `0` meant living/censored, and dropped the 6 unclassified (`NC`) patients from the subtype survival comparison.
- **Survival & genomics:** Survival curves and the log-rank test were run with `lifelines`. I converted the 173 mutation columns into simple binary flags (`mutated` vs. `not mutated`) to compare mutation rates across subtypes, and selected the 15 mRNA genes with the largest expression variance across subtypes for the heatmap.
- **5-year survival modeling:** To avoid skewing the labels, I removed patients who were still alive but tracked for under 60 months ($n = 1,843$; 77.6% survived past 5 years). I used an 80/20 stratified train/test split and kept all preprocessing (median/most-frequent imputation and one-hot encoding) inside a `scikit-learn` pipeline so no test data leaked into training. Both models used a regularized Random Forest (300 trees, `max_depth=8`, `min_samples_leaf=5`).

## 2. Results

### 2.1 Overall Survival by Subtype

Overall survival differed significantly across the six major subtypes ($\chi^2 = 52.68$, $p = 3.92 \times 10^{-10}$), with an 82.4-month median gap between **LumA** and **Her2-enriched** patients.

| PAM50 Subtype | Median Overall Survival (Months) |
| :--- | :---: |
| **claudin-low** | 219.2 |
| **LumA** | 186.4 |
| **Normal** | 158.5 |
| **Basal** | 130.9 |
| **LumB** | 123.0 |
| **Her2** | 104.0 |

<img src="km_survival_by_subtype.png" width="750">

### 2.2 Gene Mutations & mRNA Expression

Comparing mutation rates across subtypes showed two very different patterns:
- **Basal and Her2** tumors were heavily driven by *TP53* mutations (**88.4%** in Basal, **70.0%** in Her2, vs. **11.9%** in LumA).
- **LumA** tumors showed much higher rates of *PIK3CA* (**57.4%** vs. **16.1%** in Basal), *GATA3* (**19.6%** vs. **0.0%** in Basal), and *MAP3K1* (**16.2%** vs. **4.5%** in Basal).

<img src="mutation_rates_by_subtype.png" width="750">

<img src="mrna_expression_heatmap.png" width="750">

### 2.3 Predicting 5-Year Survival

Using the 1,843 patients with known 5-year outcomes (**77.6%** 5-year survival rate), adding the top 50 mRNA genes and top 20 mutations slightly improved test ROC-AUC compared to clinical variables alone:

- **Clinical Features Only (Test ROC-AUC):** `0.782`
- **Clinical + Genomic Features (Test ROC-AUC):** `0.788`

<img src="ml_roc_curve_comparison.png" width="650">

<img src="ml_feature_importance.png" width="700">

## 3. Discussion & Limitations

- **Older treatment era:** Her2-enriched tumors had the lowest median survival here (104.0 months) mostly because many METABRIC patients were treated before modern HER2-targeted drugs like trastuzumab became standard, so these numbers don't reflect today's clinical outcomes.
- **Handling censored data:** Turning survival into a yes/no 5-year question meant dropping patients followed for less than 60 months. Next, I want to try a **Cox Proportional Hazards** or **Random Survival Forest** model so every patient stays in the analysis.
- **Validation:** This version uses a single 80/20 split; adding 5-fold cross-validation and testing on an external cohort like **TCGA-BRCA** would give a stronger check on whether the model generalizes.

## 4. Code & Tools

- **Notebook:** [METABRIC_Analysis.ipynb](METABRIC_Analysis.ipynb)
- **Dataset:** [METABRIC Breast Cancer Clinical & Genomic Dataset (Kaggle / cBioPortal)](https://www.kaggle.com/datasets/raghadalharbi/breast-cancer-gene-expression-profiles-metabric/data)
- **Libraries:** `pandas`, `numpy`, `matplotlib`, `seaborn`, `lifelines`, `scikit-learn`
