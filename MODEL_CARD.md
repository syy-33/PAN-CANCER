# Model card: XGBoost model for tumour leukocyte fraction

EXSU 500, Group 13 (McGill University, Fall 2026). Course prototype for research and education only. **Not a medical device. Not for clinical use.**

## Model details
- **Model:** gradient-boosted regression trees (XGBoost 3.2.1.1, R 4.6.1), the best of the three models compared (cancer-type mean baseline, XGBoost, one-hidden-layer MLP).
- **Settings (frozen before testing, see `FROZEN_SETTINGS.md`):** squared-error objective; max_depth 6; learning rate (eta) 0.03; min_child_weight 5; subsample 0.8; colsample_bytree 0.8; 645 trees; seed 123.
- **Code:** `scripts/train_models_v2.R` (training and tuning), `scripts/test_models_v2.R` (single test evaluation).

## Intended use
- **What it predicts:** leukocyte fraction (LF), the estimated proportion of immune cells in a tumour sample, a value between 0 and 1.
- **Inputs:** somatic mutation and copy-number data for one primary tumour, plus its cancer type.
- **Purpose:** to measure how much tumour genomics explains immune infiltration beyond cancer type alone, in TCGA research data.
- **Intended users:** researchers and students working with TCGA-style pan-cancer data.
- **Out of scope:** any clinical decision, including diagnosis, prognosis, or choosing treatment such as immunotherapy.

## Training data
- **Source:** The Cancer Genome Atlas (TCGA), via UCSC Xena (GDC Pan-Cancer) and the NCI GDC. Outcome from Thorsson et al. (2018), *The Immune Landscape of Cancer*.
- **Cohort:** 9,243 primary tumours (TCGA sample type 01), one per patient, from 30 cancer types.
- **Split:** by patient, stratified by cancer type (seed 123). Training set: 6,458 tumours (70%).
- **Inputs (188):**
  - 30 one-hot cancer-type indicators
  - 77 driver-gene mutation indicators (MuTect2). These come from 84 candidate pan-cancer driver genes (Bailey et al., 2018), keeping those mutated in at least 1% of training tumours.
  - GISTIC copy-number scores for the same 77 genes
  - log10 mutation burden
  - fractions of genes gained, lost, and altered
- All gene selection and input scaling used training tumours only.

## Evaluation data
- **Validation:** 1,373 tumours (15%), used to choose all model settings.
- **Test:** 1,412 tumours (15%), held out and evaluated once, after the settings were frozen and committed.

## Metrics (test set, 1,412 tumours)
95% confidence intervals from 1,000 bootstrap resamples of test patients.

| Model | RMSE | MAE | R² | Spearman ρ |
|---|---|---|---|---|
| Baseline (cancer-type mean) | 0.137 (0.129–0.144) | 0.104 (0.099–0.108) | 0.19 (0.16–0.23) | 0.49 (0.45–0.53) |
| **XGBoost** | **0.124 (0.117–0.130)** | **0.094 (0.089–0.098)** | **0.34 (0.30–0.38)** | **0.58 (0.54–0.62)** |
| MLP | 0.141 (0.135–0.148) | 0.108 (0.103–0.112) | 0.14 (0.07–0.20) | 0.47 (0.42–0.51) |

- RMSE is the primary metric.
- XGBoost explains about 15 percentage points more of the variance in LF than cancer type alone.
- Interpretation: SHAP values (`results/test_evaluation/shap_importance.csv`, `fig_shap_top20.png`).

## Known limitations
- **Most of the variation is unexplained.** R² of 0.34 means about two-thirds of the variation in LF is not captured. Errors for individual tumours are large: a typical error of about 0.09 against a median LF of about 0.17.
- **The outcome is an estimate, not a measurement.** LF was inferred from DNA methylation, so it carries its own measurement error. Methylation and gene expression were left out as inputs because they would partly encode the outcome.
- **Single data source.** It was trained and tested only on TCGA, with TCGA's sequencing pipelines (MuTect2, GISTIC 2.0) and TCGA's patient population. Performance on other cohorts is unknown.
- **Uneven across cancer types.** Much of the accuracy comes from cancer type itself. Performance within a cancer type varies and is less certain for rare cancer types with few tumours.
- **Fixed gene panel.** Only 77 driver genes are used. Immune-related changes outside these genes are not seen by the model.
- **Associations, not causes.** SHAP importance shows which inputs the model relies on, not which mutations cause immune infiltration.
- **Not calibrated.** No calibration analysis was done.

## Do not use on
- Individual patients, or for any clinical or treatment decision.
- Data from outside TCGA, or produced with different mutation-calling or copy-number pipelines, unless it is first validated there.
- Metastatic, recurrent, or non-primary tumour samples, or blood cancers.
- Cancer types that are not among the 30 in the training data.
- Samples missing mutation or copy-number data.

## Ethical considerations
- All data are public and de-identified (TCGA open access). No identifiable health information was used.
- TCGA patients are mostly of European ancestry. Performance in under-represented populations was not assessed.

## References
- Thorsson V, et al. The Immune Landscape of Cancer. *Immunity*. 2018;48(4):812–830.
- Bailey MH, et al. Comprehensive characterization of cancer driver genes and mutations. *Cell*. 2018;173(2):371–385.
- Mitchell M, et al. Model Cards for Model Reporting. *Proc. FAT\* 2019*:220–229.
