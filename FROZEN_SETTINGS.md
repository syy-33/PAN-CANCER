# Frozen model settings

Fixed on the validation set before the test set was evaluated.
Training and tuning: `scripts/train_models_v2.R`. Test evaluation: `scripts/test_models_v2.R` (run once).

## Data
- `model_data_v2`: 9,243 primary tumours (one per patient), 30 cancer types
- Predictors: 77 driver-gene mutation indicators (from 84 candidates, kept if mutated in >= 1% of training tumours), GISTIC copy-number scores for the same 77 genes, log10 mutation burden, fractions of genes gained / lost / altered, and one-hot cancer type (188 inputs)
- Outcome: leukocyte fraction (Thorsson et al., 2018)
- Split by patient, stratified by cancer type, seed 123: train 6,458 / validation 1,373 / test 1,412

## Models
| Model | Settings |
|---|---|
| Baseline | Mean leukocyte fraction per cancer type, from training rows |
| XGBoost | reg:squarederror; max_depth 6; eta 0.03; min_child_weight 5; subsample 0.8; colsample_bytree 0.8; 645 rounds |
| MLP (nnet) | 1 hidden layer, 5 units; weight decay 0.01; maxit 2000 (converged); linear output; inputs standardised with training means/SDs |

All models: fit on training rows only; seed 123.

## Validation results (used for selection)
| Model | RMSE | MAE | R2 | Spearman |
|---|---|---|---|---|
| Baseline | 0.1280 | 0.0982 | 0.2055 | 0.4982 |
| XGBoost | 0.1151 | 0.0888 | 0.3574 | 0.5779 |
| MLP | 0.1345 | 0.1026 | 0.1234 | 0.4768 |

## Test evaluation plan
RMSE (primary), MAE, R2, Spearman; 95% CIs from 1,000 bootstrap resamples of test patients; paired differences from the baseline; within-type R2 for cancer types with >= 50 test tumours; SHAP values for XGBoost.

Software: R 4.6.1; data.table 1.18.6.1; xgboost 3.2.1.1; nnet 7.3.21.
