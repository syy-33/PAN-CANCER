# =====================================================================
# PAN-CANCER project: FINAL TEST-SET EVALUATION of the 3 frozen models
#   1) Baseline: cancer-type mean
#   2) XGBoost
#   3) MLP (one hidden layer, nnet)
# All settings below were chosen on the VALIDATION set (train_models_v2.R)
# and are frozen (FROZEN_SETTINGS.md). Nothing here is tuned.
# Run this ONCE. Do not change any setting after seeing the test results.
# Runtime: a few minutes on a laptop CPU.
# R 4.6.1; data.table 1.18.6.1; xgboost 3.2.1.1; nnet 7.3.21
# =====================================================================

# ---- 0. Setup --------------------------------------------------------
library(data.table)
library(xgboost)
library(nnet)

# Set proj to your project folder (the one containing processed_data/)
proj <- "/Users/alices/Documents/500/Group Assignment/Tiago files"

# Which rows to score. Keep "test" for the final evaluation.
eval_partition <- "test"

out_dir <- file.path(proj, "results", paste0(eval_partition, "_evaluation"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

data_file <- file.path(proj, "processed_data", "model_data_v2.csv")
if (!file.exists(data_file)) stop("Data file not found: ", data_file)
d <- fread(file = data_file)
stopifnot(nrow(d) == 9243, !anyNA(d))

# ---- 1. Frozen settings ---------------------------------------------
SEED <- 123
XGB_PARAMS  <- list(objective = "reg:squarederror", eta = 0.03, max_depth = 6,
                    min_child_weight = 5, subsample = 0.8, colsample_bytree = 0.8,
                    nthread = 2)
XGB_NROUNDS <- 645     # number of trees selected by early stopping on validation
MLP_SIZE    <- 5
MLP_DECAY   <- 0.01
MLP_MAXIT   <- 2000
N_BOOT      <- 1000

# ---- 2. Inputs (same as training) -----------------------------------
id_cols      <- c("Sample_ID", "patient_id", "cancer_type", "leukocyte_fraction", "partition")
genomic_cols <- setdiff(names(d), id_cols)       # 77 MUT_ + 77 CNV_ + 4 burden = 158
d[, cancer_type := factor(cancer_type)]

make_x <- function(dt) {
  ct <- model.matrix(~ cancer_type - 1, data = dt)   # one-hot cancer type (30 cols)
  cbind(ct, as.matrix(dt[, ..genomic_cols]))
}

train <- d[partition == "train"]
ev    <- d[partition == eval_partition]
x_tr <- make_x(train); y_tr <- train$leukocyte_fraction
x_ev <- make_x(ev);    y_ev <- ev$leukocyte_fraction
cat("Train:", nrow(x_tr), " Evaluated (", eval_partition, "):", nrow(x_ev),
    " Features:", ncol(x_tr), "\n")

# ---- 3. Fit the frozen models on TRAINING rows only ----------------
# Baseline
ct_means  <- train[, .(mean_lf = mean(leukocyte_fraction)), by = cancer_type]
pred_base <- ct_means$mean_lf[match(ev$cancer_type, ct_means$cancer_type)]

# XGBoost (fixed number of trees; no early stopping on the evaluated rows)
set.seed(SEED)
xgb <- xgb.train(params = XGB_PARAMS, data = xgb.DMatrix(x_tr, label = y_tr),
                 nrounds = XGB_NROUNDS, verbose = 0)
d_ev     <- xgb.DMatrix(x_ev)
pred_xgb <- predict(xgb, d_ev)

# MLP (inputs standardised with TRAINING means/SDs)
mu <- colMeans(x_tr); sdv <- apply(x_tr, 2, sd); sdv[sdv == 0] <- 1
set.seed(SEED)
mlp <- nnet(scale(x_tr, mu, sdv), y_tr, size = MLP_SIZE, decay = MLP_DECAY,
            linout = TRUE, maxit = MLP_MAXIT, MaxNWts = 1e5, trace = FALSE)
cat("MLP converged:", mlp$convergence == 0, "\n")
pred_mlp <- as.numeric(predict(mlp, scale(x_ev, mu, sdv)))

preds <- list("Baseline (cancer-type mean)" = pred_base,
              "XGBoost" = pred_xgb,
              "MLP" = pred_mlp)

# ---- 4. Metrics -----------------------------------------------------
rmse <- function(y, p) sqrt(mean((y - p)^2))
metric_fns <- list(
  RMSE     = rmse,
  MAE      = function(y, p) mean(abs(y - p)),
  R2       = function(y, p) 1 - sum((y - p)^2) / sum((y - mean(y))^2),
  Spearman = function(y, p) cor(y, p, method = "spearman")
)
point <- rbindlist(lapply(names(preds), function(m)
  data.table(model = m, metric = names(metric_fns),
             estimate = sapply(metric_fns, function(f) f(y_ev, preds[[m]])))))

# ---- 5. Bootstrap 95% CIs (resampling evaluated patients) -----------
# The same resampled patients are used for every model, so the
# differences from the baseline are paired.
set.seed(SEED)
n <- length(y_ev)
boot <- rbindlist(lapply(seq_len(N_BOOT), function(b) {
  i <- sample.int(n, n, replace = TRUE)
  rbindlist(lapply(names(preds), function(m)
    data.table(b = b, model = m, metric = names(metric_fns),
               value = sapply(metric_fns, function(f) f(y_ev[i], preds[[m]][i])))))
}))
ci <- boot[, .(ci_low = quantile(value, 0.025), ci_high = quantile(value, 0.975)),
           by = .(model, metric)]
results <- merge(point, ci, by = c("model", "metric"), sort = FALSE)
results[, (c("estimate", "ci_low", "ci_high")) := lapply(.SD, round, 4),
        .SDcols = c("estimate", "ci_low", "ci_high")]

# Paired RMSE and R2 differences: each model minus the baseline
base_name <- "Baseline (cancer-type mean)"
bw <- dcast(boot[metric %in% c("RMSE", "R2")], b + metric ~ model, value.var = "value")
pw <- dcast(point[metric %in% c("RMSE", "R2")], metric ~ model, value.var = "estimate")
paired <- rbindlist(lapply(setdiff(names(preds), base_name), function(m) {
  bw[, diff := get(m) - get(base_name)]
  bw[, .(comparison = paste(m, "minus baseline"),
         estimate = pw[metric == .BY$metric, get(m) - get(base_name)],
         ci_low = quantile(diff, 0.025), ci_high = quantile(diff, 0.975)),
     by = metric]
}))
paired[, (c("estimate", "ci_low", "ci_high")) := lapply(.SD, round, 4),
       .SDcols = c("estimate", "ci_low", "ci_high")]

# ---- 6. Within-cancer-type R2 (types with >= 50 evaluated tumours) --
ev[, `:=`(pred_base = pred_base, pred_xgb = pred_xgb, pred_mlp = pred_mlp)]
r2 <- function(y, p) 1 - sum((y - p)^2) / sum((y - mean(y))^2)
within_type <- ev[, .(n = .N,
                      R2_baseline = r2(leukocyte_fraction, pred_base),
                      R2_xgboost  = r2(leukocyte_fraction, pred_xgb),
                      R2_mlp      = r2(leukocyte_fraction, pred_mlp)),
                  by = cancer_type][n >= 50][order(-n)]
within_type[, (3:5) := lapply(.SD, round, 3), .SDcols = 3:5]

# ---- 7. SHAP values for XGBoost -------------------------------------
shap <- predict(xgb, d_ev, predcontrib = TRUE)
shap <- shap[, colnames(shap) %in% colnames(x_ev), drop = FALSE]   # drop the intercept column
shap_importance <- data.table(feature = colnames(shap),
                              mean_abs_shap = colMeans(abs(shap)))[order(-mean_abs_shap)]
# Direction: correlation between a feature's value and its SHAP value
shap_importance[, direction := sapply(feature, function(f) {
  v <- x_ev[, f]
  if (sd(v) == 0) NA_real_ else round(cor(v, shap[, f]), 2)
})]

top <- shap_importance[1:20]
png(file.path(out_dir, "fig_shap_top20.png"), width = 3.5, height = 4.5,
    units = "in", res = 300, pointsize = 7)
par(mar = c(4, 9, 1, 1))
barplot(rev(top$mean_abs_shap), names.arg = rev(top$feature), horiz = TRUE,
        las = 1, col = ifelse(rev(top$direction) > 0, "grey30", "grey75"),
        xlab = "Mean |SHAP value| (leukocyte fraction)")
legend("bottomright", fill = c("grey30", "grey75"), bty = "n",
       legend = c("higher value -> higher LF", "higher value -> lower LF"))
dev.off()

# ---- 8. Print and save ----------------------------------------------
cat("\n== Metrics with 95% bootstrap CIs (", eval_partition, ") ==\n"); print(results)
cat("\n== Paired differences from the baseline ==\n"); print(paired)
cat("\n== Within-cancer-type R2 ==\n"); print(within_type)
cat("\n== Top 20 features by mean |SHAP| ==\n"); print(top)

fwrite(results,         file.path(out_dir, "metrics_with_ci.csv"))
fwrite(paired,          file.path(out_dir, "paired_differences_vs_baseline.csv"))
fwrite(within_type,     file.path(out_dir, "within_type_r2.csv"))
fwrite(shap_importance, file.path(out_dir, "shap_importance.csv"))
fwrite(ev[, .(Sample_ID, cancer_type, leukocyte_fraction, pred_base, pred_xgb, pred_mlp)],
       file.path(out_dir, "predictions.csv"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info.txt"))
cat("\nSaved to", out_dir, "\n")
