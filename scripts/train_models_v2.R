# =====================================================================
# PAN-CANCER project: train the 3 candidate models on model_data_v2
#   1) Baseline: cancer-type mean
#   2) XGBoost
#   3) MLP (one hidden layer, nnet)
# Fit on TRAIN, tune/compare on VALIDATION. The TEST rows are never used here.
# The selected settings are frozen in FROZEN_SETTINGS.md and used by
# test_models_v2.R. Runtime: about 30 minutes on a laptop CPU (mostly the MLP grid).
# R 4.6.1; data.table 1.18.6.1; xgboost 3.2.1.1; nnet 7.3.21
# =====================================================================

# ---- 0. Setup --------------------------------------------------------
# One-time installs (run in the console, not here):
#   install.packages(c("data.table", "xgboost", "nnet"))
library(data.table)
library(xgboost)
library(nnet)

# Set proj to your project folder (the one containing processed_data/)
proj    <- "/Users/alices/Documents/500/Group Assignment/Tiago files"
out_dir <- file.path(proj, "results", "model_training")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

data_file <- file.path(proj, "processed_data", "model_data_v2.csv")
if (!file.exists(data_file)) stop("Data file not found: ", data_file)
d <- fread(file = data_file)
stopifnot(nrow(d) == 9243, !anyNA(d))

# ---- 1. Inputs and splits ------------------------------------------
id_cols      <- c("Sample_ID", "patient_id", "cancer_type", "leukocyte_fraction", "partition")
genomic_cols <- setdiff(names(d), id_cols)       # 77 MUT_ + 77 CNV_ + 4 burden = 158
d[, cancer_type := factor(cancer_type)]

make_x <- function(dt) {
  ct <- model.matrix(~ cancer_type - 1, data = dt)   # one-hot cancer type (30 cols)
  cbind(ct, as.matrix(dt[, ..genomic_cols]))
}

train <- d[partition == "train"]
val   <- d[partition == "validation"]
# test <- d[partition == "test"]    # DO NOT USE until all choices are frozen

x_tr <- make_x(train); y_tr <- train$leukocyte_fraction
x_va <- make_x(val);   y_va <- val$leukocyte_fraction
cat("Train:", nrow(x_tr), " Validation:", nrow(x_va), " Features:", ncol(x_tr), "\n")

metrics <- function(y, pred) data.table(
  RMSE     = sqrt(mean((y - pred)^2)),
  MAE      = mean(abs(y - pred)),
  R2       = 1 - sum((y - pred)^2) / sum((y - mean(y))^2),
  Spearman = cor(y, pred, method = "spearman")
)
rmse <- function(y, p) sqrt(mean((y - p)^2))

# ---- 2. Model 1: baseline (cancer-type mean from TRAINING rows) ------
ct_means  <- train[, .(mean_lf = mean(leukocyte_fraction)), by = cancer_type]
pred_base <- ct_means$mean_lf[match(val$cancer_type, ct_means$cancer_type)]

# ---- 3. Model 2: XGBoost, small grid, early stopping -----------------
dtr <- xgb.DMatrix(x_tr, label = y_tr)
dva <- xgb.DMatrix(x_va, label = y_va)

xgb_grid <- CJ(max_depth = c(3, 4, 6), eta = c(0.03, 0.1), min_child_weight = c(1, 5))
fit_xgb <- function(md, eta, mcw) {
  set.seed(123)
  xgb.train(
    params = list(objective = "reg:squarederror", eta = eta, max_depth = md,
                  min_child_weight = mcw, subsample = 0.8, colsample_bytree = 0.8,
                  nthread = 2),
    data = dtr, nrounds = 3000, evals = list(val = dva),
    early_stopping_rounds = 50, verbose = 0
  )
}
t0 <- Sys.time()
xgb_grid[, c("val_rmse", "best_nrounds") := {
  res <- mapply(function(md, e, m) {
    f <- fit_xgb(md, e, m)
    c(rmse(y_va, predict(f, dva)), xgb.attr(f, "best_iteration"))
  }, max_depth, eta, min_child_weight)
  list(res[1, ], as.integer(res[2, ]))
}]
cat("XGBoost grid time:", round(difftime(Sys.time(), t0, units = "secs")), "s\n")
print(xgb_grid[order(val_rmse)])
best_xgb <- xgb_grid[which.min(val_rmse)]
xgb      <- fit_xgb(best_xgb$max_depth, best_xgb$eta, best_xgb$min_child_weight)
pred_xgb <- predict(xgb, dva)

# ---- 4. Model 3: MLP (one hidden layer), small grid ------------------
# Standardise with TRAINING means/SDs only.
mu <- colMeans(x_tr); sdv <- apply(x_tr, 2, sd); sdv[sdv == 0] <- 1
xs_tr <- scale(x_tr, mu, sdv); xs_va <- scale(x_va, mu, sdv)

mlp_grid <- CJ(size = c(5, 10, 20), decay = c(0.01, 0.1, 1))
fit_mlp <- function(s, dcy) {
  set.seed(123)
  nnet(xs_tr, y_tr, size = s, decay = dcy, linout = TRUE,
       maxit = 2000, MaxNWts = 1e5, trace = FALSE)   # 500 iterations did not converge
}
t0 <- Sys.time()
mlp_grid[, c("val_rmse", "converged") := {
  res <- mapply(function(s, dcy) {
    f <- fit_mlp(s, dcy)
    c(rmse(y_va, predict(f, xs_va)), f$convergence == 0)   # convergence 0 = converged
  }, size, decay)
  list(res[1, ], as.logical(res[2, ]))
}]
cat("MLP grid time:", round(difftime(Sys.time(), t0, units = "secs")), "s\n")
print(mlp_grid[order(val_rmse)])
best_mlp <- mlp_grid[which.min(val_rmse)]
mlp      <- fit_mlp(best_mlp$size, best_mlp$decay)
pred_mlp <- as.numeric(predict(mlp, xs_va))
cat("Chosen MLP converged:", mlp$convergence == 0, "\n")

# ---- 5. Validation comparison ---------------------------------------
val_results <- rbindlist(list(
  cbind(model = "Baseline (cancer-type mean)", metrics(y_va, pred_base)),
  cbind(model = "XGBoost",                     metrics(y_va, pred_xgb)),
  cbind(model = "MLP",                         metrics(y_va, pred_mlp))
))
val_results[, (2:5) := lapply(.SD, round, 4), .SDcols = 2:5]
print(val_results)

# ---- 6. Save tuning results and the selected models -----------------
fwrite(val_results, file.path(out_dir, "validation_results_3models.csv"))
fwrite(xgb_grid,    file.path(out_dir, "xgb_tuning_grid.csv"))
fwrite(mlp_grid,    file.path(out_dir, "mlp_tuning_grid.csv"))
saveRDS(list(ct_means = ct_means,
             xgb = xgb, xgb_settings = best_xgb,
             mlp = mlp, mlp_settings = best_mlp, mlp_mu = mu, mlp_sd = sdv,
             feature_names = colnames(x_tr)),
        file.path(out_dir, "trained_models_v2.rds"))
cat("Saved to", out_dir, "\n")
