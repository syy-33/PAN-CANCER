# =====================================================================
# PAN-CANCER project: driver-gene selection and feature construction
#   Input : outputs of the data-preparation step (PANCAN_dataset.Rmd)
#             processed_data/cohort_split.rds
#             processed_data/mutation_pairs.rds
#             processed_data/mutations_per_sample.rds
#           and the raw GISTIC file raw_data/GDC-PANCAN.gistic.tsv
#   Output: processed_data/model_data_v2.rds and .csv
#           (9,243 tumours x 163 columns), used by train_models_v2.R
#   Steps :
#     1. Select driver genes mutated in >= 1% of TRAINING tumours (84 -> 77)
#     2. Mutation burden and copy-number burden
#     3. Copy-number (GISTIC) scores for the selected driver genes
#     4. Assemble and save model_data_v2
# Only training rows are used for any selection, so no information from the
# validation or test rows enters the features.
# Runtime: under a minute. R 4.6.1; data.table 1.18.6.1; org.Hs.eg.db
# =====================================================================

# ---- 0. Setup --------------------------------------------------------
# One-time installs (run in the console, not here):
#   install.packages("data.table")
#   install.packages("BiocManager"); BiocManager::install("org.Hs.eg.db")
library(data.table)
library(org.Hs.eg.db)

# Set proj to your project folder (the one containing raw_data/ and processed_data/)
proj     <- getwd()
raw_dir  <- file.path(proj, "raw_data")
proc_dir <- file.path(proj, "processed_data")
out_dir  <- proc_dir

cohort_split         <- as.data.table(readRDS(file.path(proc_dir, "cohort_split.rds")))
mutation_pairs       <- as.data.table(readRDS(file.path(proc_dir, "mutation_pairs.rds")))
mutations_per_sample <- as.data.table(readRDS(file.path(proc_dir, "mutations_per_sample.rds")))

train_keys <- cohort_split[partition == "train", sample_key]


# ---- 1. Driver-gene mutation features --------------------------------
# The most frequently mutated genes are dominated by very long genes
# (e.g. TTN, MUC16, CSMD3) that mostly reflect overall mutation load.
# We instead start from 84 well-characterised pan-cancer driver genes
# (Bailey et al., 2018), including those Thorsson et al. (2018) linked to
# leukocyte fraction (e.g. TP53, BRAF, CASP8, CTNNB1, IDH1, NRAS) and
# immune-evasion genes (B2M, HLA-A, JAK1).
driver_genes <- unique(c(
  "TP53", "PIK3CA", "PTEN", "KRAS", "NRAS", "HRAS", "BRAF", "APC", "CTNNB1",
  "ARID1A", "ARID1B", "ARID2", "KMT2D", "KMT2C", "NF1", "ATRX", "ATM",
  "IDH1", "IDH2", "CDKN2A", "SMAD4", "STK11", "KEAP1", "NFE2L2", "FBXW7",
  "RB1", "EGFR", "ERBB2", "ERBB3", "NOTCH1", "FAT1", "CASP8", "B2M", "HLA-A",
  "JAK1", "CIC", "FUBP1", "VHL", "PBRM1", "BAP1", "SETD2", "GATA3", "CDH1",
  "MAP3K1", "SF3B1", "SPOP", "FOXA1", "CTCF", "POLE", "PIK3R1", "EP300",
  "CREBBP", "KDM6A", "KDM5C", "TSC1", "TSC2", "MTOR", "NSD1", "ZFHX3",
  "CHD4", "RNF43", "SOX9", "TCF7L2", "AXIN1", "RHOA", "MET", "FGFR3",
  "GNAQ", "GNA11", "KIT", "PDGFRA", "ELF3", "RBM10", "BCOR", "TGFBR2",
  "ACVR2A", "MLH1", "MSH2", "MSH6", "BRCA1", "BRCA2", "PPP2R1A", "U2AF1",
  "CDKN1A"
))
cat("Candidate driver genes:", length(driver_genes), "\n")

# Keep drivers mutated in at least 1% of TRAINING tumours, so every
# feature has enough mutated cases to learn from.
train_freq <- mutation_pairs[
  Sample_ID %in% train_keys & gene %in% driver_genes,
  .(n_mutated = .N),
  by = gene
]
train_freq <- merge(data.table(gene = driver_genes), train_freq, by = "gene", all.x = TRUE)
train_freq[is.na(n_mutated), n_mutated := 0L]
train_freq[, pct_train := round(100 * n_mutated / length(train_keys), 2)]
train_freq[, selected := pct_train >= 1]
setorder(train_freq, -n_mutated)

selected_drivers <- train_freq[selected == TRUE, gene]
cat("Selected (>= 1% of training tumours):", length(selected_drivers), "\n")
cat("Excluded:", paste(train_freq[selected == FALSE, gene], collapse = ", "), "\n")
fwrite(train_freq, file.path(out_dir, "driver_gene_selection.csv"))

# One row per tumour, one 0/1 column per selected driver
mut_long <- mutation_pairs[
  Sample_ID %in% cohort_split$sample_key & gene %in% selected_drivers
]
mut_long[, mutated := 1L]
mut_driver <- dcast(mut_long, Sample_ID ~ gene, value.var = "mutated", fill = 0L)
mut_driver <- merge(
  data.table(Sample_ID = cohort_split$sample_key), mut_driver,
  by = "Sample_ID", all.x = TRUE
)
for (g in selected_drivers) set(mut_driver, which(is.na(mut_driver[[g]])), g, 0L)
setnames(mut_driver, selected_drivers, paste0("MUT_", selected_drivers))


# ---- 2. Mutation burden and copy-number burden ----------------------
# Immune infiltration is linked to overall mutation load (Rooney et al., 2015)
# and to aneuploidy (Davoli et al., 2017). These per-tumour summaries do not
# use the outcome.

# 2a. Mutation burden: number of genes with a qualifying mutation, log-scaled
#     because it is very skewed (median ~52, max ~9,800).
tmb <- mutations_per_sample[, .(Sample_ID, n_mutated_genes)]
tmb <- merge(
  data.table(Sample_ID = cohort_split$sample_key), tmb,
  by = "Sample_ID", all.x = TRUE
)
tmb[is.na(n_mutated_genes), n_mutated_genes := 0L]
tmb[, log_tmb := log10(n_mutated_genes + 1)]

# 2b. Copy-number burden: share of ALL GISTIC genes gained / lost per tumour.
#     The file is large, so it is read 1,000 tumour columns at a time.
gistic_file <- file.path(raw_dir, "GDC-PANCAN.gistic.tsv")
gistic_cols <- names(fread(gistic_file, nrows = 0))
gene_col    <- gistic_cols[1]
cnv_samples <- intersect(cohort_split$sample_key, gistic_cols)

chunks <- split(cnv_samples, ceiling(seq_along(cnv_samples) / 1000))
cnv_burden <- rbindlist(lapply(chunks, function(cols) {
  m <- as.matrix(fread(gistic_file, select = cols))
  data.table(
    Sample_ID     = cols,
    cnv_frac_gain = colMeans(m > 0),
    cnv_frac_loss = colMeans(m < 0)
  )
}))
cnv_burden[, cnv_frac_altered := cnv_frac_gain + cnv_frac_loss]


# ---- 3. Copy-number features for the selected driver genes ----------
# GISTIC rows are Ensembl IDs, so map gene symbols to Ensembl.
map <- as.data.table(AnnotationDbi::select(
  org.Hs.eg.db, keys = selected_drivers, columns = "ENSEMBL", keytype = "SYMBOL"
))
gistic_ids     <- fread(gistic_file, select = 1)[[1]]
gistic_ids_nov <- sub("\\.[0-9]+$", "", gistic_ids)
map <- map[!is.na(ENSEMBL) & ENSEMBL %in% gistic_ids_nov]
map <- map[!duplicated(SYMBOL)]          # one Ensembl ID per gene
missing_cnv <- setdiff(selected_drivers, map$SYMBOL)
if (length(missing_cnv) > 0) cat("Drivers with no GISTIC row:", missing_cnv, "\n")

gistic_drv <- fread(gistic_file, select = c(gene_col, cnv_samples))
gistic_drv <- gistic_drv[sub("\\.[0-9]+$", "", get(gene_col)) %in% map$ENSEMBL]
gistic_drv[, SYMBOL := map$SYMBOL[match(sub("\\.[0-9]+$", "", get(gene_col)), map$ENSEMBL)]]

cnv_driver <- as.data.table(t(as.matrix(gistic_drv[, ..cnv_samples])))
setnames(cnv_driver, paste0("CNV_", gistic_drv$SYMBOL))
cnv_driver[, Sample_ID := cnv_samples]


# ---- 4. Assemble and save model_data_v2 ------------------------------
patient_info <- cohort_split[, .(
  Sample_ID = sample_key, patient_id, cancer_type, leukocyte_fraction, partition
)]

model_data_v2 <- Reduce(
  function(a, b) merge(a, b, by = "Sample_ID"),
  list(patient_info, mut_driver, tmb[, .(Sample_ID, log_tmb)], cnv_burden, cnv_driver)
)

stopifnot(nrow(model_data_v2) == 9243, !anyNA(model_data_v2))
cat("model_data_v2:", nrow(model_data_v2), "rows x", ncol(model_data_v2), "columns\n")
print(table(model_data_v2$partition))

saveRDS(model_data_v2, file.path(out_dir, "model_data_v2.rds"))
fwrite(model_data_v2,  file.path(out_dir, "model_data_v2.csv"))
cat("Saved to", out_dir, "\n")
