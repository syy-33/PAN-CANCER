# GROUP 13 - PAN-CANCER
Developing and comparing machine learning models to predict tumor immune-cell infiltration (leukocyte fraction) from somatic mutation and copy-number data in the GDC Pan-Cancer dataset.

**Dataset Source:** GDC Pan-Cancer (PANCAN), accessed through the UCSC Xena Browser.
<br>
_Source: https://xenabrowser.net/datapages/?cohort=GDC%20Pan-Cancer%20(PANCAN)_

This dataset contains molecular data from multiple cancer types, including genomic and epigenomic measurements. 

## Problem
Our project investigates whether tumor genomic characteristics (somatic mutations and copy-number alterations) can predict the degree of immune-cell infiltration, measured as leukocyte fraction (Thorsson et al., 2018), beyond what cancer type alone explains. Methylation and gene-expression data are not used, because leukocyte fraction itself was estimated from methylation and immune cells contribute directly to tumor expression profiles.

## Why it matters
Tumor immune microenvironment plays an important role in cancer progression and treatment response. Understanding the relationship between tumor molecular characteristics and immune-cell infiltration may help characterize tumor heterogeneity and contribute to precision oncology research.

## Task type: Regression
The goal is to predict leukocyte fraction, a continuous value between 0 and 1, from tumor genomic features. Three models are compared: a cancer-type mean baseline, XGBoost, and a one-hidden-layer neural network (MLP).

## Data Sources and Download Instructions

This project uses publicly available data from The Cancer Genome Atlas (TCGA), accessed through UCSC Xena and the NCI Genomic Data Commons.

### 1. Leukocyte fraction

**Source:** [The Immune Landscape of Cancer — NCI GDC](https://gdc.cancer.gov/about-data/publications/panimmune)

Download the file `TCGA_all_leuk_estimate.masked.20170107.tsv` from the publication's supplementary data.

Rename it to:

`leukocyte_fraction.tsv`

Note: The preprocessing notebook can also download this file automatically from the GDC API.

### 2. Phenotype, somatic mutation and copy-number data

**Source:** [UCSC Xena — GDC Pan-Cancer (PANCAN)](https://xenabrowser.net/datapages/?cohort=GDC%20Pan-Cancer%20(PANCAN))

Navigate to the GDC Pan-Cancer cohort and download these datasets:

| Data type | Dataset to select |
|---|---|
| Phenotype | Phenotype |
| Somatic mutations | MuTect2 Variant Aggregation and Masking |
| Copy-number alterations | GISTIC — focal score by gene |

Save the downloaded files using these exact names:

- `GDC-PANCAN.TCGA_phenotype.tsv`
- `GDC-PANCAN.mutect2_snv.tsv`
- `GDC-PANCAN.gistic.tsv`

### 3. Directory structure

Place all four files inside a directory named `raw_data` at the project root.

```text
PANCAN-project/
├── raw_data/
│   ├── leukocyte_fraction.tsv
│   ├── GDC-PANCAN.TCGA_phenotype.tsv
│   ├── GDC-PANCAN.mutect2_snv.tsv
│   └── GDC-PANCAN.gistic.tsv
├── processed_data/
└── scripts/
    ├── PANCAN_dataset.Rmd
    └── build_features_v2.R
```

### 4. Reproduce the analytical dataset

Install the required R packages, then run the preprocessing notebook followed by the feature-construction script.

```r
rmarkdown::render(
  "scripts/PANCAN_dataset.Rmd",
  output_format = "html_document",
  knit_root_dir = getwd()
)

source("scripts/build_features_v2.R")
```

The final dataset will be saved as:

`processed_data/model_data_v2.rds`

It contains 9,243 patients across 30 cancer types and 158 genomic predictors, together with patient identifiers, cancer type, leukocyte fraction, and the predefined training/validation/test partition.

### 5. Data access and licensing

The original datasets are hosted by their respective data providers and are not redistributed in this repository. Users should review the data-access conditions and applicable terms of reuse provided by NCI GDC and UCSC Xena.

The repository's software licence applies to the original code created for this project and does not replace the terms governing the source datasets.


## Project Structure and Reproduction Instructions

All R scripts should be executed from the **project root directory**, not from within the `scripts` folder.

### 1. Required folder structure

After cloning the repository and downloading the original TCGA datasets (see Data Sources and Download Instructions), organize the files as follows:

```text
PANCAN-project/
├── README.md
├── FROZEN_SETTINGS.md
├── renv.lock
├── scripts/
│   ├── PANCAN_dataset.Rmd
│   ├── build_features_v2.R
│   ├── train_models_v2.R
│   └── test_models_v2.R
├── raw_data/
│   ├── leukocyte_fraction.tsv
│   ├── GDC-PANCAN.TCGA_phenotype.tsv
│   ├── GDC-PANCAN.mutect2_snv.tsv
│   └── GDC-PANCAN.gistic.tsv
├── processed_data/
└── results/
```

The `raw_data`, `processed_data`, and `results` directories should be created if they do not exist. The original genomic data are not included in the repository and must be downloaded separately.

### 2. Set the R working directory

Open RStudio and set the working directory to the repository root:

```r
setwd("/path/to/PANCAN-project")
```

Replace `/path/to/PANCAN-project` with the actual location of the cloned repository on your computer.

Verify the location:

```r
getwd()
```

All scripts use `proj <- getwd()` to locate their input and output directories.

### 3. Run the scripts in order

**Step 1 — Prepare the TCGA cohort**

```r
rmarkdown::render(
  "scripts/PANCAN_dataset.Rmd",
  output_format = "html_document",
  knit_root_dir = getwd()
)
```

**Step 2 — Construct the 77-driver-gene dataset**

```r
source("scripts/build_features_v2.R")
```

This generates `processed_data/model_data_v2.rds` and `processed_data/model_data_v2.csv`, containing 9,243 patients and the predefined training, validation, and test partitions.

**Step 3 — Train and validate the models**

```r
source("scripts/train_models_v2.R")
```

This trains the cancer-type baseline, XGBoost, and one-hidden-layer MLP using the training partition and compares their performance on the validation partition.

Outputs are saved in `results/model_training/`.

**Step 4 — Evaluate the finalized models**

```r
source("scripts/test_models_v2.R")
```

This evaluates the frozen model configurations on the held-out test partition, calculates performance metrics and bootstrap confidence intervals, and generates model interpretation outputs.

Outputs are saved in `results/test_evaluation/`.

The test evaluation should only be run after the models and hyperparameters have been finalized using training and validation data. The frozen settings are recorded in `FROZEN_SETTINGS.md`.

### 4. Reproducibility

The original training, validation, and test partitions are preserved throughout the pipeline. Feature selection is performed using training data only.

The repository's `renv.lock` file records the required R package versions. To recreate the software environment, run:

```r
install.packages("renv")
renv::restore()
```

The scripts should not require modification of user-specific absolute paths when executed from the project root.


### 4. Final Model Performance

All models were evaluated on an independent held-out test set of 1,412 TCGA Pan-Cancer patients. Hyperparameters were selected using the training and validation sets before final testing.

| Model | RMSE ↓ | MAE ↓ | R² ↑ | Spearman ρ ↑ |
|---|---:|---:|---:|---:|
| Baseline (cancer-type mean) | 0.1366 | 0.1035 | 0.1934 | 0.4876 |
| **XGBoost** | **0.1235** | **0.0937** | **0.3404** | **0.5792** |
| MLP (neural network) | 0.1409 | 0.1076 | 0.1415 | 0.4653 |

**Key findings:**

- XGBoost achieved the best performance across all four evaluation metrics.
- Compared with the baseline, XGBoost reduced test RMSE by approximately 9.6%.
- The paired bootstrap difference in RMSE (XGBoost − baseline) was −0.0131 (95% CI: −0.0167 to −0.0095).
- The MLP did not outperform the baseline.

**Evaluation:** Final test set (n = 1,412); 95% bootstrap confidence intervals estimated using 1,000 resamples.


### 5. Use of Generative AI Statement

Generative AI tools were used to support the development and documentation of this project. 

OpenAI ChatGPT (GPT-6) was used to support dataset preparation, R code development, debugging and troubleshooting during data preprocessing and model development; guidance on the implementation and interpretation of regression models; model evaluation metrics; supporting the organization of the GitHub repository; assisting with drafting and editing explanatory text. 

Claude Opus 5.5 (Anthropic, via Claude Code) assisted with refining the outline for data and methods section for overall cohesiveness and was sued to ensure correct grammar. It was also used to write the training scripts in R upon based on user requirement inputs. 

All code was reviewed and executed by team members using RStudio. Data preprocessing was independently reproduced, and the resulting dataset was compared with the reference dataset to confirm identical outputs. Model training and validation were executed using the finalized scripts, and the results were checked against the previously obtained results. Final model performance was evaluated on the independent held-out test set using the frozen model configurations. 

Generative AI outputs were not accepted without verification. Team members remained responsible for methodological decisions, code execution, interpretation of results, and the final submitted work.


