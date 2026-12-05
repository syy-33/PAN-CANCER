# GROUP 13 - PAN-CANCER
Developing and comparing machine learning models to predict tumor immune-cell infiltration using genomic and epigenomic data from the GDC Pan-Cancer dataset

**Dataset Source:** GDC Pan-Cancer (PANCAN), accessed through the USCS Xena Browser.
<br>
_Source: https://xenabrowser.net/datapages/?cohort=GDC%20Pan-Cancer%20(PANCAN)_

This dataset contains molecular data from multiple cancer types, including genomic and epigenomic measurements. 

## Problem
Our project will investigate whether tumor molecular characteristics can predict the degree and composition of immune-cell infiltration within the tumor microenvironment. 

## Why it matters
Tumor immune microenvironment plays an important role in cancer progression and treatment response. Understanding the relationship between tumor molecular characteristics and immune-cell infiltration may help characterize tumor heterogenuity and contribute to precision oncology research. 

## Task type: Regression
The primary goal will be to predict a quantitative measure of immune infiltration from tumor molecular features. 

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
├── PANCAN_dataset.Rmd
└── build_features_v2.R
```

### 4. Reproduce the analytical dataset

Install the required R packages, then run the preprocessing notebook followed by the feature-construction script.

```r
rmarkdown::render(
  "PANCAN_dataset.Rmd",
  output_format = "html_document",
  knit_root_dir = getwd()
)

source("build_features_v2.R")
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
├── PANCAN_dataset.Rmd
├── build_features_v2.R
├── scripts/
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
  "PANCAN_dataset.Rmd",
  output_format = "html_document",
  knit_root_dir = getwd()
)
```

**Step 2 — Construct the 77-driver-gene dataset**

```r
source("build_features_v2.R")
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

The test evaluation should only be run after the models and hyperparameters have been finalized using training and validation data.

### 4. Reproducibility

The original training, validation, and test partitions are preserved throughout the pipeline. Feature selection is performed using training data only.

The repository's `renv.lock` file records the required R package versions. To recreate the software environment, run:

```r
install.packages("renv")
renv::restore()
```

The scripts should not require modification of user-specific absolute paths when executed from the project root.
