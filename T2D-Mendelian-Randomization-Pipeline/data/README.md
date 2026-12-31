# Data Directory

This directory contains the processed data files required for the primary Mendelian randomization analyses.

## Directory Structure

- `processed/MVMR/`: Processed input files used in the multivariable Mendelian randomization analysis.

## Main Files

| File | Description |
|---|---|
| `189_MVMR_formatted_data.rds` | Formatted MVMR input data containing 189 genetic instruments. |
| `189_SNP_covariance_matrices.rds` | SNP covariance matrices used in the MVMR analysis. |

## Data Sources

The original GWAS summary statistics are available from their respective research consortia and publications. Details of the datasets, sources, and access information are provided in [`data_sources.md`](data_sources.md).

## Reproducibility

The processed files are used by the primary MVMR analysis script:

`scripts/03_MVMR/primary_MVMR/01_Primary_MVMR_Analysis.R`
