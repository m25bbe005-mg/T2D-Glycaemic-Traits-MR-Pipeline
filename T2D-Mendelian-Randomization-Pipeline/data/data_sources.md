# Data Sources and Provenance

## 1. Overview

This document describes the GWAS resources and processed input files used in the Mendelian randomization analyses investigating glycaemic traits and type 2 diabetes.

## 2. GWAS Summary Statistics

### 2.1 Exposure datasets

The exposure traits investigated were:

- Fasting insulin (FI)
- Fasting glucose (FG)
- Glycated haemoglobin (HbA1c)
- Two-hour post-glucose glucose (2hGlu)

GWAS summary statistics were obtained from the MAGIC Consortium and relevant trait-specific GWAS resources.

### 2.2 Outcome dataset

The outcome was type 2 diabetes, using European-ancestry summary statistics from the DIAMANTE Consortium (Mahajan et al., 2022).

### 2.3 Ancestry

European-ancestry datasets were used for the principal analyses to maintain ancestry consistency between exposure and outcome summary statistics.

## 3. Processed MVMR Inputs

The following processed files are included in this repository:

| File | Description |
|---|---|
| `189_MVMR_formatted_data.rds` | Formatted MVMR input containing associations for 189 genetic instruments |
| `189_SNP_covariance_matrices.rds` | SNP-specific 4 × 4 exposure covariance matrices |

The four exposures are fasting insulin, fasting glucose, HbA1c and two-hour glucose.

These files were recovered from the original MVMR analysis directory and used to reconstruct and verify the primary MVMR analysis.

## 4. Data Processing

The MVMR analysis uses harmonised genetic associations and SNP-specific covariance information.

The primary analysis uses 189 genetic instruments.

The original GWAS summary statistics are not included in this repository.

## 5. Data Access and Restrictions

Users should obtain the original GWAS summary statistics directly from the respective publications or consortium resources.

Data access, reuse and redistribution must comply with the original source terms and applicable data-use policies.

## 6. Provenance Note

The processed MVMR RDS files are retained as analysis inputs. The primary MVMR analysis script in this repository reproduces the reported IVW estimates, conditional F-statistics, IVW heterogeneity and Q-min pleiotropy statistics from these inputs using MVMR version 0.4.9.
