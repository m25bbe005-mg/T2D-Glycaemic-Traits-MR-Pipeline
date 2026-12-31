# Genetic Investigation of Glycaemic Traits and Their Causal Contribution to Type 2 Diabetes

**A Mendelian Randomization Study**

---

## 1. Overview

This repository contains the computational scripts, processed datasets, analysis results, figures, and supplementary materials associated with a Mendelian randomization (MR) study investigating the potential causal contributions of four glycaemic traits to Type 2 Diabetes (T2D).

The study integrates univariable and multivariable Mendelian randomization approaches with genetic annotation and protein–protein interaction analysis to investigate the genetic and functional relationships between glycaemic traits and T2D.

### Glycaemic traits investigated

1. Fasting insulin (FI)
2. Fasting glucose (FG)
3. Glycated haemoglobin (HbA1c)
4. Two-hour post-glucose glucose (2hGlu)

European-ancestry GWAS summary statistics were used for the principal MR analyses.

---

## 2. Research Objectives

The primary objectives of this study are:

- To investigate the potential causal associations between individual glycaemic traits and T2D using univariable Mendelian randomization.
- To evaluate the independent contributions of glycaemic traits to T2D using multivariable Mendelian randomization.
- To assess the robustness of causal estimates through sensitivity and instrument-strength analyses.
- To identify genetic loci and genes associated with the investigated traits.
- To functionally annotate selected genetic variants.
- To explore protein–protein interaction networks associated with identified genes.

---

## 3. Study Design and Data Sources

The study uses publicly available GWAS summary statistics from established genetic consortia.

### 3.1 Exposure datasets

The glycaemic traits were investigated using GWAS summary statistics from the MAGIC Consortium and relevant exposure-specific GWAS resources.

### 3.2 Outcome dataset

Type 2 Diabetes GWAS summary statistics were obtained from the DIAMANTE Consortium.

### 3.3 Ancestry

The primary analyses were conducted using European-ancestry GWAS summary statistics.

### 3.4 Data availability

Original GWAS summary statistics are not redistributed in this repository. Researchers should obtain the datasets from their respective original publications or consortium resources and follow the applicable data-access and redistribution policies.

Selected processed MVMR inputs are included under:

`data/processed/MVMR/`

Further dataset information is provided in `data/data_sources.md`.

---

## 4. Analytical Workflow

The study consists of the following major analytical components.

### 4.1 Univariable Mendelian Randomization (UVMR)

UVMR was performed to investigate the individual associations between each glycaemic trait and T2D.

The analyses included:

- Inverse-variance weighted (IVW) estimation.
- Weighted median estimation.
- MR-Egger regression.
- Simple mode estimation.
- Weighted mode estimation.

### 4.2 UVMR Sensitivity Analyses

Several complementary analyses were performed to evaluate the robustness of the MR findings.

These included:

- Cochran's Q heterogeneity assessment.
- MR-Egger intercept assessment.
- MR-PRESSO analysis.
- Leave-one-out analysis.
- Instrument-strength assessment using F-statistics.
- Steiger directionality assessment.
- Influence and mode-based analyses.

### 4.3 Multivariable Mendelian Randomization (MVMR)

MVMR was conducted to investigate the independent contributions of fasting insulin, fasting glucose, HbA1c, and two-hour glucose to T2D.

The primary MVMR analysis included 189 genetic instruments and incorporated SNP-specific exposure covariance matrices.

The analysis included:

- Multivariable IVW estimation.
- Conditional F-statistics for instrument strength.
- IVW heterogeneity assessment.
- Q-min pleiotropy assessment.

Additional robust MVMR methods were explored separately.

---

## 5. Principal MVMR Findings

The primary MVMR-IVW analysis produced the following estimates:

| Glycaemic trait | Beta | Standard error | P-value |
|---|---:|---:|---:|
| Fasting insulin | 0.4138 | 0.2988 | 0.1677 |
| Fasting glucose | 1.1712 | 0.1842 | 1.55 × 10⁻⁹ |
| HbA1c | 0.2527 | 0.2444 | 0.3024 |
| Two-hour glucose | 0.8353 | 0.1021 | 4.42 × 10⁻¹⁴ |

### Conditional instrument strength

| Glycaemic trait | Conditional F-statistic |
|---|---:|
| Fasting insulin | 12.92 |
| Fasting glucose | 37.79 |
| HbA1c | 35.71 |
| Two-hour glucose | 9.42 |

Fasting glucose and two-hour glucose showed statistically significant positive associations in the primary MVMR-IVW analysis.

The conditional F-statistic for two-hour glucose was below the conventional threshold of 10, warranting cautious interpretation of its independent effect.

Fasting insulin and HbA1c were not statistically significant in the primary multivariable analysis.

These findings should be interpreted alongside the sensitivity analyses and potential instrument heterogeneity.

---

## 6. Genetic and Functional Annotation

### 6.1 FUMA

FUMA was used for genetic locus and functional annotation analyses.

The analyses included:

- SNP2GENE annotation.
- Identification of associated genes.
- Positional mapping.
- Expression quantitative trait locus (eQTL) mapping.
- Chromatin interaction mapping.

### 6.2 AlphaGenome Atlas

Selected genetic variants were manually queried using AlphaGenome Atlas for functional annotation.

Variant coordinates were prepared in GRCh37 and converted to GRCh38 before annotation.

The annotation process included examination of variant-level functional scores and associated genomic features.

### 6.3 Protein–Protein Interaction Analysis

Protein–protein interaction networks were explored using:

- STRING
- Cytoscape

The networks were generated using the identified gene sets for the investigated glycaemic traits.

Some annotation and visualisation procedures were performed through graphical interfaces rather than custom scripts.

---

## 7. Repository Structure

```text
T2D-Mendelian-Randomization-Pipeline/
│
├── data/
│   └── processed/
│       └── MVMR/
│           ├── 189_MVMR_formatted_data.rds
│           └── 189_SNP_covariance_matrices.rds
│
├── environment/
│   ├── requirements.txt
│   └── R_sessionInfo.txt
│
├── figures/
│   ├── Expanded_UVMR/
│   ├── Previous_UVMR_FUMA/
│   ├── MVMR/
│   ├── SNP_Overlap/
│   ├── PPI/
│   └── Workflow/
│
├── results/
│   ├── AlphaGenome/
│   ├── Expanded_UVMR/
│   │   ├── Heterogeneity/
│   │   ├── Influence_Analysis/
│   │   ├── Instrument_QC/
│   │   ├── Leave_One_Out/
│   │   ├── MR_PRESSO/
│   │   ├── MR_results/
│   │   └── Pleiotropy/
│   │
│   ├── FUMA/
│   ├── MVMR/
│   │   └── Primary_Analysis/
│   ├── PPI/
│   ├── Previous_UVMR_GWAS_Catalog_Filtered/
│   └── UVMR_MVMR_Overlap/
│
├── scripts/
│   ├── 01_Expanded_UVMR/
│   │   ├── instrument_selection/
│   │   ├── primary_MR_analysis/
│   │   ├── sensitivity_analysis/
│   │   └── supplementary_analysis/
│   │
│   ├── 02_Previous_UVMR_GWAS_Catalog_Filtered/
│   │   ├── instrument_filtering/
│   │   └── MR_analysis/
│   │
│   ├── 03_MVMR/
│   │   ├── covariance_matrix/
│   │   ├── instrument_preparation/
│   │   ├── primary_MVMR/
│   │   └── robust_MVMR/
│   │
│   ├── 04_UVMR_MVMR_Overlap/
│   ├── 05_FUMA_Analysis/
│   ├── 06_PPI_Analysis/
│   └── 07_AlphaGenome_Annotation/
│
└── supplementary/
    └── T2D_Final_Supplementary_Tables.xlsx
```

---

## 8. Software and Tools

The computational analyses were performed using R and relevant bioinformatics tools.

### R packages

- TwoSampleMR
- MVMR
- data.table
- readr
- openxlsx

Additional packages and dependencies should be installed according to the requirements of the individual analysis scripts.

### External software and resources

- PLINK
- FUMA
- STRING
- Cytoscape
- AlphaGenome Atlas

The software environment and package information are documented in the `environment/` directory.

---

## 9. Reproducibility

The repository contains selected scripts, processed MVMR inputs, analysis outputs, figures, and supplementary materials.

### Running the primary MVMR analysis

From the repository root, execute:

```bash
Rscript scripts/03_MVMR/primary_MVMR/01_Primary_MVMR_Analysis.R
```

The script reads:

- `data/processed/MVMR/189_MVMR_formatted_data.rds`
- `data/processed/MVMR/189_SNP_covariance_matrices.rds`

The resulting files are written to:

`results/MVMR/Primary_Analysis/`

### Important reproducibility note

Some UVMR scripts currently refer to harmonised GWAS input files stored outside this repository. These input dependencies must be obtained and the paths configured before those scripts can be independently executed.

The FUMA, STRING/Cytoscape, Venny, and AlphaGenome Atlas procedures include graphical or manual analysis steps. These procedures are documented in the relevant study descriptions and should not be interpreted as fully automated scripts.

---

## 10. Data and Code Availability

This repository provides selected processed analysis inputs, R scripts, results, figures, and supplementary tables.

Raw GWAS summary statistics and large reference datasets are not included.

Users should obtain the original GWAS datasets from their respective sources and comply with the relevant data-use policies.

The repository is intended to support transparency and reproducibility of the reported research analyses.

---

## 11. Citation

If you use this repository, please cite the associated research manuscript when it becomes publicly available.

Please also acknowledge the original GWAS consortia and datasets used in the analyses.

---

## 12. Contact

For questions about the analysis, methodology, or repository, please contact the repository maintainer through GitHub.

---

**Repository:** T2D Glycaemic Traits MR Pipeline

**Research area:** Genetic Epidemiology | Mendelian Randomization | Type 2 Diabetes | Glycaemic Traits | Functional Genomics
