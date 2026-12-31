
# ============================================================
# PRIMARY MULTIVARIABLE MENDELIAN RANDOMIZATION ANALYSIS
# ============================================================
# Study: Genetic Investigation of Glycaemic Traits and T2D
# Exposures: FI, FG, HbA1c, 2-hour glucose
# Outcome: Type 2 Diabetes (DIAMANTE EUR)
# Instruments: 189 independent SNPs
# Package: MVMR
# ============================================================

# ------------------------------------------------------------
# 1. INITIALISE
# ------------------------------------------------------------

suppressPackageStartupMessages({
  library(MVMR)
  library(data.table)
})

# Identify repository root
args <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args, value = TRUE)

if (length(script_arg) == 0) {
  stop("Please execute this script using Rscript.")
}

script_path <- normalizePath(
  sub("^--file=", "", script_arg[1])
)

repo_root <- normalizePath(
  file.path(dirname(script_path), "../../..")
)

setwd(repo_root)

cat("\n============================================\n")
cat("PRIMARY MVMR ANALYSIS\n")
cat("============================================\n")

cat("Repository:", repo_root, "\n")
cat("MVMR version:", as.character(packageVersion("MVMR")), "\n")

# ------------------------------------------------------------
# 2. DIRECTORIES
# ------------------------------------------------------------

input_dir <- "data/processed/MVMR"

output_dir <- "results/MVMR/Primary_Analysis"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 3. LOAD INPUT DATA
# ------------------------------------------------------------

cat("\nLoading formatted MVMR data...\n")

F.data <- readRDS(
  file.path(
    input_dir,
    "189_MVMR_formatted_data.rds"
  )
)

cat("Loading SNP covariance matrices...\n")

Xcovmat <- readRDS(
  file.path(
    input_dir,
    "189_SNP_covariance_matrices.rds"
  )
)

# ------------------------------------------------------------
# 4. INPUT VALIDATION
# ------------------------------------------------------------

cat("\n========== INPUT VALIDATION ==========\n")

if (nrow(F.data) != 189) {
  stop("Expected 189 SNPs in formatted MVMR dataset.")
}

required_columns <- c(
  "SNP",
  "betaYG",
  "sebetaYG",
  "betaX1",
  "betaX2",
  "betaX3",
  "betaX4",
  "sebetaX1",
  "sebetaX2",
  "sebetaX3",
  "sebetaX4"
)

if (!all(required_columns %in% names(F.data))) {
  stop("Required MVMR columns are missing.")
}

if (anyDuplicated(F.data$SNP)) {
  stop("Duplicate SNPs detected.")
}

if (length(Xcovmat) != nrow(F.data)) {
  stop("Covariance matrix count does not match SNP count.")
}

if (!all(vapply(
  Xcovmat,
  function(x) identical(dim(x), c(4L, 4L)),
  logical(1)
))) {
  stop("One or more covariance matrices are not 4 x 4.")
}

if (any(!is.finite(as.matrix(F.data[, required_columns[-1]])))) {
  stop("Non-finite values detected in MVMR data.")
}

if (any(as.matrix(F.data[, grep("^se", names(F.data), value = TRUE)]) <= 0)) {
  stop("Non-positive standard errors detected.")
}

cat("Number of SNPs:", nrow(F.data), "\n")
cat("Number of exposures: 4\n")
cat("Number of covariance matrices:", length(Xcovmat), "\n")
cat("Input validation passed.\n")

# ------------------------------------------------------------
# 5. PRIMARY MVMR-IVW ANALYSIS
# ------------------------------------------------------------

cat("\n========== PRIMARY MVMR-IVW ==========\n")

ivw_result <- ivw_mvmr(
  r_input = F.data,
  gencov = Xcovmat
)

print(ivw_result)

ivw_table <- as.data.frame(
  ivw_result
)

ivw_table$Exposure <- c(
  "Fasting Insulin",
  "Fasting Glucose",
  "HbA1c",
  "2-hour Glucose"
)

write.table(
  ivw_table,
  file.path(output_dir, "MVMR_IVW_Results.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# ------------------------------------------------------------
# 6. CONDITIONAL INSTRUMENT STRENGTH
# ------------------------------------------------------------

cat("\n========== CONDITIONAL F-STATISTICS ==========\n")

strength_result <- strength_mvmr(
  r_input = F.data,
  gencov = Xcovmat
)

print(strength_result)

strength_table <- as.data.frame(
  strength_result
)

write.table(
  strength_table,
  file.path(output_dir, "Conditional_F_Statistics.tsv"),
  sep = "\t",
  row.names = TRUE,
  quote = FALSE
)

# ------------------------------------------------------------
# 7. IVW HETEROGENEITY
# ------------------------------------------------------------

cat("\n========== IVW HETEROGENEITY ==========\n")

q_ivw <- pleiotropy_mvmr(
  r_input = F.data,
  gencov = Xcovmat,
  estimator = "ivw"
)

print(q_ivw)

q_ivw_table <- data.frame(
  Test = "IVW",
  Q_Statistic = q_ivw$Qstat,
  P_value = q_ivw$Qpval
)

write.table(
  q_ivw_table,
  file.path(output_dir, "MVMR_IVW_Heterogeneity.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# ------------------------------------------------------------
# 8. Q-MIN PLEIOTROPY ANALYSIS
# ------------------------------------------------------------

cat("\n========== Q-MIN PLEIOTROPY ==========\n")

q_min <- pleiotropy_mvmr(
  r_input = F.data,
  gencov = Xcovmat,
  estimator = "qmin"
)

print(q_min)

q_min_table <- data.frame(
  Test = "Q-min",
  Q_Statistic = q_min$Qstat,
  P_value = q_min$Qpval
)

write.table(
  q_min_table,
  file.path(output_dir, "MVMR_Qmin_Pleiotropy.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# ------------------------------------------------------------
# 9. SAVE ANALYSIS INFORMATION
# ------------------------------------------------------------

writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "R_Session_Info.txt")
)

cat("\n============================================\n")
cat("PRIMARY MVMR ANALYSIS COMPLETED\n")
cat("============================================\n")

cat("Results saved in:", output_dir, "\n")
