# ============================================================
# EXPANDED UNIVARIABLE MENDELIAN RANDOMIZATION ANALYSIS
# Four glycaemic traits -> Type 2 Diabetes
#
# Input: Previously harmonised GWAS summary statistics
# Methods: IVW, Weighted Median, MR-Egger
# Sensitivity: Cochran Q, Egger intercept, LOO, MR-PRESSO
# ============================================================

suppressPackageStartupMessages({
  library(TwoSampleMR)
  library(MRPRESSO)
  library(dplyr)
  library(readr)
  library(ggplot2)
})

# ------------------------------------------------------------
# 1. DIRECTORIES
# ------------------------------------------------------------

base_dir <- path.expand("~/Downloads/univariable MR")

out_dir <- file.path(
  base_dir,
  "EXPANDED_UVMR_ANALYSIS"
)

result_dir <- file.path(out_dir, "01_Results")
presso_dir <- file.path(out_dir, "02_MR_PRESSO")
loo_dir <- file.path(out_dir, "03_Leave_One_Out")
plot_dir <- file.path(out_dir, "04_Plots")
log_dir <- file.path(out_dir, "05_Logs")

dirs <- c(
  result_dir,
  presso_dir,
  loo_dir,
  plot_dir,
  log_dir
)

invisible(lapply(dirs, dir.create,
                 recursive = TRUE,
                 showWarnings = FALSE))

# ------------------------------------------------------------
# 2. INPUT FILES
# ------------------------------------------------------------

files <- list(

  FI = file.path(
    base_dir,
    "MR_FI_DIAMANTE_EUR/results/",
    "harmonised_39SNPs_r2_0.01.tsv"
  ),

  FG = file.path(
    base_dir,
    "MR_FG_T2D/results/",
    "28_FG_T2D_harmonised_Group1_74SNPs.txt"
  ),

  HbA1c = file.path(
    base_dir,
    "MR_GHb-T2D/results/",
    "HbA1c_T2D_harmonised.txt"
  ),

  Glu2h = file.path(
    base_dir,
    "MR_MAGIC_2hGlu_DIAMANTE/results/",
    "09_harmonised_11SNPs.tsv"
  )
)

expected_n <- c(
  FI = 39,
  FG = 74,
  HbA1c = 80,
  Glu2h = 11
)

# ------------------------------------------------------------
# 3. MR METHODS
# ------------------------------------------------------------

methods <- c(
  "mr_ivw",
  "mr_weighted_median",
  "mr_egger_regression"
)

all_mr <- list()
all_heterogeneity <- list()
all_pleiotropy <- list()
all_loo <- list()
all_presso <- list()

# ------------------------------------------------------------
# 4. ANALYSIS FUNCTION
# ------------------------------------------------------------

run_analysis <- function(trait, file) {

  cat("\n========================================\n")
  cat("ANALYSING:", trait, "\n")
  cat("========================================\n")

  dat <- read.delim(
    file,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  # Retain harmonisation-approved instruments

  dat <- dat %>%
    filter(
      mr_keep == TRUE
    )

  dat$mr_keep <- TRUE

  # Basic validation

  if (anyDuplicated(dat$SNP)) {
    stop("Duplicate SNPs detected in ", trait)
  }

  required <- c(
    "SNP",
    "beta.exposure",
    "se.exposure",
    "beta.outcome",
    "se.outcome",
    "effect_allele.exposure",
    "other_allele.exposure",
    "effect_allele.outcome",
    "other_allele.outcome",
    "pval.exposure",
    "pval.outcome"
  )

  missing_cols <- setdiff(required, names(dat))

  if (length(missing_cols) > 0) {
    stop(
      "Missing columns in ", trait, ": ",
      paste(missing_cols, collapse = ", ")
    )
  }

  if (nrow(dat) != expected_n[trait]) {
    stop(
      "Unexpected SNP count for ", trait,
      ". Expected ", expected_n[trait],
      "; found ", nrow(dat)
    )
  }

  if (any(!is.finite(dat$beta.exposure)) ||
      any(!is.finite(dat$beta.outcome)) ||
      any(!is.finite(dat$se.exposure)) ||
      any(!is.finite(dat$se.outcome)) ||
      any(dat$se.exposure <= 0) ||
      any(dat$se.outcome <= 0)) {

    stop("Invalid beta or SE values in ", trait)
  }

  cat("Validated SNP count:", nrow(dat), "\n")

  # ----------------------------------------------------------
  # A. MAIN MR ANALYSIS
  # ----------------------------------------------------------

  mr_results <- TwoSampleMR::mr(
    dat,
    method_list = methods
  )

  mr_results$trait <- trait

  write_csv(
    mr_results,
    file.path(
      result_dir,
      paste0(trait, "_MR_results.csv")
    )
  )

  all_mr[[trait]] <<- mr_results

  # ----------------------------------------------------------
  # B. HETEROGENEITY
  # ----------------------------------------------------------

  heterogeneity <- TwoSampleMR::mr_heterogeneity(
    dat,
    method_list = c(
      "mr_ivw",
      "mr_egger_regression"
    )
  )

  heterogeneity$trait <- trait

  write_csv(
    heterogeneity,
    file.path(
      result_dir,
      paste0(trait, "_Cochran_Q.csv")
    )
  )

  all_heterogeneity[[trait]] <<- heterogeneity

  # ----------------------------------------------------------
  # C. MR-EGGER INTERCEPT
  # ----------------------------------------------------------

  if (nrow(dat) >= 3) {

    pleiotropy <- TwoSampleMR::mr_pleiotropy_test(dat)

    pleiotropy$trait <- trait

    write_csv(
      pleiotropy,
      file.path(
        result_dir,
        paste0(trait, "_Egger_intercept.csv")
      )
    )

    all_pleiotropy[[trait]] <<- pleiotropy

  }

  # ----------------------------------------------------------
  # D. LEAVE-ONE-OUT
  # ----------------------------------------------------------

  loo <- TwoSampleMR::mr_leaveoneout(
    dat,
    method = TwoSampleMR::mr_ivw
  )

  loo$trait <- trait

  write_csv(
    loo,
    file.path(
      loo_dir,
      paste0(trait, "_leave_one_out.csv")
    )
  )

  all_loo[[trait]] <<- loo

  loo_plot <- TwoSampleMR::mr_leaveoneout_plot(loo)

  pdf(
    file.path(
      plot_dir,
      paste0(trait, "_leave_one_out.pdf")
    ),
    width = 10,
    height = 8
  )

  print(loo_plot[[1]])

  dev.off()

  # ----------------------------------------------------------
  # E. MR-PRESSO
  # ----------------------------------------------------------

  if (nrow(dat) >= 4) {

    presso_data <- data.frame(
      SNP = dat$SNP,
      BetaOutcome = dat$beta.outcome,
      BetaExposure = dat$beta.exposure,
      SdOutcome = dat$se.outcome,
      SdExposure = dat$se.exposure
    )

    set.seed(20261221)

    presso_result <- tryCatch({

      MRPRESSO::mr_presso(
        BetaOutcome = "BetaOutcome",
        BetaExposure = "BetaExposure",
        SdOutcome = "SdOutcome",
        SdExposure = "SdExposure",
        OUTLIERtest = TRUE,
        DISTORTIONtest = TRUE,
        data = presso_data,
        NbDistribution = 10000,
        SignifThreshold = 0.05
      )

    }, error = function(e) {

      cat(
        "MR-PRESSO error for ",
        trait, ": ", conditionMessage(e), "\n"
      )

      return(NULL)

    })

    if (!is.null(presso_result)) {

      saveRDS(
        presso_result,
        file.path(
          presso_dir,
          paste0(trait, "_MRPRESSO.rds")
        )
      )

      sink(
        file.path(
          presso_dir,
          paste0(trait, "_MRPRESSO_report.txt")
        )
      )

      print(presso_result)

      sink()

      all_presso[[trait]] <<- presso_result

    }

  }

  cat("Completed:", trait, "\n")
}

# ------------------------------------------------------------
# 5. RUN ALL FOUR EXPOSURES
# ------------------------------------------------------------

for (trait in names(files)) {

  run_analysis(
    trait = trait,
    file = files[[trait]]
  )

}

# ------------------------------------------------------------
# 6. COMBINED RESULTS
# ------------------------------------------------------------

write_csv(
  bind_rows(all_mr),
  file.path(result_dir, "ALL_TRAITS_MR_RESULTS.csv")
)

write_csv(
  bind_rows(all_heterogeneity),
  file.path(result_dir, "ALL_TRAITS_HETEROGENEITY.csv")
)

write_csv(
  bind_rows(all_pleiotropy),
  file.path(result_dir, "ALL_TRAITS_EGGER_INTERCEPT.csv")
)

write_csv(
  bind_rows(all_loo),
  file.path(loo_dir, "ALL_TRAITS_LEAVE_ONE_OUT.csv")
)

# ------------------------------------------------------------
# 7. SESSION INFORMATION
# ------------------------------------------------------------

writeLines(
  capture.output(sessionInfo()),
  file.path(log_dir, "R_session_info.txt")
)

cat("\n========================================\n")
cat("EXPANDED UVMR ANALYSIS COMPLETED\n")
cat("========================================\n")

cat("Results directory:", result_dir, "\n")
