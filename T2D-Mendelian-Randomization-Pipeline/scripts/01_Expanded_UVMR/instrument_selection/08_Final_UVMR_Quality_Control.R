# ============================================================
# FINAL UVMR QUALITY CONTROL
# Four exposures against DIAMANTE EUR T2D
# ============================================================

library(TwoSampleMR)
library(dplyr)

# ------------------------------------------------------------
# 1. Input files
# ------------------------------------------------------------

files <- list(
  FI = "../MR_FI_DIAMANTE_EUR/results/harmonised_39SNPs_r2_0.01.tsv",
  FG = "../MR_FG_T2D/results/28_FG_T2D_harmonised_Group1_74SNPs.txt",
  HbA1c = "../MR_GHb-T2D/results/HbA1c_T2D_harmonised.txt",
  Glu2h = "../MR_MAGIC_2hGlu_DIAMANTE/results/09_harmonised_11SNPs.tsv"
)

output_dir <- "10_Final_UVMR_QC"
dir.create(output_dir, showWarnings = FALSE)

all_fstats <- data.frame()
all_steiger <- data.frame()
all_counts <- data.frame()

# ------------------------------------------------------------
# 2. Process each trait
# ------------------------------------------------------------

for (trait in names(files)) {

  cat("\n====================================\n")
  cat("TRAIT:", trait, "\n")
  cat("====================================\n")

  dat <- read.delim(
    files[[trait]],
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  # Retain SNPs used in primary MR
  dat <- dat %>%
    filter(tolower(as.character(mr_keep)) == "true")

  # ----------------------------------------------------------
  # A. Instrument strength: F-statistics
  # ----------------------------------------------------------

  dat$F_statistic <- (
    dat$beta.exposure / dat$se.exposure
  )^2

  dat$F_strength <- ifelse(
    dat$F_statistic > 10,
    "F > 10",
    "F <= 10"
  )

  f_summary <- data.frame(
    Trait = trait,
    SNPs = nrow(dat),
    Mean_F = mean(dat$F_statistic, na.rm = TRUE),
    Median_F = median(dat$F_statistic, na.rm = TRUE),
    Minimum_F = min(dat$F_statistic, na.rm = TRUE),
    Maximum_F = max(dat$F_statistic, na.rm = TRUE),
    SNPs_F_below_10 = sum(dat$F_statistic <= 10)
  )

  all_fstats <- bind_rows(all_fstats, f_summary)

  write.csv(
    dat[, c("SNP", "beta.exposure", "se.exposure",
            "F_statistic", "F_strength")],
    paste0(output_dir, "/", trait, "_F_statistics.csv"),
    row.names = FALSE
  )

  # ----------------------------------------------------------
  # B. Steiger directionality
  # ----------------------------------------------------------

  steiger_dat <- dat

  # Check required columns
  required <- c(
    "beta.exposure",
    "beta.outcome",
    "se.exposure",
    "se.outcome",
    "eaf.exposure",
    "eaf.outcome",
    "samplesize.exposure"
  )

  missing_cols <- setdiff(required, names(steiger_dat))

  if (length(missing_cols) == 0) {

    # Add exposure and outcome metadata
    steiger_dat$exposure <- trait
    steiger_dat$outcome <- "Type 2 diabetes"

    # Calculate approximate sample size for outcome
    # Only if outcome sample size is available in the file
    if ("samplesize.outcome" %in% names(steiger_dat)) {

      steiger_dat$samplesize.outcome <-
        as.numeric(steiger_dat$samplesize.outcome)

      steiger_result <- tryCatch({

        directionality_test(steiger_dat)

      }, error = function(e) {
        message("Steiger error: ", e$message)
        NULL
      })

      if (!is.null(steiger_result)) {

        steiger_result$Trait <- trait

        all_steiger <- bind_rows(
          all_steiger,
          steiger_result
        )

      }

    } else {

      cat("Steiger not calculated: outcome sample size unavailable.\n")

    }

  } else {

    cat(
      "Steiger not calculated. Missing columns:",
      paste(missing_cols, collapse = ", "),
      "\n"
    )

  }

  # ----------------------------------------------------------
  # C. Instrument count
  # ----------------------------------------------------------

  count_row <- data.frame(
    Trait = trait,
    Final_instruments = nrow(dat),
    Unique_SNPs = n_distinct(dat$SNP)
  )

  all_counts <- bind_rows(all_counts, count_row)

  cat("Final instruments:", nrow(dat), "\n")
  cat("Mean F-statistic:", mean(dat$F_statistic), "\n")
  cat("Minimum F-statistic:", min(dat$F_statistic), "\n")

}

# ------------------------------------------------------------
# 3. Save combined results
# ------------------------------------------------------------

write.csv(
  all_fstats,
  paste0(output_dir, "/ALL_TRAITS_F_STATISTICS.csv"),
  row.names = FALSE
)

write.csv(
  all_steiger,
  paste0(output_dir, "/ALL_TRAITS_STEIGER_RESULTS.csv"),
  row.names = FALSE
)

write.csv(
  all_counts,
  paste0(output_dir, "/ALL_TRAITS_INSTRUMENT_COUNTS.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 4. Display summaries
# ------------------------------------------------------------

cat("\n========== F-STATISTICS ==========\n")
print(all_fstats)

cat("\n========== INSTRUMENT COUNTS ==========\n")
print(all_counts)

cat("\n========== STEIGER RESULTS ==========\n")
print(all_steiger)

cat("\nQuality-control script completed.\n")
