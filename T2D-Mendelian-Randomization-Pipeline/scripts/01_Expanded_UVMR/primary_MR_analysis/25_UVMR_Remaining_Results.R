
# ============================================================
# SCRIPT 25: REMAINING UVMR RESULTS
#
# 1. Simple mode
# 2. Weighted mode
# 3. Leave-one-out analysis
#
# Traits: FI, FG, HbA1c, 2-hour glucose
# Outcome: Type 2 diabetes
# ============================================================

library(TwoSampleMR)
library(data.table)

setwd("~/Downloads/univariable MR/EXPANDED_UVMR_ANALYSIS")

# ------------------------------------------------------------
# OUTPUT DIRECTORIES
# ------------------------------------------------------------

outdir <- "15_UVMR_Remaining_Results"

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

loo_dir <- file.path(outdir, "Leave_One_Out")

dir.create(
  loo_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# FINAL HARMONISED INPUT FILES
# ------------------------------------------------------------

input_files <- list(

  FI = "../MR_FI_DIAMANTE_EUR/results/harmonised_39SNPs_r2_0.01.tsv",

  FG = "../MR_FG_T2D/results/28_FG_T2D_harmonised_Group1_74SNPs.txt",

  HbA1c = "../MR_GHb-T2D/results/HbA1c_T2D_harmonised.txt",

  Glu2h = "../MR_MAGIC_2hGlu_DIAMANTE/results/09_harmonised_11SNPs.tsv"

)

# ------------------------------------------------------------
# EXPECTED FINAL INSTRUMENT COUNTS
# ------------------------------------------------------------

expected_counts <- c(
  FI = 39,
  FG = 74,
  HbA1c = 80,
  Glu2h = 11
)

# ------------------------------------------------------------
# READ AND VALIDATE HARMONISED DATA
# ------------------------------------------------------------

read_harmonised <- function(file, trait) {

  if (!file.exists(file)) {
    stop(paste("File not found:", file))
  }

  dat <- data.table::fread(
    file,
    data.table = FALSE,
    check.names = FALSE,
    fill = TRUE
  )

  required_columns <- c(
    "SNP",
    "beta.exposure",
    "se.exposure",
    "beta.outcome",
    "se.outcome",
    "effect_allele.exposure",
    "other_allele.exposure",
    "effect_allele.outcome",
    "other_allele.outcome",
    "mr_keep"
  )

  missing_columns <- setdiff(
    required_columns,
    names(dat)
  )

  if (length(missing_columns) > 0) {

    stop(
      paste(
        "Missing columns for", trait, ":",
        paste(missing_columns, collapse = ", ")
      )
    )

  }

  # Ensure mr_keep is correctly interpreted
  dat$mr_keep <- toupper(
    as.character(dat$mr_keep)
  ) %in% c("TRUE", "T", "1")

  dat <- dat[
    dat$mr_keep == TRUE,
    ,
    drop = FALSE
  ]

  # Remove rows without essential values
  dat <- dat[
    !is.na(dat$SNP) &
    !is.na(dat$beta.exposure) &
    !is.na(dat$se.exposure) &
    !is.na(dat$beta.outcome) &
    !is.na(dat$se.outcome),
    ,
    drop = FALSE
  ]

  # Check duplicate SNPs
  if (anyDuplicated(dat$SNP)) {
    stop(paste("Duplicate SNPs detected for", trait))
  }

  # Check instrument count
  observed <- nrow(dat)
  expected <- expected_counts[[trait]]

  cat("\nTrait:", trait, "\n")
  cat("Eligible SNPs:", observed, "\n")

  if (observed != expected) {

    stop(
      paste(
        "Instrument count mismatch for", trait,
        "- expected", expected,
        "but found", observed
      )
    )

  }

  dat

}

# ------------------------------------------------------------
# MR METHODS TO BE CALCULATED
# ------------------------------------------------------------

methods_to_run <- c(
  "mr_simple_mode",
  "mr_weighted_mode"
)

# ------------------------------------------------------------
# STORAGE
# ------------------------------------------------------------

all_mode_results <- list()
all_loo_results <- list()
all_loo_summary <- list()

# ------------------------------------------------------------
# ANALYSE EACH TRAIT
# ------------------------------------------------------------

for (trait in names(input_files)) {

  cat("\n====================================\n")
  cat("PROCESSING:", trait, "\n")
  cat("====================================\n")

  dat <- read_harmonised(
    input_files[[trait]],
    trait
  )

  # ----------------------------------------------------------
  # A. SIMPLE MODE AND WEIGHTED MODE
  # ----------------------------------------------------------

  mode_results <- TwoSampleMR::mr(
    dat,
    method_list = methods_to_run
  )

  mode_results$Trait <- trait

  mode_results$No_of_IVs <- nrow(dat)

  mode_results <- mode_results[
    ,
    c(
      "Trait",
      "method",
      "nsnp",
      "b",
      "se",
      "pval",
      "No_of_IVs"
    )
  ]

  all_mode_results[[trait]] <- mode_results

  # Save individual trait results
  write.csv(
    mode_results,
    file.path(
      outdir,
      paste0(trait, "_Simple_Weighted_Mode.csv")
    ),
    row.names = FALSE
  )

  cat("\nSimple and weighted mode completed.\n")

  print(mode_results)

  # ----------------------------------------------------------
  # B. LEAVE-ONE-OUT ANALYSIS
  # ----------------------------------------------------------

  loo_results <- TwoSampleMR::mr_leaveoneout(
    dat,
    method = TwoSampleMR::mr_ivw
  )

  loo_results$Trait <- trait

  # Save all leave-one-out estimates
  write.csv(
    loo_results,
    file.path(
      loo_dir,
      paste0(trait, "_Complete_Leave_One_Out.csv")
    ),
    row.names = FALSE
  )

  all_loo_results[[trait]] <- loo_results

  # ----------------------------------------------------------
  # C. OVERALL ESTIMATE FROM LEAVE-ONE-OUT OUTPUT
  # ----------------------------------------------------------

  overall <- loo_results[
    loo_results$SNP == "All",
    ,
    drop = FALSE
  ]

  if (nrow(overall) == 0) {

    warning(
      paste(
        "No 'All' row returned for",
        trait,
        "- inspect the complete LOO file."
      )
    )

  } else {

    overall$Trait <- trait

    all_loo_summary[[trait]] <- overall

  }

  cat("\nLeave-one-out analysis completed.\n")

  cat(
    "Number of leave-one-out rows:",
    nrow(loo_results),
    "\n"
  )

}

# ------------------------------------------------------------
# COMBINE SIMPLE MODE AND WEIGHTED MODE RESULTS
# ------------------------------------------------------------

combined_modes <- do.call(
  rbind,
  all_mode_results
)

write.csv(
  combined_modes,
  file.path(
    outdir,
    "ALL_TRAITS_Simple_Weighted_Mode_Results.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# COMBINE COMPLETE LEAVE-ONE-OUT RESULTS
# ------------------------------------------------------------

combined_loo <- do.call(
  rbind,
  all_loo_results
)

write.csv(
  combined_loo,
  file.path(
    loo_dir,
    "ALL_TRAITS_Complete_Leave_One_Out.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# COMBINE OVERALL LOO ESTIMATES
# ------------------------------------------------------------

if (length(all_loo_summary) > 0) {

  combined_loo_summary <- do.call(
    rbind,
    all_loo_summary
  )

  write.csv(
    combined_loo_summary,
    file.path(
      loo_dir,
      "ALL_TRAITS_Leave_One_Out_Overall_Estimates.csv"
    ),
    row.names = FALSE
  )

}

# ------------------------------------------------------------
# FINAL SUMMARY
# ------------------------------------------------------------

cat("\n============================================\n")
cat("ALL REMAINING UVMR ANALYSES COMPLETED\n")
cat("============================================\n")

cat("\nSimple and weighted mode results:\n")
print(combined_modes)

cat("\nOutput directory:\n")
cat(outdir, "\n")

cat("\nLeave-one-out output directory:\n")
cat(loo_dir, "\n")
