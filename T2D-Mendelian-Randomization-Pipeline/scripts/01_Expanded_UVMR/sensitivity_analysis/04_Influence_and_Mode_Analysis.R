
# ============================================================
# 04. INFLUENCE AND MODE-BASED MR ANALYSIS
# ============================================================

library(TwoSampleMR)
library(dplyr)
library(readr)

base <- path.expand("~/Downloads/univariable MR")

out <- file.path(
  base, "EXPANDED_UVMR_ANALYSIS",
  "06_Influence_Analysis"
)

dir.create(out, recursive = TRUE, showWarnings = FALSE)

files <- list(
  FI = file.path(base,
    "MR_FI_DIAMANTE_EUR/results/harmonised_39SNPs_r2_0.01.tsv"),

  FG = file.path(base,
    "MR_FG_T2D/results/28_FG_T2D_harmonised_Group1_74SNPs.txt"),

  HbA1c = file.path(base,
    "MR_GHb-T2D/results/HbA1c_T2D_harmonised.txt"),

  Glu2h = file.path(base,
    "MR_MAGIC_2hGlu_DIAMANTE/results/09_harmonised_11SNPs.tsv")
)

methods <- c(
  "mr_ivw",
  "mr_weighted_median",
  "mr_egger_regression",
  "mr_simple_mode",
  "mr_weighted_mode"
)

all_results <- list()
all_loo <- list()

for (trait in names(files)) {

  cat("\n==========", trait, "==========\n")

  dat <- read.delim(
    files[[trait]],
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  dat <- dat %>% filter(mr_keep == TRUE)

  # Original expanded instrument analysis
  original <- TwoSampleMR::mr(
    dat,
    method_list = methods
  )

  original$trait <- trait
  original$analysis <- "All harmonised SNPs"

  # Exclude TCF7L2 variant
  without_tcf7l2 <- dat %>%
    filter(SNP != "rs7903146")

  if (nrow(without_tcf7l2) == nrow(dat)) {
    cat("rs7903146 not present in", trait, "\n")
  } else {

    tcf7_results <- TwoSampleMR::mr(
      without_tcf7l2,
      method_list = methods
    )

    tcf7_results$trait <- trait
    tcf7_results$analysis <- "Without rs7903146"

    all_results[[paste0(trait, "_without_TCF7L2")]] <-
      tcf7_results
  }

  all_results[[paste0(trait, "_original")]] <- original

  # Leave-one-out: IVW
  loo <- TwoSampleMR::mr_leaveoneout(
    dat,
    method = TwoSampleMR::mr_ivw
  )

  loo$trait <- trait

  all_loo[[trait]] <- loo

  write_csv(
    loo,
    file.path(out, paste0(trait, "_leave_one_out.csv"))
  )

  # Save individual results
  write_csv(
    original,
    file.path(out, paste0(trait, "_all_estimators.csv"))
  )

  cat("Original SNPs:", nrow(dat), "\n")
  cat("SNPs without rs7903146:", nrow(without_tcf7l2), "\n")
}

write_csv(
  bind_rows(all_results),
  file.path(out, "ALL_TRAITS_INFLUENCE_AND_MODE_RESULTS.csv")
)

write_csv(
  bind_rows(all_loo),
  file.path(out, "ALL_TRAITS_LEAVE_ONE_OUT.csv")
)

cat("\nInfluence and mode analyses completed.\n")
