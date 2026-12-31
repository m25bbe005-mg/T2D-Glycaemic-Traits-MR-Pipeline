library(data.table)

setwd("~/Downloads/univariable MR/EXPANDED_UVMR_ANALYSIS")

input_dir <- "15_UVMR_Remaining_Results/Leave_One_Out"

traits <- c("FI", "FG", "HbA1c", "Glu2h")

summary_list <- list()

for (trait in traits) {

  file <- file.path(
    input_dir,
    paste0(trait, "_Complete_Leave_One_Out.csv")
  )

  dat <- fread(file)

  cat("\n============================\n")
  cat("TRAIT:", trait, "\n")
  cat("============================\n")

  print(names(dat))

  # Exclude overall estimate
  loo <- dat[dat$SNP != "All"]

  # Extract estimates
  beta <- loo$b
  pval <- loo$p

  # Overall estimate
  overall <- dat[dat$SNP == "All"]

  result <- data.frame(
    Trait = trait,
    SNPs_removed = nrow(loo),
    Minimum_beta = min(beta, na.rm = TRUE),
    Maximum_beta = max(beta, na.rm = TRUE),
    Overall_beta = if (nrow(overall) > 0) overall$b[1] else NA,
    Overall_SE = if (nrow(overall) > 0) overall$se[1] else NA,
    Overall_P = if (nrow(overall) > 0) overall$p[1] else NA,
    Minimum_P = min(pval, na.rm = TRUE),
    Maximum_P = max(pval, na.rm = TRUE)
  )

  summary_list[[trait]] <- result

  print(result)
}

final_summary <- rbindlist(summary_list)

fwrite(
  final_summary,
  file.path(
    input_dir,
    "ALL_TRAITS_LOO_Summary.csv"
  )
)

cat("\nLOO summary saved successfully.\n")
