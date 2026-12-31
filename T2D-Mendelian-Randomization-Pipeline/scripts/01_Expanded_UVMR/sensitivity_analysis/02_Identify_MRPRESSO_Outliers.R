library(dplyr)
library(readr)

base <- path.expand("~/Downloads/univariable MR")

files <- list(
  FI = file.path(
    base,
    "MR_FI_DIAMANTE_EUR/results/harmonised_39SNPs_r2_0.01.tsv"
  ),

  FG = file.path(
    base,
    "MR_FG_T2D/results/28_FG_T2D_harmonised_Group1_74SNPs.txt"
  ),

  HbA1c = file.path(
    base,
    "MR_GHb-T2D/results/HbA1c_T2D_harmonised.txt"
  ),

  Glu2h = file.path(
    base,
    "MR_MAGIC_2hGlu_DIAMANTE/results/09_harmonised_11SNPs.tsv"
  )
)

outliers <- list(

  FI = c(4,7,8,9,12,13,14,19,21,24,25,27,29,34,36,37,38),

  FG = c(3,4,6,8,9,11,12,15,16,21,22,23,29,30,33,34,
         40,41,46,49,51,58,59,60,62,64,66,67,69,70,71,72,73,74),

  HbA1c = c(4,5,6,9,10,11,13,14,22,23,28,30,40,43,
            49,53,57,58,60,62,70,71,74,75,76,79),

  Glu2h = c(2,4,5,6,8,10,11)
)

for (trait in names(files)) {

  dat <- read.delim(
    files[[trait]],
    check.names = FALSE
  ) %>%
    filter(mr_keep == TRUE)

  idx <- outliers[[trait]]

  if (any(idx > nrow(dat))) {
    stop("Invalid outlier index for ", trait)
  }

  selected <- dat[idx, ]

  result <- selected %>%
    select(
      SNP,
      beta.exposure,
      se.exposure,
      beta.outcome,
      se.outcome,
      pval.exposure,
      pval.outcome
    )

  write_csv(
    result,
    paste0(trait, "_MRPRESSO_outlier_SNPs.csv")
  )

  cat("\n", trait, "\n")
  print(result)
}
