# ============================================================
# UVMR SUPPLEMENTARY SNP TABLE
# SNP IDs + Beta + SE + P + EAF + F-statistic + R2
# ============================================================

library(openxlsx)

setwd("~/Downloads/univariable MR/EXPANDED_UVMR_ANALYSIS")

input_files <- list(
  FI = "../MR_FI_DIAMANTE_EUR/results/harmonised_39SNPs_r2_0.01.tsv",
  FG = "../MR_FG_T2D/results/28_FG_T2D_harmonised_Group1_74SNPs.txt",
  HbA1c = "../MR_GHb-T2D/results/HbA1c_T2D_harmonised.txt",
  Glu2h = "../MR_MAGIC_2hGlu_DIAMANTE/results/09_harmonised_11SNPs.tsv"
)

trait_names <- c(
  FI = "Fasting insulin",
  FG = "Fasting glucose",
  HbA1c = "HbA1c",
  Glu2h = "2-hour glucose"
)

expected_counts <- c(
  FI = 39,
  FG = 74,
  HbA1c = 80,
  Glu2h = 11
)

output_dir <- "Supplementary_Excel_Output"

dir.create(output_dir, showWarnings = FALSE)

# ------------------------------------------------------------
# READ AND PROCESS DATA
# ------------------------------------------------------------

all_results <- list()

for (trait in names(input_files)) {

  cat("\nProcessing:", trait, "\n")

  dat <- read.delim(
    input_files[[trait]],
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )

  names(dat) <- trimws(names(dat))

  required <- c(
    "SNP",
    "beta.exposure",
    "se.exposure",
    "beta.outcome",
    "se.outcome",
    "mr_keep"
  )

  missing <- setdiff(required, names(dat))

  if (length(missing) > 0) {
    stop(
      paste(
        "Missing columns in", trait, ":",
        paste(missing, collapse = ", ")
      )
    )
  }

  # Retain eligible SNPs
  keep <- tolower(trimws(as.character(dat$mr_keep))) == "true"

  dat <- dat[
    !is.na(keep) & keep,
    ,
    drop = FALSE
  ]

  dat$SNP <- trimws(as.character(dat$SNP))

  # Convert numerical columns
  numeric_columns <- c(
    "beta.exposure",
    "se.exposure",
    "beta.outcome",
    "se.outcome"
  )

  for (column in numeric_columns) {
    dat[[column]] <- as.numeric(dat[[column]])
  }

  # Remove incomplete records
  dat <- dat[
    complete.cases(
      dat[, c("SNP", numeric_columns)]
    ),
    ,
    drop = FALSE
  ]

  if (anyDuplicated(dat$SNP)) {
    stop(paste("Duplicate SNPs detected in", trait))
  }

  if (nrow(dat) != expected_counts[[trait]]) {
    stop(
      paste(
        "Expected", expected_counts[[trait]],
        "SNPs but found", nrow(dat),
        "for", trait
      )
    )
  }

  # ----------------------------------------------------------
  # CALCULATE SINGLE-SNP WALD F-STATISTIC
  # ----------------------------------------------------------

  if (any(dat$se.exposure <= 0)) {
    stop(paste("Invalid exposure SE in", trait))
  }

  dat$F_statistic <- (
    dat$beta.exposure / dat$se.exposure
  )^2

  # ----------------------------------------------------------
  # RETAIN AVAILABLE R2 AND EAF
  # ----------------------------------------------------------

  if ("eaf.exposure" %in% names(dat)) {

    dat$EAF <- dat$eaf.exposure

  } else {

    dat$EAF <- NA_real_

  }

  if ("r2.exposure" %in% names(dat)) {

    dat$R2 <- dat$r2.exposure

  } else if ("R2" %in% names(dat)) {

    dat$R2 <- dat$R2

  } else {

    dat$R2 <- NA_real_

  }

  # Do not invent R2 if unavailable
  dat$R2_status <- ifelse(
    is.na(dat$R2),
    "Not available in input",
    "Provided in input"
  )

  # ----------------------------------------------------------
  # CREATE SUPPLEMENTARY TABLE
  # ----------------------------------------------------------

  result <- data.frame(
    Trait = trait_names[[trait]],
    SNP = dat$SNP,
    Effect_Allele = if (
      "effect_allele.exposure" %in% names(dat)
    ) dat$effect_allele.exposure else NA_character_,
    Other_Allele = if (
      "other_allele.exposure" %in% names(dat)
    ) dat$other_allele.exposure else NA_character_,
    EAF = dat$EAF,
    Beta_Exposure = dat$beta.exposure,
    SE_Exposure = dat$se.exposure,
    P_Exposure = if (
      "pval.exposure" %in% names(dat)
    ) dat$pval.exposure else NA_real_,
    F_Statistic = dat$F_statistic,
    R2 = dat$R2,
    R2_Status = dat$R2_status,
    Beta_Outcome = dat$beta.outcome,
    SE_Outcome = dat$se.outcome,
    P_Outcome = if (
      "pval.outcome" %in% names(dat)
    ) dat$pval.outcome else NA_real_,
    stringsAsFactors = FALSE
  )

  all_results[[trait]] <- result

  cat("SNPs:", nrow(result), "\n")
  cat("Minimum F-statistic:", min(result$F_Statistic), "\n")
  cat("Maximum F-statistic:", max(result$F_Statistic), "\n")
  cat("R2 values available:", sum(!is.na(result$R2)), "\n")

}

# ------------------------------------------------------------
# COMBINE ALL TRAITS
# ------------------------------------------------------------

combined <- do.call(rbind, all_results)

rownames(combined) <- NULL

# ------------------------------------------------------------
# CREATE EXCEL WORKBOOK
# ------------------------------------------------------------

wb <- createWorkbook()

title_style <- createStyle(
  fontName = "Arial",
  fontSize = 14,
  textDecoration = "bold",
  fontColour = "white",
  fgFill = "#17365D",
  halign = "left",
  valign = "center"
)

header_style <- createStyle(
  fontName = "Arial",
  fontSize = 10,
  textDecoration = "bold",
  fontColour = "white",
  fgFill = "#24527A",
  halign = "center",
  valign = "center",
  wrapText = TRUE
)

body_style <- createStyle(
  fontName = "Arial",
  fontSize = 10,
  border = "Bottom",
  borderColour = "grey85"
)

# ------------------------------------------------------------
# FUNCTION TO ADD A FORMATTED SHEET
# ------------------------------------------------------------

add_snp_sheet <- function(wb, sheet, data, title) {

  addWorksheet(wb, sheet, gridLines = FALSE)

  writeData(
    wb, sheet, title,
    startRow = 1
  )

  mergeCells(
    wb, sheet,
    cols = 1:ncol(data),
    rows = 1
  )

  addStyle(
    wb, sheet, title_style,
    rows = 1,
    cols = 1:ncol(data),
    gridExpand = TRUE
  )

  writeData(
    wb, sheet, data,
    startRow = 3,
    headerStyle = header_style,
    withFilter = TRUE
  )

  if (nrow(data) > 0) {

    addStyle(
      wb, sheet, body_style,
      rows = 4:(nrow(data) + 3),
      cols = 1:ncol(data),
      gridExpand = TRUE
    )

  }

  freezePane(
    wb, sheet,
    firstActiveRow = 4,
    firstActiveCol = 2
  )

  setColWidths(
    wb, sheet,
    cols = 1:ncol(data),
    widths = "auto"
  )

}

# Combined sheet
add_snp_sheet(
  wb,
  "All_UVMR_SNPs",
  combined,
  "Final UVMR Instruments: F-statistics and Available R2"
)

# Separate trait sheets
for (trait in names(all_results)) {

  add_snp_sheet(
    wb,
    paste0(trait, "_SNPs"),
    all_results[[trait]],
    paste("Final instruments:", trait_names[[trait]])
  )

}

# ------------------------------------------------------------
# SAVE
# ------------------------------------------------------------

output_file <- file.path(
  output_dir,
  "T2D_UVMR_SNP_Fstats_R2.xlsx"
)

saveWorkbook(
  wb,
  output_file,
  overwrite = TRUE
)

cat("\n====================================\n")
cat("SUPPLEMENTARY SNP WORKBOOK CREATED\n")
cat("====================================\n")

cat("Total SNP entries:", nrow(combined), "\n")

cat("Output:", output_file, "\n")

cat("====================================\n")
