# ============================================================
# SUPPLEMENTARY TABLE S4
# GWAS CATALOG / MR-PRESSO FILTERED UVMR INSTRUMENTS
# ============================================================

library(data.table)
library(openxlsx)

# ------------------------------------------------------------
# 1. DIRECTORIES
# ------------------------------------------------------------

base_dir <- path.expand("~/Downloads/MVMR/results/07_UVMR_MVMR_overlap")

output_dir <- path.expand(
  "~/Downloads/univariable MR/EXPANDED_UVMR_ANALYSIS/Supplementary_Excel_Output"
)

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

output_file <- file.path(
  output_dir,
  "T2D_GWAS_Catalog_Filtered_Supplementary_Table.xlsx"
)

# ------------------------------------------------------------
# 2. READ FINAL FILTERED SNP LISTS
# ------------------------------------------------------------

files <- list(
  FI = "FI_final_UVMR_SNPs.csv",
  FG = "FG_final_UVMR_SNPs.csv",
  HbA1c = "HbA1c_final_UVMR_SNPs.csv",
  Glu2h = "Two_hour_glucose_final_UVMR_SNPs.csv"
)

filtered_list <- lapply(names(files), function(trait) {

  f <- file.path(base_dir, files[[trait]])

  if (!file.exists(f)) {
    stop("Missing file: ", f)
  }

  dat <- fread(f)

  if (!"SNP" %in% names(dat)) {
    stop("SNP column missing in: ", f)
  }

  data.frame(
    Trait = trait,
    SNP = as.character(dat$SNP),
    stringsAsFactors = FALSE
  )
})

filtered_snps <- rbindlist(filtered_list)

# ------------------------------------------------------------
# 3. VALIDATE EXPECTED COUNTS
# ------------------------------------------------------------

expected_counts <- c(
  FI = 10,
  FG = 24,
  HbA1c = 46,
  Glu2h = 5
)

observed_counts <- table(
  factor(filtered_snps$Trait, levels = names(expected_counts))
)

print(observed_counts)

if (!all(as.integer(observed_counts) == expected_counts)) {
  stop("Filtered SNP counts do not match the expected counts.")
}

# ------------------------------------------------------------
# 4. READ MVMR SNP LIST
# ------------------------------------------------------------

mvmr_file <- file.path(base_dir, "MVMR_189_SNPs.csv")

mvmr <- fread(mvmr_file)

if (!"SNP" %in% names(mvmr)) {
  stop("SNP column missing from MVMR file.")
}

mvmr_snps <- unique(as.character(mvmr$SNP))

# ------------------------------------------------------------
# 5. IDENTIFY UVMR-MVMR OVERLAP
# ------------------------------------------------------------

filtered_snps$Present_in_MVMR <-
  filtered_snps$SNP %in% mvmr_snps

filtered_snps$Overlap_Status <- ifelse(
  filtered_snps$Present_in_MVMR,
  "Shared between UVMR and MVMR",
  "UVMR-specific"
)

# ------------------------------------------------------------
# 6. CREATE SUMMARY TABLE
# ------------------------------------------------------------

summary_table <- data.frame(
  Trait = names(expected_counts),
  Initial_UVMR_SNPs = c(39, 74, 80, 11),
  Final_Filtered_SNPs = as.integer(observed_counts),
  Present_in_MVMR = sapply(names(expected_counts), function(trait) {
    sum(
      filtered_snps$Trait == trait &
      filtered_snps$Present_in_MVMR
    )
  }),
  UVMR_specific_SNPs = sapply(names(expected_counts), function(trait) {
    sum(
      filtered_snps$Trait == trait &
      !filtered_snps$Present_in_MVMR
    )
  })
)

summary_table$Percentage_Retained <-
  round(
    100 * summary_table$Final_Filtered_SNPs /
      summary_table$Initial_UVMR_SNPs,
    2
  )

# ------------------------------------------------------------
# 7. CREATE EXCEL WORKBOOK
# ------------------------------------------------------------

wb <- createWorkbook()

addWorksheet(wb, "S4_Filtering_Summary")
addWorksheet(wb, "S4_Filtered_SNP_Details")

writeData(
  wb,
  "S4_Filtering_Summary",
  summary_table
)

writeData(
  wb,
  "S4_Filtered_SNP_Details",
  as.data.frame(filtered_snps)
)

# ------------------------------------------------------------
# 8. FORMATTING
# ------------------------------------------------------------

header_style <- createStyle(
  fontSize = 11,
  textDecoration = "bold",
  fgFill = "#D9EAF7",
  border = "Bottom",
  halign = "center"
)

for (sheet in names(wb)) {

  addStyle(
    wb,
    sheet,
    header_style,
    rows = 1,
    cols = 1:20,
    gridExpand = TRUE
  )

  freezePane(wb, sheet, firstRow = TRUE)
  setColWidths(wb, sheet, cols = 1:20, widths = "auto")
}

# ------------------------------------------------------------
# 9. SAVE
# ------------------------------------------------------------

saveWorkbook(
  wb,
  output_file,
  overwrite = TRUE
)

cat("\n========================================\n")
cat("GWAS CATALOG FILTERED SNP TABLE CREATED\n")
cat("========================================\n")
cat("Total filtered SNP entries:", nrow(filtered_snps), "\n")
cat("Output:", output_file, "\n")
