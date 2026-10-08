# Purpose: build one master summary workbook per life stage aggregating
#   every pairwise comparison's counts, the input files used, the DE
#   filtering info, links to the detailed workbooks, and an independent
#   validation sheet (re-reads each written workbook from disk and
#   reconciles its category counts against actual gene-level row counts
#   and checks for duplicated normalized GeneIDs within any category).
# Inputs: PCF_RESULTS, BSF_RESULTS (03/04), DEG_REGISTRY (01).
# Outputs: comparisons/PCF/PCF_master_summary.xlsx,
#   comparisons/BSF/BSF_master_summary.xlsx.
# Required packages: readxl, openxlsx (via 00_config.R).
# Usage: source("06_master_summary.R") after 03 and 04.

if (!exists("SCRIPTS_DIR")) {
  .args <- commandArgs(trailingOnly = FALSE)
  .file <- sub("^--file=", "", grep("^--file=", .args, value = TRUE))
  SCRIPTS_DIR <- if (length(.file) == 1) dirname(normalizePath(.file)) else getwd()
}
if (!exists("PCF_RESULTS")) source(file.path(SCRIPTS_DIR, "03_run_PCF_comparisons.R"))
if (!exists("BSF_RESULTS")) source(file.path(SCRIPTS_DIR, "04_run_BSF_comparisons.R"))

# Re-read a written comparison workbook from disk and check: (1) every
# non-empty category sheet's row count matches the in-memory category
# count, (2) no normalized GeneID is duplicated within any category
# sheet. Returns one validation row per category.
validate_workbook <- function(res) {
  rows <- list()
  for (nm in names(res$categories)) {
    safe_name <- substr(gsub("[^A-Za-z0-9_ ]", "_", nm), 1, 31)
    sheet_df <- suppressMessages(as.data.frame(readxl::read_excel(res$workbook, sheet = safe_name)))
    expected_n <- res$categories[[nm]]
    is_placeholder <- identical(colnames(sheet_df), "Note")
    actual_n <- if (is_placeholder) 0 else nrow(sheet_df)
    dup_n <- if (is_placeholder) 0 else sum(duplicated(sheet_df$GeneID))
    rows[[length(rows) + 1]] <- data.frame(
      Comparison = paste0(res$labelA, " vs ", res$labelB), Category = nm,
      Expected_count = expected_n, Actual_row_count = actual_n,
      Counts_reconcile = expected_n == actual_n,
      Duplicated_GeneIDs_in_category = dup_n
    )
  }
  do.call(rbind, rows)
}

build_master_summary <- function(stage, results, registry_keys) {
  comparison_counts <- do.call(rbind, lapply(names(results), function(nm) {
    res <- results[[nm]]
    data.frame(
      Comparison_dir = nm, A = res$labelA, B = res$labelB,
      A_UP = res$a_up, A_DOWN = res$a_down, B_UP = res$b_up, B_DOWN = res$b_down,
      as.list(res$categories),
      Workbook = file.path("comparisons", stage, nm, basename(res$workbook))
    )
  }))

  input_files <- do.call(rbind, lapply(registry_keys, function(k) {
    entry <- DEG_REGISTRY[[k]]
    data.frame(DEG_signature = k, UP_file = entry$up, DOWN_file = entry$down)
  }))

  validation <- do.call(rbind, lapply(results, validate_workbook))

  filtering_info <- data.frame(Note = DE_THRESHOLD_NOTE)

  sheets <- list(
    Comparison_counts = comparison_counts,
    Input_files = input_files,
    DE_filtering = filtering_info,
    Validation = validation
  )
  out_path <- file.path(COMPARISONS_DIR, stage, paste0(stage, "_master_summary.xlsx"))
  write_excel_workbook(sheets, out_path)

  n_fail <- sum(!validation$Counts_reconcile) + sum(validation$Duplicated_GeneIDs_in_category > 0)
  if (n_fail > 0) {
    stop(stage, " master summary validation FAILED: ", n_fail,
         " row(s) did not reconcile or had duplicated GeneIDs. See ", out_path)
  }
  cat(stage, "master summary validation: all", nrow(validation), "category rows reconcile, 0 duplicated GeneIDs.\n")
  out_path
}

pcf_keys <- c("PCF_OE_vs_WT", "PCF_M15_vs_WT", "PCF_M16_vs_WT", "PCF_M17_vs_WT", "PCF_KO_vs_Cas9_BIU")
bsf_keys <- c("BSF_OE_vs_WT", "BSF_M15_vs_WT", "BSF_M16_vs_WT", "BSF_M17_vs_WT",
              "BSF_M15_vs_OE", "BSF_M16_vs_OE", "BSF_M17_vs_OE")

pcf_master_path <- build_master_summary("PCF", PCF_RESULTS, pcf_keys)
bsf_master_path <- build_master_summary("BSF", BSF_RESULTS, bsf_keys)

cat("06_master_summary.R: wrote", pcf_master_path, "and", bsf_master_path, "\n")
