# Purpose: run all 10 approved PCF pairwise overlap comparisons and their
#   figures, plus an internal validation check on the OE-vs-KO comparison.
# Inputs: LOADED comparison objects (01_load_deg_registry.R), specifically
#   PCF_OE_vs_WT, PCF_M15/M16/M17_vs_WT, PCF_KO_vs_Cas9_BIU.
# Outputs: comparisons/PCF/<NN_name>/<label>_overlap.xlsx (one per
#   comparison), figures/PCF/<NN_name>.{pdf,png,svg}.
# Required packages: as in 00_config.R.
# Usage: source("03_run_PCF_comparisons.R") after 02_overlap_functions.R.

if (!exists("SCRIPTS_DIR")) {
  .args <- commandArgs(trailingOnly = FALSE)
  .file <- sub("^--file=", "", grep("^--file=", .args, value = TRUE))
  SCRIPTS_DIR <- if (length(.file) == 1) dirname(normalizePath(.file)) else getwd()
}
if (!exists("pairwise_categories")) source(file.path(SCRIPTS_DIR, "02_overlap_functions.R"))

pcf_comparisons <- list(
  list(dir = "01_OE_vs_KO_BIU_validation", keyA = "PCF_OE_vs_WT",  keyB = "PCF_KO_vs_Cas9_BIU"),
  list(dir = "02_M15_vs_M16",              keyA = "PCF_M15_vs_WT", keyB = "PCF_M16_vs_WT"),
  list(dir = "03_M15_vs_M17",              keyA = "PCF_M15_vs_WT", keyB = "PCF_M17_vs_WT"),
  list(dir = "04_M16_vs_M17",              keyA = "PCF_M16_vs_WT", keyB = "PCF_M17_vs_WT"),
  list(dir = "05_M15_vs_OE",               keyA = "PCF_M15_vs_WT", keyB = "PCF_OE_vs_WT"),
  list(dir = "06_M16_vs_OE",               keyA = "PCF_M16_vs_WT", keyB = "PCF_OE_vs_WT"),
  list(dir = "07_M17_vs_OE",               keyA = "PCF_M17_vs_WT", keyB = "PCF_OE_vs_WT"),
  list(dir = "08_M15_vs_KO_BIU",           keyA = "PCF_M15_vs_WT", keyB = "PCF_KO_vs_Cas9_BIU"),
  list(dir = "09_M16_vs_KO_BIU",           keyA = "PCF_M16_vs_WT", keyB = "PCF_KO_vs_Cas9_BIU"),
  list(dir = "10_M17_vs_KO_BIU",           keyA = "PCF_M17_vs_WT", keyB = "PCF_KO_vs_Cas9_BIU")
)

PCF_RESULTS <- list()
for (cmp in pcf_comparisons) {
  labelA <- sub("^PCF_", "", cmp$keyA)
  labelB <- sub("^PCF_", "", cmp$keyB)
  out_dir <- file.path(COMPARISONS_DIR, "PCF", cmp$dir)
  wb_name <- paste0(labelA, "_vs_", labelB, "_overlap.xlsx")
  res <- run_pairwise_comparison(cmp$keyA, cmp$keyB, labelA, labelB, out_dir, wb_name)
  make_pairwise_figure(LOADED[[cmp$keyA]], LOADED[[cmp$keyB]], labelA, labelB,
                        file.path(FIG_DIR, "PCF", cmp$dir))
  PCF_RESULTS[[cmp$dir]] <- res
  cat(sprintf("PCF %-30s UP&UP=%-3d DOWN&DOWN=%-3d UP&DOWN=%-3d DOWN&UP=%-3d onlyA=%-4d onlyB=%-4d\n",
              cmp$dir, res$categories["UP_in_both"], res$categories["DOWN_in_both"],
              res$categories["UP_in_A_and_DOWN_in_B"], res$categories["DOWN_in_A_and_UP_in_B"],
              res$categories["Significant_only_in_A"], res$categories["Significant_only_in_B"]))
}

# Validation check: the OE-vs-KO(BIU) reciprocal overlap was already
# computed correctly in a prior session (revision_v2/tables/
# PCF_OE_KO_BIU_reciprocal_genes_v2.xlsx) and is already live in the
# thesis. This pipeline must reproduce those exact counts from the
# git-authoritative BIU inputs; a mismatch means a bug in this pipeline,
# not an acceptable discrepancy.
validation_cats <- PCF_RESULTS[["01_OE_vs_KO_BIU_validation"]]$categories
expected <- c(DOWN_in_A_and_UP_in_B = 0, UP_in_A_and_DOWN_in_B = 2, UP_in_both = 0, DOWN_in_both = 5)
for (nm in names(expected)) {
  if (validation_cats[[nm]] != expected[[nm]]) {
    stop("VALIDATION FAILED: PCF OE-vs-KO(BIU) category '", nm, "' = ", validation_cats[[nm]],
         ", expected ", expected[[nm]], " (revision_v2/tables/PCF_OE_KO_BIU_reciprocal_genes_v2.xlsx). ",
         "This indicates a bug in the pipeline, not an acceptable discrepancy.")
  }
}
cat("VALIDATION PASSED: PCF OE-vs-KO(BIU) reciprocal overlap matches revision_v2 exactly ",
    "(0 repressed / 2 activated / 0 same-up / 5 same-down).\n", sep = "")

cat("03_run_PCF_comparisons.R: all 10 PCF pairwise comparisons complete.\n")
