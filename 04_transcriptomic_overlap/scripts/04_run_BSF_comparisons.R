# Purpose: run all 9 approved BSF pairwise overlap comparisons and their
#   figures, across the three requested categories: mutant-vs-WT
#   signatures against each other, each mutant-vs-WT against OE-vs-WT,
#   and the direct mutant-vs-OE DESeq2 contrasts against each other.
# Inputs: LOADED comparison objects (01_load_deg_registry.R): BSF_OE_vs_WT,
#   BSF_M15/M16/M17_vs_WT, BSF_M15/M16/M17_vs_OE. No BSF KO data exists.
# Outputs: comparisons/BSF/<NN_name>/<label>_overlap.xlsx (one per
#   comparison), figures/BSF/<NN_name>.{pdf,png,svg}.
# Required packages: as in 00_config.R.
# Usage: source("04_run_BSF_comparisons.R") after 02_overlap_functions.R.

if (!exists("SCRIPTS_DIR")) {
  .args <- commandArgs(trailingOnly = FALSE)
  .file <- sub("^--file=", "", grep("^--file=", .args, value = TRUE))
  SCRIPTS_DIR <- if (length(.file) == 1) dirname(normalizePath(.file)) else getwd()
}
if (!exists("pairwise_categories")) source(file.path(SCRIPTS_DIR, "02_overlap_functions.R"))

bsf_comparisons <- list(
  # Among mutant-vs-WT signatures
  list(dir = "01_M15vsWT_vs_M16vsWT", keyA = "BSF_M15_vs_WT", keyB = "BSF_M16_vs_WT"),
  list(dir = "02_M15vsWT_vs_M17vsWT", keyA = "BSF_M15_vs_WT", keyB = "BSF_M17_vs_WT"),
  list(dir = "03_M16vsWT_vs_M17vsWT", keyA = "BSF_M16_vs_WT", keyB = "BSF_M17_vs_WT"),
  # Each mutant-vs-WT against the OE-vs-WT response
  list(dir = "04_M15vsWT_vs_OEvsWT",  keyA = "BSF_M15_vs_WT", keyB = "BSF_OE_vs_WT"),
  list(dir = "05_M16vsWT_vs_OEvsWT",  keyA = "BSF_M16_vs_WT", keyB = "BSF_OE_vs_WT"),
  list(dir = "06_M17vsWT_vs_OEvsWT",  keyA = "BSF_M17_vs_WT", keyB = "BSF_OE_vs_WT"),
  # Among the direct mutant-vs-OE DESeq2 contrasts (refresh of the stale
  # scripts/06_BSF_mutants_vs_OE.R / BSF_mutant_comparisons work, now
  # using the corrected M17-vs-OE gene set)
  list(dir = "07_M15vsOE_vs_M16vsOE", keyA = "BSF_M15_vs_OE", keyB = "BSF_M16_vs_OE"),
  list(dir = "08_M15vsOE_vs_M17vsOE", keyA = "BSF_M15_vs_OE", keyB = "BSF_M17_vs_OE"),
  list(dir = "09_M16vsOE_vs_M17vsOE", keyA = "BSF_M16_vs_OE", keyB = "BSF_M17_vs_OE")
)

BSF_RESULTS <- list()
for (cmp in bsf_comparisons) {
  labelA <- sub("^BSF_", "", cmp$keyA)
  labelB <- sub("^BSF_", "", cmp$keyB)
  out_dir <- file.path(COMPARISONS_DIR, "BSF", cmp$dir)
  wb_name <- paste0(labelA, "_vs_", labelB, "_overlap.xlsx")
  res <- run_pairwise_comparison(cmp$keyA, cmp$keyB, labelA, labelB, out_dir, wb_name)
  make_pairwise_figure(LOADED[[cmp$keyA]], LOADED[[cmp$keyB]], labelA, labelB,
                        file.path(FIG_DIR, "BSF", cmp$dir))
  BSF_RESULTS[[cmp$dir]] <- res
  cat(sprintf("BSF %-30s UP&UP=%-3d DOWN&DOWN=%-3d UP&DOWN=%-3d DOWN&UP=%-3d onlyA=%-4d onlyB=%-4d\n",
              cmp$dir, res$categories["UP_in_both"], res$categories["DOWN_in_both"],
              res$categories["UP_in_A_and_DOWN_in_B"], res$categories["DOWN_in_A_and_UP_in_B"],
              res$categories["Significant_only_in_A"], res$categories["Significant_only_in_B"]))
}

cat("04_run_BSF_comparisons.R: all 9 BSF pairwise comparisons complete.\n")
