# Purpose: supplementary (non-pairwise) 3-way overlap views across
#   M15/M16/M17-vs-WT, one for each life stage, alongside (not replacing)
#   the required pairwise comparisons. Refreshes the equivalent PCF-only-
#   missing view and the stale scripts/05_BSF_mutants_vs_WT.R figure.
# Inputs: LOADED$PCF_M15/M16/M17_vs_WT, LOADED$BSF_M15/M16/M17_vs_WT.
# Outputs: figures/PCF/00_supplementary_3way_M15_M16_M17_vs_WT_{UP,DOWN}.*,
#   figures/BSF/00_supplementary_3way_M15_M16_M17_vs_WT_{UP,DOWN}.*,
#   comparisons/PCF/00_supplementary_3way_M15_M16_M17_vs_WT_counts.xlsx,
#   comparisons/BSF/00_supplementary_3way_M15_M16_M17_vs_WT_counts.xlsx.
# Required packages: as in 00_config.R.
# Usage: source("05_supplementary_three_way_figures.R") after
#   02_overlap_functions.R.

if (!exists("SCRIPTS_DIR")) {
  .args <- commandArgs(trailingOnly = FALSE)
  .file <- sub("^--file=", "", grep("^--file=", .args, value = TRUE))
  SCRIPTS_DIR <- if (length(.file) == 1) dirname(normalizePath(.file)) else getwd()
}
if (!exists("make_three_way_figure")) source(file.path(SCRIPTS_DIR, "02_overlap_functions.R"))

mutant_colors <- c(M15 = COL_SET[1], M16 = COL_SET[2], M17 = COL_SET[3])

run_three_way <- function(stage, key15, key16, key17) {
  m15 <- LOADED[[key15]]; m16 <- LOADED[[key16]]; m17 <- LOADED[[key17]]
  counts <- data.frame()
  for (direction in c("UP", "DOWN")) {
    setA <- m15[[direction]]$.norm_gene
    setB <- m16[[direction]]$.norm_gene
    setC <- m17[[direction]]$.norm_gene
    res <- make_three_way_figure(
      setA, setB, setC, "M15", "M16", "M17", mutant_colors,
      paste0(stage, " M15/M16/M17 vs WT: ", direction, " genes (supplementary, non-pairwise)"),
      file.path(FIG_DIR, stage, paste0("00_supplementary_3way_M15_M16_M17_vs_WT_", direction))
    )
    counts <- rbind(counts, data.frame(
      Direction = direction, M15_total = length(setA), M16_total = length(setB), M17_total = length(setC),
      Shared_all_three = length(res$shared_all3), M15_only = length(res$only_a),
      M16_only = length(res$only_b), M17_only = length(res$only_c)
    ))
  }
  out_dir <- file.path(COMPARISONS_DIR, stage)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  write_excel_workbook(list(Counts = counts),
                        file.path(out_dir, "00_supplementary_3way_M15_M16_M17_vs_WT_counts.xlsx"))
  cat(stage, "supplementary 3-way M15/M16/M17-vs-WT:\n"); print(counts)
  counts
}

three_way_PCF <- run_three_way("PCF", "PCF_M15_vs_WT", "PCF_M16_vs_WT", "PCF_M17_vs_WT")
three_way_BSF <- run_three_way("BSF", "BSF_M15_vs_WT", "BSF_M16_vs_WT", "BSF_M17_vs_WT")

cat("05_supplementary_three_way_figures.R: supplementary 3-way views complete.\n")
