# Purpose: Test whether each of the seven BSF SnoGrumpy-perturbation
#   UP/DOWN gene sets is enriched for the cross-validated stumpy or
#   slender marker genes (script 02 output), using a one-sided
#   hypergeometric test against the gene universe actually tested by
#   DESeq2 in that specific comparison. UP and DOWN gene sets, and
#   stumpy and slender marker sets, are always tested separately.
# Inputs:
#   $LIFESTAGE_OUTPUT_DIR/marker_crossvalidation_vs_old_DB_v1.xlsx
#     (sheet "Final_markers_v2"; override with $LIFESTAGE_MARKERS_INPUT)
#   DESeq2 UP/DOWN gene lists and full result CSVs for the seven BSF
#   comparisons under $LIFESTAGE_DEG_ROOT/BSF/
# Outputs: $LIFESTAGE_OUTPUT_DIR/hypergeometric_lifestage_enrichment_v1.xlsx
#   Sheets: Enrichment_results, Overlapping_genes, Marker_set_used
# Required packages: openxlsx, readxl, dplyr
# Usage: run from within this directory: Rscript 03_hypergeometric_enrichment_BSF.R
#   Requires LIFESTAGE_DEG_ROOT to be set (see 00_config_and_utils.R).
# Assumptions: this produces 28 tests (7 comparisons x 2 directions x 2
#   marker sets); Benjamini-Hochberg FDR correction is applied jointly
#   across all 28, not separately per comparison.

suppressPackageStartupMessages({
  library(openxlsx)
  library(readxl)
  library(dplyr)
})

if (!exists("read_gene_set")) source("00_config_and_utils.R")

DEG_ROOT <- get_config("LIFESTAGE_DEG_ROOT", required = TRUE)
MARKERS_INPUT <- get_config("LIFESTAGE_MARKERS_INPUT",
                             default = file.path(OUTPUT_DIR, "marker_crossvalidation_vs_old_DB_v1.xlsx"))
require_sheet(MARKERS_INPUT, "Final_markers_v2")
markers <- read_excel(MARKERS_INPUT, sheet = "Final_markers_v2")
require_columns(markers, c("Gene_ID", "Stage_Association"), "Final_markers_v2 sheet")

stumpy_markers  <- unique(markers$Gene_ID[markers$Stage_Association == "Stumpy"])
slender_markers <- unique(markers$Gene_ID[markers$Stage_Association == "Slender"])
require_nonempty(stumpy_markers, "Stumpy marker set")
require_nonempty(slender_markers, "Slender marker set")

cat("Stumpy marker set size:", length(stumpy_markers), "\n")
cat("Slender marker set size:", length(slender_markers), "\n")

# Registry of the seven BSF comparisons: UP/DOWN gene-list files and the
# full DESeq2 result CSV that provides the per-comparison tested-gene
# universe.
registry <- tibble::tribble(
  ~Comparison,   ~up_file,                                                    ~down_file,                                                  ~universe_file,
  "OE vs WT",    "BSF/OE vs WT/Feb26_OE_vs_WT-results_UP.xlsx",                "BSF/OE vs WT/Feb26_OE_vs_WT-results_DOWN.xlsx",             "BSF/OE vs WT/BSF_WIS_Feb26_OE_vs_WT_Deseq2_results.csv",
  "M15 vs WT",   "BSF/M15 vs WT/OE_mut15_vs_WT_UP.xlsx",                       "BSF/M15 vs WT/OE_mut15_vs_WT_DOWN.xlsx",                    "BSF/M15 vs WT/BSF_WIS_Feb26_OEmut15_vs_WT_Deseq2_results.csv",
  "M16 vs WT",   "BSF/M16 vs WT/OE_mut16_vs_WT_UP.xlsx",                       "BSF/M16 vs WT/OE_mut16_vs_WT_DOWN.xlsx",                    "BSF/M16 vs WT/BSF_WIS_Feb26_OEmut16_vs_WT_Deseq2_results.csv",
  "M17 vs WT",   "BSF/M17 vs WT/OE_mut17_vs_WT_UP.xlsx",                       "BSF/M17 vs WT/OE_mut17_vs_WT_DOWN.xlsx",                    "BSF/M17 vs WT/BSF_WIS_Feb26_OEmut17_vs_WT_Deseq2_results.csv",
  "M15 vs OE",   "BSF/M15 vs OE/OE_mut15_vs_OE_results_UP.xlsx",               "BSF/M15 vs OE/OE_mut15_vs_OE_results_DOWN.xlsx",            "BSF/M15 vs OE/OE_mut15_vs_OE_results-with-normalized.csv",
  "M16 vs OE",   "BSF/M16 vs OE/OE_mut16_vs_OE_UP.xlsx",                       "BSF/M16 vs OE/OE_mut16_vs_OE_DOWN.xlsx",                    "BSF/M16 vs OE/OE_mut16_vs_OE_results-with-normalized.csv",
  "M17 vs OE",   "BSF/M17 vs OE/OE_mut17_vs_OE_UP.xlsx",                       "BSF/M17 vs OE/OE_mut17_vs_OE_DOWN.xlsx",                    "BSF/M17 vs OE/OE_mut17_vs_OE_results-with-normalized.csv"
)
for (col in c("up_file", "down_file", "universe_file")) {
  missing_files <- file.path(DEG_ROOT, registry[[col]])[!file.exists(file.path(DEG_ROOT, registry[[col]]))]
  if (length(missing_files) > 0) {
    stop("Missing required input file(s):\n  ", paste(missing_files, collapse = "\n  "), call. = FALSE)
  }
}

# One-sided hypergeometric enrichment test for over-representation of a
# marker set within a DEG list, against a specific universe.
hyper_test <- function(deg_set, marker_set, universe) {
  deg_in_universe    <- intersect(deg_set, universe)
  markers_in_universe <- intersect(marker_set, universe)
  n_draws   <- length(deg_in_universe)
  K_success <- length(markers_in_universe)
  N_total   <- length(universe)
  x_overlap <- length(intersect(deg_in_universe, markers_in_universe))
  expected  <- n_draws * K_success / N_total
  pval <- phyper(x_overlap - 1, K_success, N_total - K_success, n_draws, lower.tail = FALSE)
  data.frame(
    n_universe = N_total, n_deg = n_draws, n_markers_in_universe = K_success,
    n_overlap = x_overlap, expected_overlap = round(expected, 2),
    fold_enrichment = round(ifelse(expected > 0, x_overlap / expected, NA), 2),
    p_value = pval
  )
}

results <- list()
for (i in seq_len(nrow(registry))) {
  row <- registry[i, ]
  universe <- read.csv(file.path(DEG_ROOT, row$universe_file), check.names = FALSE)$gene
  universe <- unique(normalize_gene_id(universe))
  require_nonempty(universe, paste("Universe for", row$Comparison))
  up_genes   <- read_gene_set(file.path(DEG_ROOT, row$up_file))
  down_genes <- read_gene_set(file.path(DEG_ROOT, row$down_file))

  for (direction in c("UP", "DOWN")) {
    deg_set <- if (direction == "UP") up_genes else down_genes
    for (marker_name in c("Stumpy", "Slender")) {
      marker_set <- if (marker_name == "Stumpy") stumpy_markers else slender_markers
      res <- hyper_test(deg_set, marker_set, universe)
      res$Comparison <- row$Comparison
      res$Direction  <- direction
      res$Marker_set <- marker_name
      results[[length(results) + 1]] <- res
    }
  }
}

results_df <- do.call(rbind, results)
results_df <- results_df[, c("Comparison","Direction","Marker_set","n_universe","n_deg",
                              "n_markers_in_universe","n_overlap","expected_overlap",
                              "fold_enrichment","p_value")]
if (nrow(results_df) != 28) {
  stop("Expected 28 hypergeometric tests (7 comparisons x 2 directions x 2 marker sets), got ",
       nrow(results_df), call. = FALSE)
}
results_df$FDR <- p.adjust(results_df$p_value, method = "BH")
results_df <- results_df[order(results_df$p_value), ]

cat("\n=== Hypergeometric enrichment results (sorted by p-value) ===\n")
print(results_df, digits = 3)

# List the actual overlapping genes for every test with n_overlap > 0,
# for transparency and supplementary reference.
overlap_genes <- list()
for (i in seq_len(nrow(registry))) {
  row <- registry[i, ]
  up_genes   <- read_gene_set(file.path(DEG_ROOT, row$up_file))
  down_genes <- read_gene_set(file.path(DEG_ROOT, row$down_file))
  for (direction in c("UP", "DOWN")) {
    deg_set <- if (direction == "UP") up_genes else down_genes
    for (marker_name in c("Stumpy", "Slender")) {
      marker_set <- if (marker_name == "Stumpy") stumpy_markers else slender_markers
      hit_genes <- intersect(deg_set, marker_set)
      if (length(hit_genes) > 0) {
        overlap_genes[[length(overlap_genes) + 1]] <- data.frame(
          Comparison = row$Comparison, Direction = direction, Marker_set = marker_name,
          GeneID = hit_genes,
          Gene_Symbol = markers$Gene_Symbol[match(hit_genes, markers$Gene_ID)]
        )
      }
    }
  }
}
overlap_genes_df <- do.call(rbind, overlap_genes)

sheets <- list(
  Enrichment_results = results_df,
  Overlapping_genes = overlap_genes_df,
  Marker_set_used = as.data.frame(markers)
)

wb <- createWorkbook()
hstyle <- createStyle(textDecoration = "bold", fgFill = "#D9D9D9", border = "Bottom")
for (nm in names(sheets)) {
  addWorksheet(wb, nm)
  writeData(wb, nm, sheets[[nm]], headerStyle = hstyle)
  if (ncol(sheets[[nm]]) > 0) setColWidths(wb, nm, cols = seq_len(ncol(sheets[[nm]])), widths = "auto")
  freezePane(wb, nm, firstRow = TRUE)
}
out_path <- file.path(OUTPUT_DIR, "hypergeometric_lifestage_enrichment_v1.xlsx")
saveWorkbook(wb, out_path, overwrite = TRUE)
cat("\nWrote:", out_path, "\n")
