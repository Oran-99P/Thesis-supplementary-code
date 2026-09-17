# Purpose: Consolidate the curated marker set, cross-validation,
#   BSF hypergeometric enrichment, and BIU-based PCF candidate
#   annotation into a single summary workbook.
# Inputs: outputs of scripts 02, 03 and 04 in $LIFESTAGE_OUTPUT_DIR
#   (marker_crossvalidation_vs_old_DB_v1.xlsx,
#    hypergeometric_lifestage_enrichment_v1.xlsx,
#    PCF_OE_KO_BIU_lifestage_annotation_v2.xlsx)
# Outputs: $LIFESTAGE_OUTPUT_DIR/section_4_4_4_lifestage_master_summary_v2.xlsx
#   Sheets: Overview, Significant_enrichment_FDR0.05,
#   All_enrichment_results, Overlapping_marker_genes,
#   Curated_marker_set, PCF_candidates_annotation
# Required packages: openxlsx, readxl
# Usage: run from within this directory: Rscript 06_build_lifestage_summary.R

suppressPackageStartupMessages({
  library(openxlsx)
  library(readxl)
})

if (!exists("read_gene_set")) source("00_config_and_utils.R")

markers_path     <- file.path(OUTPUT_DIR, "marker_crossvalidation_vs_old_DB_v1.xlsx")
enrichment_path  <- file.path(OUTPUT_DIR, "hypergeometric_lifestage_enrichment_v1.xlsx")
pcf_path         <- file.path(OUTPUT_DIR, "PCF_OE_KO_BIU_lifestage_annotation_v2.xlsx")

require_sheet(markers_path, "Final_markers_v2")
require_sheet(enrichment_path, "Enrichment_results")
require_sheet(enrichment_path, "Overlapping_genes")
require_sheet(pcf_path, "Gene_level_annotation")

markers        <- read_excel(markers_path, sheet = "Final_markers_v2")
enrichment     <- read_excel(enrichment_path, sheet = "Enrichment_results")
overlap_genes  <- read_excel(enrichment_path, sheet = "Overlapping_genes")
pcf_candidates <- read_excel(pcf_path, sheet = "Gene_level_annotation")
require_columns(markers, c("Stage_Association"), "Final_markers_v2 sheet")
require_columns(enrichment, c("FDR", "p_value"), "Enrichment_results sheet")
require_columns(pcf_candidates, c("Stumpy_associated", "Slender_associated"), "Gene_level_annotation sheet")

overview <- data.frame(
  Item = c(
    "Curated marker set size (after cross-validation)",
    "  - Stumpy-associated",
    "  - Slender-associated",
    "Hypergeometric tests performed (7 comparisons x 2 directions x 2 marker sets)",
    "Tests significant at FDR < 0.05",
    "PCF OE-KO reciprocal candidates classified as stumpy/slender-associated"
  ),
  Value = c(
    nrow(markers),
    sum(markers$Stage_Association == "Stumpy"),
    sum(markers$Stage_Association == "Slender"),
    nrow(enrichment),
    sum(enrichment$FDR < 0.05),
    sum(pcf_candidates$Stumpy_associated | pcf_candidates$Slender_associated)
  )
)

sig_results <- enrichment[order(enrichment$FDR), ]
sig_results <- sig_results[sig_results$FDR < 0.05, ]

sheets <- list(
  Overview = overview,
  Significant_enrichment_FDR0.05 = as.data.frame(sig_results),
  All_enrichment_results = as.data.frame(enrichment[order(enrichment$p_value), ]),
  Overlapping_marker_genes = as.data.frame(overlap_genes),
  Curated_marker_set = as.data.frame(markers),
  PCF_candidates_annotation = as.data.frame(pcf_candidates)
)

wb <- createWorkbook()
hstyle <- createStyle(textDecoration = "bold", fgFill = "#D9D9D9", border = "Bottom")
for (nm in names(sheets)) {
  addWorksheet(wb, nm)
  writeData(wb, nm, sheets[[nm]], headerStyle = hstyle)
  if (ncol(sheets[[nm]]) > 0) setColWidths(wb, nm, cols = seq_len(ncol(sheets[[nm]])), widths = "auto")
  freezePane(wb, nm, firstRow = TRUE)
}
out_path <- file.path(OUTPUT_DIR, "section_4_4_4_lifestage_master_summary_v2.xlsx")
saveWorkbook(wb, out_path, overwrite = TRUE)
cat("Wrote:", out_path, "\n")
print(overview)
