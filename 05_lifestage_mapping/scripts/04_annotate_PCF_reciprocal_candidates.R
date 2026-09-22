# Purpose: Annotate the BIU-based PCF OE-KO reciprocal and same-direction
#   candidate genes (the authoritative candidate set) against the
#   cross-validated stumpy/slender marker set. No statistical test is
#   performed because these candidate groups contain at most a few genes
#   each, too few for a hypergeometric test to have meaningful power.
# Inputs:
#   $LIFESTAGE_PCF_CANDIDATES_XLSX - the validated PCF OE-vs-KO overlap
#     workbook produced by the git/04_transcriptomic_overlap pipeline
#     (sheets UP_in_both, DOWN_in_both, UP_in_A_and_DOWN_in_B,
#     DOWN_in_A_and_UP_in_B; A = OE-vs-WT, B = KO-vs-2913Cas9 BIU).
#     Defaults to input/OE_vs_WT_vs_KO_vs_Cas9_BIU_overlap.xlsx (fetched
#     from the upstream pipeline by 00_fetch_overlap_input.R).
#   $LIFESTAGE_OUTPUT_DIR/marker_crossvalidation_vs_old_DB_v1.xlsx
#     (sheet "Final_markers_v2"; override with $LIFESTAGE_MARKERS_INPUT)
# Outputs: $LIFESTAGE_OUTPUT_DIR/PCF_OE_KO_BIU_lifestage_annotation_v2.xlsx
#   Sheets: Gene_level_annotation, Summary, Input_provenance
# Required packages: openxlsx, readxl
# Usage: run from within this directory: Rscript 04_annotate_PCF_reciprocal_candidates.R

suppressPackageStartupMessages({
  library(openxlsx)
  library(readxl)
})

if (!exists("read_gene_set")) source("00_config_and_utils.R")

PCF_CANDIDATES_XLSX <- get_config("LIFESTAGE_PCF_CANDIDATES_XLSX", default = PCF_CANDIDATES_DEFAULT)
if (!file.exists(PCF_CANDIDATES_XLSX)) {
  stop("PCF OE-vs-KO overlap workbook not found: ", PCF_CANDIDATES_XLSX, call. = FALSE)
}
MARKERS_INPUT <- get_config("LIFESTAGE_MARKERS_INPUT",
                             default = file.path(OUTPUT_DIR, "marker_crossvalidation_vs_old_DB_v1.xlsx"))
require_sheet(MARKERS_INPUT, "Final_markers_v2")
markers <- read_excel(MARKERS_INPUT, sheet = "Final_markers_v2")
require_columns(markers, c("Gene_ID", "Stage_Association"), "Final_markers_v2 sheet")

# Overlap-workbook sheet name -> readable OE/KO-direction candidate group.
group_map <- c(
  UP_in_both            = "OE_UP_KO_UP",
  DOWN_in_both          = "OE_DOWN_KO_DOWN",
  UP_in_A_and_DOWN_in_B = "OE_UP_KO_DOWN",
  DOWN_in_A_and_UP_in_B = "OE_DOWN_KO_UP"
)
candidate_sheets <- readxl::excel_sheets(PCF_CANDIDATES_XLSX)
missing_sheets <- setdiff(names(group_map), candidate_sheets)
if (length(missing_sheets) > 0) {
  stop("PCF overlap workbook is missing required sheet(s): ",
       paste(missing_sheets, collapse = ", "), call. = FALSE)
}
required_cols <- c("GeneID", "Annotation_A", "Direction_A", "log2FoldChange_A", "padj_A",
                    "Annotation_B", "Direction_B", "log2FoldChange_B", "padj_B")

annotate_group <- function(sheet_name, group_name) {
  genes <- suppressMessages(read_excel(PCF_CANDIDATES_XLSX, sheet = sheet_name))
  if (nrow(genes) == 0 || !("GeneID" %in% colnames(genes))) {
    return(data.frame(
      Candidate_group = character(0), GeneID = character(0),
      OE_Annotation = character(0), KO_Annotation = character(0),
      OE_Direction = character(0), KO_Direction = character(0),
      OE_log2FoldChange = numeric(0), OE_padj = numeric(0),
      KO_log2FoldChange = numeric(0), KO_padj = numeric(0),
      Stumpy_associated = logical(0), Slender_associated = logical(0)
    ))
  }
  require_columns(genes, required_cols, paste0(sheet_name, " sheet"))
  data.frame(
    Candidate_group     = group_name,
    GeneID              = genes$GeneID,
    OE_Annotation       = genes$Annotation_A,
    KO_Annotation       = genes$Annotation_B,
    OE_Direction        = genes$Direction_A,
    KO_Direction        = genes$Direction_B,
    OE_log2FoldChange   = genes$log2FoldChange_A,
    OE_padj             = genes$padj_A,
    KO_log2FoldChange   = genes$log2FoldChange_B,
    KO_padj             = genes$padj_B,
    Stumpy_associated   = genes$GeneID %in% markers$Gene_ID[markers$Stage_Association == "Stumpy"],
    Slender_associated  = genes$GeneID %in% markers$Gene_ID[markers$Stage_Association == "Slender"]
  )
}

all_annotated <- do.call(rbind, Map(annotate_group, names(group_map), group_map))
all_annotated$Life_stage_call <- with(all_annotated, ifelse(
  Stumpy_associated, "Stumpy-associated",
  ifelse(Slender_associated, "Slender-associated", "Unclassified (not in curated marker set)")
))

n_total <- nrow(all_annotated)
enrichment_note <- sprintf(
  "No hypergeometric enrichment test performed: %d total candidate gene(s) across all four groups is too few for a test to have meaningful power.",
  n_total
)

summary_df <- data.frame(
  Item = c(
    paste0("Candidates: ", unname(group_map)),
    "Total candidates",
    "Stumpy-associated",
    "Slender-associated",
    "Unclassified",
    "Enrichment test performed"
  ),
  Value = c(
    vapply(unname(group_map), function(g) sum(all_annotated$Candidate_group == g), integer(1)),
    n_total,
    sum(all_annotated$Stumpy_associated),
    sum(all_annotated$Slender_associated),
    sum(!all_annotated$Stumpy_associated & !all_annotated$Slender_associated),
    "No (see note below)"
  ),
  stringsAsFactors = FALSE
)
summary_df <- rbind(summary_df, data.frame(Item = "Note", Value = enrichment_note))

provenance_df <- data.frame(
  Item = c(
    "OE dataset",
    "OE source file (UP)",
    "OE source file (DOWN)",
    "KO dataset",
    "KO source file (UP)",
    "KO source file (DOWN)",
    "Overlap workbook (local copy)",
    "Overlap workbook (pipeline output)"
  ),
  Value = c(
    "WIS PCF OE vs WT",
    "02_differential_expression/PCF/OE vs WT/Dec2025_OE_vs_WT-results_UP_with_annotations.xlsx",
    "02_differential_expression/PCF/OE vs WT/Dec2025_OE_vs_WT-results_DOWN_with_annotations.xlsx",
    "BIU PCF KO vs 2913Cas9 (authoritative; WIS KO dataset must never be used)",
    "02_differential_expression/PCF/KO vs 2913Cas9/BIU/Oct2025_KO_vs_Mar25_2913Cas9-results_UP.xlsx",
    "02_differential_expression/PCF/KO vs 2913Cas9/BIU/Oct2025_KO_vs_Mar25_2913Cas9-results_DOWN.xlsx",
    "input/OE_vs_WT_vs_KO_vs_Cas9_BIU_overlap.xlsx (fetched by 00_fetch_overlap_input.R)",
    "04_transcriptomic_overlap/comparisons/PCF/01_OE_vs_KO_BIU_validation/OE_vs_WT_vs_KO_vs_Cas9_BIU_overlap.xlsx"
  ),
  stringsAsFactors = FALSE
)

cat("=== PCF OE-KO reciprocal candidate life-stage annotation (BIU KO, authoritative) ===\n")
print(all_annotated)

wb <- createWorkbook()
addWorksheet(wb, "Gene_level_annotation")
writeData(wb, "Gene_level_annotation", all_annotated)
addWorksheet(wb, "Summary")
writeData(wb, "Summary", summary_df)
addWorksheet(wb, "Input_provenance")
writeData(wb, "Input_provenance", provenance_df)
out_path <- file.path(OUTPUT_DIR, "PCF_OE_KO_BIU_lifestage_annotation_v2.xlsx")
saveWorkbook(wb, out_path, overwrite = TRUE)
cat("\nWrote:", out_path, "\n")
