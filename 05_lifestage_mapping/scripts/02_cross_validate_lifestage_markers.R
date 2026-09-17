# Purpose: Cross-validate the curated marker set (script 01) against the
#   pre-existing life-stage mapping database, and drop non-Core markers
#   whose direction conflicts with that database.
# Inputs:
#   $LIFESTAGE_OLD_DB_PATH - the original life-stage mapping database
#     (all_stages_direction.txt). This file's source and current
#     location are unresolved (see project documentation); this script
#     requires it explicitly and does not fabricate a substitute.
#   $LIFESTAGE_OUTPUT_DIR/curated_lifestage_markers_v1.xlsx (script 01
#     output; override with $LIFESTAGE_MARKERS_INPUT)
# Outputs: $LIFESTAGE_OUTPUT_DIR/marker_crossvalidation_vs_old_DB_v1.xlsx
#   Sheets: Crossvalidation_all, Discordant_genes, Final_markers_v2
# Required packages: openxlsx, readxl
# Usage: run from within this directory: Rscript 02_cross_validate_lifestage_markers.R
#   Requires LIFESTAGE_OLD_DB_PATH to be set. If the original database
#   is unavailable, this script cannot be rerun from scratch; use the
#   existing Final_markers_v2 sheet from a prior run instead (see
#   run_all_lifestage.R for a continuation mode that supports this).
# Assumptions: the old database is a tab/whitespace-delimited text file
#   with one line per named gene set (set name followed by member gene
#   IDs). "BSF" and "PC" in that database refer to bulk bloodstream and
#   procyclic samples respectively, not a pure slender population.

suppressPackageStartupMessages({
  library(openxlsx)
  library(readxl)
})

if (!exists("read_gene_set")) source("00_config_and_utils.R")

OLD_DB_PATH <- get_config("LIFESTAGE_OLD_DB_PATH", required = TRUE)
if (!file.exists(OLD_DB_PATH)) {
  stop(
    "Old life-stage mapping database not found at: ", OLD_DB_PATH, "\n",
    "This file's original source and location are unresolved (see project ",
    "documentation) and cannot be fabricated or reconstructed here. ",
    "Supply the original all_stages_direction.txt file via LIFESTAGE_OLD_DB_PATH, ",
    "or continue the pipeline from an existing cross-validated marker workbook ",
    "instead of rerunning this step (see run_all_lifestage.R).",
    call. = FALSE
  )
}

MARKERS_INPUT <- get_config("LIFESTAGE_MARKERS_INPUT",
                             default = file.path(OUTPUT_DIR, "curated_lifestage_markers_v1.xlsx"))
require_sheet(MARKERS_INPUT, "Markers")
markers <- read_excel(MARKERS_INPUT, sheet = "Markers")
require_columns(markers, c("Gene_ID", "Stage_Association", "Confidence_Tier"), "Markers sheet")

split_line <- function(s) strsplit(s, "\t+|\\s{2,}", perl = TRUE)[[1]]

lines <- readLines(OLD_DB_PATH, warn = FALSE)
lines <- lines[nzchar(trimws(lines))]
require_nonempty(lines, "Old life-stage mapping database")
db_sets <- list()
for (ln in lines) {
  parts <- split_line(ln); parts <- parts[nzchar(parts)]
  db_sets[[parts[1]]] <- parts[-1]
}

# For each marker, check membership in the two old-DB categories most
# relevant to a slender/stumpy question: Stumpy_vs_BSF and Stumpy_vs_PC
# (both directions). A gene appearing as Stumpy_vs_BSF_UP/Stumpy_vs_PC_UP
# is read as "higher in stumpy than in bulk (predominantly
# slender-dominated) bloodstream/procyclic samples" -- consistent with,
# but not identical to, a direct slender-vs-stumpy comparison.
old_db_call <- function(gene_id) {
  in_stumpy_up   <- gene_id %in% db_sets[["Stumpy_vs_BSF_UP"]]   | gene_id %in% db_sets[["Stumpy_vs_PC_UP"]]
  in_stumpy_down <- gene_id %in% db_sets[["Stumpy_vs_BSF_DOWN"]] | gene_id %in% db_sets[["Stumpy_vs_PC_DOWN"]]
  if (in_stumpy_up && !in_stumpy_down) return("Higher in stumpy (old DB)")
  if (in_stumpy_down && !in_stumpy_up) return("Lower in stumpy (old DB)")
  if (in_stumpy_up && in_stumpy_down) return("Conflicting direction across old-DB comparisons")
  return("Not found in old DB stumpy comparisons")
}

markers$Old_DB_call <- vapply(markers$Gene_ID, old_db_call, character(1))

markers$Concordant <- with(markers, ifelse(
  Stage_Association == "Stumpy" & Old_DB_call == "Higher in stumpy (old DB)", "Concordant",
  ifelse(Stage_Association == "Slender" & Old_DB_call == "Lower in stumpy (old DB)", "Concordant",
  ifelse(Old_DB_call == "Not found in old DB stumpy comparisons", "Not testable (absent from old DB)",
  "DISCORDANT - review"))))

cat("Concordance summary:\n")
print(table(markers$Stage_Association, markers$Concordant))

discordant <- markers[markers$Concordant == "DISCORDANT - review",
                       c("Gene_ID","Gene_Symbol","Stage_Association","Old_DB_call","Confidence_Tier")]
cat("\nDiscordant genes (flagged, not automatically removed - reviewed below):\n")
print(discordant)

# Non-Core discordant genes are dropped from the final marker set, per
# the conservative rule that a life stage is only assigned when the
# evidence is unambiguous. Core-tier genes are kept with the discordance
# noted, because the discordance reflects a known difference between
# "isolated stumpy vs bulk BSF/PC" (old DB) and "individually
# characterized in a dedicated stumpy paper" (curated resource), not
# necessarily an error.
final_markers <- markers
if (nrow(discordant) > 0) {
  drop_ids <- discordant$Gene_ID[markers$Confidence_Tier[match(discordant$Gene_ID, markers$Gene_ID)] != "Core (named, individually validated)"]
  final_markers <- final_markers[!(final_markers$Gene_ID %in% drop_ids), ]
  cat("\nDropped", length(drop_ids), "non-Core discordant genes from the final marker set:\n")
  print(drop_ids)
}

sheets <- list(
  Crossvalidation_all = as.data.frame(markers),
  Discordant_genes = as.data.frame(discordant),
  Final_markers_v2 = as.data.frame(final_markers)
)

wb <- createWorkbook()
hstyle <- createStyle(textDecoration = "bold", fgFill = "#D9D9D9", border = "Bottom")
for (nm in names(sheets)) {
  addWorksheet(wb, nm)
  writeData(wb, nm, sheets[[nm]], headerStyle = hstyle)
  if (ncol(sheets[[nm]]) > 0) setColWidths(wb, nm, cols = seq_len(ncol(sheets[[nm]])), widths = "auto")
  freezePane(wb, nm, firstRow = TRUE)
}
out_path <- file.path(OUTPUT_DIR, "marker_crossvalidation_vs_old_DB_v1.xlsx")
saveWorkbook(wb, out_path, overwrite = TRUE)
cat("\nWrote:", out_path, "\n")
cat("Final cross-validated marker count:", nrow(final_markers), "\n")
