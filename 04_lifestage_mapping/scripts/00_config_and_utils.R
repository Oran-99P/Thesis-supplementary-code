# Purpose: Shared paths and gene-ID utilities for the Briggs et al. (2021)
#   single-cell life-stage marker database and its BSF enrichment analysis.
# Inputs: None directly. Paths can be overridden with environment variables.
# Outputs: None (defines paths and helper functions only).
# Required packages: readxl, stringr
# Usage: source("00_config_and_utils.R") from within scripts/, or run
#   run_all.R.

suppressPackageStartupMessages({
  library(readxl)
  library(stringr)
})

get_config <- function(env_name, default = NULL) {
  val <- Sys.getenv(env_name, unset = NA)
  if (is.na(val) || !nzchar(val)) return(default)
  val
}

# Scripts are run with the working directory set to <project>/scripts.
PROJECT_ROOT <- normalizePath(file.path(getwd(), ".."))
INPUT_DIR  <- file.path(PROJECT_ROOT, "input")
OUTPUT_DIR <- get_config("BRIGGS_OUTPUT_DIR", file.path(PROJECT_ROOT, "DB"))
FIGURE_DIR <- get_config("BRIGGS_FIGURE_DIR", file.path(PROJECT_ROOT, "figures"))
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGURE_DIR, showWarnings = FALSE, recursive = TRUE)

# Briggs et al. (2021) Nat Commun 12:5268, Supplementary Data 2, downloaded
# unchanged from the publisher.
BRIGGS_XLSX  <- file.path(INPUT_DIR, "Briggs2021_NatCommun_SupplementaryData2_scRNAseq_markers.xlsx")
BRIGGS_SHEET <- "WT cluster marker genes"

# DESeq2 results (git-authoritative copy, incl. the corrected M17-vs-OE set).
DEG_ROOT <- get_config("BRIGGS_DEG_ROOT",
                       normalizePath(file.path(PROJECT_ROOT, "..", "git", "02_differential_expression"),
                                     mustWork = FALSE))

DB_FILE         <- file.path(OUTPUT_DIR, "Briggs2021_lifestage_marker_DB.xlsx")
ENRICHMENT_FILE <- file.path(OUTPUT_DIR, "Briggs2021_hypergeometric_enrichment_BSF.xlsx")

SNOGRUMPY_ID <- "snoGrumpy"

normalize_gene_id <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("^[^:]*:", "", x)
  x <- sub("\\|.*$", "", x)
  trimws(x)
}

detect_gene_id_col <- function(df) {
  candidates <- c("gene", "Gene", "geneid", "Geneid", "GeneID", "gene_id", "Gene.ID", "ID")
  hit <- intersect(candidates, colnames(df))
  if (length(hit) == 0) {
    stop("No recognizable gene ID column among: ", paste(colnames(df), collapse = ", "), call. = FALSE)
  }
  hit[1]
}

# Read a DESeq2 UP or DOWN gene list; normalized, unique IDs, SnoGrumpy excluded.
read_gene_set <- function(path) {
  if (!file.exists(path)) stop("Gene set file not found: ", path, call. = FALSE)
  df <- suppressMessages(read_excel(path))
  ids <- normalize_gene_id(df[[detect_gene_id_col(df)]])
  ids <- ids[!is.na(ids) & nchar(ids) > 0]
  ids <- ids[str_to_lower(ids) != str_to_lower(SNOGRUMPY_ID)]
  unique(ids)
}

# Seven BSF comparisons: UP/DOWN lists and the full DESeq2 table whose gene
# column defines the tested-gene universe for that comparison.
BSF_REGISTRY <- data.frame(
  Comparison = c("OE vs WT", "M15 vs WT", "M16 vs WT", "M17 vs WT",
                 "M15 vs OE", "M16 vs OE", "M17 vs OE"),
  up_file = c("BSF/OE vs WT/Feb26_OE_vs_WT-results_UP.xlsx",
              "BSF/M15 vs WT/OE_mut15_vs_WT_UP.xlsx",
              "BSF/M16 vs WT/OE_mut16_vs_WT_UP.xlsx",
              "BSF/M17 vs WT/OE_mut17_vs_WT_UP.xlsx",
              "BSF/M15 vs OE/OE_mut15_vs_OE_results_UP.xlsx",
              "BSF/M16 vs OE/OE_mut16_vs_OE_UP.xlsx",
              "BSF/M17 vs OE/OE_mut17_vs_OE_UP.xlsx"),
  down_file = c("BSF/OE vs WT/Feb26_OE_vs_WT-results_DOWN.xlsx",
                "BSF/M15 vs WT/OE_mut15_vs_WT_DOWN.xlsx",
                "BSF/M16 vs WT/OE_mut16_vs_WT_DOWN.xlsx",
                "BSF/M17 vs WT/OE_mut17_vs_WT_DOWN.xlsx",
                "BSF/M15 vs OE/OE_mut15_vs_OE_results_DOWN.xlsx",
                "BSF/M16 vs OE/OE_mut16_vs_OE_DOWN.xlsx",
                "BSF/M17 vs OE/OE_mut17_vs_OE_DOWN.xlsx"),
  universe_file = c("BSF/OE vs WT/BSF_WIS_Feb26_OE_vs_WT_Deseq2_results.csv",
                    "BSF/M15 vs WT/BSF_WIS_Feb26_OEmut15_vs_WT_Deseq2_results.csv",
                    "BSF/M16 vs WT/BSF_WIS_Feb26_OEmut16_vs_WT_Deseq2_results.csv",
                    "BSF/M17 vs WT/BSF_WIS_Feb26_OEmut17_vs_WT_Deseq2_results.csv",
                    "BSF/M15 vs OE/OE_mut15_vs_OE_results-with-normalized.csv",
                    "BSF/M16 vs OE/OE_mut16_vs_OE_results-with-normalized.csv",
                    "BSF/M17 vs OE/OE_mut17_vs_OE_results-with-normalized.csv"),
  stringsAsFactors = FALSE
)

write_sheets <- function(sheets, path) {
  wb <- openxlsx::createWorkbook()
  hstyle <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#D9D9D9", border = "Bottom")
  for (nm in names(sheets)) {
    openxlsx::addWorksheet(wb, nm)
    openxlsx::writeData(wb, nm, sheets[[nm]], headerStyle = hstyle)
    openxlsx::setColWidths(wb, nm, cols = seq_len(ncol(sheets[[nm]])), widths = "auto")
    openxlsx::freezePane(wb, nm, firstRow = TRUE)
  }
  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
}
