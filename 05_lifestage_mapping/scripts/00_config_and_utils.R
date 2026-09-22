# Purpose: Shared configuration helper and gene-ID utility functions
#   used by scripts 01-06 of the life-stage marker and enrichment
#   analysis.
# Inputs: None directly. Reads path configuration from environment
#   variables at the point each downstream script requests them.
# Outputs: None (defines functions and default output directories only).
# Required packages: readxl, stringr
# Usage: source("00_config_and_utils.R") before running any other
#   script in this directory, or run the whole pipeline via
#   run_all_lifestage.R.
# Assumptions: DESeq2 UP/DOWN result files store gene IDs in a single
#   column named one of the values checked in detect_gene_id_col().

suppressPackageStartupMessages({
  library(readxl)
  library(stringr)
})

# Read a configuration value from an environment variable. Stops with a
# clear error if required and unset; otherwise returns default.
get_config <- function(env_name, default = NULL, required = FALSE) {
  val <- Sys.getenv(env_name, unset = NA)
  if (is.na(val) || !nzchar(val)) {
    if (required) {
      stop(sprintf(
        "Required configuration value '%s' is not set. Set it with Sys.setenv(%s = \"/path/to/value\") before sourcing this script, or export %s=... in the shell before running Rscript.",
        env_name, env_name, env_name
      ), call. = FALSE)
    }
    return(default)
  }
  val
}

# Repository layout: these scripts are run with the working directory set
# to <repo>/scripts (see each script's Usage line), so <repo> is one level
# up. Every path below defaults to this layout and can be overridden with
# an environment variable for use outside it.
REPO_ROOT <- normalizePath(file.path(getwd(), ".."))

# Excel workbook output directory (created if missing).
OUTPUT_DIR <- get_config("LIFESTAGE_OUTPUT_DIR", default = file.path(REPO_ROOT, "DB"))
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
if (file.access(OUTPUT_DIR, mode = 2) != 0) {
  stop("Output directory is not writable: ", OUTPUT_DIR, call. = FALSE)
}

# Figure output directory (created if missing).
FIGURE_DIR <- get_config("LIFESTAGE_FIGURE_DIR", default = file.path(REPO_ROOT, "figures"))
dir.create(FIGURE_DIR, showWarnings = FALSE, recursive = TRUE)
if (file.access(FIGURE_DIR, mode = 2) != 0) {
  stop("Figure directory is not writable: ", FIGURE_DIR, call. = FALSE)
}

# Upstream source workbook: the git/04_transcriptomic_overlap pipeline's
# own comparison-#1 output (sibling package under the same git/
# supplementary-code repo). 00_fetch_overlap_input.R copies this into
# input/ under its own unchanged filename, so the local copy's name always
# matches its upstream source and never needs a separate rename mapping.
OVERLAP_SOURCE_DEFAULT <- normalizePath(
  file.path(REPO_ROOT, "..", "04_transcriptomic_overlap", "comparisons", "PCF",
            "01_OE_vs_KO_BIU_validation", "OE_vs_WT_vs_KO_vs_Cas9_BIU_overlap.xlsx"),
  mustWork = FALSE
)

# Local, self-contained input copy of the validated PCF OE-vs-KO overlap
# workbook, fetched from OVERLAP_SOURCE_DEFAULT by 00_fetch_overlap_input.R
# and kept under that same upstream filename for traceability.
PCF_CANDIDATES_DEFAULT <- file.path(REPO_ROOT, "input", "OE_vs_WT_vs_KO_vs_Cas9_BIU_overlap.xlsx")

# Gene ID of the SnoGrumpy locus itself, excluded from every UP/DOWN
# gene set because its own differential expression reflects the genetic
# perturbation rather than a downstream transcriptional response.
SNOGRUMPY_ID <- "snoGrumpy"

# Remove a "prefix:" tag and a "|suffix" tag and surrounding whitespace
# from a gene ID; optionally strip a single trailing letter.
normalize_gene_id <- function(x, strip_trailing_letter = FALSE) {
  x <- as.character(x)
  x <- trimws(x)
  x <- sub("^[^:]*:", "", x)
  x <- sub("\\|.*$", "", x)
  x <- trimws(x)
  if (strip_trailing_letter) {
    x <- sub("([0-9])[a-zA-Z]$", "\\1", x)
  }
  x
}

# Identify the gene ID column in a data frame, tolerating the range of
# column names used across DESeq2 output files.
detect_gene_id_col <- function(df) {
  candidates <- c("gene", "Gene", "geneid", "Geneid", "GeneID", "gene_id",
                   "GeneId", "NearestGene", "Gene.ID", "ID", "Id")
  hit <- intersect(candidates, colnames(df))
  if (length(hit) == 0) {
    stop("No recognizable gene ID column found among: ",
         paste(colnames(df), collapse = ", "), call. = FALSE)
  }
  hit[1]
}

# Read a DESeq2 UP or DOWN Excel gene list and return a normalized,
# de-duplicated character vector of gene IDs, excluding SnoGrumpy itself.
read_gene_set <- function(path, exclude_snogrumpy = TRUE) {
  if (!file.exists(path)) stop("Gene set file not found: ", path, call. = FALSE)
  df <- suppressMessages(read_excel(path))
  id_col <- detect_gene_id_col(df)
  ids <- normalize_gene_id(df[[id_col]])
  ids <- ids[!is.na(ids) & nchar(ids) > 0]
  if (exclude_snogrumpy) {
    ids <- ids[!str_to_lower(ids) == str_to_lower(SNOGRUMPY_ID)]
  }
  unique(ids)
}

# Stop with a clear error if a workbook or a required sheet within it
# does not exist.
require_sheet <- function(path, sheet) {
  if (!file.exists(path)) stop("Workbook not found: ", path, call. = FALSE)
  sheets <- readxl::excel_sheets(path)
  if (!(sheet %in% sheets)) {
    stop(sprintf("Required sheet '%s' not found in %s. Sheets present: %s",
                  sheet, path, paste(sheets, collapse = ", ")), call. = FALSE)
  }
}

# Stop with a clear error if a data frame is missing required columns.
require_columns <- function(df, cols, label = "data frame") {
  missing <- setdiff(cols, colnames(df))
  if (length(missing) > 0) {
    stop(sprintf("%s is missing required column(s): %s",
                  label, paste(missing, collapse = ", ")), call. = FALSE)
  }
}

# Stop with a clear error if a vector of gene IDs is empty.
require_nonempty <- function(x, label) {
  if (length(x) == 0) stop(label, " is empty.", call. = FALSE)
}
