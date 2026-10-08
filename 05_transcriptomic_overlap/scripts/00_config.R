# Purpose: shared paths, gene-ID normalization, and I/O helpers for the
#   Section 4.4 transcriptomic-overlap pipeline. Sourced by every other
#   numbered script; not run standalone.
# Inputs: none directly. Defines DEG_ROOT (the location of
#   02_differential_expression) and OUT_ROOT (this repo's own root).
# Outputs: none (defines functions/constants only).
# Required packages: readxl, openxlsx, eulerr, grid.
# Usage: source("00_config.R") after SCRIPTS_DIR is set (run_all.R and every
#   numbered script set SCRIPTS_DIR from their own file location if not
#   already set).

suppressPackageStartupMessages({
  library(readxl)
  library(openxlsx)
  library(eulerr)
  library(grid)
})

# Repository layout: this script lives at <repo>/scripts/00_config.R, where
# <repo> is 04_transcriptomic_overlap. 02_differential_expression is
# expected to be a sibling of <repo> (i.e. <repo>/../02_differential_expression),
# matching how the supplementary-code repository is organized. Both roots
# can be overridden with environment variables for use outside that layout.
REPO_ROOT <- normalizePath(file.path(SCRIPTS_DIR, ".."))
DEG_ROOT  <- Sys.getenv("TRANSCRIPTOMIC_OVERLAP_DEG_ROOT",
                         unset = file.path(dirname(REPO_ROOT), "02_differential_expression"))
OUT_ROOT  <- Sys.getenv("TRANSCRIPTOMIC_OVERLAP_OUT_ROOT", unset = REPO_ROOT)

if (!dir.exists(DEG_ROOT)) {
  stop("DEG_ROOT does not exist: ", DEG_ROOT,
       "\nSet TRANSCRIPTOMIC_OVERLAP_DEG_ROOT to the path of 02_differential_expression.")
}

COMPARISONS_DIR <- file.path(OUT_ROOT, "comparisons")
FIG_DIR         <- file.path(OUT_ROOT, "figures")
dir.create(file.path(COMPARISONS_DIR, "BSF"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(COMPARISONS_DIR, "PCF"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(FIG_DIR, "BSF"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(FIG_DIR, "PCF"), showWarnings = FALSE, recursive = TRUE)

# Colour-blind-friendly palette (Okabe-Ito), matching the original Section
# 4.4 pipeline for visual continuity.
COL_UP   <- "#009E73"
COL_DOWN <- "#D55E00"
COL_SET  <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00")

# DE significance threshold already applied when the UP/DOWN input files
# were produced (padj < 0.05, |log2FoldChange| >= log2(1.5)); recorded here
# for the documentation/master-summary sheets, not re-applied by this
# pipeline.
DE_THRESHOLD_NOTE <- "padj < 0.05 and |log2FoldChange| >= log2(1.5) (approx. 0.585); already applied in the source UP/DOWN files, not re-filtered here."

REQUIRED_COLS <- c("gene", "Annotation", "log2FoldChange", "padj")

# The annotation column is spelled inconsistently across the source
# DESeq2 workbooks ("Annotation", "Annotations", "annotation",
# "Annnotation" -- confirmed by inspecting every UP/DOWN file in
# DEG_ROOT). These are the only variants found; anything else is treated
# as a missing column rather than guessed.
ANNOTATION_COL_VARIANTS <- c("annotation", "annotations", "annnotation", "annnotations")

# The SnoGrumpy locus itself is excluded from every overlap: its own
# differential expression only confirms a perturbation altered SnoGrumpy
# abundance as designed, not a downstream transcriptional response, and
# would trivially appear "reciprocal" or "shared" in any OE/KO comparison.
SNOGRUMPY_ID <- "snoGrumpy"

# Trim whitespace and strip "prefix:"/"|suffix" decorations seen in some
# annotation pipelines. Trailing single-letter suffixes (e.g. "Tb927.5.285b")
# are kept: in TriTrypDB nomenclature they denote a distinct annotated gene
# copy, not a formatting artifact.
normalize_gene_id <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("^[^:]*:", "", x)
  x <- sub("\\|.*$", "", x)
  trimws(x)
}

detect_gene_id_col <- function(df, path) {
  candidates <- c("gene", "Gene", "geneid", "Geneid", "GeneID", "gene_id",
                   "GeneId", "Gene.ID", "ID", "Id")
  hit <- intersect(candidates, colnames(df))
  if (length(hit) == 0) {
    stop("No recognizable gene ID column in '", path, "'. Columns present: ",
         paste(colnames(df), collapse = ", "))
  }
  hit[1]
}

# Read one UP or DOWN DESeq2 result file, validate it, and return a data
# frame with a normalized ".norm_gene" key column. Stops with a specific
# error on a missing file, missing worksheet data, a missing required
# column, or a duplicated gene ID after normalization -- never guesses.
read_deg_table <- function(path) {
  if (!file.exists(path)) {
    stop("Required input file not found: ", path)
  }
  df <- tryCatch(
    suppressMessages(as.data.frame(read_excel(path))),
    error = function(e) stop("Failed to read '", path, "': ", conditionMessage(e))
  )
  if (nrow(df) == 0) {
    stop("Input file has no data rows: ", path)
  }
  ann_hit <- which(tolower(colnames(df)) %in% ANNOTATION_COL_VARIANTS)
  if (length(ann_hit) == 1) {
    colnames(df)[ann_hit] <- "Annotation"
  } else if (length(ann_hit) > 1) {
    stop("File '", path, "' has more than one annotation-like column: ",
         paste(colnames(df)[ann_hit], collapse = ", "))
  }
  missing_cols <- setdiff(REQUIRED_COLS, colnames(df))
  if (length(missing_cols) > 0) {
    stop("File '", path, "' is missing required column(s): ",
         paste(missing_cols, collapse = ", "),
         ". Columns present: ", paste(colnames(df), collapse = ", "))
  }
  id_col <- detect_gene_id_col(df, path)
  df$.norm_gene <- normalize_gene_id(df[[id_col]])
  df <- df[!is.na(df$.norm_gene) & nchar(df$.norm_gene) > 0, , drop = FALSE]
  df <- df[tolower(df$.norm_gene) != tolower(SNOGRUMPY_ID), , drop = FALSE]
  dup <- df$.norm_gene[duplicated(df$.norm_gene)]
  if (length(dup) > 0) {
    stop("File '", path, "' has duplicated normalized gene ID(s) after normalization: ",
         paste(unique(dup), collapse = ", "))
  }
  df
}

# Load a matched UP/DOWN pair into one comparison object, and confirm the
# same gene never appears as both UP and DOWN in the same comparison.
load_comparison <- function(key, up_path, down_path) {
  up   <- read_deg_table(up_path)
  down <- read_deg_table(down_path)
  both <- intersect(up$.norm_gene, down$.norm_gene)
  if (length(both) > 0) {
    stop("Comparison '", key, "': gene(s) listed as both UP and DOWN: ",
         paste(both, collapse = ", "))
  }
  list(key = key, UP = up, DOWN = down, up_path = up_path, down_path = down_path)
}

# Write a named list of data frames to one .xlsx file, one sheet per
# element. Empty data frames get a single-row placeholder so no sheet is
# left blank.
write_excel_workbook <- function(sheet_list, path) {
  wb <- createWorkbook()
  header_style <- createStyle(textDecoration = "bold", fgFill = "#D9D9D9", border = "Bottom")
  for (nm in names(sheet_list)) {
    df <- sheet_list[[nm]]
    safe_name <- substr(gsub("[^A-Za-z0-9_ ]", "_", nm), 1, 31)
    addWorksheet(wb, safe_name)
    if (is.data.frame(df) && nrow(df) == 0) {
      df <- data.frame(Note = "No genes in this category")
    }
    writeData(wb, safe_name, df, headerStyle = header_style)
    setColWidths(wb, safe_name, cols = seq_len(max(1, ncol(df))), widths = "auto")
    freezePane(wb, safe_name, firstRow = TRUE)
  }
  saveWorkbook(wb, path, overwrite = TRUE)
  invisible(path)
}

# Wrap a title string onto multiple lines (joined with "\n") so it fits
# within a figure's width instead of overflowing past the image edge.
wrap_title <- function(text, width_chars = 55) {
  paste(strwrap(text, width = width_chars), collapse = "\n")
}

# Save a plot object (ggplot, or a grid grob as produced by eulerr) as
# PDF, PNG and SVG using base graphics devices.
save_plot_triplet <- function(plot_obj, path_no_ext, width = 7, height = 5, dpi = 300, is_grid = FALSE) {
  render <- function() {
    if (is_grid) { grid.newpage(); grid.draw(plot_obj) } else { print(plot_obj) }
  }
  pdf(paste0(path_no_ext, ".pdf"), width = width, height = height); render(); dev.off()
  png(paste0(path_no_ext, ".png"), width = width, height = height, units = "in", res = dpi); render(); dev.off()
  svg(paste0(path_no_ext, ".svg"), width = width, height = height); render(); dev.off()
  invisible(paste0(path_no_ext, c(".pdf", ".png", ".svg")))
}

cat("00_config.R loaded. DEG_ROOT=", DEG_ROOT, " OUT_ROOT=", OUT_ROOT, "\n", sep = "")
