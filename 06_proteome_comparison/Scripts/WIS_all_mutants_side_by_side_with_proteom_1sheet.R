#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readxl)
  library(openxlsx)
  library(dplyr)
  library(stringr)
  library(purrr)
})

# Input / Output
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) == 1) dirname(normalizePath(sub("^--file=", "", file_arg))) else getwd()
repo_dir <- normalizePath(file.path(script_dir, "..", ".."), mustWork = FALSE)
results_dir <- file.path(repo_dir, "06_proteome_comparison", "Results")

# Private source workbook (not committed): it contains the OE, M15, M16, and M17 results on separate sheets.
wis_file <- "path_to_all_mutants_with_proteome_4sheets.xlsx"
# Generated intermediate workbook; intentionally not included in the repository.
out_file <- file.path(results_dir, "WIS_all_mutants_side_by_side_with_proteome_ONE_SHEET.xlsx")
# Create the Results directory if it does not already exist.
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

sheets_to_merge <- c("OE", "M15", "M16", "M17")

# Helpers
clean_gene_col <- function(df) {
  # make sure gene exists and is character
  if (!"gene" %in% names(df)) stop("No 'gene' column found")
  df$gene <- as.character(df$gene) |> str_trim()
  df
}

# keep a single 'Annotation' later (if multiple exist)
# we will coalesce them after merging
apply_quadrant_colors <- function(wb, sheet, n_rows, rna_col_idx, prot_col_idx) {
  if (n_rows < 1) return(invisible(NULL))
  if (is.na(rna_col_idx) || is.na(prot_col_idx)) return(invisible(NULL))
  
  style_green <- createStyle(bgFill = "#99FF99")  # RNA up, Protein up
  style_red   <- createStyle(bgFill = "#FF9999")  # RNA down, Protein down
  style_blue  <- createStyle(bgFill = "#BDD6EE")  # RNA down, Protein up
  style_pink  <- createStyle(bgFill = "#FFCCFF")  # RNA up, Protein down
  
  rna_col_letter  <- openxlsx::int2col(rna_col_idx)
  prot_col_letter <- openxlsx::int2col(prot_col_idx)
  rows_to_format  <- 2:(n_rows + 1)
  
  rule_green <- paste0("AND(NOT(ISBLANK($", prot_col_letter, "2)),$", rna_col_letter, "2>=0,$", prot_col_letter, "2>=0)")
  rule_red   <- paste0("AND(NOT(ISBLANK($", prot_col_letter, "2)),$", rna_col_letter, "2<=0,$", prot_col_letter, "2<=0)")
  rule_pink  <- paste0("AND(NOT(ISBLANK($", prot_col_letter, "2)),$", rna_col_letter, "2>=0,$", prot_col_letter, "2<=0)")
  rule_blue  <- paste0("AND(NOT(ISBLANK($", prot_col_letter, "2)),$", rna_col_letter, "2<=0,$", prot_col_letter, "2>=0)")
  
  conditionalFormatting(wb, sheet, cols = prot_col_idx, rows = rows_to_format,
                        type = "expression", rule = rule_green, style = style_green)
  conditionalFormatting(wb, sheet, cols = prot_col_idx, rows = rows_to_format,
                        type = "expression", rule = rule_red, style = style_red)
  conditionalFormatting(wb, sheet, cols = prot_col_idx, rows = rows_to_format,
                        type = "expression", rule = rule_pink, style = style_pink)
  conditionalFormatting(wb, sheet, cols = prot_col_idx, rows = rows_to_format,
                        type = "expression", rule = rule_blue, style = style_blue)
}

read_sheet_safe <- function(path, sh) {
  df <- readxl::read_xlsx(path, sheet = sh, .name_repair = "unique")
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  df
}

# prefix all columns except gene, but keep Annotation prefixed too
prefix_except_gene <- function(df, prefix) {
  nm <- names(df)
  nm2 <- ifelse(nm == "gene", "gene", paste0(prefix, "_", nm))
  names(df) <- nm2
  df
}

# 1) Read each sheet and prefix columns by condition
dfs <- lapply(sheets_to_merge, function(sh) {
  df <- read_sheet_safe(wis_file, sh) |>
    clean_gene_col()
  
  # Convert likely numeric columns to numeric (helps Excel + rules)
  # (won't crash if columns missing)
  numeric_cols_candidates <- c(
    "WIS log2FoldChange", "WIS FC", "WIS FoldChange", "WIS pvalue", "WIS padj",
    "Student's T-test p-value Control_M17", "Student's T-test Difference log2FC (Control_M17)",
    "prot_log2fc_matched"
  )
  for (cc in numeric_cols_candidates) {
    if (cc %in% names(df)) df[[cc]] <- suppressWarnings(as.numeric(df[[cc]]))
  }
  
  prefix_except_gene(df, sh)
})
names(dfs) <- sheets_to_merge

# 2) FULL JOIN all 4 conditions by gene
merged <- Reduce(function(x, y) full_join(x, y, by = "gene"), dfs) |>
  arrange(gene)

# 3) Create ONE unified Annotation column
#    (take first non-NA across conditions)
anno_cols <- grep("_(Annotation)$", names(merged), value = TRUE)
if (length(anno_cols) > 0) {
  merged$Annotation <- NA_character_
  for (ac in anno_cols) {
    merged$Annotation <- dplyr::coalesce(merged$Annotation, as.character(merged[[ac]]))
  }
  # drop the per-condition annotation columns
  merged <- merged |> select(-all_of(anno_cols))
}

# Put Annotation next to gene
if ("Annotation" %in% names(merged)) {
  merged <- merged |> select(gene, Annotation, everything())
}

# 4) Write ONE sheet + apply quadrant colors per condition
wb <- createWorkbook()
sheet_out <- "WIS_OE_M15_M16_M17_side_by_side"
addWorksheet(wb, sheet_out)

writeData(wb, sheet_out, merged)
freezePane(wb, sheet_out, firstRow = TRUE)
addFilter(wb, sheet_out, row = 1, cols = 1:ncol(merged))

n <- nrow(merged)
if (n > 0) {
  # Apply conditional formatting for each condition:
  # color the proteome column (prot_log2fc_matched) based on RNA log2FC, only if proteome not blank
  for (cond in sheets_to_merge) {
    rna_name  <- paste0(cond, "_WIS log2FoldChange")
    prot_name <- paste0(cond, "_prot_log2fc_matched")
    
    rna_idx  <- match(rna_name, names(merged))
    prot_idx <- match(prot_name, names(merged))
    
    # only apply if both columns exist
    if (!is.na(rna_idx) && !is.na(prot_idx)) {
      apply_quadrant_colors(wb, sheet_out, n, rna_idx, prot_idx)
    }
  }
}

# Optional: set reasonable column widths
setColWidths(wb, sheet_out, cols = 1:ncol(merged), widths = "auto")

saveWorkbook(wb, out_file, overwrite = TRUE)
message("Done. Wrote: ", out_file)
