library(readxl)
library(openxlsx)
library(dplyr)
library(stringr)
library(readr)

# paths
pcf_main_file <- "path_to_WIS_all_mutants_side_by_side_with_proteome_ONE_SHEET.xlsx" #output by the script 06_proteome_comparison\Scripts\WIS_all_mutants_side_by_side_with_proteom_1sheet.R

ko_file <- file.path(repo_dir, "02_differential_expression", "PCF", "KO vs 2913Cas9", "BIU", "Oct2025_KO_vs_Mar25_2913Cas9-results-with-normalized.csv")

out_dir <- results_dir
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

out_file <- file.path(out_dir, "PCF_WIS_KO_OE_M15_M16_M17_WITH_PROTEOME.xlsx")

# helper: clean names
clean_names <- function(df) {
  names(df) <- names(df) %>%
    str_replace_all("\\s+", " ") %>%
    str_trim()
  df
}

# read files
pcf <- read_excel(pcf_main_file, sheet = 1)
pcf <- clean_names(pcf)

ko <- read_csv(ko_file, show_col_types = FALSE)
ko <- as.data.frame(ko, stringsAsFactors = FALSE)
ko <- clean_names(ko)

# keep KO columns
wanted_ko <- c("gene", "log2FoldChange", "FC", "FoldChange", "pvalue", "padj")

missing_ko <- setdiff(wanted_ko, names(ko))
if (length(missing_ko) > 0) {
  stop("Missing KO columns: ", paste(missing_ko, collapse = ", "))
}

ko_small <- ko %>%
  select(all_of(wanted_ko)) %>%
  distinct(gene, .keep_all = TRUE)

names(ko_small)[names(ko_small) == "log2FoldChange"] <- "KO_log2FoldChange"
names(ko_small)[names(ko_small) == "FC"] <- "KO_FC"
names(ko_small)[names(ko_small) == "FoldChange"] <- "KO_FoldChange"
names(ko_small)[names(ko_small) == "pvalue"] <- "KO_pvalue"
names(ko_small)[names(ko_small) == "padj"] <- "KO_padj"

# join KO to main PCF table
merged <- full_join(pcf, ko_small, by = "gene")

# move KO columns near front
front_cols <- c(
  "gene", "Annotation",
  "KO_log2FoldChange", "KO_FC", "KO_FoldChange", "KO_pvalue", "KO_padj"
)

existing_front <- front_cols[front_cols %in% names(merged)]
other_cols <- setdiff(names(merged), existing_front)

merged <- merged %>%
  select(all_of(existing_front), all_of(other_cols))

# Excel conditional formatting styles
style_green <- createStyle(bgFill = "#99FF99")
style_red   <- createStyle(bgFill = "#FF9999")
style_blue  <- createStyle(bgFill = "#BDD6EE")
style_pink  <- createStyle(bgFill = "#FFCCFF")

apply_quadrant_cf_pair <- function(wb, sheet, df, rna_idx, prot_idx) {
  n <- nrow(df)
  if (n < 1) return(invisible(NULL))
  
  rna_col_letter  <- openxlsx::int2col(rna_idx)
  prot_col_letter <- openxlsx::int2col(prot_idx)
  
  rows_to_format <- 2:(n + 1)
  
  rule_green <- paste0("AND(NOT(ISBLANK($", prot_col_letter, "2)),$", rna_col_letter, "2>=0,$", prot_col_letter, "2>=0)")
  rule_red   <- paste0("AND(NOT(ISBLANK($", prot_col_letter, "2)),$", rna_col_letter, "2<=0,$", prot_col_letter, "2<=0)")
  rule_pink  <- paste0("AND(NOT(ISBLANK($", prot_col_letter, "2)),$", rna_col_letter, "2>=0,$", prot_col_letter, "2<=0)")
  rule_blue  <- paste0("AND(NOT(ISBLANK($", prot_col_letter, "2)),$", rna_col_letter, "2<=0,$", prot_col_letter, "2>=0)")
  
  conditionalFormatting(wb, sheet, cols = prot_idx, rows = rows_to_format,
                        type = "expression", rule = rule_green, style = style_green)
  conditionalFormatting(wb, sheet, cols = prot_idx, rows = rows_to_format,
                        type = "expression", rule = rule_red, style = style_red)
  conditionalFormatting(wb, sheet, cols = prot_idx, rows = rows_to_format,
                        type = "expression", rule = rule_pink, style = style_pink)
  conditionalFormatting(wb, sheet, cols = prot_idx, rows = rows_to_format,
                        type = "expression", rule = rule_blue, style = style_blue)
  
  invisible(NULL)
}

apply_all_proteome_cf <- function(wb, sheet, df) {
  # pairs to color: RNA column vs MATCH column
  pairs <- list(
    c("OE_WIS log2FoldChange",  "OE_prot_log2fc_matched"),
    c("M15_WIS log2FoldChange", "M15_prot_log2fc_matched"),
    c("M16_WIS log2FoldChange", "M16_prot_log2fc_matched"),
    c("M17_WIS log2FoldChange", "M17_prot_log2fc_matched")
  )
  
  for (p in pairs) {
    rna_name <- p[1]
    prot_name <- p[2]
    
    if (!(rna_name %in% names(df)) || !(prot_name %in% names(df))) next
    
    rna_idx <- match(rna_name, names(df))
    prot_idx <- match(prot_name, names(df))
    
    if (is.na(rna_idx) || is.na(prot_idx)) next
    apply_quadrant_cf_pair(wb, sheet, df, rna_idx, prot_idx)
  }
  
  invisible(NULL)
}

# save with formatting
wb <- createWorkbook()
sheet_name <- "PCF_WIS_with_KO"

addWorksheet(wb, sheet_name)
writeData(wb, sheet_name, merged)
freezePane(wb, sheet_name, firstRow = TRUE)
setColWidths(wb, sheet_name, cols = 1:ncol(merged), widths = "auto")

apply_all_proteome_cf(wb, sheet_name, merged)

saveWorkbook(wb, out_file, overwrite = TRUE)

message("Saved: ", out_file)