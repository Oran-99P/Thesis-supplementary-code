library(readxl)
library(readr)
library(openxlsx)
library(dplyr)
library(stringr)
library(tidyr)


# PATHS
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) == 1) dirname(normalizePath(sub("^--file=", "", file_arg))) else getwd()
repo_dir <- normalizePath(file.path(script_dir, "..", ".."), mustWork = FALSE)
results_dir <- file.path(repo_dir, "06_proteome_comparison", "Results")

oe_file <- file.path(repo_dir, "02_differential_expression", "BSF", "OE vs WT", "BSF_WIS_Feb26_OE_vs_WT_Deseq2_results.csv")
m15_file <- file.path(repo_dir, "02_differential_expression", "BSF", "M15 vs WT", "BSF_WIS_Feb26_OEmut15_vs_WT_Deseq2_results.csv")
m16_file <- file.path(repo_dir, "02_differential_expression", "BSF", "M16 vs WT", "BSF_WIS_Feb26_OEmut16_vs_WT_Deseq2_results.csv")
m17_file <- file.path(repo_dir, "02_differential_expression", "BSF", "M17 vs WT", "BSF_WIS_Feb26_OEmut17_vs_WT_Deseq2_results.csv")

proteome_file <- file.path(repo_dir, "06_proteome_comparison", "Proteome_data", "KSR_94629-44_95762-5-report.pg_matrix-Perseus_new.xlsx")

out_dir <- results_dir
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

out_file <- file.path(out_dir, "BSF_WIS_OE_M15_M16_M17_WITH_PROTEOME.xlsx")

# HELPERS
clean_names <- function(df) {
  names(df) <- names(df) %>%
    str_replace_all("\\s+", " ") %>%
    str_trim()
  df
}

clean_tb_gene <- function(x) {
  x <- as.character(x)
  x <- str_trim(x)
  x <- str_replace(x, ":.*$", "")
  x <- str_replace(x, "-p\\d+$", "")
  
  dot_count <- str_count(x, "\\.")
  has_iso <- !is.na(dot_count) & dot_count >= 3
  x[has_iso] <- sub("\\.[0-9]+$", "", x[has_iso])
  
  x
}

read_deseq_file <- function(path) {
  df <- read_csv(path, show_col_types = FALSE)
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  clean_names(df)
}

extract_condition <- function(df, cond, annotation_df = NULL) {
  wanted <- c("gene", "log2FoldChange", "FC", "padj")
  missing_cols <- setdiff(wanted, names(df))
  if (length(missing_cols) > 0) {
    stop("Missing columns in ", cond, ": ", paste(missing_cols, collapse = ", "))
  }
  
  out <- df %>%
    select(all_of(wanted)) %>%
    distinct(gene, .keep_all = TRUE)
  
  if (!is.null(annotation_df)) {
    out <- out %>% left_join(annotation_df, by = "gene")
  }
  
  # move Annotation after gene if exists
  if ("Annotation" %in% names(out)) {
    out <- out %>% select(gene, Annotation, everything())
  }
  
  names(out)[names(out) == "log2FoldChange"] <- paste0(cond, "_log2FoldChange")
  names(out)[names(out) == "FC"] <- paste0(cond, "_FC")
  names(out)[names(out) == "padj"] <- paste0(cond, "_padj")
  
  out
}


# READ RNA TABLES
oe_df  <- read_deseq_file(oe_file)
m15_df <- read_deseq_file(m15_file)
m16_df <- read_deseq_file(m16_file)
m17_df <- read_deseq_file(m17_file)

# annotation source: use OE if exists, else first available table with Annotation
annotation_df <- NULL
if ("Annotation" %in% names(oe_df)) {
  annotation_df <- oe_df %>% select(gene, Annotation) %>% distinct(gene, .keep_all = TRUE)
} else if ("Annotation" %in% names(m15_df)) {
  annotation_df <- m15_df %>% select(gene, Annotation) %>% distinct(gene, .keep_all = TRUE)
} else if ("Annotation" %in% names(m16_df)) {
  annotation_df <- m16_df %>% select(gene, Annotation) %>% distinct(gene, .keep_all = TRUE)
} else if ("Annotation" %in% names(m17_df)) {
  annotation_df <- m17_df %>% select(gene, Annotation) %>% distinct(gene, .keep_all = TRUE)
}

oe_small  <- extract_condition(oe_df,  "OE",  annotation_df)
m15_small <- extract_condition(m15_df, "M15", annotation_df)
m16_small <- extract_condition(m16_df, "M16", annotation_df)
m17_small <- extract_condition(m17_df, "M17", annotation_df)

# full join RNA
merged <- oe_small %>%
  full_join(m15_small, by = "gene") %>%
  full_join(m16_small, by = "gene") %>%
  full_join(m17_small, by = "gene")

# coalesce Annotation columns if multiple were created
annot_cols <- names(merged)[grepl("^Annotation", names(merged))]
if (length(annot_cols) > 0) {
  merged$Annotation <- NA_character_
  for (ac in annot_cols) {
    merged$Annotation <- dplyr::coalesce(merged$Annotation, as.character(merged[[ac]]))
  }
  merged <- merged %>% select(-all_of(setdiff(annot_cols, "Annotation")))
  merged <- merged %>% select(gene, Annotation, everything())
}


# READ PROTEOME TABLE
prot_raw <- read_xlsx(
  proteome_file,
  sheet = 1,
  skip = 0,
  .name_repair = "unique"
)

prot_raw <- as.data.frame(prot_raw, stringsAsFactors = FALSE)
names(prot_raw) <- names(prot_raw) %>%
  str_replace_all("\\s+", " ") %>%
  str_trim()

prot_long <- prot_raw %>%
  mutate(Protein.Group = as.character(Protein.Group)) %>%
  separate_rows(Protein.Group, sep = ";") %>%
  rename(pg_part = Protein.Group) %>%
  mutate(pg_part = str_trim(pg_part)) %>%
  filter(str_detect(pg_part, "^Tb")) %>%
  mutate(gene = clean_tb_gene(pg_part))

prot_map <- prot_long %>%
  group_by(gene) %>%
  summarise(
    `OE_Student's T-test p-value Control_OE` = first(`Student's T-test p-value Control_OE`),
    `OE_Student's T-test Difference log2FC (Control_OE)` = first(`Student's T-test Difference log2FC (Control_OE)`),
    OE_prot_log2fc_matched = -first(`Student's T-test Difference log2FC (Control_OE)`),
    
    `M15_Student's T-test p-value Control_M15` = first(`Student's T-test p-value Control_M15`),
    `M15_Student's T-test Difference log2FC (Control_M15)` = first(`Student's T-test Difference log2FC (Control_M15)`),
    M15_prot_log2fc_matched = -first(`Student's T-test Difference log2FC (Control_M15)`),
    
    `M16_Student's T-test p-value Control_M16` = first(`Student's T-test p-value Control_M16`),
    `M16_Student's T-test Difference log2FC (Control_M16)` = first(`Student's T-test Difference log2FC (Control_M16)`),
    M16_prot_log2fc_matched = -first(`Student's T-test Difference log2FC (Control_M16)`),
    
    `M17_Student's T-test p-value Control_M17` = first(`Student's T-test p-value Control_M17`),
    `M17_Student's T-test Difference log2FC (Control_M17)` = first(`Student's T-test Difference log2FC (Control_M17)`),
    M17_prot_log2fc_matched = -first(`Student's T-test Difference log2FC (Control_M17)`),
    .groups = "drop"
  )

# MERGE RNA + PROTEOME
merged <- merged %>%
  left_join(prot_map, by = "gene")

# FINAL COLUMN ORDER
final_cols <- c(
  "gene", "Annotation",
  
  "OE_log2FoldChange", "OE_FC", "OE_padj",
  "OE_Student's T-test p-value Control_OE",
  "OE_Student's T-test Difference log2FC (Control_OE)",
  "OE_prot_log2fc_matched",
  
  "M15_log2FoldChange", "M15_FC", "M15_padj",
  "M15_Student's T-test p-value Control_M15",
  "M15_Student's T-test Difference log2FC (Control_M15)",
  "M15_prot_log2fc_matched",
  
  "M16_log2FoldChange", "M16_FC", "M16_padj",
  "M16_Student's T-test p-value Control_M16",
  "M16_Student's T-test Difference log2FC (Control_M16)",
  "M16_prot_log2fc_matched",
  
  "M17_log2FoldChange", "M17_FC", "M17_padj",
  "M17_Student's T-test p-value Control_M17",
  "M17_Student's T-test Difference log2FC (Control_M17)",
  "M17_prot_log2fc_matched"
)

for (col in final_cols) {
  if (!col %in% names(merged)) merged[[col]] <- NA
}

merged <- merged %>%
  select(all_of(final_cols)) %>%
  arrange(gene)


# CONDITIONAL FORMATTING
style_green <- createStyle(bgFill = "#99FF99")  # RNA up, Protein up
style_red   <- createStyle(bgFill = "#FF9999")  # RNA down, Protein down
style_blue  <- createStyle(bgFill = "#BDD6EE")  # RNA down, Protein up
style_pink  <- createStyle(bgFill = "#FFCCFF")  # RNA up, Protein down

apply_quadrant_colors <- function(wb, sheet, n_rows, rna_col_idx, prot_col_idx) {
  if (n_rows < 1) return(invisible(NULL))
  if (is.na(rna_col_idx) || is.na(prot_col_idx)) return(invisible(NULL))
  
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


# WRITE OUTPUT
wb <- createWorkbook()
sheet_name <- "BSF_WIS_OE_M15_M16_M17"
addWorksheet(wb, sheet_name)

writeData(wb, sheet_name, merged)
freezePane(wb, sheet_name, firstRow = TRUE)
addFilter(wb, sheet_name, row = 1, cols = 1:ncol(merged))
setColWidths(wb, sheet_name, cols = 1:ncol(merged), widths = "auto")

n <- nrow(merged)
if (n > 0) {
  pairs <- list(
    c("OE_log2FoldChange",  "OE_prot_log2fc_matched"),
    c("M15_log2FoldChange", "M15_prot_log2fc_matched"),
    c("M16_log2FoldChange", "M16_prot_log2fc_matched"),
    c("M17_log2FoldChange", "M17_prot_log2fc_matched")
  )
  
  for (p in pairs) {
    rna_idx  <- match(p[1], names(merged))
    prot_idx <- match(p[2], names(merged))
    if (!is.na(rna_idx) && !is.na(prot_idx)) {
      apply_quadrant_colors(wb, sheet_name, n, rna_idx, prot_idx)
    }
  }
}

saveWorkbook(wb, out_file, overwrite = TRUE)

message("Saved: ", out_file)