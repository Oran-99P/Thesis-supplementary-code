# Purpose: Shared paths, comparison registry, gene-ID utilities and status
#   rules for the life-stage annotation and marker enrichment of the BSF
#   transcriptomic overlap groups (Briggs et al. 2021 marker DB).
# Inputs: none directly. Paths can be overridden with environment variables.
# Outputs: none (defines constants and helper functions only).
# Required packages: readxl, openxlsx
# Usage: source("00_config.R") from within scripts/, or run run_all.R.

suppressPackageStartupMessages({
  library(readxl)
  library(openxlsx)
})

get_config <- function(env_name, default) {
  val <- Sys.getenv(env_name, unset = NA)
  if (is.na(val) || !nzchar(val)) default else val
}

# Scripts are run with the working directory set to <extension>/scripts.
EXT_ROOT      <- normalizePath(file.path(getwd(), ".."))
THESIS_ROOT   <- normalizePath(file.path(EXT_ROOT, "..", ".."))
SUPP_CODE     <- THESIS_ROOT
LIFESTAGE_DIR <- file.path(SUPP_CODE, "04_lifestage_mapping")

DEG_ROOT     <- get_config("EXT_DEG_ROOT", file.path(SUPP_CODE, "02_differential_expression"))
OVERLAP_DIR  <- get_config("EXT_OVERLAP_DIR", file.path(SUPP_CODE, "05_transcriptomic_overlap", "comparisons", "BSF"))
COUNTS_DIR   <- get_config("EXT_COUNTS_DIR", file.path(SUPP_CODE, "01_rnaseq_data_processing",
                                                       "single_end_processing", "counts", "BSF_Feb2026"))
MARKER_DB    <- file.path(LIFESTAGE_DIR, "DB", "Briggs2021_lifestage_marker_DB.xlsx")
APPROVED_ENR <- file.path(LIFESTAGE_DIR, "DB", "Briggs2021_hypergeometric_enrichment_BSF.xlsx")
GFF_FILE     <- get_config("EXT_GFF", Sys.getenv("TBRUCEI_GFF", unset = ""))
if (!nzchar(GFF_FILE) || !file.exists(GFF_FILE)) {
  stop("Set EXT_GFF or TBRUCEI_GFF to the TriTrypDB-68 GFF file.")
}

INTER_DIR <- file.path(EXT_ROOT, "intermediate")
ANNOT_DIR <- file.path(EXT_ROOT, "annotated_overlap_workbooks")
MASTER_WB <- file.path(EXT_ROOT, "BSF_lifestage_overlap_groups.xlsx")
for (d in c(INTER_DIR, ANNOT_DIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

SNOGRUMPY_ID <- "snoGrumpy"

# Approved DE rule, as written by the DESeq2 scripts in 02_differential_expression/scripts:
# padj <= 0.05 and FC >= 1.5 (UP) or FC <= -1.5 (DOWN), i.e. |log2FC| >= log2(1.5).
PADJ_MAX <- 0.05
LFC_MIN  <- log2(1.5)

# Seven BSF comparisons. Short names are used as column suffixes everywhere.
REGISTRY <- data.frame(
  Comparison = c("OE_vs_WT", "M15_vs_WT", "M16_vs_WT", "M17_vs_WT", "M15_vs_OE", "M16_vs_OE", "M17_vs_OE"),
  overlap_key = c("BSF_OE_vs_WT", "BSF_M15_vs_WT", "BSF_M16_vs_WT", "BSF_M17_vs_WT",
                  "BSF_M15_vs_OE", "BSF_M16_vs_OE", "BSF_M17_vs_OE"),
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
  full_file = c("BSF/OE vs WT/BSF_WIS_Feb26_OE_vs_WT_Deseq2_results.csv",
                "BSF/M15 vs WT/BSF_WIS_Feb26_OEmut15_vs_WT_Deseq2_results.csv",
                "BSF/M16 vs WT/BSF_WIS_Feb26_OEmut16_vs_WT_Deseq2_results.csv",
                "BSF/M17 vs WT/BSF_WIS_Feb26_OEmut17_vs_WT_Deseq2_results.csv",
                "BSF/M15 vs OE/OE_mut15_vs_OE_results-with-normalized.csv",
                "BSF/M16 vs OE/OE_mut16_vs_OE_results-with-normalized.csv",
                "BSF/M17 vs OE/OE_mut17_vs_OE_results-with-normalized.csv"),
  coldata_file = c("BSF/OE vs WT/colData_GRUMPY.txt", "BSF/M15 vs WT/colData_mut15.txt",
                   "BSF/M16 vs WT/colData_mut16.txt", "BSF/M17 vs WT/colData_mut17.txt",
                   "BSF/M15 vs OE/colData_mut15_OE.txt", "BSF/M16 vs OE/colData_mut16_OE.txt",
                   "BSF/M17 vs OE/colData_mut17_OE.txt"),
  counts_file = paste0("Grumpy_Feb26_UMI_", c("OE_vs_WT", "M15_vs_WT", "M16_vs_WT", "M17_vs_WT",
                                              "M15_vs_OE", "M16_vs_OE", "M17_vs_OE"), "_featureCounts.txt"),
  stringsAsFactors = FALSE
)
COMPS <- REGISTRY$Comparison

# The nine approved BSF pairwise overlap workbooks (A, B as in the overlap pipeline).
PAIRWISE <- data.frame(
  dir = c("01_M15vsWT_vs_M16vsWT", "02_M15vsWT_vs_M17vsWT", "03_M16vsWT_vs_M17vsWT",
          "04_M15vsWT_vs_OEvsWT", "05_M16vsWT_vs_OEvsWT", "06_M17vsWT_vs_OEvsWT",
          "07_M15vsOE_vs_M16vsOE", "08_M15vsOE_vs_M17vsOE", "09_M16vsOE_vs_M17vsOE"),
  A = c("M15_vs_WT", "M15_vs_WT", "M16_vs_WT", "M15_vs_WT", "M16_vs_WT", "M17_vs_WT",
        "M15_vs_OE", "M15_vs_OE", "M16_vs_OE"),
  B = c("M16_vs_WT", "M17_vs_WT", "M17_vs_WT", "OE_vs_WT", "OE_vs_WT", "OE_vs_WT",
        "M16_vs_OE", "M17_vs_OE", "M17_vs_OE"),
  stringsAsFactors = FALSE
)
CATEGORY_SHEETS <- c("UP_in_both", "DOWN_in_both", "UP_in_A_and_DOWN_in_B",
                     "DOWN_in_A_and_UP_in_B", "Significant_only_in_A", "Significant_only_in_B")

# Same normalization as both approved pipelines: trim, drop "prefix:" and "|suffix".
normalize_gene_id <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("^[^:]*:", "", x)
  x <- sub("\\|.*$", "", x)
  trimws(x)
}

drop_sno <- function(ids) ids[tolower(ids) != tolower(SNOGRUMPY_ID)]

# Status of genes in one comparison. "not_tested" = absent from that comparison's
# full DESeq2 table (removed by the rowSums(counts) >= 10 prefilter); kept apart
# from "ns" (tested, criteria not met).
gene_status <- function(sets, comp, genes) {
  s <- sets[[comp]]
  ifelse(!genes %in% s$tested, "not_tested",
         ifelse(genes %in% s$UP, "UP", ifelse(genes %in% s$DOWN, "DOWN", "ns")))
}

write_sheets <- function(sheets, path) {
  wb <- createWorkbook()
  hstyle <- createStyle(textDecoration = "bold", fgFill = "#D9D9D9", border = "Bottom")
  for (nm in names(sheets)) {
    df <- sheets[[nm]]
    if (is.data.frame(df) && nrow(df) == 0) df <- data.frame(Note = "No rows")
    addWorksheet(wb, nm)
    writeData(wb, nm, df, headerStyle = hstyle)
    setColWidths(wb, nm, cols = seq_len(ncol(df)), widths = "auto")
    freezePane(wb, nm, firstRow = TRUE)
  }
  saveWorkbook(wb, path, overwrite = TRUE)
}

collapse_ids <- function(x) if (length(x) == 0) "" else paste(sort(x), collapse = ", ")
