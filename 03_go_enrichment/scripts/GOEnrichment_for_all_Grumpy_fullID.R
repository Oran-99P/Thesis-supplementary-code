#!/usr/bin/env Rscript

# =========================================================
# GO Enrichment for all Grumpy DESeq2 UP/DOWN lists
# topGO; weight01 + Fisher
# Input: UP/DOWN XLSX files from 02_differential_expression
# Output: GO XLSX workbooks under 03_go_enrichment/03_go_enrichment_v3_fullID
#
# CORRECTED COPY (2026-10-04) of 03_go_enrichment_v2/scripts/GOEnrichment_for_all_Grumpy.R.
# Changes (enrichment method, thresholds and outputs otherwise identical):
#  1. Gene IDs are kept complete (whitespace trimmed only). The original to_base_id()
#     stripped ".vN." and truncated clone-style IDs, merging distinct genes
#     (e.g. Tb11.0310 + Tb11.v5.0310 -> Tb11.0310; Tb05.5K5.100/.160/.290 -> Tb05.5K5).
#     All DE-list IDs match the universe exactly, so no explicit ID mapping is needed.
#     ID_MODE=legacy restores the original function (used only to verify that nothing
#     else changed).
#  2. Paths are resolved for the 03_go_enrichment_v3_fullID layout; outputs mirror the
#     DE input sub-folders (so PCF KO stays under "KO vs 2913Cas9/BIU").
#  3. GO_ONLY=<regex> restricts the run to matching DE files (used to run comparisons in parallel).
#  4. Non-interactive Rscript: the display list is enabled so insertPlot() can embed the graphs.
#  5. GO_R_LIBS=<dir[:dir]> is prepended to .libPaths() (GO.db 3.19.1 / topGO location).
# =========================================================

if (nzchar(Sys.getenv("GO_R_LIBS"))) .libPaths(c(strsplit(Sys.getenv("GO_R_LIBS"), ":")[[1]], .libPaths()))
if (!interactive()) options(device = function(...) { pdf(NULL); dev.control("enable") })

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(topGO)
  library(GO.db)
  library(Rgraphviz)
  library(ggplot2)
  library(openxlsx)
  library(tools)
  library(tibble)
  library(purrr)
})

select <- dplyr::select
filter <- dplyr::filter

options(scipen = 999)

# -------------------------------
# PATHS
# -------------------------------

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) == 1) {
  dirname(normalizePath(sub("^--file=", "", file_arg)))
} else {
  getwd()
}
v3_dir <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)          # 03_go_enrichment_v3_fullID
repo_dir <- normalizePath(file.path(v3_dir, "..", ".."), mustWork = TRUE)        # Thesis-supplementary-code

de_dir <- file.path(repo_dir, "02_differential_expression")
go_out_base <- if (nzchar(Sys.getenv("GO_OUT_DIR"))) Sys.getenv("GO_OUT_DIR") else v3_dir
go_db_dir <- file.path(v3_dir, "GO_Analysis_DB")

gene2go_path <- file.path(go_db_dir, "geneid2go_fixed.txt")
universe_file <- file.path(go_db_dir, "gene_list.txt")

if (!file.exists(gene2go_path)) {
  stop("geneid2go_fixed.txt not found at:\n", gene2go_path)
}

if (!file.exists(universe_file)) {
  stop("gene_list.txt not found at:\n", universe_file)
}

dir.create(go_out_base, recursive = TRUE, showWarnings = FALSE)

# -------------------------------
# Gene IDs: complete identifiers (corrected)
# -------------------------------

id_mode <- if (nzchar(Sys.getenv("ID_MODE"))) Sys.getenv("ID_MODE") else "full"

# Original function, kept only for ID_MODE=legacy verification runs.
to_base_id_legacy <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- sub("^.*?:", "", x)
  x <- sub("\\|.*$", "", x)
  x <- sub("\\.v[0-9]+\\.", ".", x, ignore.case = TRUE)
  x <- sub("\\.v[0-9]+$", "", x, ignore.case = TRUE)
  x <- sub("(?<=\\d)[A-Za-z]$", "", x, perl = TRUE)
  
  split_list <- strsplit(x, "\\.")
  vapply(seq_along(split_list), function(i) {
    parts <- split_list[[i]]
    if (length(parts) >= 3) {
      penult <- parts[length(parts) - 1]
      if (grepl("[A-Za-z]", penult)) {
        paste(parts[-length(parts)], collapse = ".")
      } else {
        paste(parts, collapse = ".")
      }
    } else {
      paste(parts, collapse = ".")
    }
  }, character(1))
}

to_full_id <- function(x) trimws(as.character(x))

to_base_id <- if (id_mode == "legacy") to_base_id_legacy else to_full_id
message("ID mode: ", id_mode)

# -------------------------------
# Build gene -> GO mapping
# -------------------------------

build_gene2go_from_two_col <- function(tsv_file) {
  m <- read.delim(
    tsv_file,
    header = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    sep = "\t"
  )
  
  if (nrow(m) == 0) stop("GO mapping file is empty: ", tsv_file)
  
  colnames(m)[1:2] <- c("gene", "go")
  
  m <- m %>%
    mutate(
      gene = as.character(gene),
      go = as.character(go)
    ) %>%
    filter(!is.na(gene), nzchar(gene), !is.na(go), grepl("^GO:\\d+$", go)) %>%
    mutate(base = to_base_id(gene))
  
  if (nrow(m) == 0) {
    stop("No valid GO rows found in mapping file.")
  }
  
  split_list <- split(m$go, m$base)
  lapply(split_list, function(v) sort(unique(v)))
}

# -------------------------------
# Run topGO for a single ontology
# -------------------------------

perform_go <- function(geneList_factor, ontology, signature_vec, gene2GO) {
  
  GOdata <- new(
    "topGOdata",
    ontology = ontology,
    allGenes = geneList_factor,
    annot = annFUN.gene2GO,
    gene2GO = gene2GO
  )
  
  wt <- runTest(
    GOdata,
    algorithm = "weight01",
    statistic = "fisher"
  )
  
  all_nodes <- usedGO(GOdata)
  if (length(all_nodes) == 0) return(NULL)
  
  tab <- GenTable(
    GOdata,
    weightFisher = wt,
    orderBy = "weightFisher",
    topNodes = length(all_nodes),
    numChar = 1000
  )
  
  tab$weightFisher <- as.numeric(sub("<", "", tab$weightFisher))
  tab$p.adj <- p.adjust(tab$weightFisher, method = "BH")
  
  tab$genes <- sapply(tab$GO.ID, function(goid) {
    g <- genesInTerm(GOdata, goid)[[1]]
    paste(intersect(g, signature_vec), collapse = ",")
  })
  
  tab[order(tab$p.adj, tab$weightFisher), ]
}

# -------------------------------
# Write GO workbook
# -------------------------------

write_go_workbook <- function(out_xlsx, res_BP, res_MF, res_CC, run_info, sig_thr = 0.01) {
  
  wb <- createWorkbook()
  
  add_tab <- function(name, res) {
    addWorksheet(wb, name)
    if (!is.null(res) && nrow(res) > 0) {
      writeData(wb, name, res)
    } else {
      writeData(wb, name, data.frame(note = "No GO terms returned."))
    }
  }
  
  add_tab("BP", res_BP)
  add_tab("MF", res_MF)
  add_tab("CC", res_CC)
  
  addWorksheet(wb, "RUN_INFO")
  info_df <- data.frame(
    key = names(run_info),
    value = unname(unlist(run_info)),
    check.names = FALSE
  )
  writeData(wb, "RUN_INFO", info_df)
  
  add_plots <- function(sheet_name, res) {
    
    if (is.null(res) || nrow(res) == 0) return()
    
    sig <- subset(res, weightFisher <= sig_thr)
    if (nrow(sig) == 0) return()
    
    sig$log_pval <- -log10(as.numeric(sig$weightFisher))
    
    p1 <- ggplot(sig, aes(Significant, reorder(Term, Significant))) +
      geom_col() +
      geom_text(aes(label = Significant), hjust = -0.1, size = 3) +
      xlab("Number of genes") +
      ylab(NULL) +
      theme_minimal(base_size = 10) +
      theme(panel.grid = element_blank())
    
    p2 <- ggplot(sig, aes(log_pval, reorder(Term, log_pval))) +
      geom_col() +
      geom_text(aes(label = Significant), hjust = -0.1, size = 3) +
      xlab("-log10(p-value)") +
      ylab(NULL) +
      theme_minimal(base_size = 10) +
      theme(panel.grid = element_blank())
    
    addWorksheet(wb, sheet_name)
    
    print(p1)
    insertPlot(wb, sheet = sheet_name, width = 6, height = 4, xy = c("B", 2))
    
    print(p2)
    insertPlot(wb, sheet = sheet_name, width = 6, height = 4, xy = c("J", 2))
  }
  
  add_plots("Graphs_BP", res_BP)
  add_plots("Graphs_MF", res_MF)
  add_plots("Graphs_CC", res_CC)
  
  saveWorkbook(wb, out_xlsx, overwrite = TRUE)
}

# -------------------------------
# Load GO mapping and universe
# -------------------------------

gene2GO <- build_gene2go_from_two_col(gene2go_path)
genes_with_go <- names(gene2GO)

background_genes <- readLines(universe_file, warn = FALSE)
background_genes <- background_genes[nzchar(trimws(background_genes))]
background_genes <- unique(to_base_id(background_genes))

overlap <- length(intersect(background_genes, genes_with_go))

message("Universe size: ", length(background_genes))
message("Genes with GO: ", length(genes_with_go))
message("Background-GO overlap: ", overlap)

# -------------------------------
# Collect all UP/DOWN XLSX files
# -------------------------------

xlsx_files <- list.files(
  de_dir,
  pattern = "(_UP|_DOWN).*\\.xlsx$",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

xlsx_files <- xlsx_files[
  !grepl("GO\\.xlsx$", xlsx_files, ignore.case = TRUE)
]

if (length(xlsx_files) == 0) {
  stop("No UP/DOWN XLSX files found under:\n", de_dir)
}

input_table <- tibble(input_file = xlsx_files) %>%
  mutate(
    rel_path = str_replace(
      normalizePath(input_file, winslash = "/", mustWork = TRUE),
      paste0(normalizePath(de_dir, winslash = "/", mustWork = TRUE), "/"),
      ""
    ),
    life_stage = str_split_fixed(rel_path, "/", 3)[, 1],
    comparison = str_split_fixed(rel_path, "/", 3)[, 2],
    direction = case_when(
      str_detect(basename(input_file), regex("_UP", ignore_case = TRUE)) ~ "UP",
      str_detect(basename(input_file), regex("_DOWN", ignore_case = TRUE)) ~ "DOWN",
      TRUE ~ "UNKNOWN"
    ),
    outdir = file.path(go_out_base, dirname(rel_path)),
    out_file = file.path(
      outdir,
      paste0(file_path_sans_ext(basename(input_file)), "_GO.xlsx")
    )
  )

if (nzchar(Sys.getenv("GO_ONLY"))) {
  input_table <- input_table %>% filter(str_detect(rel_path, Sys.getenv("GO_ONLY")))
}
print(input_table %>% dplyr::select(life_stage, comparison, direction, input_file, out_file))

# -------------------------------
# Run GO for each list
# -------------------------------

run_go_for_file <- function(infile, out_xlsx, life_stage, comparison, direction) {
  
  message("\n========================================")
  message("GO for: ", life_stage, " | ", comparison, " | ", direction)
  message("Input: ", infile)
  message("Output: ", out_xlsx)
  
  dir.create(dirname(out_xlsx), recursive = TRUE, showWarnings = FALSE)
  
  df <- read.xlsx(infile, sheet = 1)
  
  sign_col <- if ("NearestGene" %in% names(df)) {
    "NearestGene"
  } else if ("gene" %in% names(df)) {
    "gene"
  } else if ("Geneid" %in% names(df)) {
    "Geneid"
  } else {
    names(df)[1]
  }
  
  signature <- unique(to_base_id(df[[sign_col]]))
  signature <- signature[!is.na(signature) & nzchar(signature)]
  
  signature_raw_size <- length(signature)
  
  signature <- intersect(signature, genes_with_go)
  signature <- intersect(signature, background_genes)
  
  if (length(signature) == 0) {
    
    wb <- createWorkbook()
    addWorksheet(wb, "NOTE")
    writeData(wb, "NOTE", data.frame(
      file = basename(infile),
      note = "No candidate genes matched the GO mapping after BASE-ID normalization and universe intersection."
    ))
    
    addWorksheet(wb, "RUN_INFO")
    writeData(wb, "RUN_INFO", data.frame(
      Life_stage = life_stage,
      Comparison = comparison,
      Direction = direction,
      Input_file = basename(infile),
      ID_column_used = sign_col,
      Raw_signature_size = signature_raw_size,
      Signature_after_filters = 0,
      Universe_size = length(background_genes),
      Genes_with_GO = length(genes_with_go),
      Overlap_BG_GO = overlap
    ))
    
    saveWorkbook(wb, out_xlsx, overwrite = TRUE)
    message("Wrote placeholder GO report: ", out_xlsx)
    return(NULL)
  }
  
  geneList <- factor(
    as.integer(background_genes %in% signature),
    levels = c(0, 1)
  )
  names(geneList) <- background_genes
  
  res_BP <- perform_go(geneList, "BP", signature, gene2GO)
  res_MF <- perform_go(geneList, "MF", signature, gene2GO)
  res_CC <- perform_go(geneList, "CC", signature, gene2GO)
  
  run_info <- list(
    Life_stage = life_stage,
    Comparison = comparison,
    Direction = direction,
    Input_file = basename(infile),
    ID_column_used = sign_col,
    Raw_signature_size = signature_raw_size,
    Signature_after_filters = length(signature),
    Universe_size = length(background_genes),
    Genes_with_GO = length(genes_with_go),
    Overlap_BG_GO = overlap,
    GO_algorithm = "weight01",
    GO_statistic = "Fisher",
    Ontologies = "BP, MF, CC",
    ID_mode = id_mode,
    GO.db_version = as.character(packageVersion("GO.db")),
    topGO_version = as.character(packageVersion("topGO")),
    P_value_threshold_for_graphs = 0.01
  )
  
  write_go_workbook(
    out_xlsx = out_xlsx,
    res_BP = res_BP,
    res_MF = res_MF,
    res_CC = res_CC,
    run_info = run_info,
    sig_thr = 0.01
  )
  
  message("Wrote GO workbook: ", out_xlsx)
}

pwalk(
  input_table,
  function(input_file, rel_path, life_stage, comparison, direction, outdir, out_file) {
    run_go_for_file(
      infile = input_file,
      out_xlsx = out_file,
      life_stage = life_stage,
      comparison = comparison,
      direction = direction
    )
  }
)

message("\nALL DONE. GO results written under: ", go_out_base)