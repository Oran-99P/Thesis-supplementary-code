#!/usr/bin/env Rscript
# Plot existing GO enrichment results; do not rerun enrichment or adjust P values.
# CORRECTED-ID COPY (2026-10-04) of 03_go_enrichment_v2/scripts/GO_figures.R for the
# 03_go_enrichment_v3_fullID results. Changes: paths only (go_root = this folder, output in
# Figures_GO/), optional GO_R_LIBS library path, and an SVG fallback to grDevices::svg (cairo)
# when svglite is not installed. Significance, selection, exclusion and plotting rules unchanged.
if (nzchar(Sys.getenv("GO_R_LIBS"))) .libPaths(c(strsplit(Sys.getenv("GO_R_LIBS"), ":")[[1]], .libPaths()))
# Save this script in 03_go_enrichment/scripts/GO_figures.R.
# Run with source(".../03_go_enrichment/scripts/GO_figures.R") or Rscript.

packages <- c("readxl", "dplyr", "stringr", "ggplot2", "tibble")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Install missing packages first: install.packages(c(",
       paste(sprintf('"%s"', missing_packages), collapse = ", "), "))")
}
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(stringr)
  library(ggplot2)
  library(tibble)
})

# CONFIGURATION
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) == 1) dirname(normalizePath(sub("^--file=", "", file_arg))) else getwd()
go_root <- normalizePath(file.path(script_dir, ".."))      # 03_go_enrichment_v3_fullID
out_dir <- file.path(go_root, "Figures_GO")
main_terms_per_ontology <- 5L
# Focused figures: rank terms within BP/MF/CC by recurrence, then best adjusted P.
# Complete figures retain every significant term. No minimum gene count is imposed.
padj_cutoff <- 0.05
# Keep the original plotting rule: adjusted P strictly below 0.05.
exclude_antigenicity_terms <- TRUE
# Presentation exclusion only; no genes or terms are removed from enrichment.
excluded_term_names <- c("antigenic variation", "evasion of host immune response")
png_dpi <- 600
ontologies <- c("BP", "MF", "CC")

comparison_manifest <- tribble(
  ~Stage, ~Comparison, ~Dataset,
  "BSF", "OE vs WT", "WIS",
  "BSF", "M15 vs WT", "WIS",
  "BSF", "M16 vs WT", "WIS",
  "BSF", "M17 vs WT", "WIS",
  "BSF", "M15 vs OE", "WIS",
  "BSF", "M16 vs OE", "WIS",
  "BSF", "M17 vs OE", "WIS",
  "PCF", "OE vs WT", "WIS",
  "PCF", "M15 vs WT", "WIS",
  "PCF", "M16 vs WT", "WIS",
  "PCF", "M17 vs WT", "WIS",
  "PCF", "KO vs 2913Cas9", "BIU"
) %>%
  mutate(Folder = if_else(
    Dataset == "BIU",
    file.path(go_root, Stage, Comparison, "BIU"),
    file.path(go_root, Stage, Comparison)
  ))

# ---------------- INPUT RESOLUTION ----------------
resolve_workbook <- function(folder, direction, dataset) {
  if (!dir.exists(folder)) stop("Missing comparison folder: ", folder)
  if (dataset == "BIU") {
    candidate <- file.path(folder, paste0(
      "Oct2025_KO_vs_Mar25_2913Cas9-results_", toupper(direction), "_GO.xlsx"
    ))
    if (!file.exists(candidate)) stop("Missing BIU KO workbook: ", candidate)
    return(candidate)
  }
  # Only the specified comparison folder: no archive or output subdirectories.
  files <- list.files(folder, pattern = "_GO\\.xlsx$", full.names = TRUE,
                      ignore.case = TRUE, recursive = FALSE)
  files <- files[!startsWith(basename(files), "~$")]
  pattern <- paste0("(^|[ _-])", toupper(direction), "([ _-]|\\.)")
  files <- files[str_detect(basename(files), regex(pattern, ignore_case = TRUE))]
  if (length(files) != 1L) {
    stop("Expected exactly one ", direction, " GO workbook in: ", folder,
         "\nFound: ", paste(basename(files), collapse = ", "),
         "\nKeep only the intended result workbook in this folder.")
  }
  files
}

source_manifest <- bind_rows(lapply(seq_len(nrow(comparison_manifest)), function(i) {
  row <- comparison_manifest[i, ]
  bind_rows(lapply(c("Up", "Down"), function(direction) {
    tibble(Stage = row$Stage, Comparison = row$Comparison,
           Dataset = row$Dataset, Direction = direction,
           File = resolve_workbook(row$Folder, direction, row$Dataset))
  }))
}))

count_genes <- function(x) {
  if (is.na(x) || !nzchar(trimws(x)) || x == "NA") return(NA_integer_)
  ids <- unlist(strsplit(x, "[,;[:space:]]+"))
  length(unique(ids[nzchar(ids)]))
}

read_workbook <- function(meta) {
  available_sheets <- excel_sheets(meta$File)
  if (!all(ontologies %in% available_sheets)) {
    stop("Workbook must have BP, MF and CC sheets: ", meta$File)
  }
  bind_rows(lapply(ontologies, function(ontology) {
    df <- as.data.frame(read_excel(meta$File, sheet = ontology))
    required <- c("GO.ID", "Term", "p.adj")
    if (!all(required %in% names(df))) {
      stop("Missing GO.ID, Term or p.adj in ", meta$File, " / ", ontology)
    }
    if (anyDuplicated(df$GO.ID)) {
      stop("Duplicate GO IDs in ", meta$File, " / ", ontology,
           ". Resolve duplicates in the source; they will not be merged.")
    }
    adjusted_p <- suppressWarnings(as.numeric(df$p.adj))
    if (any(!is.na(df$p.adj) & is.na(adjusted_p))) {
      stop("Non-numeric adjusted P values in ", meta$File, " / ", ontology)
    }
    if (any(adjusted_p < 0 | adjusted_p > 1, na.rm = TRUE)) {
      stop("Adjusted P values outside [0,1] in ", meta$File)
    }
    genes <- if ("genes" %in% names(df)) as.character(df$genes) else rep(NA_character_, nrow(df))
    counts_from_ids <- vapply(genes, count_genes, integer(1))
    # topGO Significant is the selected-gene count for each term.
    significant_count <- if ("Significant" %in% names(df)) {
      suppressWarnings(as.numeric(df$Significant))
    } else rep(NA_real_, nrow(df))
    gene_count <- ifelse(is.na(significant_count), counts_from_ids, significant_count)
    tibble(Stage = meta$Stage, Comparison = meta$Comparison,
           Dataset = meta$Dataset, Direction = meta$Direction,
           Ontology = ontology, GO_ID = as.character(df$GO.ID),
           Term = as.character(df$Term), padj = adjusted_p,
           Gene_count = gene_count, Genes = genes,
           Gene_count_from_IDs = counts_from_ids,
           Source_file = meta$File)
  }))
}

all_terms <- bind_rows(lapply(seq_len(nrow(source_manifest)), function(i) {
  read_workbook(source_manifest[i, ])
}))
sig_terms <- all_terms %>% filter(!is.na(padj), padj < padj_cutoff)
sig_terms <- sig_terms %>% mutate(
  Excluded_from_figure = exclude_antigenicity_terms &
    str_to_lower(str_trim(Term)) %in% excluded_term_names
)
plot_terms <- sig_terms %>% filter(!Excluded_from_figure)
if (any(!is.finite(plot_terms$Gene_count) | plot_terms$Gene_count <= 0)) {
  stop("A plotted GO term has no valid positive gene count; check Significant/genes in its workbook.")
}

# Zero P values cannot be log-transformed. Keep their original values in tables,
# and use a documented finite floor only for the colour scale.
positive_p <- plot_terms$padj[plot_terms$padj > 0]
colour_p_floor <- if (length(positive_p)) {
  max(.Machine$double.xmin, min(positive_p) / 10)
} else .Machine$double.xmin
plot_terms <- plot_terms %>% mutate(
  P_for_colour = pmax(padj, colour_p_floor),
  Minus_log10_padj = -log10(P_for_colour)
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(source_manifest, file.path(out_dir, "GO_source_files.csv"), row.names = FALSE)
write.csv(sig_terms, file.path(out_dir, "GO_all_significant_terms.csv"), row.names = FALSE)
write.csv(plot_terms, file.path(out_dir, "GO_terms_used_in_figures.csv"), row.names = FALSE)

# Include zero-result combinations explicitly in the audit summary.
summary_counts <- all_terms %>%
  group_by(Stage, Comparison, Dataset, Direction, Ontology) %>%
  summarise(N_input_terms = n(),
            N_significant = sum(!is.na(padj) & padj < padj_cutoff),
            .groups = "drop")
write.csv(summary_counts, file.path(out_dir, "GO_significant_term_counts.csv"), row.names = FALSE)

# FIGURES
save_formats <- function(p, name, width, height) {
  svg_device <- if (requireNamespace("svglite", quietly = TRUE)) svglite::svglite else grDevices::svg
  ggsave(file.path(out_dir, paste0(name, ".svg")), p,
         device = svg_device, width = width, height = height,
         units = "in", bg = "white")
  ggsave(file.path(out_dir, paste0(name, ".pdf")), p,
         device = grDevices::pdf, width = width, height = height,
         units = "in", useDingbats = FALSE, bg = "white")
  if (requireNamespace("ragg", quietly = TRUE)) {
    ggsave(file.path(out_dir, paste0(name, ".png")), p,
           device = ragg::agg_png, width = width, height = height,
           units = "in", dpi = png_dpi, bg = "white")
  } else {
    ggsave(file.path(out_dir, paste0(name, ".png")), p,
           width = width, height = height, units = "in", dpi = png_dpi, bg = "white")
  }
}

make_dotplot <- function(stage, filename, dataset = NULL, comparisons = NULL,
                         focused = TRUE) {
  df <- plot_terms %>% filter(Stage == stage)
  manifest <- comparison_manifest %>% filter(Stage == stage)
  if (!is.null(dataset)) {
    df <- df %>% filter(Dataset == dataset)
    manifest <- manifest %>% filter(Dataset == dataset)
  }
  if (!is.null(comparisons)) {
    df <- df %>% filter(Comparison %in% comparisons)
    manifest <- manifest %>% filter(Comparison %in% comparisons)
  }
  if (!nrow(df)) {
    message("No significant terms for ", filename, "; see audit tables.")
    return(invisible(NULL))
  }
  # Rank unique terms, not individual points. After selecting a term, retain
  # ALL its significant cells in this figure, including the opposite direction.
  ranked <- df %>% group_by(Ontology, GO_ID, Term) %>%
    summarise(N_comparisons = n_distinct(Comparison),
              Best_padj = min(padj), .groups = "drop") %>%
    group_by(Ontology) %>%
    arrange(desc(N_comparisons), Best_padj, GO_ID, .by_group = TRUE) %>%
    mutate(Rank = row_number(),
           Selected = !focused | Rank <= main_terms_per_ontology) %>%
    ungroup()
  write.csv(ranked, file.path(out_dir, paste0(filename, "_selection.csv")),
            row.names = FALSE)
  selected <- ranked %>% filter(Selected)
  df <- df %>% semi_join(selected, by = c("Ontology", "GO_ID", "Term"))
  write.csv(df, file.path(out_dir, paste0(filename, "_plotted_data.csv")),
            row.names = FALSE)
  
  make_label <- function(comparison, dataset, direction) {
    paste0(comparison, ifelse(dataset == "BIU", " (BIU)", ""), "\n", direction)
  }
  all_columns <- unlist(lapply(seq_len(nrow(manifest)), function(i) {
    make_label(manifest$Comparison[i], manifest$Dataset[i], c("Up", "Down"))
  }))
  df$Column_text <- make_label(df$Comparison, df$Dataset, df$Direction)
  # Omit empty columns to avoid unused space. Absence is recorded in audit
  # tables and must not be described as absence of a biological response.
  column_order <- all_columns[all_columns %in% df$Column_text]
  term_key <- selected %>%
    mutate(Ontology = factor(Ontology, levels = ontologies)) %>%
    arrange(Ontology, desc(N_comparisons), Best_padj, GO_ID) %>%
    mutate(Key = paste(Ontology, GO_ID, sep = ":"))
  display_labels <- setNames(str_wrap(term_key$Term, width = 48), term_key$Key)
  df <- df %>% mutate(
    Key = factor(paste(Ontology, GO_ID, sep = ":"), levels = rev(term_key$Key)),
    Column = factor(Column_text, levels = column_order),
    Ontology = factor(Ontology, levels = ontologies)
  )
  ontology_labels <- c(BP = "BP", MF = "MF", CC = "CC")
  p <- ggplot(df, aes(Column, Key)) +
    geom_point(aes(size = Gene_count, fill = Minus_log10_padj),
               shape = 21, colour = "#25435C", stroke = 0.3) +
    # Fixed labels to the right, outside the maximum-sized circles.
    # Wider export columns leave space for both the circle and its count.
    geom_text(aes(label = as.integer(Gene_count)),
              nudge_x = 0.18, hjust = 0, vjust = 0.5,
              size = 3, colour = "black", show.legend = FALSE) +
    facet_grid(Ontology ~ ., scales = "free_y", space = "free_y",
               labeller = labeller(Ontology = ontology_labels)) +
    # The entire colour range is significant; use purple through blue to green.
    scale_fill_viridis_c(
      option = "D",
      begin = 0.05,
      end = 0.85,
      name = expression(-log[10]("adjusted P"))
    ) +
    # sqrt scaling of counts, with a visible minimum point diameter.
    # The legend describes this scale; diameter is not proportional to count.
    scale_size_continuous(
      name = "DE genes in term",
      range = c(3, 7),
      trans = "sqrt",
      breaks = c(5, 25, 100, 300)
    ) +
    scale_x_discrete(drop = FALSE, expand = expansion(add = c(0.6, 0.9))) +
    scale_y_discrete(labels = display_labels, expand = expansion(add = 0.5)) +
    labs(x = NULL, y = NULL) +
    guides(size = guide_legend(order = 1, override.aes = list(fill = "#568DB7")),
           fill = guide_colourbar(order = 2)) +
    theme_bw(base_size = 11, base_family = "sans") +
    theme(axis.text = element_text(colour = "black"),
          axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1),
          axis.ticks = element_blank(),
          strip.background = element_rect(fill = "#EEF3F7", colour = "grey75"),
          strip.text.y = element_text(size = 10),
          panel.grid.major = element_line(colour = "grey92", linewidth = 0.25),
          panel.grid.minor = element_blank(),
          panel.border = element_rect(colour = "grey75", linewidth = 0.4),
          panel.spacing.y = grid::unit(0.15, "in"),
          legend.position = "right",
          legend.title = element_text(size = 10),
          plot.margin = margin(8, 12, 8, 8))
  n_lines <- sum(str_count(unname(display_labels), "\n") + 1L)
  width <- max(10, 6.5 + 0.85 * length(column_order))
  height <- max(3.2, 1.7 + 0.28 * n_lines + 0.15 * n_distinct(df$Ontology))
  save_formats(p, filename, width, height)
  message("Saved ", filename, ": ", nrow(term_key), " terms / ", nrow(df), " points.")
  invisible(p)
}

# BSF: focused and complete figures for comparisons with WT and OE.
make_dotplot("BSF", "BSF_GO_vs_WT_main", comparisons = c("OE vs WT", "M15 vs WT", "M16 vs WT", "M17 vs WT"))
make_dotplot("BSF", "BSF_GO_mutants_vs_OE_main", comparisons = c("M15 vs OE", "M16 vs OE", "M17 vs OE"))
# Complete reference figures. No top-N limit; same significance/exclusion rules.
make_dotplot("BSF", "BSF_GO_vs_WT_full", comparisons = c("OE vs WT", "M15 vs WT", "M16 vs WT", "M17 vs WT"), focused = FALSE)
make_dotplot("BSF", "BSF_GO_mutants_vs_OE_full", comparisons = c("M15 vs OE", "M16 vs OE", "M17 vs OE"), focused = FALSE)
# One PCF figure containing all significant terms from WIS and BIU.
make_dotplot(
  "PCF",
  "PCF_GO_combined_full",
  focused = FALSE
)
writeLines(c(
  "These figures summarise existing GO enrichment results; enrichment was not rerun.",
  paste0("Significance rule: adjusted P < ", padj_cutoff, "."),
  paste0("Main figures: at most ", main_terms_per_ontology, " unique terms per ontology in each figure."),
  "Rank: number of distinct comparisons with significant enrichment (descending), then best adjusted P (ascending), then GO ID.",
  "All significant cells for a selected term are displayed. Selection is descriptive, not a claim of biological importance.",
  "Full figures include all significant terms passing the presentation exclusion.",
  "Empty comparison/direction columns are omitted; inspect the count summary for all comparisons.",
  "Term selection and plotted data are saved separately for each figure.",
  "Point sizes use sqrt-transformed gene counts with a visible minimum diameter; see the size legend.",
  "Black numbers to the right of points are the corresponding DE gene counts.",
  paste0("Antigenicity term exclusion enabled: ", exclude_antigenicity_terms, "."),
  paste0("Excluded term names: ", paste(excluded_term_names, collapse = "; "), "."),
  "Exclusion is based on term names only; it does not establish which genes drive enrichment.",
  "Gene count uses Significant where available, otherwise the unique IDs in genes.",
  "Blank cells mean no displayed significant term, not absence of a biological effect.",
  "PCF WIS and BIU results are displayed together; KO is labelled BIU. Enrichment was calculated separately for each comparison.",
  paste0("Display floor for zero adjusted P values: ", format(colour_p_floor, scientific = TRUE), "."),
  "Original P values are retained in the audit CSV tables."
), file.path(out_dir, "GO_figure_settings.txt"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_GO_figures.txt"))
message("Done. Figures and audit tables saved in: ", out_dir)
