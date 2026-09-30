# Publication-ready volcano plots from DESeq2 result files
# Grumpy thesis - PCF and BSF

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(tibble)
  library(purrr)
  library(stringr)
  library(svglite)
  library(patchwork)
})

#  Parameters
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) == 1) {
  dirname(normalizePath(sub("^--file=", "", file_arg)))
} else {
  getwd()
}
repo_dir <- "C:/Users/p8ora/OneDrive/שולחן העבודה/bioinformatics/שנה ד/Labbing/תזה/Thesis-supplementary-code/"
base_dir <- file.path(repo_dir, "02_differential_expression")

padj_cutoff <- 0.05
fc_cutoff <- 1.5
log2fc_cutoff <- log2(fc_cutoff)

output_dir <- file.path(base_dir, "volcano_plots_publication_v3")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

#  Colors: colorblind-friendly / publication style 
cols <- c(
  "Upregulated" = "#D55E00",
  "Downregulated" = "#0072B2",
  "Not significant" = "grey82",
  "snoGrumpy" = "#009E73"
)

#  Folder structure 
comparisons <- tribble(
  ~life_stage, ~comparison, ~folder,
  
  "PCF", "OE vs WT",        file.path(base_dir, "PCF", "OE vs WT"),
  "PCF", "KO vs 2913Cas9", file.path(base_dir, "PCF", "KO vs 2913Cas9", "BIU"),
  "PCF", "M15 vs WT",      file.path(base_dir, "PCF", "M15 vs WT"),
  "PCF", "M16 vs WT",      file.path(base_dir, "PCF", "M16 vs WT"),
  "PCF", "M17 vs WT",      file.path(base_dir, "PCF", "M17 vs WT"),
  
  "BSF", "OE vs WT",       file.path(base_dir, "BSF", "OE vs WT"),
  "BSF", "M15 vs WT",     file.path(base_dir, "BSF", "M15 vs WT"),
  "BSF", "M16 vs WT",     file.path(base_dir, "BSF", "M16 vs WT"),
  "BSF", "M17 vs WT",     file.path(base_dir, "BSF", "M17 vs WT"),
  
  "BSF", "M15 vs OE",     file.path(base_dir, "BSF", "M15 vs OE"),
  "BSF", "M16 vs OE",     file.path(base_dir, "BSF", "M16 vs OE"),
  "BSF", "M17 vs OE",     file.path(base_dir, "BSF", "M17 vs OE")
)

# Find the full DESeq2 CSV in each folder
find_result_file <- function(folder) {
  
  if (!dir.exists(folder)) {
    stop("Folder does not exist:\n", folder)
  }
  
  csv_files <- list.files(
    folder,
    pattern = "\\.csv$",
    full.names = TRUE
  )
  
  # Ignore possible summary/count files if they exist
  csv_files <- csv_files[
    !str_detect(
      basename(csv_files),
      regex("summary|counts|volcano", ignore_case = TRUE)
    )
  ]
  
  if (length(csv_files) != 1) {
    stop(
      "Expected exactly one full DESeq2 CSV file in:\n",
      folder,
      "\nFound ", length(csv_files), " CSV files:\n",
      paste(basename(csv_files), collapse = "\n")
    )
  }
  
  csv_files
}

comparisons <- comparisons %>%
  mutate(file = map_chr(folder, find_result_file))

print(comparisons %>% select(life_stage, comparison, file))

# Read and classify DESeq2 results
read_deseq_result <- function(path, life_stage, comparison) {
  
  df <- read_csv(path, show_col_types = FALSE)
  
  required_cols <- c("gene", "log2FoldChange", "padj")
  
  if (!all(required_cols %in% colnames(df))) {
    stop(
      "File does not contain required columns: gene, log2FoldChange, padj\n",
      path,
      "\nAvailable columns:\n",
      paste(colnames(df), collapse = ", ")
    )
  }
  
  df %>%
    transmute(
      life_stage = life_stage,
      comparison = comparison,
      gene = as.character(gene),
      log2FoldChange = as.numeric(log2FoldChange),
      padj = as.numeric(padj),
      is_snoGrumpy = gene == "snoGrumpy"
    ) %>%
    filter(!is.na(log2FoldChange), !is.na(padj), padj > 0) %>%
    mutate(
      neglog10_padj = -log10(padj),
      category = case_when(
        is_snoGrumpy ~ "snoGrumpy",
        padj <= padj_cutoff & log2FoldChange >= log2fc_cutoff  ~ "Upregulated",
        padj <= padj_cutoff & log2FoldChange <= -log2fc_cutoff ~ "Downregulated",
        TRUE ~ "Not significant"
      ),
      category = factor(
        category,
        levels = c("Upregulated", "Downregulated", "Not significant", "snoGrumpy")
      )
    )
}

all_results <- pmap_dfr(
  comparisons,
  function(life_stage, comparison, folder, file) {
    read_deseq_result(file, life_stage, comparison)
  }
)

all_results <- all_results %>%
  mutate(
    comparison = factor(
      comparison,
      levels = c(
        "OE vs WT",
        "M15 vs WT",
        "M16 vs WT",
        "M17 vs WT",
        "KO vs 2913Cas9",
        "M15 vs OE",
        "M16 vs OE",
        "M17 vs OE"
      )
    )
  )
  

# Summary table
make_summary <- function(df) {
  df %>%
    filter(!is_snoGrumpy) %>%
    summarise(
      Up = sum(category == "Upregulated"),
      Down = sum(category == "Downregulated"),
      Total_DE = Up + Down,
      Quantified_genes = n(),
      .groups = "drop"
    )
}

# Counts from the actual plotted input, excluding the highlighted snoGrumpy locus.
# These are an audit of the plotted data, not manually entered thesis counts.
summary_table <- all_results %>%
  group_by(life_stage, comparison) %>%
  make_summary()
write_csv(summary_table, file.path(output_dir, "DESeq2_volcano_counts_from_plot_input.csv"))
print(summary_table)

# Plot functions
make_safe_name <- function(x) {
  x %>%
    str_replace_all("2913Cas9", "2913Cas9") %>%
    str_replace_all("[ /]+", "_") %>%
    str_replace_all("[^A-Za-z0-9_\\-]", "")
}

# Panel letters are added by patchwork, independently of comparison titles.
# Each panel retains its own axis ranges, as in the original script.
# No Figure number is embedded: keep thesis numbering in the Word caption.
show_counts <- FALSE

volcano_theme <- function(base_size = 10) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1, hjust = 0.5),
      plot.subtitle = element_text(size = base_size - 1, hjust = 0.5),
      axis.title = element_text(size = base_size, face = "bold"),
      axis.text = element_text(color = "black", size = base_size - 1),
      axis.line = element_line(linewidth = 0.35),
      axis.ticks = element_line(linewidth = 0.3),
      legend.position = "none",
      panel.grid = element_blank(),
      plot.margin = margin(8, 10, 8, 8),
      plot.tag = element_text(face = "bold", size = 12),
      plot.tag.position = "topleft",
      plot.background = element_rect(fill = "white", color = NA)
    )
}

plot_single_volcano <- function(df, title_text, life_stage_i, comparison_i,
                                base_size = 10) {
  p <- ggplot(df, aes(log2FoldChange, neglog10_padj)) +
    geom_vline(xintercept = c(-log2fc_cutoff, log2fc_cutoff),
               linetype = "dashed", color = "grey50", linewidth = 0.3) +
    geom_hline(yintercept = -log10(padj_cutoff),
               linetype = "dashed", color = "grey50", linewidth = 0.3) +
    geom_point(data = filter(df, category == "Not significant"),
               color = cols["Not significant"], size = 0.85, alpha = 0.6) +
    geom_point(data = filter(df, category == "Upregulated"),
               color = cols["Upregulated"], size = 1.1, alpha = 0.85) +
    geom_point(data = filter(df, category == "Downregulated"),
               color = cols["Downregulated"], size = 1.1, alpha = 0.85) +
    geom_point(data = filter(df, is_snoGrumpy), shape = 23,
               fill = cols["snoGrumpy"], color = "black",
               size = 3.3, stroke = 0.45) +
    scale_x_continuous(expand = expansion(mult = c(0.06, 0.06))) +
    scale_y_continuous(expand = expansion(mult = c(0.025, 0.08))) +
    labs(title = title_text, x = expression(log[2]~"fold change"),
         y = expression(-log[10]("adjusted p-value"))) +
    volcano_theme(base_size)

  if (show_counts) {
    counts <- make_summary(df)
    p <- p + annotate("text", x = Inf, y = Inf,
                       label = paste0("Up: ", counts$Up,
                                      "\nDown: ", counts$Down),
                       hjust = 1.05, vjust = 1.15, size = 2.8)
  }
  p
}

make_panel <- function(stage, comparison_name, dataset_label = NULL) {
  df <- filter(all_results, life_stage == stage,
               as.character(comparison) == comparison_name)
  if (nrow(df) == 0) stop("No plottable data: ", stage, " / ", comparison_name)
  p <- plot_single_volcano(df, comparison_name, stage, comparison_name)
  if (!is.null(dataset_label)) p <- p + labs(subtitle = dataset_label)
  p
}

make_combined <- function(stage, comparisons_order, ncol = 2,
                          dataset_labels = NULL, design = NULL) {
  
  # Shared axis ranges for PCF WIS comparisons only
  shared_limits <- NULL
  
  if (stage == "PCF") {
    wis_comparisons <- setdiff(comparisons_order, "KO vs 2913Cas9")
    
    wis_df <- all_results %>%
      filter(
        life_stage == stage,
        as.character(comparison) %in% wis_comparisons
      )
    
    if (nrow(wis_df) > 0) {
      xmax <- ceiling(max(abs(wis_df$log2FoldChange), na.rm = TRUE))
      ymax <- ceiling(max(wis_df$neglog10_padj, na.rm = TRUE) / 10) * 10
      
      shared_limits <- list(
        x = c(-max(xmax, 1), max(xmax, 1)),
        y = c(0, max(ymax, 10))
      )
    }
  }
  
  panels <- lapply(seq_along(comparisons_order), function(i) {
    comparison_i <- comparisons_order[i]
    label <- if (is.null(dataset_labels)) NULL else dataset_labels[i]
    
    p <- make_panel(stage, comparison_i, label)
    
    if (!is.null(shared_limits) &&
        comparison_i != "KO vs 2913Cas9") {
      p <- p + coord_cartesian(
        xlim = shared_limits$x,
        ylim = shared_limits$y
      )
    }
    
    p
  })
  
  # Equalise space occupied by axes, labels and titles
  grobs <- lapply(panels, ggplotGrob)
  
  common_widths <- do.call(
    grid::unit.pmax,
    lapply(grobs, function(g) g$widths)
  )
  
  common_heights <- do.call(
    grid::unit.pmax,
    lapply(grobs, function(g) g$heights)
  )
  
  aligned_panels <- lapply(grobs, function(g) {
    g$widths <- common_widths
    g$heights <- common_heights
    patchwork::wrap_elements(full = g, clip = FALSE)
  })
  
  if (is.null(design)) {
    combined <- wrap_plots(aligned_panels, ncol = ncol)
  } else {
    combined <- wrap_plots(aligned_panels, design = design)
  }
  
  combined +
    plot_annotation(
      tag_levels = "A",
      tag_prefix = "(",
      tag_suffix = ")"
    ) &
    theme(
      plot.tag = element_text(face = "bold", size = 12),
      plot.tag.position = "topleft",
      plot.background = element_rect(fill = "white", color = NA)
    )
}

save_plot_all_formats <- function(plot, filename_base, width, height) {
  # SVG/PDF preserve vector points, lines and text; dpi applies only to PNG.
  ggsave(file.path(output_dir, paste0(filename_base, ".svg")),
         plot = plot, device = svglite::svglite,
         width = width, height = height, units = "in", bg = "white")
  ggsave(file.path(output_dir, paste0(filename_base, ".pdf")),
         plot = plot, device = grDevices::pdf,
         width = width, height = height, units = "in", bg = "white",
         useDingbats = FALSE)
  if (requireNamespace("ragg", quietly = TRUE)) {
    ggsave(file.path(output_dir, paste0(filename_base, ".png")),
           plot = plot, device = ragg::agg_png, width = width, height = height,
           units = "in", dpi = 600, bg = "white")
  } else {
    ggsave(file.path(output_dir, paste0(filename_base, ".png")),
           plot = plot, width = width, height = height,
           units = "in", dpi = 600, bg = "white")
  }
}

# Individual plots
for (i in seq_len(nrow(comparisons))) {
  
  life_stage_i <- comparisons$life_stage[i]
  comparison_i <- comparisons$comparison[i]
  
  df_i <- all_results %>%
    filter(life_stage == life_stage_i, comparison == comparison_i)
  
  p <- plot_single_volcano(
    df_i,
    title_text = paste(life_stage_i, "-", comparison_i),
    life_stage_i = life_stage_i,
    comparison_i = comparison_i
  )
  
  file_base <- paste0(
    "volcano_",
    make_safe_name(life_stage_i),
    "_",
    make_safe_name(comparison_i)
  )
  
  save_plot_all_formats(p, file_base, width = 6.5, height = 5)
}

# Combined figures: fixed panel order, automatic letters, consistent formatting.
wt_order <- c("OE vs WT", "M15 vs WT", "M16 vs WT", "M17 vs WT")
mut_oe_order <- c("M15 vs OE", "M16 vs OE", "M17 vs OE")

p_bsf <- make_combined("BSF", wt_order, ncol = 2)
p_bsf_mut <- make_combined("BSF", mut_oe_order, ncol = 3)
p_pcf_wis <- make_combined("PCF", wt_order, ncol = 2)

# Five-panel PCF figure: A-D = WIS comparisons; E = independent BIU KO.
# The final panel is centred below the four WIS panels.
pcf_design <- "AABB\nCCDD\n#EE#"
p_pcf <- make_combined(
  "PCF", c(wt_order, "KO vs 2913Cas9"),
  dataset_labels = c(rep("WIS", 4), "BIU"), design = pcf_design
)
p_pcf_ko <- make_panel("PCF", "KO vs 2913Cas9", "BIU")

save_plot_all_formats(p_bsf, "combined_volcano_BSF_main", 7.2, 7.0)
save_plot_all_formats(p_bsf_mut, "combined_volcano_BSF_mutants_vs_OE", 9.0, 3.8)
save_plot_all_formats(p_pcf, "combined_volcano_PCF_main", 7.2, 10.2)
# Optional separate figures for PCF WIS and BIU, with identical styling.
save_plot_all_formats(p_pcf_wis, "combined_volcano_PCF_WIS", 7.2, 7.0)
save_plot_all_formats(p_pcf_ko, "volcano_PCF_KO_BIU", 4.0, 3.8)

# Record panel-to-comparison mapping for figure captions.
panel_key <- bind_rows(
  tibble(Figure = "BSF_main", Panel = LETTERS[1:4],
         Comparison = wt_order, Dataset = "WIS"),
  tibble(Figure = "BSF_mutants_vs_OE", Panel = LETTERS[1:3],
         Comparison = mut_oe_order, Dataset = "WIS"),
  tibble(Figure = "PCF_main", Panel = LETTERS[1:5],
         Comparison = c(wt_order, "KO vs 2913Cas9"),
         Dataset = c(rep("WIS", 4), "BIU"))
)
write_csv(panel_key, file.path(output_dir, "volcano_panel_key.csv"))

# Overview PDF; use the individual SVG/PDF files for thesis insertion.
grDevices::pdf(file.path(output_dir, "Grumpy_volcano_plots_publication_all.pdf"),
               width = 10, height = 11, onefile = TRUE,
               paper = "special", useDingbats = FALSE)
print(p_bsf)
print(p_bsf_mut)
print(p_pcf)
for (i in seq_len(nrow(comparisons))) {
  print(make_panel(comparisons$life_stage[i], comparisons$comparison[i]))
}
grDevices::dev.off()

message("Done. Output written to: ", output_dir)
