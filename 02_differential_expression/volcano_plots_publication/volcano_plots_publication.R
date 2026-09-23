# =========================================================
# Publication-ready volcano plots from DESeq2 result files
# Grumpy thesis - PCF and BSF
# =========================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(tibble)
  library(purrr)
  library(stringr)
  library(svglite)
})

# ---------- Parameters ----------
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) == 1) {
  dirname(normalizePath(sub("^--file=", "", file_arg)))
} else {
  getwd()
}
repo_dir <- normalizePath(file.path(script_dir, "..", ".."), mustWork = FALSE)
base_dir <- file.path(repo_dir, "02_differential_expression")

padj_cutoff <- 0.05
fc_cutoff <- 1.5
log2fc_cutoff <- log2(fc_cutoff)

output_dir <- file.path(base_dir, "volcano_plots_publication")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---------- Colors: colorblind-friendly / publication style ----------
cols <- c(
  "Upregulated" = "#D55E00",
  "Downregulated" = "#0072B2",
  "Not significant" = "grey82",
  "snoGrumpy" = "#009E73"
)

# ---------- Folder structure ----------
comparisons <- tribble(
  ~life_stage, ~comparison, ~folder,
  
  "PCF", "OE vs WT",        file.path(base_dir, "PCF", "OE vs WT"),
  "PCF", "KO vs 2913Cas9", file.path(base_dir, "PCF", "KO vs 2913Cas9"),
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

# ---------- Find the full DESeq2 CSV in each folder ----------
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

manual_counts <- tribble(
  ~life_stage, ~comparison, ~Up, ~Down, ~Total_DE,
  
  "PCF", "OE vs WT",        9,   65,  74,
  "PCF", "KO vs 2913Cas9", 40,  6,   46,
  "PCF", "M15 vs WT",      29,  42,  71,
  "PCF", "M16 vs WT",      13,  16,  29,
  "PCF", "M17 vs WT",      82,  6,   88,
  
  "BSF", "OE vs WT",       662, 27,  689,
  "BSF", "M15 vs WT",      808, 111, 919,
  "BSF", "M16 vs WT",      334, 44,  378,
  "BSF", "M17 vs WT",      512, 39,  551,
  "BSF", "M15 vs OE",      196, 160, 356,
  "BSF", "M16 vs OE",      22,  387, 409,
  "BSF", "M17 vs OE",      3,   47,  50
)

print(comparisons %>% select(life_stage, comparison, file))

# ---------- Read and classify DESeq2 results ----------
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
  

# ---------- Summary table ----------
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

summary_table <- manual_counts %>%
  arrange(life_stage, comparison)

write_csv(
  summary_table,
  file.path(output_dir, "DESeq2_volcano_summary_counts_MANUAL.csv")
)

print(summary_table)


# ---------- Plot functions ----------
make_safe_name <- function(x) {
  x %>%
    str_replace_all("2913Cas9", "2913Cas9") %>%
    str_replace_all("[ /]+", "_") %>%
    str_replace_all("[^A-Za-z0-9_\\-]", "")
}

volcano_theme <- function(base_size = 12) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 2),
      plot.subtitle = element_text(size = base_size - 1, color = "black"),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(color = "black"),
      legend.position = "top",
      legend.title = element_blank(),
      legend.key = element_blank(),
      strip.background = element_rect(fill = "grey95", color = "grey70"),
      strip.text = element_text(face = "bold"),
      panel.grid = element_blank()
    )
}

plot_single_volcano <- function(df, title_text, life_stage_i, comparison_i) {
  
  counts <- manual_counts %>%
    filter(life_stage == life_stage_i, comparison == comparison_i)
  
  if (nrow(counts) != 1) {
    stop("Manual counts not found for: ", life_stage_i, " - ", comparison_i)
  }
  
  label_text <- paste0(
    "Up: ", counts$Up,
    "\nDown: ", counts$Down,
    "\nTotal DE: ", counts$Total_DE
  )
  
  x_range <- range(df$log2FoldChange, na.rm = TRUE)
  y_range <- range(df$neglog10_padj, na.rm = TRUE)
  
  ggplot(df, aes(x = log2FoldChange, y = neglog10_padj)) +
    geom_point(
      data = df %>% filter(category == "Not significant"),
      color = cols["Not significant"],
      size = 1.2,
      alpha = 0.65
    ) +
    geom_point(
      data = df %>% filter(category == "Upregulated"),
      color = cols["Upregulated"],
      size = 1.45,
      alpha = 0.85
    ) +
    geom_point(
      data = df %>% filter(category == "Downregulated"),
      color = cols["Downregulated"],
      size = 1.45,
      alpha = 0.85
    ) +
    geom_point(
      data = df %>% filter(is_snoGrumpy),
      shape = 23,
      fill = cols["snoGrumpy"],
      color = "black",
      size = 4.8,
      stroke = 0.6
    ) +
    geom_vline(
      xintercept = c(-log2fc_cutoff, log2fc_cutoff),
      linetype = "dashed",
      color = "grey45",
      linewidth = 0.35
    ) +
    geom_hline(
      yintercept = -log10(padj_cutoff),
      linetype = "dashed",
      color = "grey45",
      linewidth = 0.35
    ) +
    annotate(
      "label",
      x = x_range[1] + 0.03 * diff(x_range),
      y = y_range[2] - 0.08 * diff(y_range),
      label = label_text,
      hjust = 0,
      vjust = 1,
      size = 3.4,
      label.size = 0.25,
      fill = "white"
    ) +
    labs(
      title = title_text,
      x = "log2 fold change",
      y = expression(-log[10]("adjusted p-value"))
    ) +
    volcano_theme()
}

plot_combined_volcano <- function(df, title_text) {
  
  ggplot(df, aes(x = log2FoldChange, y = neglog10_padj)) +
    geom_point(
      data = df %>% filter(category == "Not significant"),
      color = cols["Not significant"],
      size = 1.0,
      alpha = 0.6
    ) +
    geom_point(
      data = df %>% filter(category == "Upregulated"),
      color = cols["Upregulated"],
      size = 1.2,
      alpha = 0.85
    ) +
    geom_point(
      data = df %>% filter(category == "Downregulated"),
      color = cols["Downregulated"],
      size = 1.2,
      alpha = 0.85
    ) +
    geom_point(
      data = df %>% filter(is_snoGrumpy),
      shape = 23,
      fill = cols["snoGrumpy"],
      color = "black",
      size = 3.8,
      stroke = 0.55
    ) +
    facet_wrap(~comparison, scales = "free") +
    geom_vline(
      xintercept = c(-log2fc_cutoff, log2fc_cutoff),
      linetype = "dashed",
      color = "grey45",
      linewidth = 0.3
    ) +
    geom_hline(
      yintercept = -log10(padj_cutoff),
      linetype = "dashed",
      color = "grey45",
      linewidth = 0.3
    ) +
    labs(
      title = title_text,
      x = "log2 fold change",
      y = expression(-log[10]("adjusted p-value"))
    ) +
    volcano_theme()
}

save_plot_all_formats <- function(plot, filename_base, width, height) {
  
  ggsave(
    filename = file.path(output_dir, paste0(filename_base, ".png")),
    plot = plot,
    width = width,
    height = height,
    dpi = 300
  )
  
  ggsave(
    filename = file.path(output_dir, paste0(filename_base, ".pdf")),
    plot = plot,
    width = width,
    height = height
  )
  
  ggsave(
    filename = file.path(output_dir, paste0(filename_base, ".svg")),
    plot = plot,
    width = width,
    height = height
  )
}

# ---------- Individual plots ----------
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

# ---------- Combined main-text plots ----------
pcf_main <- all_results %>%
  filter(life_stage == "PCF", comparison %in% c(
    "OE vs WT",
    "M15 vs WT",
    "M16 vs WT",
    "M17 vs WT",
    "KO vs 2913Cas9")
    )

bsf_main <- all_results %>%
  filter(life_stage == "BSF", comparison %in% c("OE vs WT", "M15 vs WT", "M16 vs WT", "M17 vs WT"))

bsf_mut_vs_oe <- all_results %>%
  filter(life_stage == "BSF", comparison %in% c("M15 vs OE", "M16 vs OE", "M17 vs OE"))

p_pcf <- plot_combined_volcano(pcf_main, "PCF - OE and Grumpy mutants")
p_bsf <- plot_combined_volcano(bsf_main, "BSF - OE and Grumpy mutants")
p_bsf_mut <- plot_combined_volcano(bsf_mut_vs_oe, "BSF - Grumpy mutants relative to OE")

save_plot_all_formats(p_pcf, "combined_volcano_PCF_main", width = 10, height = 7)
save_plot_all_formats(p_bsf, "combined_volcano_BSF_main", width = 10, height = 7)
save_plot_all_formats(p_bsf_mut, "combined_volcano_BSF_mutants_vs_OE", width = 9, height = 5.5)

# ---------- Combined PDF containing all plots ----------
pdf(file.path(output_dir, "Grumpy_volcano_plots_publication_all.pdf"), width = 10, height = 7)
print(p_pcf)
print(p_bsf)
print(p_bsf_mut)

for (i in seq_len(nrow(comparisons))) {
  df_i <- all_results %>%
    filter(
      life_stage == comparisons$life_stage[i],
      comparison == comparisons$comparison[i]
    )
  
  print(plot_single_volcano(
    df_i,
    title_text = paste(comparisons$life_stage[i], "-", comparisons$comparison[i]),
    life_stage_i = comparisons$life_stage[i],
    comparison_i = comparisons$comparison[i]
  ))
}

dev.off()

message("Done. Output written to: ", output_dir)