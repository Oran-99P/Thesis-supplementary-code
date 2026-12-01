# =========================================================
# Transcriptome-proteome directional categories by stage
#
# Internal working script.
#
# Selection:
#   RNA adjusted P value <= 0.05
#   Available RNA and protein log2 fold changes
#   Non-zero RNA and protein log2 fold changes
#
# No protein-level significance threshold is applied.
#
# Outputs:
#   BSF RNA vs PCF protein: PNG + PDF
#   PCF RNA vs PCF protein: PNG + PDF
# =========================================================

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(ggplot2)
})

# ---------------------------------------------------------
# Paths
# ---------------------------------------------------------

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) != 1) stop("Run this script with Rscript.")
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg)))
BASE_DIR <- normalizePath(file.path(script_dir, ".."))

BSF_FILE <- file.path(
  BASE_DIR,
  "Results",
  "BSF_OE_M15_M16_M17_WITH_PROTEOME.xlsx"
)

PCF_FILE <- file.path(
  BASE_DIR,
  "Results",
  "PCF_BIU_KO_WIS_OE_M15_M16_M17_WITH_PROTEOME.xlsx"
)

OUT_DIR <- file.path(BASE_DIR, "figures")

for (path in c(BSF_FILE, PCF_FILE)) {
  if (!file.exists(path)) {
    stop("Input file not found: ", path)
  }
}

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------
# Settings
# ---------------------------------------------------------

PADJ_THRESHOLD <- 0.05

LINE_LEVELS <- c("OE", "M15", "M16", "M17")

CATEGORY_LEVELS <- c(
  "RNA↑ Protein↑",
  "RNA↓ Protein↓",
  "RNA↑ Protein↓",
  "RNA↓ Protein↑"
)

# Same category colours as the integrated Excel tables
CATEGORY_COLORS <- c(
  "RNA↑ Protein↑" = "#99FF99",
  "RNA↓ Protein↓" = "#FF9999",
  "RNA↑ Protein↓" = "#FFCCFF",
  "RNA↓ Protein↑" = "#BDD6EE"
)

# ---------------------------------------------------------
# Read tables
# ---------------------------------------------------------

read_integrated_table <- function(path) {
  
  df <- as.data.frame(
    read_excel(path, sheet = 1),
    stringsAsFactors = FALSE
  )
  
  # Standardize whitespace in column names
  names(df) <- trimws(gsub("\\s+", " ", names(df)))
  
  if (!"gene" %in% names(df)) {
    stop("Missing 'gene' column in: ", path)
  }
  
  df$gene <- trimws(as.character(df$gene))
  
  if (any(is.na(df$gene) | df$gene == "")) {
    stop("Missing gene identifiers in: ", path)
  }
  
  if (anyDuplicated(df$gene)) {
    stop(
      "Duplicate gene identifiers in: ", path,
      "\nResolve these before counting genes."
    )
  }
  
  df
}

bsf <- read_integrated_table(BSF_FILE)
pcf <- read_integrated_table(PCF_FILE)

# ---------------------------------------------------------
# Classify one comparison
# ---------------------------------------------------------

classify_comparison <- function(
    df, stage, line, rna_col, padj_col, prot_col) {
  
  required_cols <- c("gene", rna_col, padj_col, prot_col)
  missing_cols <- setdiff(required_cols, names(df))
  
  if (length(missing_cols) > 0) {
    stop(
      stage, " ", line, ": missing columns: ",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  to_numeric <- function(x, column_name) {
    
    converted <- suppressWarnings(as.numeric(x))
    
    invalid <- !is.na(x) &
      trimws(as.character(x)) != "" &
      is.na(converted)
    
    if (any(invalid)) {
      stop(
        stage, " ", line,
        ": non-numeric values in ", column_name
      )
    }
    
    converted
  }
  
  selected <- data.frame(
    gene = df$gene,
    RNA = to_numeric(df[[rna_col]], rna_col),
    padj = to_numeric(df[[padj_col]], padj_col),
    Protein = to_numeric(df[[prot_col]], prot_col)
  ) %>%
    filter(
      is.finite(padj),
      padj <= PADJ_THRESHOLD,
      is.finite(RNA),
      is.finite(Protein)
    )
  
  zero_protein <- sum(selected$Protein == 0)
  
  zero_rna <- sum(
    selected$RNA == 0 & selected$Protein != 0
  )
  
  selected <- selected %>%
    filter(RNA != 0, Protein != 0) %>%
    mutate(
      Category = case_when(
        RNA > 0 & Protein > 0 ~ "RNA↑ Protein↑",
        RNA < 0 & Protein < 0 ~ "RNA↓ Protein↓",
        RNA > 0 & Protein < 0 ~ "RNA↑ Protein↓",
        RNA < 0 & Protein > 0 ~ "RNA↓ Protein↑"
      )
    )
  
  total <- nrow(selected)
  
  if (total == 0) {
    stop("No eligible genes for ", stage, " ", line)
  }
  
  category_counts <- table(
    factor(selected$Category, levels = CATEGORY_LEVELS)
  )
  
  counts <- as.integer(category_counts)
  
  stopifnot(sum(counts) == total)
  
  message(
    stage, " ", line,
    ": genes compared = ", total,
    "; excluded protein log2FC = 0: ", zero_protein,
    "; excluded RNA log2FC = 0: ", zero_rna
  )
  
  data.frame(
    Stage = stage,
    Line = line,
    Category = CATEGORY_LEVELS,
    Count = counts,
    Total = total,
    Percent = 100 * counts / total
  )
}

# ---------------------------------------------------------
# Summarize BSF and PCF comparisons
# ---------------------------------------------------------

results <- list()

for (line in LINE_LEVELS) {
  
  results[[paste0("BSF_", line)]] <- classify_comparison(
    df = bsf,
    stage = "BSF",
    line = line,
    rna_col = paste0(line, "_log2FoldChange"),
    padj_col = paste0(line, "_padj"),
    prot_col = paste0(line, "_prot_log2fc_matched")
  )
  
  results[[paste0("PCF_", line)]] <- classify_comparison(
    df = pcf,
    stage = "PCF",
    line = line,
    rna_col = paste0(line, "_WIS log2FoldChange"),
    padj_col = paste0(line, "_WIS padj"),
    prot_col = paste0(line, "_prot_log2fc_matched")
  )
}

plot_data <- bind_rows(results) %>%
  mutate(
    Line = factor(Line, levels = LINE_LEVELS),
    Category = factor(Category, levels = CATEGORY_LEVELS),
    Label = sprintf("%.1f%%", Percent)
  )

# Print counts and percentages for inspection
print(
  plot_data %>%
    mutate(Percent = round(Percent, 1)) %>%
    arrange(Stage, Line, Category),
  row.names = FALSE
)

# ---------------------------------------------------------
# Create one figure per stage
# ---------------------------------------------------------

make_category_plot <- function(stage) {
  
  stage_data <- plot_data %>%
    filter(Stage == stage)
  
  totals_data <- stage_data %>%
    distinct(Line, Total)
  
  plot_title <- if (stage == "BSF") {
    "BSF RNA vs. PCF protein"
  } else {
    "PCF RNA vs. PCF protein"
  }
  
  ggplot(
    stage_data,
    aes(x = Line, y = Percent, fill = Category)
  ) +
    geom_col(
      width = 0.65,
      colour = "black",
      linewidth = 0.25,
      position = position_stack(reverse = TRUE)
    ) +
    geom_text(
      aes(label = Label),
      position = position_stack(
        vjust = 0.5,
        reverse = TRUE
      ),
      size = 3.5,
      colour = "black"
    ) +
    geom_text(
      data = totals_data,
      aes(
        x = Line,
        y = 104,
        label = paste0(
          "n = ",
          format(Total, big.mark = ",", trim = TRUE)
        )
      ),
      inherit.aes = FALSE,
      size = 3.5
    ) +
    scale_fill_manual(
      values = CATEGORY_COLORS,
      breaks = CATEGORY_LEVELS,
      drop = FALSE,
      name = NULL
    ) +
    scale_y_continuous(
      breaks = seq(0, 100, 25),
      labels = function(x) paste0(x, "%"),
      expand = expansion(mult = c(0, 0))
    ) +
    coord_cartesian(ylim = c(0, 109)) +
    labs(
      x = NULL,
      y = "Genes compared (%)",
      title = plot_title
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(colour = "black"),
      legend.position = "bottom",
      plot.title = element_text(hjust = 0.5),
      plot.margin = margin(10, 10, 10, 10)
    ) +
    guides(
      fill = guide_legend(nrow = 2, byrow = TRUE)
    )
}

# ---------------------------------------------------------
# Save PNG and PDF
# ---------------------------------------------------------

for (stage in c("BSF", "PCF")) {
  
  p <- make_category_plot(stage)
  
  filename <- paste0(
    "Figure_", stage,
    "_Transcriptome_Proteome_Directional_Categories"
  )
  
  png_path <- file.path(
    OUT_DIR, paste0(filename, ".png")
  )
  
  pdf_path <- file.path(
    OUT_DIR, paste0(filename, ".pdf")
  )
  
  # Cairo preserves the arrow characters when supported.
  if (capabilities("cairo")) {
    
    ggsave(
      filename = pdf_path,
      plot = p,
      width = 6.5,
      height = 5.5,
      device = grDevices::cairo_pdf,
      bg = "white"
    )
    
    ggsave(
      filename = png_path,
      plot = p,
      width = 6.5,
      height = 5.5,
      dpi = 300,
      device = "png",
      type = "cairo",
      bg = "white"
    )
    
  } else {
    
    # ASCII legend labels for devices without Cairo support
    fallback_labels <- c(
      "RNA up / Protein up",
      "RNA down / Protein down",
      "RNA up / Protein down",
      "RNA down / Protein up"
    )
    
    p <- p +
      scale_fill_manual(
        values = CATEGORY_COLORS,
        breaks = CATEGORY_LEVELS,
        labels = fallback_labels,
        drop = FALSE,
        name = NULL
      )
    
    ggsave(
      filename = pdf_path,
      plot = p,
      width = 6.5,
      height = 5.5,
      device = "pdf",
      bg = "white"
    )
    
    ggsave(
      filename = png_path,
      plot = p,
      width = 6.5,
      height = 5.5,
      dpi = 300,
      device = "png",
      bg = "white"
    )
  }
  
  message("Saved: ", png_path)
  message("Saved: ", pdf_path)
}

message("Finished. Figures saved in: ", OUT_DIR)