# Purpose: Dot-matrix figure of the Briggs (2021) stumpy/slender enrichment
#   results (script 02), in the same style as the earlier curated-marker
#   figure (point size = -log10 FDR, fill = UP/DOWN, faded if FDR >= 0.05,
#   Okabe-Ito colours).
# Inputs: DB/Briggs2021_hypergeometric_enrichment_BSF.xlsx
# Outputs: figures/Briggs2021_stumpy_slender_enrichment.{pdf,png,svg}
#   figures/Briggs2021_cluster_enrichment.{pdf,png,svg} (supplementary)
# Required packages: readxl, ggplot2, dplyr
# Usage: Rscript 03_plot_enrichment.R (from scripts/)

suppressPackageStartupMessages({
  library(readxl)
  library(ggplot2)
  library(dplyr)
})

if (!exists("read_gene_set")) source("00_config_and_utils.R")

COL_UP   <- "#009E73"
COL_DOWN <- "#D55E00"
COMPARISON_LEVELS <- BSF_REGISTRY$Comparison

plot_dots <- function(df, y_col, y_levels, y_label, base, height) {
  df <- df %>% mutate(
    Comparison = factor(Comparison, levels = COMPARISON_LEVELS),
    Direction  = factor(Direction, levels = c("UP", "DOWN")),
    y = factor(.data[[y_col]], levels = y_levels),
    neg_log10_FDR = -log10(pmax(FDR, 1e-12)),
    Significant = FDR < 0.05)
  p <- ggplot(df, aes(x = Comparison, y = y)) +
    geom_point(aes(size = neg_log10_FDR, fill = Direction, alpha = Significant), shape = 21, color = "black") +
    scale_fill_manual(values = c(UP = COL_UP, DOWN = COL_DOWN), name = "Direction") +
    scale_alpha_manual(values = c(`TRUE` = 0.95, `FALSE` = 0.25), guide = "none") +
    scale_size_continuous(name = expression(-log[10](FDR)), range = c(1, 10)) +
    facet_wrap(~Direction, nrow = 1) +
    labs(x = "BSF comparison", y = y_label) +
    theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.minor = element_blank())
  ggsave(file.path(FIGURE_DIR, paste0(base, ".pdf")), p, width = 9, height = height)
  ggsave(file.path(FIGURE_DIR, paste0(base, ".png")), p, width = 9, height = height, dpi = 300)
  grDevices::svg(file.path(FIGURE_DIR, paste0(base, ".svg")), width = 9, height = height)
  print(p)
  invisible(dev.off())
  cat("Saved", base, "(.pdf/.png/.svg)\n")
}

primary <- read_excel(ENRICHMENT_FILE, sheet = "Enrichment_results")
stopifnot(nrow(primary) == 28)
plot_dots(primary, "Marker_set", c("Stumpy", "Slender"),
          "Briggs et al. (2021) marker set", "Briggs2021_stumpy_slender_enrichment", 3.6)

by_cluster <- read_excel(ENRICHMENT_FILE, sheet = "Enrichment_by_cluster")
stopifnot(nrow(by_cluster) == 56)
plot_dots(by_cluster, "Cluster", c("Stumpy B", "Stumpy A", "Slender B", "Slender A"),
          "Briggs et al. (2021) cluster", "Briggs2021_cluster_enrichment", 4.4)
