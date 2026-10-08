# Purpose: Plot the hypergeometric stumpy/slender marker enrichment
#   results (script 03) as a dot-matrix figure, following the same
#   visual convention used for GO enrichment elsewhere in this thesis
#   (point size = statistical support, fill = Up/Down direction,
#   colour-blind-friendly Okabe-Ito palette).
# Inputs: $LIFESTAGE_OUTPUT_DIR/hypergeometric_lifestage_enrichment_v1.xlsx
#   (sheet "Enrichment_results"; override with $LIFESTAGE_ENRICHMENT_INPUT)
# Outputs: $LIFESTAGE_FIGURE_DIR/Figure_4_4_4_stumpy_slender_enrichment.{pdf,png,svg}
# Required packages: readxl, ggplot2, dplyr
# Usage: run from within this directory: Rscript 05_plot_lifestage_enrichment.R

suppressPackageStartupMessages({
  library(readxl)
  library(ggplot2)
  library(dplyr)
})

if (!exists("read_gene_set")) source("00_config_and_utils.R")

COL_UP   <- "#009E73"
COL_DOWN <- "#D55E00"

ENRICHMENT_INPUT <- get_config("LIFESTAGE_ENRICHMENT_INPUT",
                                default = file.path(OUTPUT_DIR, "hypergeometric_lifestage_enrichment_v1.xlsx"))
require_sheet(ENRICHMENT_INPUT, "Enrichment_results")
df <- read_excel(ENRICHMENT_INPUT, sheet = "Enrichment_results")
require_columns(df, c("Comparison", "Direction", "Marker_set", "FDR"), "Enrichment_results sheet")

df <- df %>%
  mutate(
    Comparison = factor(Comparison, levels = c("OE vs WT","M15 vs WT","M16 vs WT","M17 vs WT",
                                                 "M15 vs OE","M16 vs OE","M17 vs OE")),
    Direction  = factor(Direction, levels = c("UP","DOWN")),
    Marker_set = factor(Marker_set, levels = c("Stumpy","Slender")),
    neg_log10_FDR = -log10(pmax(FDR, 1e-12)),
    Significant = FDR < 0.05
  )

if (nrow(df) != 28) {
  stop("Expected 28 enrichment test rows, got ", nrow(df), call. = FALSE)
}
cat("Rows plotted:", nrow(df), "| significant (FDR<0.05):", sum(df$Significant), "\n")

p <- ggplot(df, aes(x = Comparison, y = Marker_set)) +
  geom_point(aes(size = neg_log10_FDR, fill = Direction, alpha = Significant),
             shape = 21, color = "black") +
  scale_fill_manual(values = c(UP = COL_UP, DOWN = COL_DOWN), name = "Direction") +
  scale_alpha_manual(values = c(`TRUE` = 0.95, `FALSE` = 0.25), guide = "none") +
  scale_size_continuous(name = expression(-log[10](FDR)), range = c(1, 10)) +
  facet_wrap(~Direction, nrow = 1) +
  labs(x = "BSF comparison", y = "Marker set") +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.minor = element_blank()
  )

base <- "Figure_4_4_4_stumpy_slender_enrichment"
ggsave(file.path(FIGURE_DIR, paste0(base, ".pdf")), p, width = 9, height = 3.6)
ggsave(file.path(FIGURE_DIR, paste0(base, ".png")), p, width = 9, height = 3.6, dpi = 300)
grDevices::svg(file.path(FIGURE_DIR, paste0(base, ".svg")), width = 9, height = 3.6)
print(p)
dev.off()

cat("Saved", base, "(.pdf/.png/.svg)\n")
