# Purpose: heatmap view of the cross-stage (PCF vs BSF) directional-overlap
#   counts, requested by the user 2026-10-08. Same 4 x 4 matrix as the
#   heatmap made by the earlier pipeline's 02_cross_stage_overlap.R
#   (thesis/04_transcriptomic_overlap/figures/
#   Figure_4_4_1_cross_stage_directional_overlap), rebuilt here on this
#   pipeline's own registry/helpers and recolored: white -> purple
#   sequential fill (replacing the old white -> blue), with cell labels
#   switched to white on dark cells so every count stays readable.
#   Counts are recomputed from the DE inputs (not read from a workbook)
#   and then asserted equal to the Overview sheet of
#   07_cross_stage_PCF_BSF.R's workbook, so the figure cannot drift from
#   the delivered table. KO is excluded: no corresponding BSF KO exists.
# Inputs: LOADED comparison objects (01_load_deg_registry.R), plus
#   comparisons/cross_stage/PCF_vs_BSF_cross_stage_overlap.xlsx (check only).
# Outputs:
#   figures_not_pushed_to_git/cross_stage/PCF_vs_BSF_cross_stage_heatmap.{pdf,png,svg}
# Required packages: as in 00_config.R, plus ggplot2.
# Usage: /usr/bin/Rscript 04_transcriptomic_overlap/scripts/10_cross_stage_heatmap.R

if (!exists("SCRIPTS_DIR")) {
  .args <- commandArgs(trailingOnly = FALSE)
  .file <- sub("^--file=", "", grep("^--file=", .args, value = TRUE))
  SCRIPTS_DIR <- if (length(.file) == 1) dirname(normalizePath(.file)) else getwd()
}
if (!exists("pairwise_categories")) source(file.path(SCRIPTS_DIR, "02_overlap_functions.R"))
suppressPackageStartupMessages({ library(ggplot2); library(readxl) })

perturbations <- c(OE = "OE_vs_WT", M15 = "M15_vs_WT", M16 = "M16_vs_WT", M17 = "M17_vs_WT")
categories <- c(UP_in_both            = "PCF UP & BSF UP",
                DOWN_in_both          = "PCF DOWN & BSF DOWN",
                UP_in_A_and_DOWN_in_B = "PCF UP & BSF DOWN",
                DOWN_in_A_and_UP_in_B = "PCF DOWN & BSF UP")
heat_cols <- c("#FFFFFF", "#BCBDDC", "#54278F")   # white -> lavender -> deep purple

out_dir_fig <- file.path(OUT_ROOT, "figures_not_pushed_to_git", "cross_stage")
dir.create(out_dir_fig, showWarnings = FALSE, recursive = TRUE)

plot_rows <- list()
for (lab in names(perturbations)) {
  cats <- pairwise_categories(LOADED[[paste0("PCF_", perturbations[[lab]])]],
                              LOADED[[paste0("BSF_", perturbations[[lab]])]])
  plot_rows[[lab]] <- data.frame(Perturbation = lab,
                                 Key = names(categories),
                                 Count = vapply(cats[names(categories)], length, integer(1)),
                                 stringsAsFactors = FALSE)
}
plot_df <- do.call(rbind, plot_rows)
rownames(plot_df) <- NULL

# Consistency check against the delivered cross-stage workbook.
wb_path <- file.path(COMPARISONS_DIR, "cross_stage", "PCF_vs_BSF_cross_stage_overlap.xlsx")
overview <- as.data.frame(read_excel(wb_path, sheet = "Overview"))
wb_cols <- c(UP_in_both = "UP_in_both", DOWN_in_both = "DOWN_in_both",
             UP_in_A_and_DOWN_in_B = "UP_PCF_DOWN_BSF", DOWN_in_A_and_UP_in_B = "DOWN_PCF_UP_BSF")
for (i in seq_len(nrow(plot_df))) {
  wb_row <- overview[overview$Perturbation == gsub("_", " ", perturbations[[plot_df$Perturbation[i]]]), ]
  if (nrow(wb_row) != 1) stop("Perturbation ", plot_df$Perturbation[i], " not found once in ", wb_path)
  wb_n <- wb_row[[wb_cols[[plot_df$Key[i]]]]]
  if (wb_n != plot_df$Count[i]) {
    stop(sprintf("%s / %s: recomputed %d but workbook has %d",
                 plot_df$Perturbation[i], plot_df$Key[i], plot_df$Count[i], wb_n))
  }
}
cat("All", nrow(plot_df), "heatmap cells match the Overview sheet of", basename(wb_path), "\n")

plot_df$Perturbation <- factor(plot_df$Perturbation, levels = names(perturbations))
plot_df$Category <- factor(categories[plot_df$Key], levels = rev(categories))
max_n <- max(plot_df$Count)
plot_df$label_col <- ifelse(plot_df$Count > 0.55 * max_n, "white", "black")

p <- ggplot(plot_df, aes(x = Perturbation, y = Category, fill = Count)) +
  geom_tile(color = "grey55", linewidth = 0.5) +
  geom_text(aes(label = Count, color = label_col), size = 4.2) +
  scale_color_identity() +
  scale_fill_gradientn(colors = heat_cols, limits = c(0, max_n),
                       breaks = pretty(c(0, max_n)), name = "Shared\ngenes") +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0), position = "right") +
  labs(title = "Directional overlap: PCF vs BSF", x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        panel.grid = element_blank(),
        axis.text = element_text(color = "black"),
        axis.text.y.right = element_text(hjust = 0),
        legend.position = "left",
        legend.title = element_text(size = 10))

save_plot_triplet(p, file.path(out_dir_fig, "PCF_vs_BSF_cross_stage_heatmap"), width = 6.5, height = 4)

cat("Wrote:", file.path(out_dir_fig, "PCF_vs_BSF_cross_stage_heatmap.{pdf,png,svg}"), "\n")
cat("10_cross_stage_heatmap.R: cross-stage heatmap complete.\n")
