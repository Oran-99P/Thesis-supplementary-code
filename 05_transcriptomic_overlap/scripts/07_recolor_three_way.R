# Purpose: alternative-color version of the supplementary 3-way
#   M15/M16/M17-vs-WT Venn diagrams (PCF and BSF; UP, DOWN), requested by
#   the user 2026-10-06. Same sets, same area-proportional eulerr fit as
#   05_supplementary_three_way_figures.R; only the fill colors change, and
#   the title is drawn in its own reserved row so it is no longer clipped
#   at the top edge (as it is in the original UP figure). Set names are in
#   a color key and counts are kept inside their regions or called out
#   (see draw_three_set_panel() in 02_overlap_functions.R). The original
#   figures are left untouched; this writes new "_recolored" files.
# Inputs: LOADED$<stage>_M15/M16/M17_vs_WT (01_load_deg_registry.R).
# Outputs: figures_not_pushed_to_git/{PCF,BSF}/recolored/
#   00_supplementary_3way_M15_M16_M17_vs_WT_{UP,DOWN}_recolored.{pdf,png,svg}
# Required packages: as in 00_config.R.
# Usage: /usr/bin/Rscript 04_transcriptomic_overlap/scripts/07_recolor_three_way.R

if (!exists("SCRIPTS_DIR")) {
  .args <- commandArgs(trailingOnly = FALSE)
  .file <- sub("^--file=", "", grep("^--file=", .args, value = TRUE))
  SCRIPTS_DIR <- if (length(.file) == 1) dirname(normalizePath(.file)) else getwd()
}
if (!exists("pairwise_categories")) source(file.path(SCRIPTS_DIR, "02_overlap_functions.R"))

# Okabe-Ito colors not used by the original version (blue/orange/green)
# and distinct from COL_UP/COL_DOWN used in the pairwise figures.
recolor <- c(M15 = "#CC79A7", M16 = "#56B4E9", M17 = "#F0E442")
for (stage in c("PCF", "BSF")) {
out_dir <- file.path(OUT_ROOT, "figures_not_pushed_to_git", stage, "recolored")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

for (direction in c("UP", "DOWN")) {
  setA <- LOADED[[paste0(stage, "_M15_vs_WT")]][[direction]]$.norm_gene
  setB <- LOADED[[paste0(stage, "_M16_vs_WT")]][[direction]]$.norm_gene
  setC <- LOADED[[paste0(stage, "_M17_vs_WT")]][[direction]]$.norm_gene
  abc <- intersect(intersect(setA, setB), setC)
  ab  <- setdiff(intersect(setA, setB), setC)
  ac  <- setdiff(intersect(setA, setC), setB)
  bc  <- setdiff(intersect(setB, setC), setA)
  counts <- c(M15 = length(setdiff(setA, union(setB, setC))),
              M16 = length(setdiff(setB, union(setA, setC))),
              M17 = length(setdiff(setC, union(setA, setB))),
              "M15&M16" = length(ab), "M15&M17" = length(ac),
              "M16&M17" = length(bc), "M15&M16&M17" = length(abc))
  title <- wrap_title(paste0(stage, " M15/M16/M17 vs WT: ", direction,
                             " genes (supplementary, non-pairwise)"), width_chars = 45)
  # Layout (user request, same day as the recolor): drawn with
  # draw_three_set_panel() -- set names in a key under the diagram,
  # counts inside their regions or called out, so nothing is clipped or
  # overlapping. Circle positions are eulerr's seeded fit, as before.
  render <- function() {
    grid.newpage()
    pushViewport(viewport(width = 0.95, height = 0.96))
    draw_three_set_panel(counts, recolor, alpha = 0.7, title = title)
    popViewport()
  }
  base <- file.path(out_dir, paste0("00_supplementary_3way_M15_M16_M17_vs_WT_", direction, "_recolored"))
  pdf(paste0(base, ".pdf"), width = 6.5, height = 6.2); render(); dev.off()
  png(paste0(base, ".png"), width = 6.5, height = 6.2, units = "in", res = 300); render(); dev.off()
  svg(paste0(base, ".svg"), width = 6.5, height = 6.2); render(); dev.off()
  cat(stage, " ", direction, ": ", paste(names(counts), counts, sep = "=", collapse = " "), "\n", sep = "")
}
}

cat("07_recolor_three_way.R: recolored PCF and BSF 3-way figures written.\n")
