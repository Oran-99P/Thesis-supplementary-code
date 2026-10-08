# Purpose: two-shade version of all 19 pairwise overlap figures (10 PCF,
#   9 BSF), requested by the user 2026-10-06. Same sets, counts, labels and
#   2x2 panel arrangement as 03/04_run_*_comparisons.R; only the fills
#   change so the two gene sets in each panel are distinguishable:
#   comparison A = light shade, comparison B = dark shade, green for UP
#   sets and orange for DOWN sets -- applied the same way in the
#   opposite-direction (reciprocal) panels. The original figures are left
#   untouched; this writes same-named files into a recolored/ subfolder.
# Layout (user request, same day): set names are shown in a color key
#   under each panel instead of inside the diagram, so no name can run
#   past the panel edge or collide with another; counts stay inside
#   their regions.
# Palette choice: muted greens/oranges at alpha09_recolor 0.85. Checked before use:
#   black-label contrast >= 6.7:1 on every fill (incl. the dark shades and
#   the eulerr-mixed overlap colors), and each overlap region differs from
#   both of its parent sets by CIELAB dE >= 17.
# Inputs: LOADED comparison objects (01_load_deg_registry.R).
# Outputs: figures_not_pushed_to_git/{PCF,BSF}/recolored/<original name>.{pdf,png,svg}
# Required packages: as in 00_config.R.
# Usage: /usr/bin/Rscript 04_transcriptomic_overlap/scripts/08_recolor_pairwise.R

if (!exists("SCRIPTS_DIR")) {
  .args <- commandArgs(trailingOnly = FALSE)
  .file <- sub("^--file=", "", grep("^--file=", .args, value = TRUE))
  SCRIPTS_DIR <- if (length(.file) == 1) dirname(normalizePath(.file)) else getwd()
}
if (!exists("pairwise_categories")) source(file.path(SCRIPTS_DIR, "02_overlap_functions.R"))

two_shade <- c(A_UP = "#BFE0BA", B_UP = "#3F8F55",
               A_DOWN = "#F7CFA3", B_DOWN = "#C9772E")

# Same comparisons as 03_run_PCF_comparisons.R / 04_run_BSF_comparisons.R
# (not sourced here: those scripts also rewrite the comparison workbooks
# and original figures).
comparisons <- list(
  PCF = list(
    c("01_OE_vs_KO_BIU",       "PCF_OE_vs_WT",  "PCF_KO_vs_Cas9_BIU"),
    c("02_M15_vs_M16",         "PCF_M15_vs_WT", "PCF_M16_vs_WT"),
    c("03_M15_vs_M17",         "PCF_M15_vs_WT", "PCF_M17_vs_WT"),
    c("04_M16_vs_M17",         "PCF_M16_vs_WT", "PCF_M17_vs_WT"),
    c("05_M15_vs_OE",          "PCF_M15_vs_WT", "PCF_OE_vs_WT"),
    c("06_M16_vs_OE",          "PCF_M16_vs_WT", "PCF_OE_vs_WT"),
    c("07_M17_vs_OE",          "PCF_M17_vs_WT", "PCF_OE_vs_WT"),
    c("08_M15_vs_KO_BIU",      "PCF_M15_vs_WT", "PCF_KO_vs_Cas9_BIU"),
    c("09_M16_vs_KO_BIU",      "PCF_M16_vs_WT", "PCF_KO_vs_Cas9_BIU"),
    c("10_M17_vs_KO_BIU",      "PCF_M17_vs_WT", "PCF_KO_vs_Cas9_BIU")),
  BSF = list(
    c("01_M15vsWT_vs_M16vsWT", "BSF_M15_vs_WT", "BSF_M16_vs_WT"),
    c("02_M15vsWT_vs_M17vsWT", "BSF_M15_vs_WT", "BSF_M17_vs_WT"),
    c("03_M16vsWT_vs_M17vsWT", "BSF_M16_vs_WT", "BSF_M17_vs_WT"),
    c("04_M15vsWT_vs_OEvsWT",  "BSF_M15_vs_WT", "BSF_OE_vs_WT"),
    c("05_M16vsWT_vs_OEvsWT",  "BSF_M16_vs_WT", "BSF_OE_vs_WT"),
    c("06_M17vsWT_vs_OEvsWT",  "BSF_M17_vs_WT", "BSF_OE_vs_WT"),
    c("07_M15vsOE_vs_M16vsOE", "BSF_M15_vs_OE", "BSF_M16_vs_OE"),
    c("08_M15vsOE_vs_M17vsOE", "BSF_M15_vs_OE", "BSF_M17_vs_OE"),
    c("09_M16vsOE_vs_M17vsOE", "BSF_M16_vs_OE", "BSF_M17_vs_OE"))
)

fig_root <- file.path(OUT_ROOT, "figures_not_pushed_to_git")
for (stage in names(comparisons)) {
  out_dir <- file.path(fig_root, stage, "recolored")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  for (cmp in comparisons[[stage]]) {
    # Reuse each original figure's file name (PCF 01's figure is named
    # "01_OE_vs_KO_BIU_validation", not after its comparison folder).
    orig <- list.files(file.path(fig_root, stage),
                       pattern = paste0("^", substr(cmp[1], 1, 3), ".*\\.pdf$"))
    if (length(orig) != 1) stop("Expected one original figure for ", stage, "/", cmp[1])
    name <- sub("\\.pdf$", "", orig)
    labelA <- sub(paste0("^", stage, "_"), "", cmp[2])
    labelB <- sub(paste0("^", stage, "_"), "", cmp[3])
    # eulerr's label placement is randomized; fix the seed so reruns match.
    set.seed(1)
    make_pairwise_figure(LOADED[[cmp[2]]], LOADED[[cmp[3]]], labelA, labelB,
                         file.path(out_dir, name), cols = two_shade, alpha = 0.85,
                         set_labels = "key")
    cat(stage, "recolored:", name, "\n")
  }
}

cat("08_recolor_pairwise.R: 19 two-shade pairwise figures written.\n")
