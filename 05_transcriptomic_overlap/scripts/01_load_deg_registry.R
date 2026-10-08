# Purpose: registry of every DEG signature used by this pipeline, and the
#   loaded, validated, normalized comparison objects built from it.
# Inputs: UP/DOWN .xlsx files under DEG_ROOT/{BSF,PCF}/<contrast>/, as
#   defined in DEG_REGISTRY below. The PCF KO row points at BIU/ only --
#   the WIS-era KO dataset must never be used.
# Outputs: none written to disk. Defines DEG_REGISTRY and LOADED (list of
#   comparison objects keyed by the names in DEG_REGISTRY).
# Required packages: readxl (via 00_config.R).
# Usage: source("01_load_deg_registry.R") after 00_config.R.

if (!exists("SCRIPTS_DIR")) {
  .args <- commandArgs(trailingOnly = FALSE)
  .file <- sub("^--file=", "", grep("^--file=", .args, value = TRUE))
  SCRIPTS_DIR <- if (length(.file) == 1) dirname(normalizePath(.file)) else getwd()
}
if (!exists("DEG_ROOT")) source(file.path(SCRIPTS_DIR, "00_config.R"))

DEG_REGISTRY <- list(
  PCF_OE_vs_WT  = list(
    up   = file.path(DEG_ROOT, "PCF", "OE vs WT", "Dec2025_OE_vs_WT-results_UP_with_annotations.xlsx"),
    down = file.path(DEG_ROOT, "PCF", "OE vs WT", "Dec2025_OE_vs_WT-results_DOWN_with_annotations.xlsx")
  ),
  PCF_M15_vs_WT = list(
    up   = file.path(DEG_ROOT, "PCF", "M15 vs WT", "OE_mut15_vs_WT_UP_with_annotations.xlsx"),
    down = file.path(DEG_ROOT, "PCF", "M15 vs WT", "OE_mut15_vs_WT_DOWN_with_annotations.xlsx")
  ),
  PCF_M16_vs_WT = list(
    up   = file.path(DEG_ROOT, "PCF", "M16 vs WT", "OE_mut16_vs_WT_UP_with_annotations.xlsx"),
    down = file.path(DEG_ROOT, "PCF", "M16 vs WT", "OE_mut16_vs_WT_DOWN_with_annotations.xlsx")
  ),
  PCF_M17_vs_WT = list(
    up   = file.path(DEG_ROOT, "PCF", "M17 vs WT", "OE_mut17_vs_WT_UP_with_annotations.xlsx"),
    down = file.path(DEG_ROOT, "PCF", "M17 vs WT", "OE_mut17_vs_WT_DOWN_with_annotations.xlsx")
  ),
  # Authoritative PCF KO dataset: BIU only. The WIS-era dataset
  # (DEG_ROOT/PCF/KO vs 2913Cas9/WIS/) must never be used here.
  PCF_KO_vs_Cas9_BIU = list(
    up   = file.path(DEG_ROOT, "PCF", "KO vs 2913Cas9", "BIU", "Oct2025_KO_vs_Mar25_2913Cas9-results_UP.xlsx"),
    down = file.path(DEG_ROOT, "PCF", "KO vs 2913Cas9", "BIU", "Oct2025_KO_vs_Mar25_2913Cas9-results_DOWN.xlsx")
  ),
  BSF_OE_vs_WT  = list(
    up   = file.path(DEG_ROOT, "BSF", "OE vs WT", "Feb26_OE_vs_WT-results_UP.xlsx"),
    down = file.path(DEG_ROOT, "BSF", "OE vs WT", "Feb26_OE_vs_WT-results_DOWN.xlsx")
  ),
  BSF_M15_vs_WT = list(
    up   = file.path(DEG_ROOT, "BSF", "M15 vs WT", "OE_mut15_vs_WT_UP.xlsx"),
    down = file.path(DEG_ROOT, "BSF", "M15 vs WT", "OE_mut15_vs_WT_DOWN.xlsx")
  ),
  BSF_M16_vs_WT = list(
    up   = file.path(DEG_ROOT, "BSF", "M16 vs WT", "OE_mut16_vs_WT_UP.xlsx"),
    down = file.path(DEG_ROOT, "BSF", "M16 vs WT", "OE_mut16_vs_WT_DOWN.xlsx")
  ),
  BSF_M17_vs_WT = list(
    up   = file.path(DEG_ROOT, "BSF", "M17 vs WT", "OE_mut17_vs_WT_UP.xlsx"),
    down = file.path(DEG_ROOT, "BSF", "M17 vs WT", "OE_mut17_vs_WT_DOWN.xlsx")
  ),
  BSF_M15_vs_OE = list(
    up   = file.path(DEG_ROOT, "BSF", "M15 vs OE", "OE_mut15_vs_OE_results_UP.xlsx"),
    down = file.path(DEG_ROOT, "BSF", "M15 vs OE", "OE_mut15_vs_OE_results_DOWN.xlsx")
  ),
  BSF_M16_vs_OE = list(
    up   = file.path(DEG_ROOT, "BSF", "M16 vs OE", "OE_mut16_vs_OE_UP.xlsx"),
    down = file.path(DEG_ROOT, "BSF", "M16 vs OE", "OE_mut16_vs_OE_DOWN.xlsx")
  ),
  BSF_M17_vs_OE = list(
    up   = file.path(DEG_ROOT, "BSF", "M17 vs OE", "OE_mut17_vs_OE_UP.xlsx"),
    down = file.path(DEG_ROOT, "BSF", "M17 vs OE", "OE_mut17_vs_OE_DOWN.xlsx")
  )
)

LOADED <- list()
for (key in names(DEG_REGISTRY)) {
  entry <- DEG_REGISTRY[[key]]
  LOADED[[key]] <- tryCatch(
    load_comparison(key, entry$up, entry$down),
    error = function(e) stop("Failed to load registry entry '", key, "': ", conditionMessage(e))
  )
  cat(sprintf("Loaded %-22s UP=%-4d DOWN=%-4d\n", key,
              nrow(LOADED[[key]]$UP), nrow(LOADED[[key]]$DOWN)))
}

cat("01_load_deg_registry.R: all", length(LOADED), "DEG signatures loaded and validated.\n")
