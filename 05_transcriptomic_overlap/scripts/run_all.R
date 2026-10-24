# Purpose: run the complete Section 4.4 transcriptomic-overlap pipeline
#   end to end (config -> DEG registry -> overlap engine -> PCF
#   comparisons -> BSF comparisons -> supplementary 3-way figures ->
#   master summaries).
# Inputs: DEG_ROOT/{BSF,PCF}/... (see 01_load_deg_registry.R). Override
#   with env var TRANSCRIPTOMIC_OVERLAP_DEG_ROOT if not run from the
#   default repo layout.
# Outputs: comparisons/{BSF,PCF}/**, figures/{BSF,PCF}/**.
# Required packages: readxl, openxlsx, eulerr, grid.
# Usage:
#   cd <repo>/scripts && Rscript run_all.R
#   (or from any directory: Rscript /path/to/<repo>/scripts/run_all.R)
# Optional recoloring (run separately from <repo>/scripts):
#   Rscript 07_recolor_three_way.R
#   Rscript 08_recolor_pairwise.R

.args <- commandArgs(trailingOnly = FALSE)
.file <- sub("^--file=", "", grep("^--file=", .args, value = TRUE))
SCRIPTS_DIR <- if (length(.file) == 1) dirname(normalizePath(.file)) else normalizePath(".")

source(file.path(SCRIPTS_DIR, "00_config.R"))
source(file.path(SCRIPTS_DIR, "01_load_deg_registry.R"))
source(file.path(SCRIPTS_DIR, "02_overlap_functions.R"))
source(file.path(SCRIPTS_DIR, "03_run_PCF_comparisons.R"))
source(file.path(SCRIPTS_DIR, "04_run_BSF_comparisons.R"))
source(file.path(SCRIPTS_DIR, "05_supplementary_three_way_figures.R"))
source(file.path(SCRIPTS_DIR, "06_master_summary.R"))

cat("\nrun_all.R: pipeline complete.\n")
