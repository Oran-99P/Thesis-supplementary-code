# Purpose: Run the life-stage marker and enrichment analysis pipeline
#   (scripts 01-06) in order, sourcing 00_config_and_utils.R first.
#   Skips a step if its output file already exists, unless
#   LIFESTAGE_FORCE_RERUN=true.
# Inputs: see the header of each numbered script for what it requires.
# Outputs: all files written by scripts 01-06.
# Required packages: see 00_config_and_utils.R and each numbered script.
# Usage: run from within this directory: Rscript run_all_lifestage.R
#   Set LIFESTAGE_FORCE_RERUN=true to rerun steps whose output already
#   exists.
# Assumptions - reconstruction modes:
#   1. Full reconstruction: set LIFESTAGE_OLD_DB_PATH to the original
#      life-stage mapping database (all_stages_direction.txt). Scripts
#      01 and 02 rebuild and cross-validate the marker set from scratch.
#   2. Continuation: if LIFESTAGE_OLD_DB_PATH is unset or the file does
#      not exist, set LIFESTAGE_MARKERS_XLSX to an existing
#      cross-validated marker workbook (sheet "Final_markers_v2").
#      Steps 01 and 02 are skipped and the pipeline continues from step
#      03. The original database file's source and current location are
#      unresolved (see project documentation); this script does not
#      fabricate or guess a replacement for it.

source("00_config_and_utils.R")

FORCE_RERUN <- tolower(get_config("LIFESTAGE_FORCE_RERUN", default = "false")) == "true"

# Source a numbered step, reporting its name and skipping it if its
# output already exists and a rerun was not requested.
run_step <- function(label, script_file, output_check = NULL) {
  if (!is.null(output_check) && file.exists(output_check) && !FORCE_RERUN) {
    cat(sprintf("[skip] %s - output already exists: %s\n", label, output_check))
    return(invisible(NULL))
  }
  cat(sprintf("[run]  %s (%s)\n", label, script_file))
  tryCatch(
    source(script_file),
    error = function(e) stop(sprintf("Step '%s' (%s) failed: %s", label, script_file, conditionMessage(e)), call. = FALSE)
  )
}

run_step("00 fetch PCF overlap input workbook", "00_fetch_overlap_input.R")

old_db_path       <- get_config("LIFESTAGE_OLD_DB_PATH")
markers_override  <- get_config("LIFESTAGE_MARKERS_XLSX")
final_markers_path <- file.path(OUTPUT_DIR, "marker_crossvalidation_vs_old_DB_v1.xlsx")

can_reconstruct   <- !is.null(old_db_path) && file.exists(old_db_path)
have_continuation <- !is.null(markers_override) && file.exists(markers_override)

if (can_reconstruct) {
  cat("Reconstruction mode: LIFESTAGE_OLD_DB_PATH is available; running the full pipeline from step 01.\n")
  run_step("01 build curated markers", "01_build_curated_lifestage_markers.R",
            file.path(OUTPUT_DIR, "curated_lifestage_markers_v1.xlsx"))
  run_step("02 cross-validate markers", "02_cross_validate_lifestage_markers.R", final_markers_path)
} else if (have_continuation) {
  cat("Continuation mode: the original life-stage mapping database is unavailable; ",
      "continuing from the supplied marker workbook (steps 01-02 skipped).\n", sep = "")
  if (!file.exists(final_markers_path) || FORCE_RERUN) {
    file.copy(markers_override, final_markers_path, overwrite = TRUE)
  }
} else {
  stop(
    "Cannot proceed: the original life-stage mapping database (all_stages_direction.txt) ",
    "is unavailable and no continuation workbook was supplied.\n",
    "Set LIFESTAGE_OLD_DB_PATH to the original database file for full reconstruction, or\n",
    "set LIFESTAGE_MARKERS_XLSX to an existing cross-validated marker workbook ",
    "(sheet 'Final_markers_v2') to continue from step 03.",
    call. = FALSE
  )
}

run_step("03 BSF hypergeometric enrichment", "03_hypergeometric_enrichment_BSF.R",
          file.path(OUTPUT_DIR, "hypergeometric_lifestage_enrichment_v1.xlsx"))
run_step("04 annotate PCF reciprocal candidates", "04_annotate_PCF_reciprocal_candidates.R",
          file.path(OUTPUT_DIR, "PCF_OE_KO_BIU_lifestage_annotation_v2.xlsx"))
run_step("05 plot enrichment figure", "05_plot_lifestage_enrichment.R",
          file.path(FIGURE_DIR, "Figure_4_4_4_stumpy_slender_enrichment.png"))
run_step("06 build summary workbook", "06_build_lifestage_summary.R",
          file.path(OUTPUT_DIR, "section_4_4_4_lifestage_master_summary_v2.xlsx"))

cat("\nPipeline complete.\n")
cat("Excel outputs:\n"); print(list.files(OUTPUT_DIR))
cat("Figure outputs:\n"); print(list.files(FIGURE_DIR))
