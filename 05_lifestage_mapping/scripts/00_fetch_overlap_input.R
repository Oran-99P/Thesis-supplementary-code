# Purpose: Fetch the authoritative PCF OE-vs-KO(BIU) overlap workbook from
#   the git/04_transcriptomic_overlap pipeline's own output into this
#   repo's local input/ directory, under its original upstream filename.
#   This keeps the two Git-ready packages traceable step by step: whatever
#   this workbook is called in 04_transcriptomic_overlap/comparisons/ is
#   exactly what it is called here too, with no separate rename mapping to
#   keep in sync by hand.
# Inputs: $LIFESTAGE_OVERLAP_SOURCE_XLSX - the upstream workbook. Defaults
#   to OVERLAP_SOURCE_DEFAULT (see 00_config_and_utils.R):
#     ../04_transcriptomic_overlap/comparisons/PCF/01_OE_vs_KO_BIU_validation/
#     OE_vs_WT_vs_KO_vs_Cas9_BIU_overlap.xlsx, relative to this repo.
# Outputs: input/<same filename as the source> - copied byte-for-byte.
#   Skipped (not re-copied) if the destination already matches the
#   source's checksum. Any older, differently-named local copy of this
#   same input that this fetch step superseded is removed, so input/ never
#   holds two copies of the same workbook under two different names.
# Required packages: tools (base R)
# Usage: run from within this directory: Rscript 00_fetch_overlap_input.R
#   Run automatically as the first step of run_all_lifestage.R.

if (!exists("read_gene_set")) source("00_config_and_utils.R")

SOURCE_XLSX <- get_config("LIFESTAGE_OVERLAP_SOURCE_XLSX", default = OVERLAP_SOURCE_DEFAULT)
if (!file.exists(SOURCE_XLSX)) {
  stop(
    "Upstream overlap workbook not found: ", SOURCE_XLSX, "\n",
    "Set LIFESTAGE_OVERLAP_SOURCE_XLSX to its current location if the ",
    "git/04_transcriptomic_overlap package has moved or been renamed.",
    call. = FALSE
  )
}

dest_path <- file.path(REPO_ROOT, "input", basename(SOURCE_XLSX))
source_md5 <- unname(tools::md5sum(SOURCE_XLSX))

needs_copy <- !file.exists(dest_path) || unname(tools::md5sum(dest_path)) != source_md5
if (needs_copy) {
  ok <- file.copy(SOURCE_XLSX, dest_path, overwrite = TRUE)
  if (!ok) stop("Failed to copy ", SOURCE_XLSX, " to ", dest_path, call. = FALSE)
  cat("Fetched", basename(SOURCE_XLSX), "\n  from:", SOURCE_XLSX, "\n  to:  ", dest_path, "\n")
} else {
  cat(basename(SOURCE_XLSX), "already up to date in input/ (checksum match) - not re-copied.\n")
}

# Remove an older, differently-named local copy this fetch step superseded
# (the pre-rename filename used before this script existed), so the two
# names never coexist and point at the same data under two different
# labels.
superseded_path <- file.path(REPO_ROOT, "input", "PCF_OE_KO_BIU_reciprocal_genes_v2.xlsx")
if (file.exists(superseded_path) &&
    normalizePath(superseded_path) != normalizePath(dest_path)) {
  file.remove(superseded_path)
  cat("Removed superseded local copy:", superseded_path, "\n")
}

if (unname(tools::md5sum(dest_path)) != source_md5) {
  stop("Post-copy verification failed: ", dest_path,
       " does not match the upstream checksum.", call. = FALSE)
}
cat("Verified: input/", basename(SOURCE_XLSX),
    " is byte-identical to the upstream pipeline output.\n", sep = "")
