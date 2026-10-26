# Purpose: Write annotated copies of the nine approved BSF pairwise overlap
#   workbooks. Every original sheet, column, value and gene row is kept
#   unchanged; life-stage marker membership, TriTrypDB-68 gene name and
#   description, statistics and status in all seven BSF comparisons, and a
#   strict category (splitting the "Significant_only" sheets by direction and
#   by whether the other comparison tested the gene) are appended on the right.
#   Two sheets are added per workbook: Marker_counts and Added_columns_README.
# Inputs: approved workbooks under OVERLAP_DIR; intermediate/data.rds (script 01)
# Outputs: annotated_overlap_workbooks/<dir>_<name>_lifestage_annotated.xlsx;
#   intermediate/validation_02.rds
# Required packages: readxl, openxlsx
# Usage: Rscript 02_annotate_overlap_workbooks.R (from scripts/)

if (!exists("REGISTRY")) source("00_config.R")
d <- readRDS(file.path(INTER_DIR, "data.rds")); genes <- d$genes; sets <- d$sets

checks <- list()
add_check <- function(check, detail, pass) {
  checks[[length(checks) + 1]] <<- data.frame(Script = "02", Check = check, Detail = detail,
                                              Result = ifelse(pass, "PASS", "FAIL"), stringsAsFactors = FALSE)
  if (!pass) warning("Validation FAILED: ", check, " | ", detail, call. = FALSE)
}

added_cols <- setdiff(colnames(genes), "GeneID")

strict_category <- function(sheet, g, A, B) {
  sa <- gene_status(sets, A, g); sb <- gene_status(sets, B, g)
  if (sheet == "Significant_only_in_A") {
    ifelse(sb == "ns", paste0("A ", sa, " only (tested and not DE in B)"),
           paste0("A ", sa, "; not tested in B (absent from B table)"))
  } else if (sheet == "Significant_only_in_B") {
    ifelse(sa == "ns", paste0("B ", sb, " only (tested and not DE in A)"),
           paste0("B ", sb, "; not tested in A (absent from A table)"))
  } else sheet
}

readme <- data.frame(
  Column = c("Strict_category", "Gene_name_TriTrypDB68", "Description_TriTrypDB68", "Annotation_DE_workbooks",
             "Briggs_stage", "Stumpy_marker / Slender_marker", "Ambiguous_stage_marker",
             "Briggs_Slender_A ... Briggs_Stumpy_B", "Briggs_gene_symbol",
             "log2FC_<comparison>, padj_<comparison>", "Status_<comparison>"),
  Meaning = c("Original category for relational sheets. For Significant_only sheets: direction in the DE comparison and whether the other comparison tested the gene. 'only (tested and not DE in X)' = tested in X and not meeting the DE criteria in either direction. 'not tested in X' = absent from X's full DESeq2 table (total count < 10 across its six samples); such genes cannot be called non-DE in X.",
              "Gene Name attribute in TriTrypDB release-68 GFF (empty when the record has none).",
              "Description attribute in TriTrypDB release-68 GFF.",
              "Annotation text from the approved DE UP/DOWN workbooks (available only for genes DE in at least one comparison).",
              "Briggs et al. (2021) stage from the approved marker DB: Stumpy, Slender, Ambiguous (marker of both Slender B and Stumpy A; excluded from both stage sets) or Not a marker.",
              "Membership of the stage-level marker sets used for enrichment.",
              "TRUE for the 4 genes that are markers of both a slender and a stumpy cluster.",
              "Membership of each of the four Briggs WT clusters (ambiguous genes included).",
              "Gene symbol as given by Briggs et al. (2021).",
              "Full DESeq2 results for the comparison (all tested genes, DE or not). Empty = gene not tested in that comparison.",
              "UP / DOWN = approved criteria (padj <= 0.05 and |log2FC| >= log2(1.5)); ns = tested, criteria not met; not_tested = absent from that comparison's full table."),
  stringsAsFactors = FALSE
)

out_files <- character(0)
for (i in seq_len(nrow(PAIRWISE))) {
  p <- PAIRWISE[i, ]
  src <- list.files(file.path(OVERLAP_DIR, p$dir), pattern = "\\.xlsx$", full.names = TRUE)
  sheets_in <- excel_sheets(src)
  out <- list(); mc <- list()
  for (s in sheets_in) {
    w <- suppressMessages(as.data.frame(read_excel(src, sheet = s)))
    if (s %in% CATEGORY_SHEETS && "GeneID" %in% names(w)) {
      add <- genes[match(w$GeneID, genes$GeneID), added_cols]
      add <- cbind(Strict_category = strict_category(s, w$GeneID, p$A, p$B), add)
      out[[s]] <- cbind(w, add)
      for (sc in unique(add$Strict_category)) {
        g <- w$GeneID[add$Strict_category == sc]
        mc[[length(mc) + 1]] <- data.frame(
          Original_category = s, Strict_category = sc, n_genes = length(g),
          n_stumpy = sum(g %in% d$STUMPY), n_slender = sum(g %in% d$SLENDER), n_ambiguous = sum(g %in% d$AMBIG),
          Stumpy_markers = collapse_ids(intersect(g, d$STUMPY)), Slender_markers = collapse_ids(intersect(g, d$SLENDER)),
          Ambiguous_markers = collapse_ids(intersect(g, d$AMBIG)), stringsAsFactors = FALSE)
      }
    } else {
      out[[s]] <- w
      if (s %in% CATEGORY_SHEETS) mc[[length(mc) + 1]] <- data.frame(Original_category = s, Strict_category = s, n_genes = 0L,
        n_stumpy = 0L, n_slender = 0L, n_ambiguous = 0L, Stumpy_markers = "", Slender_markers = "", Ambiguous_markers = "")
    }
  }
  mcdf <- do.call(rbind, mc)
  mcdf <- cbind(Comparison_A = p$A, Comparison_B = p$B, mcdf)
  out[["Marker_counts"]] <- mcdf
  out[["Added_columns_README"]] <- rbind(
    data.frame(Column = "Source workbook", Meaning = src),
    data.frame(Column = "A / B", Meaning = paste0("A = ", p$A, ", B = ", p$B)),
    readme)
  dest <- file.path(ANNOT_DIR, paste0(p$dir, "_lifestage_annotated.xlsx"))
  write_sheets(out, dest); out_files <- c(out_files, dest)

  # Read back: original sheets, columns, values and gene rows unchanged.
  for (s in sheets_in) {
    o <- suppressMessages(as.data.frame(read_excel(src, sheet = s)))
    n <- suppressMessages(as.data.frame(read_excel(dest, sheet = s)))
    same <- nrow(o) == nrow(n) && isTRUE(all.equal(o, n[, colnames(o), drop = FALSE], check.attributes = FALSE)) &&
      identical(colnames(n)[seq_len(ncol(o))], colnames(o))
    add_check("Annotated copy keeps original sheet unchanged", paste(p$dir, s), same)
  }
  add_check("Annotated copy keeps original sheet order", p$dir, identical(excel_sheets(dest)[seq_along(sheets_in)], sheets_in))
  only_rows <- mcdf[mcdf$Original_category %in% c("Significant_only_in_A", "Significant_only_in_B"), ]
  orig_n <- vapply(c("Significant_only_in_A", "Significant_only_in_B"), function(s) {
    w <- out[[s]]; if ("GeneID" %in% names(w)) nrow(w) else 0L }, integer(1))
  add_check("Strict sub-categories sum to original Significant_only counts", p$dir,
            all(tapply(only_rows$n_genes, only_rows$Original_category, sum)[names(orig_n)] == orig_n))
}

saveRDS(do.call(rbind, checks), file.path(INTER_DIR, "validation_02.rds"))
v <- do.call(rbind, checks)
cat("02: wrote", length(out_files), "annotated workbooks | checks:", sum(v$Result == "PASS"), "PASS,", sum(v$Result == "FAIL"), "FAIL\n")
