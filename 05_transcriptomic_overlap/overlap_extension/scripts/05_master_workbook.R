# Purpose: Assemble the master workbook for the life-stage annotation of the
#   BSF overlap groups: definitions, backgrounds, group summary with marker
#   counts, primary and cluster enrichment, multiple-testing record, gene-level
#   membership, the two focused gene-level tables (20 stumpy markers UP in M15
#   or M16 vs WT; 31 slender markers DOWN in M15 vs OE), the full per-gene
#   status table, the proposed (not run) direct group comparisons, all
#   validation checks and the input manifest.
# Inputs: intermediate/{data,groups,enrichment,validation_0*,input_manifest}.rds
# Outputs: BSF_lifestage_overlap_groups.xlsx
# Required packages: openxlsx
# Usage: Rscript 05_master_workbook.R (from scripts/)

if (!exists("REGISTRY")) source("00_config.R")
d  <- readRDS(file.path(INTER_DIR, "data.rds")); genes <- d$genes; sets <- d$sets
gr <- readRDS(file.path(INTER_DIR, "groups.rds")); en <- readRDS(file.path(INTER_DIR, "enrichment.rds"))
group_df <- gr$group_df; members <- gr$members

stat_cols <- unlist(lapply(COMPS, function(c) paste0(c("log2FC_", "padj_", "Status_"), c)))
info_cols <- c("GeneID", "Briggs_gene_symbol", "Gene_name_TriTrypDB68", "Description_TriTrypDB68", "Briggs_stage",
               "Briggs_Slender_A", "Briggs_Slender_B", "Briggs_Stumpy_A", "Briggs_Stumpy_B")
cluster_string <- function(g) {
  r <- genes[match(g, genes$GeneID), ]
  vapply(seq_len(nrow(r)), function(i) {
    cl <- c("Slender A", "Slender B", "Stumpy A", "Stumpy B")[unlist(r[i, c("Briggs_Slender_A", "Briggs_Slender_B", "Briggs_Stumpy_A", "Briggs_Stumpy_B")])]
    paste(cl, collapse = "; ") }, character(1))
}
gtab <- function(g) {
  r <- genes[match(g, genes$GeneID), ]
  cbind(r[, c("GeneID", "Briggs_gene_symbol", "Gene_name_TriTrypDB68", "Description_TriTrypDB68", "Briggs_stage")],
        Briggs_clusters = cluster_string(g), r[, stat_cols])
}

# ---- Group summary ----
p_wide <- function(ms) {
  x <- en$primary[en$primary$Marker_set == ms, c("Group_ID", "P_value", "BH_adjusted_P")]
  setNames(x, c("Group_ID", paste0(ms, "_P"), paste0(ms, "_BH_P")))
}
gs <- merge(group_df, gr$bg_df[, c("Background_ID", "Size")], by = "Background_ID", all.x = TRUE, sort = FALSE)
names(gs)[names(gs) == "Size"] <- "Background_size"
gs <- merge(gs, en$desc, by = "Group_ID", sort = FALSE)
gs <- merge(gs, p_wide("Stumpy"), by = "Group_ID", all.x = TRUE, sort = FALSE)
gs <- merge(gs, p_wide("Slender"), by = "Group_ID", all.x = TRUE, sort = FALSE)
gs <- gs[match(group_df$Group_ID, gs$Group_ID), c("Group_ID", "Section", "Label", "Definition", "Defining_comparisons",
  "Background_ID", "Background_size", "Enrichment_tested", "n_genes", "n_stumpy", "expected_stumpy", "Stumpy_P", "Stumpy_BH_P",
  "n_slender", "expected_slender", "Slender_P", "Slender_BH_P", "n_ambiguous", "Stumpy_markers", "Slender_markers",
  "Ambiguous_markers", "Note")]

# ---- Long membership ----
membership <- do.call(rbind, lapply(group_df$Group_ID, function(id) {
  g <- members[[id]]; if (length(g) == 0) return(NULL)
  cbind(Group_ID = id, Group_label = group_df$Label[group_df$Group_ID == id], gtab(g))
}))
marker_membership <- membership[membership$Briggs_stage != "Not a marker", ]

# ---- 20 stumpy markers UP in M15 or M16 vs WT ----
s15 <- intersect(sets$M15_vs_WT$UP, d$STUMPY); s16 <- intersect(sets$M16_vs_WT$UP, d$STUMPY)
s20 <- sort(union(s15, s16)); shared7 <- sort(intersect(s15, s16))
oe_up <- sets$OE_vs_WT$UP
rel_label <- function(g, a, b) {
  sa <- gene_status(sets, paste0(a, "_vs_WT"), g); sb <- gene_status(sets, paste0(b, "_vs_WT"), g)
  ifelse(sa == "UP" & sb == "UP", paste0("UP in both ", a, " and ", b, " vs WT"),
  ifelse(sa == "UP" & sb == "ns", paste0("UP in ", a, " but not UP in ", b, " vs WT (tested, not DE in ", b, ": ", a, "-only DE)"),
  ifelse(sa == "UP" & sb == "DOWN", paste0("UP in ", a, ", DOWN in ", b, " vs WT"),
  ifelse(sa == "UP" & sb == "not_tested", paste0("UP in ", a, " vs WT; not tested in ", b, " vs WT"), NA_character_))))
}
lab <- ifelse(s20 %in% shared7, "UP in both M15 and M16 vs WT",
         ifelse(s20 %in% s15, rel_label(s20, "M15", "M16"), rel_label(s20, "M16", "M15")))
stumpy20 <- cbind(GeneID = s20, M15_M16_membership = lab,
                  In_M15_M16_shared_7 = s20 %in% shared7,
                  UP_in_OE_vs_WT = s20 %in% oe_up,
                  UP_in_M15_and_OE_vs_WT = s20 %in% intersect(s15, oe_up),
                  UP_in_M16_and_OE_vs_WT = s20 %in% intersect(s16, oe_up),
                  UP_in_M17_vs_WT = s20 %in% sets$M17_vs_WT$UP,
                  gtab(s20)[, -1])
stumpy20 <- stumpy20[order(-stumpy20$In_M15_M16_shared_7, -stumpy20$UP_in_OE_vs_WT, stumpy20$GeneID), ]
m15_oe <- sort(intersect(s15, oe_up)); m16_oe <- sort(intersect(s16, oe_up))
stumpy20_summary <- data.frame(
  Item = c("Stumpy markers UP in M15 vs WT", "Stumpy markers UP in M16 vs WT", "UP in both M15 and M16 vs WT (shared 7)",
           "UP in M15 vs WT and UP in OE vs WT", "UP in M16 vs WT and UP in OE vs WT",
           "Shared 7 identical to M15-and-OE set?", "Shared 7 identical to M16-and-OE set?",
           "Shared 7 also UP in OE vs WT", "Shared 7 also UP in M17 vs WT",
           "UP in M15 but not UP in M16 vs WT", "UP in M16 but not UP in M15 vs WT",
           "Stumpy markers UP in OE vs WT (all)"),
  Count = c(length(s15), length(s16), length(shared7), length(m15_oe), length(m16_oe),
            NA, NA, sum(shared7 %in% oe_up), sum(shared7 %in% sets$M17_vs_WT$UP),
            length(setdiff(s15, s16)), length(setdiff(s16, s15)), length(intersect(oe_up, d$STUMPY))),
  Genes_or_answer = c(collapse_ids(s15), collapse_ids(s16), collapse_ids(shared7), collapse_ids(m15_oe), collapse_ids(m16_oe),
                      ifelse(setequal(shared7, m15_oe), "Yes", paste0("No. Shared 7 not in M15-and-OE: ", collapse_ids(setdiff(shared7, m15_oe)),
                                                               " | M15-and-OE not in shared 7: ", collapse_ids(setdiff(m15_oe, shared7)))),
                      ifelse(setequal(shared7, m16_oe), "Yes", paste0("No. Shared 7 not in M16-and-OE: ", collapse_ids(setdiff(shared7, m16_oe)),
                                                               " | M16-and-OE not in shared 7: ", collapse_ids(setdiff(m16_oe, shared7)))),
                      collapse_ids(intersect(shared7, oe_up)), collapse_ids(intersect(shared7, sets$M17_vs_WT$UP)),
                      collapse_ids(setdiff(s15, s16)), collapse_ids(setdiff(s16, s15)), collapse_ids(intersect(oe_up, d$STUMPY))),
  stringsAsFactors = FALSE)

# ---- 31 slender markers DOWN in M15 vs OE ----
g31 <- sort(intersect(sets$M15_vs_OE$DOWN, d$SLENDER))
t31 <- gtab(g31)
sgn <- function(x) ifelse(x > 0, "higher", ifelse(x < 0, "lower", "unchanged"))
t31$Direction_OE_vs_WT  <- sgn(t31$log2FC_OE_vs_WT)
t31$Direction_M15_vs_WT <- sgn(t31$log2FC_M15_vs_WT)
t31$Pattern_relative_to_WT <- paste0("OE ", t31$Direction_OE_vs_WT, ", M15 ", t31$Direction_M15_vs_WT, " than WT")
t31$Difference_log2FC_M15vsWT_minus_OEvsWT <- t31$log2FC_M15_vs_WT - t31$log2FC_OE_vs_WT
t31$Share_of_M15vsOE_from_OE_shift <- ifelse(t31$Difference_log2FC_M15vsWT_minus_OEvsWT < 0,
                                             pmax(t31$log2FC_OE_vs_WT, 0) / -t31$Difference_log2FC_M15vsWT_minus_OEvsWT, NA_real_)
t31 <- t31[order(t31$log2FC_M15_vs_OE), ]
pat <- as.data.frame(table(Pattern_relative_to_WT = t31$Pattern_relative_to_WT), stringsAsFactors = FALSE)
pat$Genes <- vapply(pat$Pattern_relative_to_WT, function(p) collapse_ids(t31$GeneID[t31$Pattern_relative_to_WT == p]), character(1))
st_counts <- do.call(rbind, lapply(COMPS, function(c) {
  s <- t31[[paste0("Status_", c)]]
  data.frame(Comparison = c, UP = sum(s == "UP"), DOWN = sum(s == "DOWN"), ns = sum(s == "ns"), not_tested = sum(s == "not_tested"),
             Median_log2FC = median(t31[[paste0("log2FC_", c)]]), Min_log2FC = min(t31[[paste0("log2FC_", c)]]),
             Max_log2FC = max(t31[[paste0("log2FC_", c)]]),
             DE_genes = collapse_ids(t31$GeneID[s %in% c("UP", "DOWN")]), stringsAsFactors = FALSE)
}))
slender31_summary <- rbind(
  data.frame(Block = "Status per comparison", Key = st_counts$Comparison,
             Value = sprintf("UP %d | DOWN %d | ns %d | not tested %d | median log2FC %.2f (range %.2f to %.2f)",
                             st_counts$UP, st_counts$DOWN, st_counts$ns, st_counts$not_tested,
                             st_counts$Median_log2FC, st_counts$Min_log2FC, st_counts$Max_log2FC),
             Genes = st_counts$DE_genes, stringsAsFactors = FALSE),
  data.frame(Block = "Sign pattern relative to WT (descriptive, not tested)", Key = pat$Pattern_relative_to_WT,
             Value = paste(pat$Freq, "genes"), Genes = pat$Genes, stringsAsFactors = FALSE))

# ---- Proposed direct comparisons (NOT run; awaiting approval) ----
proposed <- data.frame(
  Proposed_test = c(paste0("D.", rep(c("M15", "M16", "M17"), each = 3), ".", 1:3)),
  Comparison = unlist(lapply(c("M15", "M16", "M17"), function(m) c(
    paste0("Stumpy fraction: A.", m, ".1 (UP in both) vs A.", m, ".5 (", m, "-only UP)"),
    paste0("Stumpy fraction: A.", m, ".1 (UP in both) vs A.", m, ".3 (OE-only UP)"),
    paste0("Slender fraction: A.", m, ".2 (DOWN in both) vs A.", m, ".6 (", m, "-only DOWN)")))),
  Status = "NOT RUN. Rationale in REPORT/analysis_report.md, Section 6; awaiting approval.",
  stringsAsFactors = FALSE)

# ---- Definitions / README ----
defs <- data.frame(Item = c(
  "DE criteria (approved)", "Status values", "not_tested", "Eligibility / missing values", "snoGrumpy",
  "'only' groups", "Opposite-direction genes", "Background", "Marker sets", "Ambiguous markers",
  "Primary test", "Primary multiple testing", "Supplementary cluster tests", "Depletion",
  "Direct between-group comparisons", "Overlapping groups", "Original overlap workbooks"),
  Definition = c(
  "padj <= 0.05 and |log2FC| >= log2(1.5), as written by the BSF DESeq2 scripts; all 14 UP/DOWN lists reproduce exactly from the full tables.",
  "UP / DOWN (criteria met), ns (tested, criteria not met), not_tested (absent from the comparison's full DESeq2 table).",
  "Each full table contains exactly the genes with total count >= 10 across that comparison's six samples (DESeq2 prefilter, verified against featureCounts). Genes below this are absent from that table and have no statistics there.",
  "No NA p-value or adjusted p-value exists in any of the seven full tables, so DESeq2 independent filtering and Cook's outlier flagging removed nothing. Unavailable statistics therefore means absent from the table (not_tested).",
  "Excluded from every group and every background (in the approved enrichment it was excluded from DE lists but present in the universe; that approved result is unchanged).",
  "DE in one comparison and tested and not DE in either direction in the other comparison(s). Genes not tested in the other comparison are kept in separate groups (A.*.9a/9b, B.not_in_background) and are never treated as non-DE.",
  "Kept as separate groups (A.*.7/8, C.2o.*), described but not tested.",
  "Genes tested in every comparison that defines the group (intersection of full tables), snoGrumpy excluded. This differs from the approved per-comparison universe only by snoGrumpy and by genes absent from one of the defining tables.",
  "Approved Briggs et al. (2021) DB, unchanged: Stumpy = Stumpy A or B markers; Slender = Slender A or B markers; markers present in the background are counted.",
  "4 genes are markers of both Slender B and Stumpy A. Excluded from both stage-level sets; included in the cluster sets, as in the approved analysis.",
  "One-sided hypergeometric P(X >= x) (phyper(x - 1, K, N - K, n, lower.tail = FALSE)), as in the approved analysis; equals the one-sided Fisher exact test (verified).",
  "54 planned tests (27 groups x Stumpy/Slender). Identical (gene set, background, marker set) tests computed once; empty groups and groups without markers in the background would be reported as not computable. Final: 54 unique computable tests; one Benjamini-Hochberg correction (p.adjust method 'BH') across all 54.",
  "Same 27 groups x the four Briggs clusters = 108 tests, own BH correction.",
  "Fewer markers than expected is reported only as observed vs expected counts. No lower-tail test is run, and depletion is not described as significant.",
  "Not run. Significance in one group and non-significance in another does not show that marker proportions differ between the groups.",
  "Pairwise C.2 groups (shared DOWN in two mutants vs OE) all contain the C.1 genes (DOWN in all three); B.1 contains B.1a. These tests are not independent and are not presented as independent findings.",
  "Annotated copies in annotated_overlap_workbooks/ keep every original sheet, column, value and gene row (verified); new columns are appended on the right."),
  stringsAsFactors = FALSE)

validation <- do.call(rbind, lapply(sprintf("validation_%02d.rds", 1:4), function(f) readRDS(file.path(INTER_DIR, f))))
manifest <- readRDS(file.path(INTER_DIR, "input_manifest.rds"))

readme <- data.frame(Sheet = c("Definitions", "Backgrounds", "Group_summary", "Enrichment_primary", "Enrichment_by_cluster",
  "Multiple_testing", "Stumpy_M15_M16_summary", "Stumpy_M15_M16_20_genes", "Slender_M15vsOE_summary", "Slender_M15vsOE_31_genes",
  "Marker_genes_by_group", "Group_membership", "Gene_status_7comparisons", "Proposed_direct_tests", "Validation", "Input_manifest"),
  Content = c("Rules for status, eligibility, groups, backgrounds and tests",
  "Background per group family with size", "One row per group (68): definition, size, marker counts, expected counts, primary P/BH (tested groups), marker lists",
  "54 primary tests, all reported fields", "108 supplementary four-cluster tests (own BH family)",
  "Test counts before/after deduplication and BH family sizes",
  "Answers for the 20 stumpy markers UP in M15 or M16 vs WT", "The 20 genes with membership labels and statistics in all 7 comparisons",
  "Status counts and sign patterns of the 31 slender markers DOWN in M15 vs OE", "The 31 genes, sorted by log2FC in M15 vs OE",
  "Marker genes only, per group, with statistics in all 7 comparisons", "Every gene of every group, with statistics in all 7 comparisons",
  "All 9,571 tested genes: annotation, marker membership, log2FC/padj/status in all 7 comparisons",
  "Nine between-group tests proposed, not run", "All validation checks (scripts 01-04)", "Input files with size and MD5"),
  stringsAsFactors = FALSE)
readme <- rbind(data.frame(Sheet = "Generated", Content = format(Sys.time(), "%Y-%m-%d %H:%M")), readme)

write_sheets(list(README = readme, Definitions = defs, Backgrounds = gr$bg_df, Group_summary = gs,
                  Enrichment_primary = en$primary, Enrichment_by_cluster = en$cluster,
                  Multiple_testing = en$dedup_log, Stumpy_M15_M16_summary = stumpy20_summary,
                  Stumpy_M15_M16_20_genes = stumpy20, Slender_M15vsOE_summary = slender31_summary,
                  Slender_M15vsOE_31_genes = t31, Marker_genes_by_group = marker_membership,
                  Group_membership = membership, Gene_status_7comparisons = genes,
                  Proposed_direct_tests = proposed, Validation = validation, Input_manifest = manifest), MASTER_WB)
cat("05: wrote", MASTER_WB, "| validation:", sum(validation$Result == "PASS"), "PASS,", sum(validation$Result == "FAIL"), "FAIL\n")
