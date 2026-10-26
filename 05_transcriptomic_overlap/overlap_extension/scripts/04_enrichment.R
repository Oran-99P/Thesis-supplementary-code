# Purpose: Marker over-representation in the focused overlap groups.
#   Same one-sided hypergeometric test as the approved analysis
#   (lifestage_briggs2021/scripts/02): P(X >= x), X ~ Hypergeometric(N, K, n),
#   with N = group background, K = markers in the background, n = group size.
#   Primary family: 27 groups x {Stumpy, Slender} = 54 planned tests; identical
#   (gene set, background, marker set) tests are computed once; one joint BH
#   correction over the unique computable tests. Supplementary family: same
#   groups x the four Briggs clusters, own joint BH. No lower-tail (depletion)
#   tests and no between-group tests are run here.
#   Marker counts and expected values are also reported (no P) for every
#   descriptive group with a defined background.
# Inputs: intermediate/data.rds, intermediate/groups.rds
# Outputs: intermediate/enrichment.rds; intermediate/validation_04.rds
# Required packages: none beyond base R
# Usage: Rscript 04_enrichment.R (from scripts/)

if (!exists("REGISTRY")) source("00_config.R")
d  <- readRDS(file.path(INTER_DIR, "data.rds"))
gr <- readRDS(file.path(INTER_DIR, "groups.rds"))
group_df <- gr$group_df; members <- gr$members; backgrounds <- gr$backgrounds

checks <- list()
add_check <- function(check, detail, pass) {
  checks[[length(checks) + 1]] <<- data.frame(Script = "04", Check = check, Detail = detail,
                                              Result = ifelse(pass, "PASS", "FAIL"), stringsAsFactors = FALSE)
  if (!pass) warning("Validation FAILED: ", check, " | ", detail, call. = FALSE)
}

stage_sets   <- list(Stumpy = d$STUMPY, Slender = d$SLENDER)
cluster_sets <- d$CLUSTERS[c("Slender A", "Slender B", "Stumpy A", "Stumpy B")]

run_family <- function(marker_sets, family) {
  tested <- group_df[group_df$Enrichment_tested, ]
  rows <- list()
  for (i in seq_len(nrow(tested))) for (ms in names(marker_sets)) {
    id <- tested$Group_ID[i]; bg_id <- tested$Background_ID[i]
    bg <- backgrounds[[bg_id]]; g <- members[[id]]
    mk <- intersect(marker_sets[[ms]], bg); hits <- sort(intersect(g, mk))
    N <- length(bg); K <- length(mk); n <- length(g); x <- length(hits)
    expected <- n * K / N
    status <- if (n == 0) "Not computable: empty group" else if (K == 0) "Not computable: no markers in background" else "Computed"
    p <- if (status == "Computed") phyper(x - 1, K, N - K, n, lower.tail = FALSE) else NA_real_
    rows[[length(rows) + 1]] <- data.frame(
      Family = family, Group_ID = id, Group_label = tested$Label[i], Group_definition = tested$Definition[i],
      Background_ID = bg_id, Background_size = N, Marker_set = ms, Markers_in_background = K,
      Group_size_in_background = n, Observed_markers = x, Expected_markers = expected,
      Fold_enrichment = ifelse(expected > 0, x / expected, NA_real_), P_value = p,
      Test_status = status, Marker_genes = collapse_ids(hits),
      Dedup_key = paste(bg_id, ms, paste(g, collapse = ","), sep = "|"), stringsAsFactors = FALSE)
  }
  df <- do.call(rbind, rows)
  # Deduplicate: identical gene set + background + marker set -> one test.
  first <- !duplicated(df$Dedup_key)
  df$Unique_test <- first
  df$Duplicate_of <- ifelse(first, "", df$Group_ID[match(df$Dedup_key, df$Dedup_key)])
  # Background identity matters only through gene content; compare content, not label.
  computable_unique <- first & df$Test_status == "Computed"
  df$BH_adjusted_P <- NA_real_
  df$BH_adjusted_P[computable_unique] <- p.adjust(df$P_value[computable_unique], method = "BH")
  df$BH_adjusted_P[!first] <- df$BH_adjusted_P[match(df$Dedup_key[!first], df$Dedup_key)]
  df$BH_family_size <- sum(computable_unique)
  df
}

primary <- run_family(stage_sets, "Primary (stage-level markers)")
cluster <- run_family(cluster_sets, "Supplementary (four Briggs clusters)")

# Content-based duplicate detection across differently labelled backgrounds as well.
content_key <- function(df) vapply(seq_len(nrow(df)), function(i) {
  paste(df$Marker_set[i], paste(sort(backgrounds[[df$Background_ID[i]]]), collapse = ","),
        paste(members[[df$Group_ID[i]]], collapse = ","), sep = "|") }, character(1))
add_check("No duplicate tests hidden behind different background labels", "primary family",
          sum(!duplicated(content_key(primary))) == sum(primary$Unique_test))

dedup_log <- rbind(
  data.frame(Family = "Primary", Planned_tests = nrow(primary), Duplicates_removed = sum(!primary$Unique_test),
             Not_computable = sum(primary$Unique_test & primary$Test_status != "Computed"),
             Tests_in_BH = primary$BH_family_size[1], stringsAsFactors = FALSE),
  data.frame(Family = "Supplementary clusters", Planned_tests = nrow(cluster), Duplicates_removed = sum(!cluster$Unique_test),
             Not_computable = sum(cluster$Unique_test & cluster$Test_status != "Computed"),
             Tests_in_BH = cluster$BH_family_size[1], stringsAsFactors = FALSE))
dup_rows <- rbind(primary[!primary$Unique_test, c("Family", "Group_ID", "Marker_set", "Duplicate_of")],
                  cluster[!cluster$Unique_test, c("Family", "Group_ID", "Marker_set", "Duplicate_of")])

add_check("Primary family has 54 planned tests", nrow(primary), nrow(primary) == 54)
add_check("Cluster family has 108 planned tests", nrow(cluster), nrow(cluster) == 108)
add_check("Observed <= min(group size, markers in background)", "both families",
          all(with(rbind(primary, cluster), Observed_markers <= pmin(Group_size_in_background, Markers_in_background))))
# Independent recomputation of every primary P with fisher.test (one-sided, greater).
fp <- vapply(which(primary$Test_status == "Computed"), function(i) {
  r <- primary[i, ]; N <- r$Background_size; K <- r$Markers_in_background; n <- r$Group_size_in_background; x <- r$Observed_markers
  fisher.test(matrix(c(x, n - x, K - x, N - n - K + x), 2), alternative = "greater")$p.value }, numeric(1))
add_check("Hypergeometric P equals one-sided Fisher exact P", "primary family",
          isTRUE(all.equal(fp, primary$P_value[primary$Test_status == "Computed"], tolerance = 1e-10)))

# Descriptive marker counts for every group with a defined background (no P values).
desc <- lapply(seq_len(nrow(group_df)), function(i) {
  id <- group_df$Group_ID[i]; g <- members[[id]]; bg_id <- group_df$Background_ID[i]
  bg <- backgrounds[[bg_id]]
  e <- function(ms) if (is.null(bg)) NA_real_ else length(g) * length(intersect(ms, bg)) / length(bg)
  data.frame(Group_ID = id, n_genes = length(g),
             n_stumpy = sum(g %in% d$STUMPY), expected_stumpy = e(d$STUMPY),
             n_slender = sum(g %in% d$SLENDER), expected_slender = e(d$SLENDER),
             n_ambiguous = sum(g %in% d$AMBIG),
             Stumpy_markers = collapse_ids(intersect(g, d$STUMPY)), Slender_markers = collapse_ids(intersect(g, d$SLENDER)),
             Ambiguous_markers = collapse_ids(intersect(g, d$AMBIG)), stringsAsFactors = FALSE)
})
desc <- do.call(rbind, desc)

primary$Dedup_key <- NULL; cluster$Dedup_key <- NULL
saveRDS(list(primary = primary, cluster = cluster, dedup_log = dedup_log, dup_rows = dup_rows, desc = desc),
        file.path(INTER_DIR, "enrichment.rds"))
saveRDS(do.call(rbind, checks), file.path(INTER_DIR, "validation_04.rds"))
v <- do.call(rbind, checks)
cat("04: checks:", sum(v$Result == "PASS"), "PASS,", sum(v$Result == "FAIL"), "FAIL\n")
print(dedup_log)
o <- primary[order(primary$P_value), c("Group_ID", "Marker_set", "Group_size_in_background", "Observed_markers",
                                       "Expected_markers", "Fold_enrichment", "P_value", "BH_adjusted_P", "Unique_test")]
print(head(o, 20), digits = 3, row.names = FALSE)
