# Purpose: Test whether each BSF SnoGrumpy-perturbation UP/DOWN gene set is
#   enriched for Briggs et al. (2021) stumpy or slender markers. Same method
#   as the earlier curated-marker analysis (git/05_lifestage_mapping script
#   03): one-sided hypergeometric test, universe = genes tested by DESeq2 in
#   that comparison, UP/DOWN and Stumpy/Slender tested separately, BH-FDR
#   applied jointly across the 28 primary tests.
#   Supplementary: the same test per individual cluster (Slender A/B,
#   Stumpy A/B; 56 tests, own joint BH-FDR).
# Inputs: DB/Briggs2021_lifestage_marker_DB.xlsx (script 01); BSF DESeq2
#   UP/DOWN lists and full result CSVs under $BRIGGS_DEG_ROOT/BSF/
# Outputs: DB/Briggs2021_hypergeometric_enrichment_BSF.xlsx
#   Sheets: Enrichment_results, Enrichment_by_cluster, Overlapping_genes,
#   Markers_not_in_universe
# Required packages: readxl, openxlsx, dplyr
# Usage: Rscript 02_hypergeometric_enrichment_BSF.R (from scripts/)

suppressPackageStartupMessages({
  library(readxl)
  library(openxlsx)
  library(dplyr)
})

if (!exists("read_gene_set")) source("00_config_and_utils.R")

db  <- read_excel(DB_FILE, sheet = "Marker_DB")
raw <- read_excel(DB_FILE, sheet = "Cluster_markers_raw")

marker_sets <- list(
  Stumpy  = unique(db$Gene_ID[db$Stage == "Stumpy"]),
  Slender = unique(db$Gene_ID[db$Stage == "Slender"])
)
cluster_sets <- split(raw$Gene_ID, raw$Cluster)
cluster_sets <- lapply(cluster_sets, unique)
cat("Stumpy markers:", length(marker_sets$Stumpy), "| Slender markers:", length(marker_sets$Slender), "\n")

for (col in c("up_file", "down_file", "universe_file")) {
  f <- file.path(DEG_ROOT, BSF_REGISTRY[[col]])
  if (any(!file.exists(f))) stop("Missing input file(s):\n  ", paste(f[!file.exists(f)], collapse = "\n  "), call. = FALSE)
}

hyper_test <- function(deg_set, marker_set, universe) {
  deg_u    <- intersect(deg_set, universe)
  marker_u <- intersect(marker_set, universe)
  n_draws <- length(deg_u); K <- length(marker_u); N <- length(universe)
  x <- length(intersect(deg_u, marker_u))
  expected <- n_draws * K / N
  data.frame(n_universe = N, n_deg = n_draws, n_markers_in_universe = K,
             n_overlap = x, expected_overlap = round(expected, 2),
             fold_enrichment = round(ifelse(expected > 0, x / expected, NA), 2),
             p_value = phyper(x - 1, K, N - K, n_draws, lower.tail = FALSE))
}

data_by_comparison <- lapply(seq_len(nrow(BSF_REGISTRY)), function(i) {
  r <- BSF_REGISTRY[i, ]
  list(
    Comparison = r$Comparison,
    universe = unique(normalize_gene_id(read.csv(file.path(DEG_ROOT, r$universe_file), check.names = FALSE)$gene)),
    UP   = read_gene_set(file.path(DEG_ROOT, r$up_file)),
    DOWN = read_gene_set(file.path(DEG_ROOT, r$down_file))
  )
})

run_tests <- function(sets, set_label) {
  out <- list()
  for (d in data_by_comparison) for (direction in c("UP", "DOWN")) for (nm in names(sets)) {
    res <- hyper_test(d[[direction]], sets[[nm]], d$universe)
    out[[length(out) + 1]] <- cbind(data.frame(Comparison = d$Comparison, Direction = direction), setNames(data.frame(nm), set_label), res)
  }
  df <- do.call(rbind, out)
  df$FDR <- p.adjust(df$p_value, method = "BH")
  df
}

results_df <- run_tests(marker_sets, "Marker_set")
if (nrow(results_df) != 28) stop("Expected 28 primary tests, got ", nrow(results_df), call. = FALSE)
results_df <- results_df[order(results_df$p_value), ]

cluster_df <- run_tests(cluster_sets, "Cluster")
cluster_df <- cluster_df[order(cluster_df$p_value), ]

cat("\n=== Primary enrichment (Stumpy/Slender), sorted by p ===\n")
print(results_df, digits = 3, row.names = FALSE)
cat("\nSignificant (FDR < 0.05):", sum(results_df$FDR < 0.05), "of", nrow(results_df), "\n")

overlap_rows <- list()
for (d in data_by_comparison) for (direction in c("UP", "DOWN")) for (nm in names(marker_sets)) {
  hits <- intersect(intersect(d[[direction]], marker_sets[[nm]]), d$universe)
  if (length(hits) > 0) {
    m <- db[match(hits, db$Gene_ID), ]
    overlap_rows[[length(overlap_rows) + 1]] <- data.frame(
      Comparison = d$Comparison, Direction = direction, Marker_set = nm, Gene_ID = hits,
      Briggs_clusters = m$Clusters, Gene_Symbol = m$Gene_Symbol, Product_Description = m$Product_Description)
  }
}
overlap_df <- do.call(rbind, overlap_rows)

# Markers that cannot be tested because no comparison's DESeq2 table contains them
# (e.g. maxicircle genes or IDs from an older genome annotation).
all_universe <- unique(unlist(lapply(data_by_comparison, `[[`, "universe")))
missing_df <- as.data.frame(db[!db$Gene_ID %in% all_universe, c("Gene_ID", "Stage", "Clusters", "Gene_Symbol", "Product_Description")])
cat("Markers absent from every DESeq2 universe:", nrow(missing_df), "\n")

write_sheets(list(Enrichment_results = results_df,
                  Enrichment_by_cluster = cluster_df,
                  Overlapping_genes = overlap_df,
                  Markers_not_in_universe = missing_df), ENRICHMENT_FILE)
cat("Wrote:", ENRICHMENT_FILE, "\n")
