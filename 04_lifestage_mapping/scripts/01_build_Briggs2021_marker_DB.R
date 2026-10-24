# Purpose: Build a slender/stumpy life-stage marker database directly from
#   Briggs et al. (2021) single-cell RNA-seq cluster markers, with no
#   additional curation: every marker of the two slender clusters (Slender A,
#   Slender B) is a Slender marker, every marker of the two stumpy clusters
#   (Stumpy A, Stumpy B) is a Stumpy marker.
# Inputs: input/Briggs2021_NatCommun_SupplementaryData2_scRNAseq_markers.xlsx, sheet "WT cluster marker
#   genes" (MAST test; Bonferroni adj. p < 0.05, avg logFC > 0.25, detected in
#   > 25% of cells of the cluster - as in the paper's Methods and confirmed in
#   the data: min pct.1 = 0.251. The sheet's own header says ">= 10%", which the
#   data does not support).
# Outputs: DB/Briggs2021_lifestage_marker_DB.xlsx
#   Sheets: Marker_DB (one row per gene), Cluster_markers_raw (all 694 rows
#   as published), Summary, Source
# Required packages: readxl, openxlsx, dplyr
# Usage: Rscript 01_build_Briggs2021_marker_DB.R (from scripts/)

suppressPackageStartupMessages({
  library(readxl)
  library(openxlsx)
  library(dplyr)
})

if (!exists("read_gene_set")) source("00_config_and_utils.R")

if (!file.exists(BRIGGS_XLSX)) stop("Briggs supplementary table not found: ", BRIGGS_XLSX, call. = FALSE)

# The sheet has 4 description lines above the header row.
raw <- suppressMessages(read_excel(BRIGGS_XLSX, sheet = BRIGGS_SHEET, skip = 4, col_names = FALSE))
colnames(raw) <- c("Feature", "p_val", "avg_logFC", "pct.1", "pct.2", "p_val_adj",
                   "Cluster", "Gene_ID", "Gene_Symbol", "Product_Description", "Unique_or_repeated")
raw <- raw %>% filter(!is.na(Gene_ID), Cluster %in% c("Slender A", "Slender B", "Stumpy A", "Stumpy B"))
raw <- raw %>% mutate(across(c(p_val, avg_logFC, pct.1, pct.2, p_val_adj), as.numeric),
                      Gene_ID = normalize_gene_id(Gene_ID),
                      Gene_Symbol = ifelse(Gene_Symbol %in% c("N/A", "NA"), NA, Gene_Symbol),
                      Stage = ifelse(grepl("^Slender", Cluster), "Slender", "Stumpy"))

stopifnot(nrow(raw) == 694)

db <- raw %>%
  group_by(Gene_ID) %>%
  summarise(
    Stage = paste(sort(unique(Stage)), collapse = ";"),
    Clusters = paste(sort(unique(Cluster)), collapse = "; "),
    Gene_Symbol = first(na.omit(Gene_Symbol)),
    Product_Description = first(Product_Description),
    max_avg_logFC = max(avg_logFC),
    min_p_val_adj = min(p_val_adj),
    .groups = "drop"
  ) %>%
  arrange(Stage, desc(max_avg_logFC))

# A few genes are markers of both a slender and a stumpy cluster (the
# authors' "unique" column does not flag them). They cannot be assigned to
# one stage, so they are labelled Ambiguous and left out of both stage-level
# marker sets; they remain in the per-cluster sets used in script 02.
db <- db %>% mutate(Stage = ifelse(grepl(";", Stage), "Ambiguous", Stage))
cat("Ambiguous (slender and stumpy) genes:", paste(db$Gene_ID[db$Stage == "Ambiguous"], collapse = ", "), "\n")

summary_df <- bind_rows(
  raw %>% count(Cluster, name = "n_marker_rows") %>% rename(Group = Cluster),
  db %>% count(Stage, name = "n_marker_rows") %>% mutate(Group = paste(Stage, "(all clusters, unique genes)")) %>% select(Group, n_marker_rows)
)
cat("Marker DB summary:\n"); print(summary_df)

source_df <- data.frame(
  Field = c("Publication", "DOI", "Supplementary file", "Sheet", "Marker criteria (authors)",
            "Stage assignment rule", "Curation applied"),
  Value = c("Briggs EM, Rojas F, McCulloch R, Matthews KR, Otto TD (2021). Single-cell transcriptomic analysis of bloodstream Trypanosoma brucei reconstructs cell cycle progression and developmental quorum sensing. Nature Communications 12:5268.",
            "10.1038/s41467-021-25607-2",
            "Supplementary Data 2 (publisher file 41467_2021_25607_MOESM5_ESM.xlsx, renamed locally to Briggs2021_NatCommun_SupplementaryData2_scRNAseq_markers.xlsx), downloaded unchanged from the publisher",
            BRIGGS_SHEET,
            "MAST test; Bonferroni-adjusted p < 0.05; average logFC > 0.25; detected in > 25% of the cluster's cells (paper Methods; the sheet header's '>= 10%' is not supported by the data, min pct.1 = 0.251)",
            "Slender A or Slender B marker -> Slender; Stumpy A or Stumpy B marker -> Stumpy; marker of both a slender and a stumpy cluster -> Ambiguous (excluded from both stage-level sets)",
            "None beyond the ambiguity rule. All published wild-type cluster markers are kept in the DB."),
  stringsAsFactors = FALSE
)

write_sheets(list(Marker_DB = as.data.frame(db),
                  Cluster_markers_raw = as.data.frame(raw),
                  Summary = summary_df,
                  Source = source_df), DB_FILE)
cat("Wrote:", DB_FILE, "\n")
