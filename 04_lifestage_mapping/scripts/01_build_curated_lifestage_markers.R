# Purpose: Build the curated, evidence-graded slender/stumpy marker
#   resource for bloodstream-form T. brucei from hand-curated literature
#   evidence (seven sources: MacGregor & Matthews 2012; Silvester et al.
#   2017; Briggs et al. 2021; Larcombe et al. 2023; Mony et al. 2014;
#   Toh et al. 2021; Rico et al. 2017), and flag which marker gene IDs
#   are present in the BSF DESeq2 gene universe used downstream.
# Inputs: A BSF DESeq2 result CSV, used only to check which marker gene
#   IDs are present in the tested gene universe
#     $LIFESTAGE_DEG_ROOT/BSF/OE vs WT/BSF_WIS_Feb26_OE_vs_WT_Deseq2_results.csv
# Outputs: $LIFESTAGE_OUTPUT_DIR/curated_lifestage_markers_v1.xlsx
#   Sheets: Markers, Excluded_or_ambiguous, Provenance_notes
# Required packages: openxlsx, dplyr, tibble
# Usage: run from within this directory: Rscript 01_build_curated_lifestage_markers.R
#   Requires LIFESTAGE_DEG_ROOT to be set (see 00_config_and_utils.R).
# Assumptions: the marker table below is hand-curated from the literature
#   review documented in the thesis Methods; it is not derived
#   programmatically from any external file.

suppressPackageStartupMessages({
  library(openxlsx)
  library(dplyr)
})

if (!exists("read_gene_set")) source("00_config_and_utils.R")

DEG_ROOT <- get_config("LIFESTAGE_DEG_ROOT", required = TRUE)
BSF_UNIVERSE_FILE <- file.path(DEG_ROOT, "BSF", "OE vs WT", "BSF_WIS_Feb26_OE_vs_WT_Deseq2_results.csv")
if (!file.exists(BSF_UNIVERSE_FILE)) {
  stop("BSF universe file not found: ", BSF_UNIVERSE_FILE, call. = FALSE)
}

# CORE markers: individually named genes with direct expression and/or
# functional (RNAi/KO) evidence in a specific named paper.
core_markers <- tibble::tribble(
  ~Gene_ID,          ~Gene_Symbol, ~Stage_Association, ~Evidence_Type,
  "Tb927.7.5930",    "PAD1",       "Stumpy",  "mRNA detectable from the intermediate stage onward; protein restricted to stumpy forms (immunofluorescence + molecular characterization)",
  "Tb927.7.5940",    "PAD2",       "Stumpy",  "Stumpy-enriched expression; further up-regulated at 20C; surface relocalization in stumpy forms",
  "Tb927.4.5390",    "NRKA",       "Stumpy",  "Described as exclusively expressed in stumpy forms (NEK-family kinase, quorum-sensing pathway component)",
  "Tb927.8.6930",    "NRKB",       "Stumpy",  "Described as exclusively expressed in stumpy forms (NEK-family kinase, quorum-sensing pathway component)",
  "Tb927.9.6100",    "TbPIP39",    "Stumpy",  "Reported to reach its highest mRNA level in stumpy forms (PTP1-interacting phosphatase, quorum-sensing pathway component)",
  "Tb927.7.2660",    "ZC3H20",     "Stumpy",  "RNA-binding developmental regulator whose expression rises through the slender-to-stumpy transition in single-cell pseudotime data; functionally required for the transition",
  "Tb927.8.2780",    "RBP10",      "Slender", "Master post-transcriptional regulator that maintains the bloodstream slender-form gene-expression program",
  "Tb927.11.14220",  "REG9.1",     "Slender", "Negative regulator that represses stumpy-associated surface-gene families (ESAG9 and related families) in slender forms"
)
core_markers$Source_Citation <- c(
  "Silvester, McWilliam & Matthews (2017), Pathogens; PAD1 mRNA/protein timing per MacGregor & Matthews (2012), Nucleic Acids Research",
  "MacGregor & Matthews (2012), Nucleic Acids Research; Briggs et al. (2021), Nature Communications; Larcombe et al. (2023), PNAS",
  "Silvester, McWilliam & Matthews (2017), Pathogens",
  "Silvester, McWilliam & Matthews (2017), Pathogens",
  "Silvester, McWilliam & Matthews (2017), Pathogens",
  "Briggs et al. (2021), Nature Communications",
  "Silvester, McWilliam & Matthews (2017), Pathogens [master regulator identity is well established in the wider literature but was not independently re-verified from a primary paper within this project]",
  "Silvester, McWilliam & Matthews (2017), Pathogens"
)
core_markers$Confidence_Tier <- "Core (named, individually validated)"

# SUPPORTING markers: members of a specific published gene family or a
# specific published single-cell/bulk cluster-marker dataset.
esag9_family2 <- c("Tb927.1.5080","Tb927.11.17850","Tb927.3.5760","Tb927.5.150",
                   "Tb927.5.4620","Tb927.9.720","Tb927.9.730","Tb927.9.7340",
                   "Tb927.9.7370","Tb927.9.7770")
surface_family5 <- c("Tb927.10.5700","Tb927.10.5710","Tb927.3.2550","Tb927.3.2560",
                      "Tb927.3.2570","Tb927.3.2580","Tb927.3.5670","Tb927.3.600")
surface_family7 <- c("Tb927.9.7850","Tb927.9.7860","Tb927.9.7870","Tb927.9.7880",
                      "Tb927.9.7900","Tb927.9.7910","Tb927.9.7930","Tb927.9.7940",
                      "Tb927.9.7950")

supporting_stumpy_family <- data.frame(
  Gene_ID = c(esag9_family2, surface_family5, surface_family7),
  Gene_Symbol = NA_character_,
  Stage_Association = "Stumpy",
  Evidence_Type = c(rep("Member of the ESAG9 / stumpy-specific surface-protein family 2", length(esag9_family2)),
                     rep("Member of stumpy-specific surface-protein Family 5", length(surface_family5)),
                     rep("Member of stumpy-specific surface-protein Family 7", length(surface_family7))),
  Source_Citation = "Rico et al. (2017), PLoS Pathogens, DOI 10.1371/journal.ppat.1006279",
  Confidence_Tier = "Supporting (published family, DOI-cited)"
)

supporting_cluster_markers <- tibble::tribble(
  ~Gene_ID,          ~Gene_Symbol, ~Stage_Association, ~Evidence_Type,
  "Tb927.10.10260",  "EP1",        "Stumpy",  "scRNA-seq cluster marker of the most advanced stumpy sub-cluster; reflects anticipatory procyclin expression rather than exclusive stumpy identity (see caveat in text) - a procyclin gene otherwise treated as a PCF marker elsewhere in this thesis",
  "Tb927.6.510",     "GPEET",      "Stumpy",  "scRNA-seq cluster marker of the stumpy cluster; same procyclin-priming caveat as EP1",
  "Tb927.11.14950",  "ZFP2",       "Stumpy",  "scRNA-seq cluster marker of the late-stumpy (SS B) sub-cluster; annotated to a cellular-differentiation GO term",
  "Tb927.6.4280",    "GAPDH",      "Slender", "scRNA-seq cluster marker distinguishing slender-like from stumpy-like clusters",
  "Tb927.5.4380",    "KPP1",       "Slender", "scRNA-seq cluster marker of the replication-competent ('true slender') cluster",
  "Tb927.9.8350",    "FAZ27",      "Slender", "scRNA-seq cluster marker of the replication-competent ('true slender') cluster"
)
supporting_cluster_markers$Source_Citation <- c(
  "Briggs et al. (2021), Nature Communications",
  "Larcombe et al. (2023), PNAS",
  "Briggs et al. (2021), Nature Communications",
  "Briggs et al. (2021), Nature Communications",
  "Larcombe et al. (2023), PNAS",
  "Larcombe et al. (2023), PNAS"
)
supporting_cluster_markers$Confidence_Tier <- "Supporting (single-cell cluster marker)"

markers <- bind_rows(core_markers, supporting_stumpy_family, supporting_cluster_markers) %>%
  distinct(Gene_ID, Stage_Association, .keep_all = TRUE)

if (nrow(markers) != 41) {
  stop("Expected 41 curated markers before cross-validation, found ", nrow(markers),
       ". Check the hard-coded marker tables above for an unintended change.", call. = FALSE)
}

# Confirm presence of every marker gene ID in the BSF gene universe
# actually tested in this thesis' DESeq2 analyses (sanity check only;
# does not affect which markers are retained).
universe <- read.csv(BSF_UNIVERSE_FILE, check.names = FALSE)$gene
require_nonempty(universe, "BSF universe")
markers$Present_in_BSF_universe <- markers$Gene_ID %in% universe

cat("Curated marker set:", nrow(markers), "genes\n")
print(table(markers$Stage_Association, markers$Confidence_Tier))
cat("\nMarkers NOT found in the BSF DESeq2 gene universe (excluded from hypergeometric tests, kept in table for transparency):\n")
print(markers$Gene_ID[!markers$Present_in_BSF_universe])

# Documented exclusions: large, generically pattern-matched families and
# single genes with insufficient/ambiguous individual support,
# considered but not included in the marker set above.
excluded <- tibble::tribble(
  ~Group_or_Gene, ~Reason_excluded,
  "Generic VSG family (~412 genes, life_stage/Tbrucei_stage_gene_master_expanded.xlsx)",
    "Pattern-matched from GFF description ('variant surface glycoprotein'), not individually validated as slender-vs-stumpy discriminating; VSG expression is dominated by antigenic-variation switching, not developmental stage, and the family is already treated with caution elsewhere in this thesis (Sections 4.3.3, 4.4.3) for the same reason.",
  "Hexose transporter family (~19 genes)",
    "Pattern-matched from GFF description; plausible as a general procyclic-vs-bloodstream metabolic distinction but not validated as a slender-vs-stumpy marker set in any of the six source papers.",
  "BARP family (~21 genes)",
    "Insect-midgut epimastigote / salivary-gland stage marker family, not relevant to a bloodstream slender-vs-stumpy comparison.",
  "EP/GPEET/PAG procyclin family (excl. EP1, GPEET already listed as Supporting)",
    "Established procyclic-form (PCF) marker family, already used as such in Section 4.4.3; not included again here as a distinct BSF slender/stumpy category to avoid double-counting the same genes under two different labels.",
  "RDK2 (Tb927.4.5310)",
    "Labelled 'Stumpy/metacyclic overlap' in the source curation with no specific paper, figure, or table cited beyond 'user text'; excluded for insufficient traceable evidence.",
  "TbTOR4 (Tb927.1.1930)",
    "Functionally required for the slender-to-stumpy transition (kinase activity, genetic knockdown phenotype) but not reported as differentially expressed at the mRNA level between slender and stumpy forms; excluded from the transcript-overlap marker panel because this analysis compares mRNA-level DEG lists, and included instead only as narrative/mechanistic context.",
  "PYK1, ZC3H11",
    "Named as slender- or stumpy-associated in the source papers, but no confidently verified TREU927 gene ID was available; excluded rather than guessing an identifier.",
  "mVSG397/653/1954/531/639 (metacyclic VSGs)",
    "Strain-specific labels from a metacyclic-differentiation paper with no TREU927 gene ID recoverable; not relevant to bloodstream slender/stumpy comparison in any case.",
  "FLA2BP-2 alias mapping",
    "Flagged as alias-based in the source curation (GFF does not natively annotate this name); excluded to avoid an uncertain identifier.",
  "PP1 (Tb927.4.3620/3630/3640), NEK (Tb927.10.5930/5940/5950), YAK (Tb927.10.15020), RBP7A/RBP7B (Tb927.10.12090/12100), DS-PHOS, HYP1, HYP2",
    "Identified by genome-wide RNAi screening as functionally required for (or implicated in) bloodstream stumpy formation (Mony et al. 2014, Nature, the quorum-sensing RNAi screen paper). This is a functional/genetic requirement, not a documented difference in the genes' own mRNA abundance between slender and stumpy forms; excluded from this transcript-overlap marker panel for the same reason as TbTOR4 above, and noted here only as mechanistic/regulatory context, not as an expression marker.",
  "AMPKa2, RBP10 (as a metacyclogenesis regulator), ZC3H45",
    "Reported as negative regulators of procyclic-to-metacyclic differentiation (Toh et al. 2021, Scientific Reports) -- a distinct tsetse-stage developmental transition, not the bloodstream slender-to-stumpy transition. RBP10's bloodstream slender-maintenance role (used in the Core marker set above) is a separate, independently established finding and should not be conflated with this metacyclogenesis result."
)

# Provenance summary: how many retained markers each source contributed.
provenance <- tibble::tribble(
  ~Source, ~Description, ~n_genes_contributed,
  "MacGregor & Matthews (2012), Nucleic Acids Research", "PAD1 regulatory-element paper", 1L,
  "Silvester, McWilliam & Matthews (2017), Pathogens (review)", "Review of cytological/molecular control of BSF life-cycle development", 6L,
  "Briggs et al. (2021), Nature Communications", "scRNA-seq of bloodstream T. brucei (slender/stumpy clusters, pseudotime)", 4L,
  "Larcombe et al. (2023), PNAS", "Developmental hierarchy / scarcity of replicative slender forms", 3L,
  "Rico et al. (2017), PLoS Pathogens, DOI 10.1371/journal.ppat.1006279", "ESAG9 / Surface Family 2, 5, 7", 27L
)

sheets <- list(
  Markers = markers,
  Excluded_or_ambiguous = as.data.frame(excluded),
  Provenance_notes = as.data.frame(provenance)
)

wb <- createWorkbook()
hstyle <- createStyle(textDecoration = "bold", fgFill = "#D9D9D9", border = "Bottom")
for (nm in names(sheets)) {
  addWorksheet(wb, nm)
  writeData(wb, nm, sheets[[nm]], headerStyle = hstyle)
  setColWidths(wb, nm, cols = seq_len(ncol(sheets[[nm]])), widths = "auto")
  freezePane(wb, nm, firstRow = TRUE)
}
out_path <- file.path(OUTPUT_DIR, "curated_lifestage_markers_v1.xlsx")
saveWorkbook(wb, out_path, overwrite = TRUE)
cat("\nWrote:", out_path, "\n")
