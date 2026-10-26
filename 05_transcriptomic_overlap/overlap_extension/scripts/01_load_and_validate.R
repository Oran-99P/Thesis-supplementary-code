# Purpose: Load the seven BSF DESeq2 result tables, the approved UP/DOWN lists,
#   the Briggs et al. (2021) marker DB and TriTrypDB-68 gene annotation; build
#   one status/statistics row per gene; and validate the inputs against the
#   approved outputs (DE lists, prefilter, nine pairwise overlap workbooks,
#   three-way counts, approved enrichment results).
# Inputs: see 00_config.R (DEG_ROOT, COUNTS_DIR, OVERLAP_DIR, MARKER_DB,
#   APPROVED_ENR, GFF_FILE).
# Outputs: intermediate/data.rds; intermediate/validation_01.rds;
#   intermediate/input_manifest.rds
# Required packages: readxl, openxlsx, tools
# Usage: Rscript 01_load_and_validate.R (from scripts/)

if (!exists("REGISTRY")) source("00_config.R")

checks <- list()
add_check <- function(check, detail, pass) {
  checks[[length(checks) + 1]] <<- data.frame(Script = "01", Check = check, Detail = detail,
                                              Result = ifelse(pass, "PASS", "FAIL"), stringsAsFactors = FALSE)
  if (!pass) warning("Validation FAILED: ", check, " | ", detail, call. = FALSE)
}

# ---- DE tables and lists ----
read_list <- function(path) {
  df <- suppressMessages(as.data.frame(read_excel(path)))
  id_col <- intersect(c("gene", "Gene", "GeneID", "gene_id"), colnames(df))[1]
  ann_col <- which(tolower(colnames(df)) %in% c("annotation", "annotations", "annnotation", "annnotations"))
  ids <- normalize_gene_id(df[[id_col]])
  ann <- if (length(ann_col) == 1) as.character(df[[ann_col]]) else rep(NA_character_, length(ids))
  keep <- !is.na(ids) & nzchar(ids) & tolower(ids) != tolower(SNOGRUMPY_ID)
  list(ids = unique(ids[keep]), ann = setNames(ann[keep], ids[keep]))
}

sets <- list(); stats <- list(); de_annotation <- character(0)
for (i in seq_len(nrow(REGISTRY))) {
  r <- REGISTRY[i, ]; comp <- r$Comparison
  full <- read.csv(file.path(DEG_ROOT, r$full_file), check.names = FALSE, stringsAsFactors = FALSE)
  full$gene <- normalize_gene_id(full$gene)
  add_check("Full table has unique gene IDs", comp, !any(duplicated(full$gene)))
  add_check("No NA log2FoldChange / pvalue / padj in full table", comp,
            !any(is.na(full$log2FoldChange) | is.na(full$pvalue) | is.na(full$padj)))
  sno_in_full <- any(tolower(full$gene) == tolower(SNOGRUMPY_ID))
  full <- full[tolower(full$gene) != tolower(SNOGRUMPY_ID), ]

  up <- read_list(file.path(DEG_ROOT, r$up_file)); dn <- read_list(file.path(DEG_ROOT, r$down_file))
  de_annotation <- c(de_annotation, up$ann, dn$ann)

  rule_up <- full$gene[full$padj <= PADJ_MAX & full$log2FoldChange >= LFC_MIN]
  rule_dn <- full$gene[full$padj <= PADJ_MAX & full$log2FoldChange <= -LFC_MIN]
  add_check("UP list = approved rule applied to full table", sprintf("%s: list %d, rebuilt %d", comp, length(up$ids), length(rule_up)),
            setequal(up$ids, rule_up))
  add_check("DOWN list = approved rule applied to full table", sprintf("%s: list %d, rebuilt %d", comp, length(dn$ids), length(rule_dn)),
            setequal(dn$ids, rule_dn))
  add_check("No gene in both UP and DOWN", comp, length(intersect(up$ids, dn$ids)) == 0)

  # Prefilter: full table = genes with rowSums(counts) >= 10 over this comparison's samples.
  fc <- read.table(file.path(COUNTS_DIR, r$counts_file), header = TRUE, sep = "\t", check.names = FALSE, comment.char = "#")
  cd <- read.table(file.path(DEG_ROOT, r$coldata_file), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  m <- round(as.matrix(fc[, intersect(cd$SampleID, colnames(fc)), drop = FALSE]))
  kept <- drop_sno(normalize_gene_id(fc$Geneid[rowSums(m) >= 10]))
  add_check("Full table = genes with rowSums(counts) >= 10 (snoGrumpy excluded)",
            sprintf("%s: %d samples, %d genes kept, %d in table", comp, ncol(m), length(kept), nrow(full)),
            setequal(kept, full$gene))

  sets[[comp]] <- list(tested = full$gene, UP = up$ids, DOWN = dn$ids, sno_in_full = sno_in_full,
                       n_featurecounts = nrow(fc))
  stats[[comp]] <- full[, c("gene", "baseMean", "log2FoldChange", "pvalue", "padj")]
}

# ---- Annotation: TriTrypDB-68 gene features ----
gff <- readLines(GFF_FILE)
gl <- grep("^[^#][^\t]*\t[^\t]*\t[A-Za-z_]*gene\t", gff, value = TRUE)
attr_val <- function(lines, key) {
  v <- ifelse(grepl(paste0("(^|;)", key, "="), lines), sub(paste0(".*(^|;)", key, "=([^;]*).*"), "\\2", lines), NA_character_)
  vapply(v, function(s) if (is.na(s)) NA_character_ else URLdecode(s), character(1), USE.NAMES = FALSE)
}
attrs <- sub("^([^\t]*\t){8}", "", gl)
gff_ann <- data.frame(GeneID = attr_val(attrs, "ID"), Gene_type = sub("^([^\t]*\t){2}([^\t]*)\t.*", "\\2", gl),
                      Gene_name = attr_val(attrs, "Name"), Description = attr_val(attrs, "description"),
                      stringsAsFactors = FALSE)
gff_ann <- gff_ann[!duplicated(gff_ann$GeneID), ]

# ---- Marker DB (approved, unchanged) ----
db  <- as.data.frame(read_excel(MARKER_DB, sheet = "Marker_DB"))
raw <- as.data.frame(read_excel(MARKER_DB, sheet = "Cluster_markers_raw"))
add_check("Marker DB composition as approved (61 stumpy, 451 slender, 4 ambiguous)",
          paste(names(table(db$Stage)), table(db$Stage), collapse = "; "),
          identical(as.integer(table(db$Stage)[c("Ambiguous", "Slender", "Stumpy")]), c(4L, 451L, 61L)))
STUMPY  <- db$Gene_ID[db$Stage == "Stumpy"]
SLENDER <- db$Gene_ID[db$Stage == "Slender"]
AMBIG   <- db$Gene_ID[db$Stage == "Ambiguous"]
CLUSTERS <- lapply(split(raw$Gene_ID, raw$Cluster), unique)

# ---- Gene table: union of all seven tested sets ----
all_genes <- sort(unique(unlist(lapply(sets, `[[`, "tested"))))
genes <- data.frame(GeneID = all_genes, stringsAsFactors = FALSE)
ga <- gff_ann[match(all_genes, gff_ann$GeneID), ]
genes$Gene_name_TriTrypDB68   <- ga$Gene_name
genes$Description_TriTrypDB68 <- ga$Description
genes$Annotation_DE_workbooks <- unname(de_annotation[match(all_genes, names(de_annotation))])
add_check("Every tested gene has a TriTrypDB-68 gene record", sprintf("%d of %d", sum(!is.na(ga$GeneID)), length(all_genes)),
          all(!is.na(ga$GeneID)))
dbm <- db[match(all_genes, db$Gene_ID), ]
genes$Briggs_stage <- ifelse(is.na(dbm$Stage), "Not a marker", dbm$Stage)
genes$Stumpy_marker  <- all_genes %in% STUMPY
genes$Slender_marker <- all_genes %in% SLENDER
genes$Ambiguous_stage_marker <- all_genes %in% AMBIG
for (cl in c("Slender A", "Slender B", "Stumpy A", "Stumpy B")) {
  genes[[paste0("Briggs_", gsub(" ", "_", cl))]] <- all_genes %in% CLUSTERS[[cl]]
}
genes$Briggs_gene_symbol <- dbm$Gene_Symbol
for (comp in COMPS) {
  s <- stats[[comp]][match(all_genes, stats[[comp]]$gene), ]
  genes[[paste0("log2FC_", comp)]] <- s$log2FoldChange
  genes[[paste0("padj_", comp)]]   <- s$padj
  genes[[paste0("Status_", comp)]] <- gene_status(sets, comp, all_genes)
}
add_check("snoGrumpy absent from gene table", "", !any(tolower(all_genes) == tolower(SNOGRUMPY_ID)))
add_check("Statistics present exactly where the gene is tested", "all 7 comparisons",
          all(vapply(COMPS, function(c) all(is.na(genes[[paste0("padj_", c)]]) == (genes[[paste0("Status_", c)]] == "not_tested")), logical(1))))

# ---- Reconstruct the nine approved pairwise workbooks ----
for (i in seq_len(nrow(PAIRWISE))) {
  p <- PAIRWISE[i, ]; A <- sets[[p$A]]; B <- sets[[p$B]]
  aa <- union(A$UP, A$DOWN); bb <- union(B$UP, B$DOWN)
  rec <- list(UP_in_both = intersect(A$UP, B$UP), DOWN_in_both = intersect(A$DOWN, B$DOWN),
              UP_in_A_and_DOWN_in_B = intersect(A$UP, B$DOWN), DOWN_in_A_and_UP_in_B = intersect(A$DOWN, B$UP),
              Significant_only_in_A = setdiff(aa, bb), Significant_only_in_B = setdiff(bb, aa))
  wb <- list.files(file.path(OVERLAP_DIR, p$dir), pattern = "\\.xlsx$", full.names = TRUE)
  for (s in CATEGORY_SHEETS) {
    w <- suppressMessages(as.data.frame(read_excel(wb, sheet = s)))
    g <- if ("GeneID" %in% names(w)) w$GeneID else character(0)
    add_check("Approved pairwise category reproduced from DE lists", sprintf("%s / %s: workbook %d, rebuilt %d", p$dir, s, length(g), length(rec[[s]])),
              setequal(g, rec[[s]]))
  }
}

# ---- Approved three-way counts (original, direction-specific, non-strict definition) ----
tw <- as.data.frame(read_excel(file.path(OVERLAP_DIR, "00_supplementary_3way_M15_M16_M17_vs_WT_counts.xlsx")))
for (d in c("UP", "DOWN")) {
  a <- sets$M15_vs_WT[[d]]; b <- sets$M16_vs_WT[[d]]; c <- sets$M17_vs_WT[[d]]
  rebuilt <- c(length(Reduce(intersect, list(a, b, c))), length(setdiff(a, union(b, c))),
               length(setdiff(b, union(a, c))), length(setdiff(c, union(a, b))))
  ref <- unlist(tw[tw$Direction == d, c("Shared_all_three", "M15_only", "M16_only", "M17_only")])
  add_check("Approved three-way counts reproduced", sprintf("%s: %s", d, paste(rebuilt, collapse = "/")), all(rebuilt == ref))
}

# ---- Approved enrichment (28 tests) reproduced with its own universe (incl. snoGrumpy) ----
appr <- as.data.frame(read_excel(APPROVED_ENR, sheet = "Enrichment_results"))
mset <- list(Stumpy = STUMPY, Slender = SLENDER)
lab <- setNames(c("OE vs WT", "M15 vs WT", "M16 vs WT", "M17 vs WT", "M15 vs OE", "M16 vs OE", "M17 vs OE"), COMPS)
maxdiff <- 0
for (comp in COMPS) for (d in c("UP", "DOWN")) for (ms in names(mset)) {
  N <- length(sets[[comp]]$tested) + sets[[comp]]$sno_in_full
  K <- length(intersect(mset[[ms]], sets[[comp]]$tested)); n <- length(sets[[comp]][[d]])
  x <- length(intersect(sets[[comp]][[d]], mset[[ms]]))
  p <- phyper(x - 1, K, N - K, n, lower.tail = FALSE)
  ref <- appr[appr$Comparison == lab[comp] & appr$Direction == d & appr$Marker_set == ms, ]
  maxdiff <- max(maxdiff, abs(p - ref$p_value) / ref$p_value, abs(x - ref$n_overlap))
}
add_check("Approved 28-test enrichment reproduced (approved universe incl. snoGrumpy)",
          sprintf("max relative difference %.2e", maxdiff), maxdiff < 1e-9)
rep_counts <- c(length(intersect(sets$M15_vs_WT$UP, STUMPY)), length(intersect(sets$M16_vs_WT$UP, STUMPY)),
                length(intersect(sets$M15_vs_OE$DOWN, SLENDER)))
add_check("Reported reference counts (19 / 8 / 31)", paste(rep_counts, collapse = " / "), all(rep_counts == c(19, 8, 31)))

# ---- Input manifest ----
inputs <- c(file.path(DEG_ROOT, c(REGISTRY$full_file, REGISTRY$up_file, REGISTRY$down_file, REGISTRY$coldata_file)),
            file.path(COUNTS_DIR, REGISTRY$counts_file),
            list.files(OVERLAP_DIR, pattern = "\\.xlsx$", recursive = TRUE, full.names = TRUE),
            MARKER_DB, APPROVED_ENR, GFF_FILE)
manifest <- data.frame(File = inputs, Bytes = file.size(inputs), MD5 = unname(tools::md5sum(inputs)), stringsAsFactors = FALSE)

saveRDS(list(sets = sets, genes = genes, STUMPY = STUMPY, SLENDER = SLENDER, AMBIG = AMBIG,
             CLUSTERS = CLUSTERS, db = db), file.path(INTER_DIR, "data.rds"))
saveRDS(do.call(rbind, checks), file.path(INTER_DIR, "validation_01.rds"))
saveRDS(manifest, file.path(INTER_DIR, "input_manifest.rds"))
v <- do.call(rbind, checks)
cat("01: genes =", nrow(genes), "| checks:", sum(v$Result == "PASS"), "PASS,", sum(v$Result == "FAIL"), "FAIL\n")
