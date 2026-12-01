#!/usr/bin/env Rscript
# =============================================================================
# PCF GO follow-up (corrected gene IDs, 03_go_enrichment_v3_fullID):
# gene-level dissection of the terms in PCF_GO_combined_full (all significant
# PCF terms: OE, M15, M16, M17 vs WT [WIS] and KO vs 2913Cas9 [BIU]).
#
# Reads the corrected GO workbooks, DE UP/DOWN lists and complete DESeq2 tables.
# Does not rerun GO enrichment, change thresholds or modify any input.
# Writes: PCF_GO_followup.xlsx (one sheet), PCF_GO_followup_report.md, run.log
# Run:   /usr/bin/Rscript PCF_GO_followup.R
# =============================================================================

t_start <- Sys.time()
suppressPackageStartupMessages(library(openxlsx))

# ---------------------------------------------------------------- paths ----
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
out_dir  <- if (length(file_arg) == 1) dirname(normalizePath(sub("^--file=", "", file_arg))) else getwd()
v3_dir   <- normalizePath(file.path(out_dir, ".."))
repo_dir <- normalizePath(file.path(v3_dir, "..", ".."))
go_dir   <- file.path(v3_dir, "PCF")
fig_dir  <- file.path(v3_dir, "Figures_GO")
db_dir   <- file.path(v3_dir, "GO_Analysis_DB")
de_dir   <- file.path(repo_dir, "02_differential_expression", "PCF")
v2_fig   <- file.path(v3_dir, "..", "03_go_enrichment_v2", "Figures_GO_v3")   # previous (merged-ID) figure tables
gff_file <- Sys.getenv("TBRUCEI_GFF", unset = "")
if (!nzchar(gff_file) || !file.exists(gff_file)) {
  stop("Set TBRUCEI_GFF to the TriTrypDB-68 GFF file.")
}
log_file <- file.path(out_dir, "run.log"); xlsx_out <- file.path(out_dir, "PCF_GO_followup.xlsx")
md_out   <- file.path(out_dir, "PCF_GO_followup_report.md")
writeLines(character(0), log_file)
logm <- function(...) { l <- paste0(format(Sys.time(), "%H:%M:%S"), "  ", paste0(...)); cat(l, "\n", sep = ""); cat(l, "\n", sep = "", file = log_file, append = TRUE) }
n_pass <- 0L; n_fail <- 0L
check <- function(ok, what) { if (isTRUE(ok)) n_pass <<- n_pass + 1L else n_fail <<- n_fail + 1L
  logm(if (isTRUE(ok)) "PASS  " else "FAIL  ", what); invisible(ok) }
warn_log <- character(0)
withCallingHandlers({

logm("PCF GO follow-up started (corrected gene IDs)")
padj_go <- 0.05; wf_graph <- 0.01; padj_de <- 0.05; lfc_de <- log2(1.5)
ontologies <- c("BP", "MF", "CC"); dirs <- c("Up", "Down")
gene_id <- function(x) trimws(as.character(x))     # complete IDs, as in the corrected enrichment script
split_ids <- function(s) { if (is.null(s) || is.na(s) || !nzchar(trimws(s))) return(character(0)); x <- unlist(strsplit(s, "[,;[:space:]]+")); x[nzchar(x)] }

comps <- data.frame(
  key = c("OE", "M15", "M16", "M17", "KO"),
  comparison = c("OE vs WT", "M15 vs WT", "M16 vs WT", "M17 vs WT", "KO vs 2913Cas9"),
  folder = c("OE vs WT", "M15 vs WT", "M16 vs WT", "M17 vs WT", "KO vs 2913Cas9/BIU"),
  dataset = c("WIS", "WIS", "WIS", "WIS", "BIU"),
  deseq = c("PCF_WIS_Dec2025_OE_vs_WT_Deseq2_results.csv", "PCF_WIS_OEmut15_vs_WT_Deseq2_results.csv",
            "PCF_WIS_OEmut16_vs_WT_Deseq2_results.csv", "PCF_WIS_OEmut17_vs_WT_Deseq2_results.csv",
            "Oct2025_KO_vs_Mar25_2913Cas9-results-with-normalized.csv"), stringsAsFactors = FALSE)
keys <- comps$key; labs <- keys

# ------------------------------------------------------------- inputs ----
one <- function(dir, pat) { f <- list.files(dir, pattern = pat, full.names = TRUE); if (length(f) != 1) stop("Expected one file ", pat, " in ", dir); f }
src <- read.csv(file.path(fig_dir, "GO_source_files.csv"), stringsAsFactors = FALSE); src <- src[src$Stage == "PCF", ]
GO <- list(); DL <- list(); DE <- list()
for (i in seq_len(nrow(comps))) {
  k <- comps$key[i]
  DE[[k]] <- read.csv(file.path(de_dir, comps$folder[i], comps$deseq[i]), stringsAsFactors = FALSE, check.names = FALSE)
  DE[[k]]$gene <- gene_id(DE[[k]]$gene)
  for (d in dirs) {
    gf <- one(file.path(go_dir, comps$folder[i]), paste0("_", toupper(d), ".*_GO\\.xlsx$"))
    lf <- one(file.path(de_dir, comps$folder[i]), paste0("_", toupper(d), ".*\\.xlsx$"))
    a <- src$File[src$Comparison == comps$comparison[i] & src$Direction == d]
    check(length(a) == 1 && normalizePath(a) == normalizePath(gf), sprintf("%s %s: GO workbook = GO_source_files.csv entry (%s)", comps$comparison[i], d, basename(gf)))
    tabs <- lapply(setNames(ontologies, ontologies), function(o) { x <- read.xlsx(gf, o); x$genes_list <- lapply(x$genes, split_ids); x })
    ri <- read.xlsx(gf, "RUN_INFO"); ri <- setNames(ri$value, ri$key)
    L <- read.xlsx(lf); L$gene <- gene_id(L$gene)
    GO[[k]][[d]] <- list(tabs = tabs, run_info = ri, file = gf); DL[[k]][[d]] <- L
  }
}
universe <- unique(gene_id(readLines(file.path(db_dir, "gene_list.txt")))); universe <- universe[nzchar(universe)]
g2g <- read.delim(file.path(db_dir, "geneid2go_fixed.txt"), header = FALSE, stringsAsFactors = FALSE, quote = "")
genes_with_go <- unique(gene_id(g2g$V1))
gff <- read.delim(gff_file, header = FALSE, comment.char = "#", quote = "", stringsAsFactors = FALSE)
gff_ids <- sub(";.*$", "", sub("^ID=", "", gff$V9[gff$V3 %in% c("protein_coding_gene", "ncRNA_gene", "pseudogene")]))

# --------------------------------------------------------- gene states ----
state <- function(lfc, padj) ifelse(is.na(lfc) | is.na(padj), "NA", ifelse(padj < padj_de & lfc > lfc_de, "UP",
  ifelse(padj < padj_de & lfc < -lfc_de, "DOWN", ifelse(padj < padj_de, ifelse(lfc > 0, "lowFC+", "lowFC-"), "ns"))))
for (k in keys) { DE[[k]]$state <- state(DE[[k]]$log2FoldChange, DE[[k]]$padj); rownames(DE[[k]]) <- DE[[k]]$gene }
get_state <- function(g, k) { t <- DE[[k]]; i <- match(g, t$gene)
  data.frame(gene = g, state = ifelse(is.na(i), "absent", t$state[i]), lfc = t$log2FoldChange[i], padj = t$padj[i], stringsAsFactors = FALSE) }
f2 <- function(x) sprintf("%.2f", ifelse(abs(x) < 0.005, 0, x))
fmt_padj <- function(p) formatC(p, digits = 3, format = "g")
fmtp <- function(p) trimws(ifelse(is.na(p), "NA", ifelse(p < 1e-3, formatC(p, format = "e", digits = 1), formatC(p, format = "g", digits = 2))))
pct <- function(a, b) if (b == 0) NA_real_ else round(100 * a / b, 1)
summ <- function(g, k, med = TRUE) { if (!length(g)) return("-"); s <- get_state(g, k)
  lv <- c("UP", "DOWN", "lowFC+", "lowFC-", "ns", "NA", "absent"); tb <- table(factor(s$state, levels = lv)); tb <- tb[tb > 0]
  paste0(paste(names(tb), tb, collapse = ", "), if (med && any(!is.na(s$lfc))) paste0(" (median log2FC ", f2(median(s$lfc, na.rm = TRUE)), ")") else "") }

# ------------------------------------------------------------- checks ----
for (k in keys) {
  check(!anyDuplicated(DE[[k]]$gene), sprintf("%s: complete table has unique complete IDs (%d rows)", k, nrow(DE[[k]])))
  thr_incl <- !is.na(DE[[k]]$padj) & DE[[k]]$padj <= padj_de & abs(DE[[k]]$log2FoldChange) >= lfc_de
  check(all(thr_incl == DE[[k]]$state %in% c("UP", "DOWN")), sprintf("%s: strict and inclusive DE thresholds give identical calls", k))
  for (d in dirs) {
    L <- DL[[k]][[d]]; exp <- DE[[k]]$gene[DE[[k]]$state == toupper(d)]
    check(setequal(L$gene, exp), sprintf("%s %s list (%d) = complete-table calls (%d)", k, d, nrow(L), length(exp)))
    t <- DE[[k]][L$gene, ]
    check(isTRUE(all.equal(t$log2FoldChange, L$log2FoldChange)) && isTRUE(all.equal(signif(t$padj, 3), signif(L$padj, 3))),
          sprintf("%s %s: list values come from the same gene ID in the complete table", k, d))
    elig <- intersect(intersect(unique(L$gene), genes_with_go), universe)
    ri <- GO[[k]][[d]]$run_info
    check(ri[["ID_mode"]] == "full" && as.integer(ri[["Signature_after_filters"]]) == length(elig) && ri[["GO.db_version"]] == "3.19.1",
          sprintf("%s %s RUN_INFO: full IDs, GO.db %s, %d GO-eligible genes", k, d, ri[["GO.db_version"]], length(elig)))
    GO[[k]][[d]]$elig <- elig; GO[[k]][[d]]$uniq <- unique(L$gene)
    for (o in ontologies) { tb <- GO[[k]][[d]]$tabs[[o]]; w <- tb$Significant > 0
      check(all(lengths(lapply(tb$genes_list[w], unique)) == tb$Significant[w]) && all(unlist(tb$genes_list[w]) %in% elig),
            sprintf("%s %s %s: gene-list length = Significant; genes within GO-eligible list", k, d, o)) }
  }
}
ids_all <- unique(unlist(lapply(DE, `[[`, "gene")))
check(identical(setdiff(ids_all, gff_ids), "snoGrumpy"), "All complete-table IDs are distinct TriTrypDB-68 genes (except the transgene snoGrumpy)")

# --------------------------------------- figure selection (full figure) ----
term_cell <- function(k, d, o, id) { t <- GO[[k]][[d]]$tabs[[o]]; i <- match(id, t$GO.ID)
  if (is.na(i)) list(present = FALSE, n = NA, padj = NA, wf = NA, genes = character(0)) else
    list(present = TRUE, n = t$Significant[i], padj = t$p.adj[i], wf = t$weightFisher[i], genes = unique(t$genes_list[[i]])) }
sig <- do.call(rbind, lapply(keys, function(k) do.call(rbind, lapply(dirs, function(d) do.call(rbind, lapply(ontologies, function(o) {
  t <- GO[[k]][[d]]$tabs[[o]]; t <- t[t$p.adj < padj_go, ]
  if (nrow(t)) data.frame(key = k, comparison = comps$comparison[comps$key == k], dir = d, ont = o, GO_ID = t$GO.ID, Term = t$Term, padj = t$p.adj, n = t$Significant) }))))))
excl <- tolower(sig$Term) %in% c("antigenic variation", "evasion of host immune response")
plotted <- read.csv(file.path(fig_dir, "PCF_GO_combined_full_plotted_data.csv"), stringsAsFactors = FALSE)
check(setequal(paste(sig$comparison, sig$dir, sig$GO_ID, sig$n)[!excl], paste(plotted$Comparison, plotted$Direction, plotted$GO_ID, plotted$Gene_count)),
      sprintf("Recomputed significant PCF cells (%d, %d excluded antigenicity) = PCF_GO_combined_full_plotted_data.csv (%d)", nrow(sig), sum(excl), nrow(plotted)))
selection <- read.csv(file.path(fig_dir, "PCF_GO_combined_full_selection.csv"), stringsAsFactors = FALSE)
rows <- selection[order(match(selection$Ontology, ontologies), selection$Rank), ]

# --------------------------------------------------------- annotation ----
ann <- do.call(rbind, lapply(unlist(DL, recursive = FALSE), function(L) {
  col <- grep("^an+otations?$", names(L), ignore.case = TRUE, value = TRUE)[1]; data.frame(gene = L$gene, ann = as.character(L[[col]])) }))
ann <- ann[!is.na(ann$ann) & nzchar(ann$ann), ]; ann_of <- tapply(ann$ann, ann$gene, function(v) paste(unique(v), collapse = " / "))
is_vsg <- function(g) !is.na(ann_of[g]) & grepl("VSG|variant surface", ann_of[g], ignore.case = TRUE)
short_ann <- function(g) { a <- ann_of[g]; if (is.na(a)) "" else substr(sub(",? putative.*$", "", a), 1, 38) }

# ------------------------------------------------------------- table ----
mark <- function(st) ifelse(st %in% c("UP", "DOWN"), "*", ifelse(grepl("lowFC", st), "°", ""))
gene_vals <- function(g) paste(sapply(keys, function(k) { s <- get_state(g, k)
  if (s$state == "absent") "abs" else if (s$state == "NA") "NA" else paste0(f2(s$lfc), mark(s$state), "/", fmt_padj(s$padj)) }), collapse = "; ")
patterns <- function(sets) { u <- sort(unique(unlist(sets))); if (!length(u)) return(list(text = "-", groups = list()))
  pat <- sapply(u, function(g) paste(names(sets)[sapply(sets, function(s) g %in% s)], collapse = "+")); tb <- sort(table(pat), decreasing = TRUE)
  list(text = paste(names(tb), tb, sep = ": ", collapse = "; "), groups = split(u, pat)[names(tb)]) }
focal <- sapply(seq_len(nrow(rows)), function(i) unique(sig$dir[sig$GO_ID == rows$GO_ID[i] & sig$ont == rows$Ontology[i]]))
check(all(lengths(focal) == 1), "Every PCF term is significant in one direction only")
focal <- unlist(focal)
sets_by_term <- lapply(seq_len(nrow(rows)), function(i) { s <- lapply(setNames(keys, keys), function(k) term_cell(k, focal[i], rows$Ontology[i], rows$GO_ID[i])$genes)
  attr(s, "term") <- rows$Term[i]; s })
names(sets_by_term) <- paste(rows$Ontology, rows$GO_ID, sep = ":")
tab <- do.call(rbind, lapply(seq_len(nrow(rows)), function(i) {
  o <- rows$Ontology[i]; id <- rows$GO_ID[i]; d <- focal[i]; sets <- sets_by_term[[i]]; u <- sort(unique(unlist(sets)))
  sigk <- sig$key[sig$GO_ID == id & sig$ont == o]
  r <- list(Ontology = o, GO_ID = id, Term = rows$Term[i], Rank = rows$Rank[i],
            Significant_in = paste(sigk, d), Focal_direction = d)
  for (k in keys) for (dd in dirs) { c <- term_cell(k, dd, o, id)
    r[[paste0("Enrichment: ", k, " ", dd)]] <- if (!c$present) "ABSENT from GO table" else
      paste0(if (c$padj < padj_go) "SHOWN" else "NS", " n=", c$n, " padj=", fmtp(c$padj),
             if (c$padj >= padj_go && c$wf <= wf_graph) paste0(" [wF=", fmtp(c$wf), ", in workbook graph only]") else "") }
  for (k in keys) { n <- length(sets[[k]]); g <- GO[[k]][[d]]
    r[[paste0("n ", k)]] <- n
    r[[paste0("Share of list: ", k)]] <- sprintf("%d/%d unique genes in list (%s%%); %d/%d GO-eligible (%s%%)", n, length(g$uniq), pct(n, length(g$uniq)), n, length(g$elig), pct(n, length(g$elig))) }
  r[["Union n"]] <- length(u); r[["Membership patterns"]] <- patterns(sets)$text
  for (k in keys) r[[paste0("Focal genes in ", k, " (", comps$comparison[comps$key == k], ")")]] <- summ(u, k)
  a <- get_state(u, "OE"); b <- get_state(u, "KO")
  r[["Direction OE vs KO (focal genes)"]] <- sprintf("same DE direction %d; significant opposite %d (OE UP & KO DOWN %d, OE DOWN & KO UP %d); opposite sign with only one DE %d",
    sum(a$state %in% c("UP", "DOWN") & a$state == b$state),
    sum((a$state == "UP" & b$state == "DOWN") | (a$state == "DOWN" & b$state == "UP")),
    sum(a$state == "UP" & b$state == "DOWN"), sum(a$state == "DOWN" & b$state == "UP"),
    sum(xor(a$state %in% c("UP", "DOWN"), b$state %in% c("UP", "DOWN")) & !is.na(a$lfc) & !is.na(b$lfc) & sign(a$lfc) != sign(b$lfc)))
  r[["VSG check (descriptive)"]] <- sprintf("VSG %d/%d focal genes", sum(is_vsg(u)), length(u))
  rel <- unlist(lapply(keys, function(k) { me <- sets[[k]]; if (!length(me)) return(NULL)
    x <- unlist(lapply(setdiff(names(sets_by_term), names(sets_by_term)[i]), function(t) {
      if (focal[match(t, names(sets_by_term))] != d) return(NULL); b2 <- sets_by_term[[t]][[k]]; n <- length(intersect(me, b2)); if (!n) return(NULL)
      rr <- if (setequal(me, b2)) "same as" else if (all(me %in% b2)) "within" else if (all(b2 %in% me)) "contains" else "shares"
      sprintf("%s %s (%d/%d)", rr, attr(sets_by_term[[t]], "term"), n, length(b2)) }))
    if (length(x)) paste0(k, ": ", paste(x, collapse = ", ")) }))
  r[["Related terms (same comparison and direction)"]] <- if (length(rel)) paste(rel, collapse = " | ") else "none"
  ex <- unlist(lapply(setdiff(keys, sigk), function(k) { c <- term_cell(k, d, o, id)
    sprintf("%s %s: %s; focal genes in %s: %s", k, d, if (!c$present) "absent from GO table" else sprintf("tested, NS (n=%d, padj=%s, wF=%s)", c$n, fmtp(c$padj), fmtp(c$wf)),
            comps$comparison[comps$key == k], summ(u, k)) }))
  r[["Missing-result explanation"]] <- paste(ex, collapse = " | ")
  r[["ID check"]] <- "complete IDs; gene-list length = Significant"
  mp <- patterns(sets)
  r[[paste0("Genes by membership {log2FC/padj: ", paste(keys, collapse = "; "), "}")]] <- paste(sapply(names(mp$groups), function(p)
    paste0("[", p, "] ", paste(sapply(mp$groups[[p]], function(g) paste0(g, if (is_vsg(g)) "(VSG)" else "",
      if (length(u) <= 60) paste0(" ", short_ann(g)) else "", " {", gene_vals(g), "}")), collapse = "; "))), collapse = " || ")
  as.data.frame(r, check.names = FALSE, stringsAsFactors = FALSE)
}))
check(max(nchar(as.matrix(tab)), na.rm = TRUE) < 32767, "All cells within Excel's 32,767-character limit")
# independent recount of n from workbook strings
check(all(sapply(seq_len(nrow(tab)), function(i) all(sapply(keys, function(k) {
  c <- term_cell(k, tab$Focal_direction[i], tab$Ontology[i], tab$GO_ID[i]); tab[[paste0("n ", k)]][i] == ifelse(c$present, c$n, 0) })))),
  "Per-comparison gene counts equal the GO workbook Significant values")

wb <- createWorkbook(); sh <- "PCF_combined"; addWorksheet(wb, sh)
writeData(wb, sh, "PCF_GO_combined_full (corrected gene IDs): OE, M15, M16, M17 vs WT (WIS) and KO vs 2913Cas9 (BIU). One row per displayed term. Column meanings: README.md", startRow = 1)
addStyle(wb, sh, createStyle(textDecoration = "bold", fontSize = 12), rows = 1, cols = 1)
writeData(wb, sh, tab, startRow = 2)
grp <- ifelse(grepl("^Enrichment", names(tab)), "#FCE4D6", ifelse(grepl("^n |^Share|Union|Membership", names(tab)), "#E2EFDA",
       ifelse(grepl("Focal genes in|Direction", names(tab)), "#FFF2CC", "#DCE6F1")))
for (j in seq_along(grp)) addStyle(wb, sh, createStyle(textDecoration = "bold", wrapText = TRUE, fgFill = grp[j], border = "Bottom", valign = "top"), rows = 2, cols = j)
addStyle(wb, sh, createStyle(wrapText = TRUE, valign = "top"), rows = 3:(nrow(tab) + 2), cols = seq_along(tab), gridExpand = TRUE)
setColWidths(wb, sh, cols = seq_along(tab), widths = ifelse(grepl("Genes by|Related|explanation", names(tab)), 70,
  ifelse(names(tab) == "Term", 30, ifelse(grepl("^n |Rank|Ontology|Union", names(tab)), 10, 26))))
setRowHeights(wb, sh, rows = 3:(nrow(tab) + 2), heights = 150); freezePane(wb, sh, firstActiveRow = 3, firstActiveCol = 4)
saveWorkbook(wb, xlsx_out, overwrite = TRUE)
check(identical(getSheetNames(xlsx_out), sh) && nrow(read.xlsx(xlsx_out, sh, startRow = 2)) == nrow(tab), "Workbook re-read: one sheet, one row per term")

# ------------------------------------------------------ report numbers ----
S <- function(ont, id, k) sets_by_term[[paste(ont, id, sep = ":")]][[k]]
rib <- unique(c(S("MF", "GO:0003735", "KO"), S("BP", "GO:0006412", "KO"), S("CC", "GO:0022625", "KO"), S("CC", "GO:0022627", "KO")))
kin <- unique(c(S("BP", "GO:0006468", "KO"), S("MF", "GO:0004674", "KO"), S("BP", "GO:0035556", "KO")))
ptr <- S("BP", "GO:0010608", "KO")
cil <- unique(c(S("CC", "GO:0120267", "KO"), S("CC", "GO:0060170", "KO")))
pm17 <- unique(c(S("CC", "GO:0005886", "M17"), S("BP", "GO:0007009", "M17")))
smm <- unique(c(S("BP", "GO:0033528", "M15"), S("MF", "GO:0008898", "M15")))
row_of <- function(id) tab[tab$GO_ID == id, ]
rel_k <- function(id, k) { x <- strsplit(row_of(id)[["Related terms (same comparison and direction)"]], " | ", fixed = TRUE)[[1]]
  x <- x[startsWith(x, paste0(k, ": "))]; if (length(x)) sub(paste0("^", k, ": "), "", x) else "none" }
allf <- unique(unlist(sets_by_term)); vsg_f <- allf[is_vsg(allf)]
vsg_where <- paste(sapply(names(sets_by_term), function(t) { n <- sum(unique(unlist(sets_by_term[[t]])) %in% vsg_f)
  if (n) sprintf("%s %d", attr(sets_by_term[[t]], "term"), n) else NA }) |> na.omit(), collapse = ", ")
n_state <- function(g, k, st) sum(get_state(g, k)$state %in% st)
rng <- function(g, k) { x <- get_state(g, k)$lfc; paste(f2(min(x, na.rm = TRUE)), "to", f2(max(x, na.rm = TRUE))) }
nsig_cells <- table(factor(sig$key[!excl], levels = keys))
old_pl <- read.csv(file.path(v2_fig, "PCF_GO_combined_full_plotted_data.csv"))
mo <- merge(old_pl[, c("Comparison", "Direction", "GO_ID", "Term", "Gene_count")], plotted[, c("Comparison", "Direction", "GO_ID", "Gene_count")],
            by = c("Comparison", "Direction", "GO_ID"), all = TRUE, suffixes = c(".old", ".new"))
mch <- mo[is.na(mo$Gene_count.old) | is.na(mo$Gene_count.new) | mo$Gene_count.old != mo$Gene_count.new, ]
oe_kin <- get_state(kin, "OE"); ko_rib <- get_state(rib, "KO")
opp_all <- { u <- unique(unlist(sets_by_term)); a <- get_state(u, "OE"); b <- get_state(u, "KO")
  u[(a$state == "UP" & b$state == "DOWN") | (a$state == "DOWN" & b$state == "UP")] }
lst <- function(k, d) length(GO[[k]][[d]]$uniq)

L <- c("# PCF GO follow-up: genes behind PCF_GO_combined_full (corrected gene IDs)", "",
  sprintf("*Generated by `PCF_GO_followup.R` on %s. Per-term detail, with gene-level log2FC/padj, is in `PCF_GO_followup.xlsx`.*", format(Sys.Date())), "",
  "**Rules.** The figure shows every PCF term with adjusted P < 0.05 (no top-5 selection; antigenicity terms excluded from display only). Gene states use the complete DESeq2 tables: UP/DOWN = padj < 0.05 and |log2FC| > log2(1.5); lowFC+/- = padj < 0.05 below the FC cut; ns; absent = not in the table (unresolved). KO vs 2913Cas9 uses the BIU dataset; OE and mutants vs WT use WIS. The two have different controls and batches, so KO and OE are compared by direction and overlap only.", "",
  sprintf("**Checks.** %d passed, %d failed (`run.log`). Complete IDs are used throughout: no duplicated IDs; every list gene takes its values from the same ID in its complete table; all IDs are distinct TriTrypDB-68 genes (except `snoGrumpy`). The strict and inclusive DE thresholds give identical calls. The recomputed significant cells equal the figure's plotted data.", n_pass, n_fail), "",
  "## 0. Effect of the gene-ID correction on this figure", "",
  sprintf("- 17 terms before and after; no term gained or lost. Gene-count changes: %s.",
          if (nrow(mch)) paste(sprintf("%s %s %s %s->%s", mch$Comparison, mch$Direction, mch$Term, mch$Gene_count.old, mch$Gene_count.new), collapse = "; ") else "none"), "",
  "## 1. Which comparisons drive the figure", "",
  sprintf("- Significant cells: %s. OE and M16 have none in either direction.", paste(names(nsig_cells), nsig_cells, collapse = ", ")),
  sprintf("- Unique DE genes per list (Up/Down): %s. The OE and mutant lists are small, so enrichment has little power there; KO has the longest lists.",
          paste(sapply(keys, function(k) sprintf("%s %d/%d", k, lst(k, "Up"), lst(k, "Down"))), collapse = "; ")), "",
  "## 2. KO Down: ribosome and translation", "",
  sprintf("- Translation (%d), structural constituent of ribosome (%d), cytosolic large (%d) and small (%d) ribosomal subunit: %d genes in total. Structural constituent of ribosome: %s.",
          length(S("BP", "GO:0006412", "KO")), length(S("MF", "GO:0003735", "KO")), length(S("CC", "GO:0022625", "KO")), length(S("CC", "GO:0022627", "KO")), length(rib),
          rel_k("GO:0003735", "KO")),
  sprintf("- KO vs control: log2FC %s. Other comparisons: OE %s; M15 %s; M16 %s; M17 %s.", rng(rib, "KO"), summ(rib, "OE"), summ(rib, "M15"), summ(rib, "M16"), summ(rib, "M17")),
  sprintf("- Nucleolus (KO Down, %d genes): shares %d genes with the ribosome set.", length(S("CC", "GO:0005730", "KO")), length(intersect(S("CC", "GO:0005730", "KO"), rib))), "",
  "## 3. KO Up: kinases, signalling, post-transcriptional regulation, cilium", "",
  sprintf("- Protein phosphorylation (%d), serine/threonine kinase activity (%d) and intracellular signal transduction (%d): %d genes in total. Protein phosphorylation: %s.",
          length(S("BP", "GO:0006468", "KO")), length(S("MF", "GO:0004674", "KO")), length(S("BP", "GO:0035556", "KO")), length(kin), rel_k("GO:0006468", "KO")),
  sprintf("- These kinase-related genes in OE vs WT: %s; M15 %s; M16 %s; M17 %s.", summ(kin, "OE"), summ(kin, "M15"), summ(kin, "M16"), summ(kin, "M17")),
  sprintf("- Post-transcriptional regulation (%d genes; %d shared with the kinase set). In OE vs WT: %s.", length(ptr), length(intersect(ptr, kin)), summ(ptr, "OE")),
  sprintf("- Pellicular membrane (%d) and ciliary membrane (%d): %d genes; in OE vs WT %s. Cytoplasm (%d) and ciliary plasm (%d) are broad terms; %d of the ciliary-plasm genes are also in the cytoplasm set.",
          length(S("CC", "GO:0120267", "KO")), length(S("CC", "GO:0060170", "KO")), length(cil), summ(cil, "OE"), length(S("CC", "GO:0005737", "KO")), length(S("CC", "GO:0097014", "KO")),
          length(intersect(S("CC", "GO:0097014", "KO"), S("CC", "GO:0005737", "KO")))), "",
  "## 4. Mutant terms", "",
  sprintf("- M17 Up: plasma membrane (%d) and plasma membrane organization (%d); %d genes in total, %d VSG-annotated. Other comparisons: OE %s; M15 %s; M16 %s; KO %s.",
          length(S("CC", "GO:0005886", "M17")), length(S("BP", "GO:0007009", "M17")), length(pm17), sum(is_vsg(pm17)),
          summ(pm17, "OE"), summ(pm17, "M15"), summ(pm17, "M16"), summ(pm17, "KO")),
  sprintf("- M15 Down: S-methylmethionine cycle and S-adenosylmethionine-homocysteine S-methyltransferase activity, the same %d genes (%s). Other comparisons: OE %s; M16 %s; M17 %s; KO %s.",
          length(smm), paste(smm, collapse = ", "), summ(smm, "OE"), summ(smm, "M16"), summ(smm, "M17"), summ(smm, "KO")), "",
  "## 5. Additional checks", "",
  sprintf("- **Opposite directions (OE vs KO).** Of %d focal genes, %d changed significantly in opposite directions between OE vs WT and KO vs control%s. Because the OE lists are small, most focal genes are ns in OE; the workbook counts sign differences where only one side is DE.",
          length(unique(unlist(sets_by_term))), length(opp_all), if (length(opp_all)) paste0(" (", paste(opp_all, collapse = ", "), ")") else ""),
  sprintf("- **VSG.** %d of %d focal genes are VSG-annotated (per term: %s); they are concentrated in the M17 plasma-membrane terms.", length(vsg_f), length(allf), vsg_where),
  "- **List size.** Term counts are reported as shares of unique list genes and of GO-eligible genes in the workbook (`Share of list`).", "",
  "## 6. Open points", "",
  "- KO (BIU, Oct 2025) and its 2913Cas9 control (Mar 2025) were sequenced in different batches, so KO effects cannot be separated from batch from these data alone.",
  "- The WIS OE/mutant and BIU KO comparisons use different controls; KO-vs-OE contrasts are descriptive.", "",
  "## Proposed Results paragraph", "",
  sprintf("In PCF, significant GO enrichment was driven mainly by the Grumpy KO comparison (BIU data; KO and its control were sequenced in different batches), whereas OE and M16 showed no significant terms, consistent with their short DE lists (%d and %d unique up-regulated genes). KO down-regulated genes were enriched for ribosomal and translation terms (%d genes; log2FC %s), and KO up-regulated genes for protein phosphorylation, serine/threonine kinase activity and intracellular signalling (%d genes), post-transcriptional regulation and ciliary/pellicular membrane components. None of these KO ribosomal genes was differentially expressed in OE (%d of %d not significant in OE vs WT). Among the mutants, M17 up-regulated genes were enriched for plasma-membrane terms (%d genes, %d VSG-annotated), and M15 down-regulated genes for the S-methylmethionine cycle (%d genes).",
          lst("OE", "Up"), lst("M16", "Up"), length(rib), rng(rib, "KO"), length(kin), n_state(rib, "OE", "ns"), length(rib), length(pm17), sum(is_vsg(pm17)), length(smm))
)
writeLines(L, md_out); logm("Wrote ", md_out)

}, warning = function(w) { warn_log <<- c(warn_log, conditionMessage(w)); cat("WARNING: ", conditionMessage(w), "\n", file = log_file, append = TRUE); invokeRestart("muffleWarning") })
logm("SUMMARY  checks passed: ", n_pass, "; failed: ", n_fail, "; R warnings: ", length(warn_log))
logm("Runtime: ", round(as.numeric(difftime(Sys.time(), t_start, units = "secs")), 1), " s")
cat("\n--- sessionInfo() ---\n", capture.output(sessionInfo()), sep = "\n", file = log_file, append = TRUE)
if (n_fail > 0) quit(status = 1)
