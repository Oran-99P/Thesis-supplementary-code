#!/usr/bin/env Rscript
# =============================================================================
# BSF GO follow-up (corrected gene IDs, 03_go_enrichment_v3_fullID): gene-level dissection of the terms shown in the thesis
# BSF GO figures (panel A = BSF_GO_vs_WT_main, panel B = BSF_GO_mutants_vs_OE_main).
#
# Reads existing GO workbooks, DE UP/DOWN lists and complete DESeq2 tables.
# Does NOT rerun GO enrichment, change thresholds or modify any input file.
# Writes exactly: BSF_GO_followup.xlsx, BSF_GO_followup_report.md, run.log
# (README.md is maintained by hand next to this script).
#
# Run:  /usr/bin/Rscript BSF_GO_followup.R      (from any working directory)
# =============================================================================

t_start <- Sys.time()
suppressPackageStartupMessages({
  library(openxlsx)
  library(parallel)
})

# ---------------------------------------------------------------- paths ----
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
out_dir <- if (length(file_arg) == 1) dirname(normalizePath(sub("^--file=", "", file_arg))) else getwd()
v3_dir   <- normalizePath(file.path(out_dir, ".."))                  # 03_go_enrichment_v3_fullID
repo_dir <- normalizePath(file.path(v3_dir, "..", ".."))             # Thesis-supplementary-code
go_dir   <- file.path(v3_dir, "BSF")
fig_dir  <- file.path(v3_dir, "Figures_GO")
db_dir   <- file.path(v3_dir, "GO_Analysis_DB")
# Previous follow-up (merged base IDs), used only to report what changed.
prev_xlsx <- file.path(v3_dir, "..", "03_go_enrichment_v2", "GO_followup", "BSF_GO_followup.xlsx")
de_dir   <- file.path(repo_dir, "02_differential_expression", "BSF")
# Project genome annotation (TriTrypDB release 68, T. brucei TREU927) - used to check that IDs are distinct genes.
gff_file <- Sys.getenv("TBRUCEI_GFF", unset = "")
if (!nzchar(gff_file) || !file.exists(gff_file)) {
  stop("Set TBRUCEI_GFF to the TriTrypDB-68 GFF file.")
}

log_file <- file.path(out_dir, "run.log")
xlsx_out <- file.path(out_dir, "BSF_GO_followup.xlsx")
md_out   <- file.path(out_dir, "BSF_GO_followup_report.md")
writeLines(character(0), log_file)
logm <- function(...) {
  line <- paste0(format(Sys.time(), "%H:%M:%S"), "  ", paste0(...))
  cat(line, "\n", sep = "")
  cat(line, "\n", sep = "", file = log_file, append = TRUE)
}
n_fail <- 0L; n_pass <- 0L
check <- function(ok, what) {
  if (isTRUE(ok)) n_pass <<- n_pass + 1L else n_fail <<- n_fail + 1L
  logm(if (isTRUE(ok)) "PASS  " else "FAIL  ", what)
  invisible(ok)
}
flags <- character(0)
flag <- function(what) { flags <<- c(flags, what); logm("FLAG  ", what) }
warn_log <- character(0)
withCallingHandlers({

logm("BSF GO follow-up started")
logm("Output directory: ", out_dir)

# ---------------------------------------------------------- thresholds ----
padj_go   <- 0.05          # combined figures: adjusted P strictly < 0.05
wf_graph  <- 0.01          # workbook-embedded graphs: weightFisher <= 0.01 (kept separate)
padj_de   <- 0.05          # DE lists: padj < 0.05
lfc_de    <- log2(1.5)     # DE lists: |log2FC| > log2(1.5) = 0.585
top_n     <- 5L            # main figure: top 5 terms per ontology
excluded_terms <- c("antigenic variation", "evasion of host immune response")
ontologies <- c("BP", "MF", "CC")
dirs <- c("Up", "Down")

# ---------------------------------------------------------- manifest ----
comps <- data.frame(
  key        = c("OE", "M15", "M16", "M17", "M15vOE", "M16vOE", "M17vOE"),
  label      = c("OE", "M15", "M16", "M17", "M15", "M16", "M17"),
  comparison = c("OE vs WT", "M15 vs WT", "M16 vs WT", "M17 vs WT",
                 "M15 vs OE", "M16 vs OE", "M17 vs OE"),
  deseq      = c("BSF_WIS_Feb26_OE_vs_WT_Deseq2_results.csv",
                 "BSF_WIS_Feb26_OEmut15_vs_WT_Deseq2_results.csv",
                 "BSF_WIS_Feb26_OEmut16_vs_WT_Deseq2_results.csv",
                 "BSF_WIS_Feb26_OEmut17_vs_WT_Deseq2_results.csv",
                 "OE_mut15_vs_OE_results-with-normalized.csv",
                 "OE_mut16_vs_OE_results-with-normalized.csv",
                 "OE_mut17_vs_OE_results-with-normalized.csv"),
  stringsAsFactors = FALSE)
panelA <- comps$key[1:4]
panelB <- comps$key[5:7]
mutants <- c("M15", "M16", "M17")
vsOE <- setNames(paste0(mutants, "vOE"), mutants)

# Complete gene IDs, exactly as in GOEnrichment_for_all_Grumpy_fullID.R (whitespace trimmed only).
# The former to_base_id() merged distinct genes and is no longer used.
to_base_id <- function(x) trimws(as.character(x))
split_ids <- function(s) {
  if (is.null(s) || is.na(s) || !nzchar(trimws(s))) return(character(0))
  ids <- unlist(strsplit(s, "[,;[:space:]]+")); ids[nzchar(ids)]
}

# ------------------------------------------------------- input resolution ----
# GO workbooks: same rule as GO_figures.R resolve_workbook(), then matched by
# basename to the audit file GO_source_files.csv (written on Windows paths).
src_audit <- read.csv(file.path(fig_dir, "GO_source_files.csv"), stringsAsFactors = FALSE)
src_audit <- src_audit[src_audit$Stage == "BSF", ]
resolve_go <- function(comparison, direction) {
  f <- list.files(file.path(go_dir, comparison), pattern = "_GO\\.xlsx$", full.names = TRUE)
  f <- f[grepl(paste0("(^|[ _-])", toupper(direction), "([ _-]|\\.)"), basename(f), ignore.case = TRUE)]
  if (length(f) != 1) stop("Expected one GO workbook for ", comparison, " ", direction)
  f
}
resolve_list <- function(comparison, direction) {
  f <- list.files(file.path(de_dir, comparison), pattern = paste0("_", toupper(direction), "\\.xlsx$"),
                  full.names = TRUE)
  if (length(f) != 1) stop("Expected one DE list for ", comparison, " ", direction)
  f
}
files <- do.call(rbind, lapply(seq_len(nrow(comps)), function(i) do.call(rbind, lapply(dirs, function(d)
  data.frame(key = comps$key[i], comparison = comps$comparison[i], dir = d,
             go = resolve_go(comps$comparison[i], d), de_list = resolve_list(comps$comparison[i], d),
             stringsAsFactors = FALSE)))))
for (i in seq_len(nrow(files))) {
  a <- src_audit$File[src_audit$Comparison == files$comparison[i] & src_audit$Direction == files$dir[i]]
  check(length(a) == 1 && basename(a) == basename(files$go[i]),
        sprintf("GO workbook %s %s matches GO_source_files.csv (%s)", files$comparison[i], files$dir[i], basename(files$go[i])))
}

# ---------------------------------------------- read inputs (parallel) ----
n_cores <- min(7L, max(1L, parallel::detectCores() - 1L))
logm("Reading inputs with ", n_cores, " cores")
read_go <- function(f) {
  sh <- lapply(ontologies, function(o) {
    x <- read.xlsx(f, sheet = o)
    x$genes_list <- lapply(x$genes, split_ids)
    x
  })
  names(sh) <- ontologies
  ri <- read.xlsx(f, sheet = "RUN_INFO")
  list(tabs = sh, run_info = setNames(ri$value, ri$key))
}
go_raw <- mclapply(files$go, read_go, mc.cores = n_cores)
de_lists <- mclapply(files$de_list, read.xlsx, mc.cores = n_cores)
deseq <- mclapply(seq_len(nrow(comps)), function(i)
  read.csv(file.path(de_dir, comps$comparison[i], comps$deseq[i]), stringsAsFactors = FALSE, check.names = FALSE),
  mc.cores = n_cores)
names(deseq) <- comps$key
GO <- list(); DL <- list()
for (i in seq_len(nrow(files))) {
  GO[[files$key[i]]][[files$dir[i]]] <- go_raw[[i]]
  DL[[files$key[i]]][[files$dir[i]]] <- de_lists[[i]]
}

# GO universe and mapping, rebuilt exactly as in the enrichment script (for validation only).
universe <- unique(to_base_id(readLines(file.path(db_dir, "gene_list.txt"), warn = FALSE)))
universe <- universe[nzchar(universe)]
g2g <- read.delim(file.path(db_dir, "geneid2go_fixed.txt"), header = FALSE, stringsAsFactors = FALSE, quote = "")
genes_with_go <- unique(to_base_id(g2g$V1[grepl("^GO:\\d+$", g2g$V2)]))

# ------------------------------------------------ DESeq2 gene status ----
status_raw <- function(lfc, padj) {
  ifelse(is.na(lfc) | is.na(padj), "NA",
  ifelse(padj < padj_de & lfc >  lfc_de, "UP",
  ifelse(padj < padj_de & lfc < -lfc_de, "DOWN",
  ifelse(padj < padj_de, "lowFC", "ns"))))
}
prio <- c("UP", "DOWN", "lowFC", "ns", "NA")
collapsed <- list()
BS <- lapply(comps$key, function(k) {
  d <- deseq[[k]]
  d$base <- to_base_id(d$gene)
  d$status <- status_raw(d$log2FoldChange, d$padj)
  collapsed[[k]] <<- names(which(table(d$base) > 1))
  sp <- split(seq_len(nrow(d)), d$base)
  out <- do.call(rbind, lapply(names(sp), function(b) {
    r <- d[sp[[b]], ]
    st <- if (any(r$status == "UP") && any(r$status == "DOWN")) "UP+DOWN" else prio[min(match(r$status, prio))]
    rr <- r[r$status == sub("\\+DOWN", "", st), ]
    rr <- rr[order(rr$padj, na.last = TRUE), ][1, ]
    data.frame(base = b, status = st, lfc = rr$log2FoldChange, padj = rr$padj, rep = rr$gene,
               n_rows = nrow(r), raw = paste(r$gene, collapse = "/"), stringsAsFactors = FALSE)
  }))
  rownames(out) <- out$base
  out
})
names(BS) <- comps$key
merged_any <- unique(unlist(collapsed))
merged_raw <- sapply(merged_any, function(b) paste(unique(unlist(lapply(BS, function(t)
  if (b %in% t$base) strsplit(t[b, "raw"], "/")[[1]]))), collapse = "+"), simplify = FALSE)
get_status <- function(bases, k) {
  t <- BS[[k]]
  data.frame(base = bases,
             status = ifelse(bases %in% t$base, t[bases, "status"], "absent"),
             lfc = ifelse(bases %in% t$base, t[bases, "lfc"], NA_real_),
             padj = ifelse(bases %in% t$base, t[bases, "padj"], NA_real_),
             rep = ifelse(bases %in% t$base, t[bases, "rep"], NA_character_),
             stringsAsFactors = FALSE)
}
f2 <- function(x) sprintf("%.2f", ifelse(abs(x) < 0.005, 0, x))   # avoids "-0.00"
status_summary <- function(bases, k, median_lfc = TRUE) {
  if (!length(bases)) return("-")
  s <- get_status(bases, k)
  # lowFC split by sign: padj < 0.05 but |log2FC| <= log2(1.5)
  s$status[s$status == "lowFC"] <- ifelse(s$lfc[s$status == "lowFC"] > 0, "lowFC+", "lowFC-")
  lv <- c("UP", "DOWN", "UP+DOWN", "lowFC+", "lowFC-", "ns", "NA", "absent")
  tb <- table(factor(s$status, levels = lv)); tb <- tb[tb > 0]
  paste0(paste(names(tb), tb, collapse = ", "),
         if (median_lfc && any(!is.na(s$lfc))) paste0(" (median log2FC ", f2(median(s$lfc, na.rm = TRUE)), ")") else "")
}

# --------------------------------------------- DE list consistency ----
for (i in seq_len(nrow(files))) {
  k <- files$key[i]; d <- files$dir[i]; L <- DL[[k]][[d]]; full <- deseq[[k]]
  st <- status_raw(full$log2FoldChange, full$padj)
  expect <- full$gene[st == toupper(d)]
  check(setequal(L$gene, expect),
        sprintf("%s %s list (%d rows) = complete-table genes with padj<0.05 & %s (%d)",
                files$comparison[i], d, nrow(L), if (d == "Up") "log2FC>0.585" else "log2FC<-0.585", length(expect)))
  sig <- unique(to_base_id(L$gene)); sig <- sig[nzchar(sig)]
  elig <- intersect(intersect(sig, genes_with_go), universe)
  ri <- GO[[k]][[d]]$run_info
  if ("Signature_after_filters" %in% names(ri) && as.integer(ri[["Signature_after_filters"]]) != length(elig)) {
    used <- unique(unlist(lapply(GO[[k]][[d]]$tabs, function(t) unlist(t$genes_list[t$Significant > 0]))))
    flag(sprintf("%s %s: GO workbook RUN_INFO reports %s raw / %s GO-eligible genes, but the current DE list gives %d / %d. Genes used by the workbook: %s; current GO-eligible genes not used: %s. The workbook appears to predate the current list; it is reported as is (not rerun).",
                 files$comparison[i], d, ri[["Raw_signature_size"]], ri[["Signature_after_filters"]], length(sig), length(elig),
                 paste(used, collapse = ","), paste(setdiff(elig, used), collapse = ",")))
  } else if ("Signature_after_filters" %in% names(ri)) {
    check(ri[["Input_file"]] == basename(files$de_list[i]) &&
            as.integer(ri[["Raw_signature_size"]]) == length(sig) &&
            as.integer(ri[["Signature_after_filters"]]) == length(elig),
          sprintf("%s %s RUN_INFO: input %s, %d base IDs, %d GO-eligible", files$comparison[i], d,
                  ri[["Input_file"]], length(sig), length(elig)))
  } else {
    # Older RUN_INFO layout (M17 vs WT workbooks): only Signature_size is recorded.
    check(ri[["Input_file"]] == basename(files$de_list[i]) && as.integer(ri[["Signature_size"]]) == length(elig),
          sprintf("%s %s RUN_INFO (older layout, Signature_size only): input %s, Signature_size %s vs %d GO-eligible recomputed",
                  files$comparison[i], d, ri[["Input_file"]], ri[["Signature_size"]], length(elig)))
  }
  GO[[k]][[d]]$sig  <- sig
  GO[[k]][[d]]$elig <- elig
  GO[[k]][[d]]$n_rows <- nrow(L)
}
for (k in comps$key) {
  if (length(collapsed[[k]]))
    logm("NOTE  ", k, ": ", length(collapsed[[k]]), " base IDs merge >1 DESeq2 row (e.g. ",
         paste(head(collapsed[[k]], 4), collapse = ", "), "); status = any-row rule")
  check(!anyDuplicated(deseq[[k]]$gene), paste0(k, ": no duplicated gene IDs in complete DESeq2 table"))
  logm("INFO  ", k, ": complete table rows ", nrow(deseq[[k]]), "; missing padj ",
       sum(is.na(deseq[[k]]$padj)), "; missing log2FC ", sum(is.na(deseq[[k]]$log2FoldChange)))
}

# ------------------------ strict (this script) vs inclusive (thesis) DE rule ----
# Thesis Methods and the DESeq2 scripts in 02_differential_expression use padj <= 0.05 and FC >= 1.5
# (i.e. |log2FC| >= log2(1.5)); this script uses padj < 0.05 and |log2FC| > log2(1.5).
thr_rows <- do.call(rbind, lapply(comps$key, function(k) {
  d <- deseq[[k]]; a <- abs(d$log2FoldChange); p <- d$padj
  strict <- !is.na(p) & p < padj_de & a > lfc_de
  incl   <- !is.na(p) & p <= padj_de & a >= lfc_de
  rnd    <- !is.na(p) & p < padj_de & a > 0.585
  data.frame(key = k, differ = sum(strict != incl), differ_0585 = sum(strict != rnd),
             min_dist_padj = min(abs(p - padj_de), na.rm = TRUE), min_dist_lfc = min(abs(a - lfc_de), na.rm = TRUE))
}))
check(all(thr_rows$differ == 0),
      sprintf("Strict vs inclusive DE rule: identical calls in all 7 complete tables (closest padj to 0.05: %.2e away; closest |log2FC| to log2(1.5): %.2e away)",
              min(thr_rows$min_dist_padj), min(thr_rows$min_dist_lfc)))
logm("INFO  Using the rounded cut 0.585 instead of log2(1.5) would change ", sum(thr_rows$differ_0585), " call(s): ",
     paste(thr_rows$key[thr_rows$differ_0585 > 0], collapse = ", "))

# ---------------------------------------- exact gene IDs vs genome annotation ----
gff <- read.delim(gff_file, header = FALSE, comment.char = "#", quote = "", stringsAsFactors = FALSE)
gff <- gff[gff$V3 %in% c("protein_coding_gene", "ncRNA_gene", "pseudogene"), ]
gff$id <- sub(";.*$", "", sub("^ID=", "", gff$V9))
check(all(lengths(collapsed) == 0), "Complete IDs: no two DESeq2 rows share an ID in any of the 7 complete tables")
check(length(universe) == length(unique(trimws(readLines(file.path(db_dir, "gene_list.txt"))))),
      sprintf("Universe keeps all %d complete IDs (no merging)", length(universe)))
same_vals <- sapply(seq_len(nrow(files)), function(i) {
  L <- DL[[files$key[i]]][[files$dir[i]]]; t <- BS[[files$key[i]]][to_base_id(L$gene), ]
  # M15 list files store padj rounded to 3 significant digits; compare at that precision.
  isTRUE(all.equal(t$lfc, L$log2FoldChange)) && isTRUE(all.equal(signif(t$padj, 3), signif(L$padj, 3))) && all(t$rep == L$gene) })
rounded_lists <- files$comparison[sapply(seq_len(nrow(files)), function(i) {
  L <- DL[[files$key[i]]][[files$dir[i]]]; t <- BS[[files$key[i]]][to_base_id(L$gene), ]; !isTRUE(all.equal(t$padj, L$padj)) })]
if (length(rounded_lists)) logm("NOTE  padj in the UP/DOWN list files of ", paste(unique(rounded_lists), collapse = ", "),
                                " is rounded to 3 significant digits; full-precision padj from the complete tables is used throughout")
for (i in which(!same_vals)) { L <- DL[[files$key[i]]][[files$dir[i]]]; t <- BS[[files$key[i]]][to_base_id(L$gene), ]
  logm("      mismatch ", files$comparison[i], " ", files$dir[i], ": lfc ", all.equal(t$lfc, L$log2FoldChange), "; padj ", all.equal(t$padj, L$padj),
       "; ids ", sum(t$rep != L$gene, na.rm = TRUE), "/", sum(is.na(t$rep))) }
check(all(same_vals), "Every DE-list gene takes log2FC/padj from the same gene ID in its complete DESeq2 table (14 lists; padj compared at 3 significant digits)")
all_ids <- unique(unlist(lapply(BS, function(t) t$base)))
not_gff <- setdiff(all_ids, gff$id)
check(identical(not_gff, "snoGrumpy") || length(not_gff) == 0,
      sprintf("All complete-table IDs are distinct TriTrypDB-68 genes, except: %s", paste(not_gff, collapse = ", ")))
merged_any <- character(0)

# ---------------------------------------------- annotations / VSG ----
ann <- do.call(rbind, lapply(de_lists, function(L) {
  col <- grep("^an+otation$", names(L), ignore.case = TRUE, value = TRUE)[1]
  data.frame(base = to_base_id(L$gene), ann = as.character(L[[col]]), stringsAsFactors = FALSE)
}))
ann <- ann[!is.na(ann$ann) & nzchar(ann$ann), ]
ann_by_base <- tapply(ann$ann, ann$base, function(v) paste(unique(v), collapse = " / "))
vsg_regex <- "VSG|variant surface"
is_vsg <- function(b) !is.na(ann_by_base[b]) & grepl(vsg_regex, ann_by_base[b], ignore.case = TRUE)
logm("INFO  Annotation: ", length(ann_by_base), " base IDs annotated from the 14 DE lists; VSG regex '", vsg_regex, "'")

# ---------------------------------------------- GO term helpers ----
term_cell <- function(k, d, o, id) {
  t <- GO[[k]][[d]]$tabs[[o]]
  i <- match(id, t$GO.ID)
  if (is.na(i)) return(list(present = FALSE, n = NA, padj = NA, wf = NA, genes = character(0)))
  list(present = TRUE, n = t$Significant[i], padj = t$p.adj[i], wf = t$weightFisher[i],
       genes = unique(t$genes_list[[i]]))
}

# ID-normalisation and gene-count check across all BSF terms with DE genes.
id_issues <- character(0); n_terms_checked <- 0L
for (k in comps$key) for (d in dirs) for (o in ontologies) {
  t <- GO[[k]][[d]]$tabs[[o]]
  for (i in which(t$Significant > 0)) {
    n_terms_checked <- n_terms_checked + 1L
    g <- t$genes_list[[i]]
    if (length(unique(g)) != t$Significant[i] || anyDuplicated(g) || !all(g %in% GO[[k]][[d]]$elig))
      id_issues <- c(id_issues, sprintf("%s %s %s %s: %d unique IDs vs Significant %d", k, d, o, t$GO.ID[i],
                                        length(unique(g)), t$Significant[i]))
  }
  check(!anyDuplicated(t$GO.ID), sprintf("%s %s %s: no duplicated GO IDs", k, d, o))
}
check(length(id_issues) == 0,
      sprintf("All %d BSF term-cells with DE genes: unique gene-list length = Significant, IDs within GO-eligible list", n_terms_checked))
for (x in head(id_issues, 20)) logm("      ", x)

# --------------------------- reproduce significance + figure selection ----
all_sig <- do.call(rbind, lapply(comps$key, function(k) do.call(rbind, lapply(dirs, function(d)
  do.call(rbind, lapply(ontologies, function(o) {
    t <- GO[[k]][[d]]$tabs[[o]]; t <- t[!is.na(t$p.adj) & t$p.adj < padj_go, ]
    if (!nrow(t)) return(NULL)
    data.frame(key = k, comparison = comps$comparison[comps$key == k], dir = d, ont = o,
               GO_ID = t$GO.ID, Term = t$Term, padj = t$p.adj, n = t$Significant, stringsAsFactors = FALSE)
  }))))))
audit_sig <- read.csv(file.path(fig_dir, "GO_all_significant_terms.csv"), stringsAsFactors = FALSE)
audit_sig <- audit_sig[audit_sig$Stage == "BSF", ]
ka <- paste(audit_sig$Comparison, audit_sig$Direction, audit_sig$GO_ID, signif(audit_sig$padj, 6), audit_sig$Gene_count)
kb <- paste(all_sig$comparison, all_sig$dir, all_sig$GO_ID, signif(all_sig$padj, 6), all_sig$n)
check(setequal(ka, kb), sprintf("Recomputed BSF significant cells (%d) = GO_all_significant_terms.csv BSF rows (%d)",
                                length(kb), length(ka)))

rank_terms <- function(keys) {
  s <- all_sig[all_sig$key %in% keys & !(tolower(trimws(all_sig$Term)) %in% excluded_terms), ]
  r <- do.call(rbind, lapply(split(s, paste(s$ont, s$GO_ID)), function(x)
    data.frame(ont = x$ont[1], GO_ID = x$GO_ID[1], Term = x$Term[1],
               N_comp = length(unique(x$key)), Best_padj = min(x$padj), stringsAsFactors = FALSE)))
  r <- do.call(rbind, lapply(ontologies, function(o) {
    x <- r[r$ont == o, ]; x <- x[order(-x$N_comp, x$Best_padj, x$GO_ID), ]
    if (nrow(x)) x$Rank <- seq_len(nrow(x)); x }))
  r$Selected <- r$Rank <= top_n
  r
}
panels <- list(
  A = list(keys = panelA, fig = "BSF_GO_vs_WT_main", sheet = "Panel_A_vs_WT"),
  B = list(keys = panelB, fig = "BSF_GO_mutants_vs_OE_main", sheet = "Panel_B_vs_OE"))
for (p in names(panels)) {
  r <- rank_terms(panels[[p]]$keys)
  sel <- read.csv(file.path(fig_dir, paste0(panels[[p]]$fig, "_selection.csv")), stringsAsFactors = FALSE)
  m <- merge(r, sel, by.x = c("ont", "GO_ID"), by.y = c("Ontology", "GO_ID"))
  check(nrow(m) == nrow(r) && nrow(m) == nrow(sel) && all(m$Rank.x == m$Rank.y) &&
          all(m$Selected.x == m$Selected.y) && all(m$N_comp == m$N_comparisons) &&
          all(abs(m$Best_padj.x - m$Best_padj.y) <= 1e-9 * pmax(1, m$Best_padj.y)),
        sprintf("Panel %s: reproduced ranking/selection = %s_selection.csv (%d terms, %d selected)",
                p, panels[[p]]$fig, nrow(r), sum(r$Selected)))
  plotted <- read.csv(file.path(fig_dir, paste0(panels[[p]]$fig, "_plotted_data.csv")), stringsAsFactors = FALSE)
  shown <- all_sig[all_sig$key %in% panels[[p]]$keys & paste(all_sig$ont, all_sig$GO_ID) %in% paste(r$ont, r$GO_ID)[r$Selected], ]
  check(setequal(paste(shown$comparison, shown$dir, shown$GO_ID, shown$n),
                 paste(plotted$Comparison, plotted$Direction, plotted$GO_ID, plotted$Gene_count)),
        sprintf("Panel %s: reproduced displayed cells (%d) = %s_plotted_data.csv (%d)",
                p, nrow(shown), panels[[p]]$fig, nrow(plotted)))
  panels[[p]]$rank <- r
}

# Prompt-stated counts.
check(identical(sapply(panelA, function(k) term_cell(k, "Up", "CC", "GO:0005886")$n), c(OE = 171, M15 = 165, M16 = 84, M17 = 129)),
      "Plasma membrane Up counts 171/165/84/129 (OE/M15/M16/M17)")
check(all(sapply(c("OE", "M16", "M17"), function(k) term_cell(k, "Down", "BP", "GO:0055085")$n) == 11) &&
        all(sapply(c("OE", "M16", "M17"), function(k) term_cell(k, "Down", "BP", "GO:1904659")$n) == 2) &&
        term_cell("M15", "Down", "MF", "GO:0022857")$n == 16,
      "Transport counts: 11 (BP transmembrane transport) and 2 (glucose) in OE/M16/M17 Down; 16 MF in M15 Down")

# ---------------------------------------------- formatting helpers ----
fmtp <- function(p) trimws(ifelse(is.na(p), "NA", ifelse(p < 1e-3, formatC(p, format = "e", digits = 1), formatC(p, format = "g", digits = 2))))
pct <- function(a, b) if (b == 0) NA_real_ else round(100 * a / b, 1)
cell_text <- function(k, d, o, id, rank_row) {
  c <- term_cell(k, d, o, id)
  if (!c$present) return("ABSENT from GO table")
  code <- if (!is.na(c$padj) && c$padj < padj_go) {
    if (isTRUE(rank_row$Selected)) "SHOWN" else sprintf("SIG-OMITTED (rank %d>%d)", rank_row$Rank, top_n)
  } else "NS"
  paste0(code, sprintf(" n=%d padj=%s", c$n, fmtp(c$padj)),
         if (code == "NS" && !is.na(c$wf) && c$wf <= wf_graph) sprintf(" [wF=%s, in workbook graph only]", fmtp(c$wf)) else "")
}
mark <- function(st) c(UP = "*", DOWN = "*", "UP+DOWN" = "*", lowFC = "°", ns = "", "NA" = "?", absent = "")[st]
fmt_padj <- function(p) formatC(p, digits = 3, format = "g")   # 3 significant digits, e.g. 0.0499, 3.21e-05
gene_vals <- function(b, keys, labels) {
  # compact log2FC/padj pairs in the fixed order given in the column header
  v <- sapply(seq_along(keys), function(j) {
    s <- get_status(b, keys[j])
    if (s$status == "absent") "abs" else if (s$status == "NA") "NA" else
      sprintf("%s%s/%s", f2(s$lfc), mark(s$status), fmt_padj(s$padj))
  })
  out <- paste(v, collapse = "; ")
  if (b %in% merged_any) out <- paste0(out, " | feature used: ",
    paste(sapply(keys, function(k) { r <- get_status(b, k)$rep; if (is.na(r)) "-" else r }), collapse = "; "))
  out
}
short_ann <- function(b) { a <- ann_by_base[b]; if (is.na(a)) "" else substr(sub(",? putative.*$", "", a), 1, 38) }
membership_patterns <- function(sets) {
  u <- sort(unique(unlist(sets)))
  if (!length(u)) return(list(text = "-", groups = list()))
  pat <- sapply(u, function(g) paste(names(sets)[sapply(sets, function(s) g %in% s)], collapse = "+"))
  tb <- sort(table(pat), decreasing = TRUE)
  list(text = paste(names(tb), tb, sep = ": ", collapse = "; "), groups = split(u, pat)[names(tb)], pat = pat)
}
gene_detail <- function(sets, val_keys, val_labels) {
  mp <- membership_patterns(sets)
  if (!length(mp$groups)) return("-")
  small <- length(unlist(sets)) <= 60
  paste(sapply(names(mp$groups), function(p) {
    g <- mp$groups[[p]]
    paste0("[", p, "] ", paste(sapply(g, function(b)
      paste0(b, if (is_vsg(b)) "(VSG)" else "", if (b %in% merged_any) paste0("(merged IDs: ", merged_class[[b]], ")") else "",
             if (small) paste0(" ", short_ann(b)) else "",
             " {", gene_vals(b, val_keys, val_labels), "}")), collapse = "; "))
  }), collapse = " || ")
}
pair_text <- function(a, b, na, nb) {
  i <- length(intersect(a, b))
  sprintf("%d (%s%% of %s; %s%% of %s)", i, pct(i, length(a)), na, pct(i, length(b)), nb)
}
containment <- function(sets) {
  out <- character(0); nm <- names(sets)
  for (i in seq_along(sets)) for (j in seq_along(sets)) if (i != j && length(sets[[i]]) && length(sets[[j]]) &&
      all(sets[[i]] %in% sets[[j]])) {
    if (setequal(sets[[i]], sets[[j]])) { if (i < j) out <- c(out, paste(nm[i], "=", nm[j])) }
    else out <- c(out, paste(nm[i], "within", nm[j]))
  }
  if (length(out)) paste(out, collapse = "; ") else "none"
}
# Opposite / same direction classification between OE and a mutant (both vs WT),
# with the direct mutant-vs-OE result for genes changed in both.
direction_check <- function(bases, mx) {
  if (!length(bases)) return("-")
  a <- get_status(bases, "OE"); b <- get_status(bases, mx); dvo <- get_status(bases, vsOE[[mx]])
  opp <- (a$status == "UP" & b$status == "DOWN") | (a$status == "DOWN" & b$status == "UP")
  # opposite log2FC sign where only one of the two comparisons meets the DE threshold
  sign_opp <- !opp & xor(a$status %in% c("UP", "DOWN"), b$status %in% c("UP", "DOWN")) &
    !is.na(a$lfc) & !is.na(b$lfc) & sign(a$lfc) != sign(b$lfc)
  same <- a$status %in% c("UP", "DOWN") & a$status == b$status
  sv <- dvo$status[same]
  sprintf("sig opposite %d; opposite sign with only one DE %d; DE same direction in both %d (direct %s vs OE: UP %d, DOWN %d, lowFC %d, ns %d, NA/abs %d)",
          sum(opp), sum(sign_opp), sum(same), mx, sum(sv == "UP"), sum(sv == "DOWN"), sum(sv == "lowFC"),
          sum(sv == "ns"), sum(sv %in% c("NA", "absent")))
}
related_terms <- function(row_id, sets_by_term, keys, labels) {
  # sets_by_term: list over terms (named "ONT:GO") of list over keys of gene sets in focal dir of the row
  me <- sets_by_term[[row_id]]
  out <- character(0)
  for (j in seq_along(keys)) {
    a <- me[[keys[j]]]; if (!length(a)) next
    rel <- character(0)
    for (t in setdiff(names(sets_by_term), row_id)) {
      b <- sets_by_term[[t]][[keys[j]]]; i <- length(intersect(a, b)); if (!i) next
      r <- if (setequal(a, b)) "same as" else if (all(a %in% b)) "within" else if (all(b %in% a)) "contains" else "shares"
      rel <- c(rel, sprintf("%s %s (%d/%d)", r, attr(sets_by_term[[t]], "term"), i, length(b)))
    }
    if (length(rel)) out <- c(out, paste0(labels[j], ": ", paste(rel, collapse = ", ")))
  }
  if (length(out)) paste(out, collapse = " | ") else "none"
}

# ---------------------------------------------- build panel tables ----
build_panel <- function(p) {
  P <- panels[[p]]; keys <- P$keys; r <- P$rank
  labs <- comps$label[match(keys, comps$key)]
  rows <- r[order(match(r$ont, ontologies), r$Rank), ]
  # focal direction: direction(s) of significant cells in this panel
  focal <- sapply(seq_len(nrow(rows)), function(i) {
    dd <- unique(all_sig$dir[all_sig$key %in% keys & all_sig$GO_ID == rows$GO_ID[i] & all_sig$ont == rows$ont[i]])
    if (length(dd) == 1) dd else "Up"   # (no term in either panel is significant in both directions; checked below)
  })
  multi <- sapply(seq_len(nrow(rows)), function(i)
    length(unique(all_sig$dir[all_sig$key %in% keys & all_sig$GO_ID == rows$GO_ID[i] & all_sig$ont == rows$ont[i]])))
  check(all(multi == 1), sprintf("Panel %s: every term is significant in one direction only (focal direction defined)", p))
  rid <- paste(rows$ont, rows$GO_ID, sep = ":")
  sets_by_term <- lapply(seq_len(nrow(rows)), function(i) {
    s <- lapply(keys, function(k) term_cell(k, focal[i], rows$ont[i], rows$GO_ID[i])$genes); names(s) <- keys
    attr(s, "term") <- rows$Term[i]; s })
  names(sets_by_term) <- rid
  # "related" comparisons: same-term sets in the same focal direction across all 7 comparisons
  out <- lapply(seq_len(nrow(rows)), function(i) {
    o <- rows$ont[i]; id <- rows$GO_ID[i]; d <- focal[i]
    sets <- sets_by_term[[i]]; names(sets) <- labs
    u <- sort(unique(unlist(sets)))
    rec <- list(Ontology = o, GO_ID = id, Term = rows$Term[i],
                Displayed = if (rows$Selected[i]) "Yes" else "No (top-5 rule)",
                Rank = rows$Rank[i], N_sig_comparisons = rows$N_comp[i], Best_padj = signif(rows$Best_padj[i], 3),
                Focal_direction = d)
    for (j in seq_along(keys)) for (dd in dirs)
      rec[[paste0("Enrichment: ", labs[j], " ", dd)]] <- cell_text(keys[j], dd, o, id, rows[i, ])
    for (j in seq_along(keys)) {
      g <- GO[[keys[j]]][[d]]; n <- length(sets[[j]])
      rec[[paste0("n ", labs[j])]] <- n
      rec[[paste0("Share of list: ", labs[j])]] <- sprintf("%d/%d unique genes in list (%s%%) [list has %d feature rows]; %d/%d GO-eligible genes (%s%%)",
        n, length(g$sig), pct(n, length(g$sig)), g$n_rows, n, length(g$elig), pct(n, length(g$elig)))
    }
    rec[["Union n"]] <- length(u)
    rec[[paste0("All-", length(keys), " intersection n")]] <- length(Reduce(intersect, sets))
    rec[["Unique to one group"]] <- paste(sapply(seq_along(sets), function(j)
      paste(labs[j], length(setdiff(sets[[j]], unlist(sets[-j]))))), collapse = "; ")
    rec[["Membership patterns"]] <- membership_patterns(sets)$text
    rec[["Containment"]] <- containment(sets)
    if (p == "A") {
      for (mx in mutants) {
        a <- sets[["OE"]]; b <- sets[[mx]]; i2 <- length(intersect(a, b))
        rec[[paste0("OE∩", mx, " n")]] <- i2
        rec[[paste0("OE∩", mx, " %OE")]] <- pct(i2, length(a))
        rec[[paste0("OE∩", mx, " %", mx)]] <- pct(i2, length(b))
        rec[[paste0("OE-only vs ", mx, ": status in ", mx, " vs WT")]] <- status_summary(setdiff(a, b), mx)
        rec[[paste0(mx, "-only: status in OE vs WT")]] <- status_summary(setdiff(b, a), "OE")
        rec[[paste0("OE set in ", mx, " vs OE (direct)")]] <- status_summary(a, vsOE[[mx]])
        rec[[paste0("Direction OE vs ", mx, " (union)")]] <- direction_check(u, mx)
      }
      rec[["Union in direct mutant vs OE"]] <- paste(sapply(mutants, function(mx)
        paste0(mx, " vs OE: ", status_summary(u, vsOE[[mx]]))), collapse = " | ")
    } else {
      pr <- combn(labs, 2)
      rec[["Pairwise overlaps"]] <- paste(apply(pr, 2, function(x)
        paste0(x[1], "∩", x[2], " ", pair_text(sets[[x[1]]], sets[[x[2]]], x[1], x[2]))), collapse = "; ")
      # links back to panel A (same GO term, both directions, vs WT)
      for (j in seq_along(keys)) {
        mx <- labs[j]; b <- sets[[mx]]
        if (!length(b)) { rec[[paste0("Link to panel A: ", mx)]] <- "-"; next }
        inA <- function(k) { s <- c(Up = length(intersect(b, term_cell(k, "Up", o, id)$genes)),
                                    Down = length(intersect(b, term_cell(k, "Down", o, id)$genes)))
                             paste0("Up ", s["Up"], "/Down ", s["Down"]) }
        oeU <- term_cell("OE", "Up", o, id)$genes; mxU <- term_cell(mx, "Up", o, id)$genes
        oeD <- term_cell("OE", "Down", o, id)$genes; mxD <- term_cell(mx, "Down", o, id)$genes
        both <- length(intersect(b, intersect(union(oeU, oeD), union(mxU, mxD))))
        rec[[paste0("Link to panel A: ", mx)]] <- sprintf(
          "same-term panel-A sets: OE %s, %s %s; in both OE and %s sets %d, OE only %d, %s only %d, neither %d | status OE vs WT: %s | %s vs WT: %s | %s",
          inA("OE"), mx, inA(mx), mx, both,
          length(setdiff(intersect(b, union(oeU, oeD)), union(mxU, mxD))),
          mx, length(setdiff(intersect(b, union(mxU, mxD)), union(oeU, oeD))),
          length(setdiff(b, union(union(oeU, oeD), union(mxU, mxD)))),
          status_summary(b, "OE"), mx, status_summary(b, mx), direction_check(b, mx))
      }
    }
    # VSG supplementary check
    v <- u[is_vsg(u)]
    sv <- lapply(sets, function(s) setdiff(s, v))
    vtxt <- paste0("VSG in union ", length(v), "/", length(u), " (", paste(labs, sapply(sets, function(s) sum(is_vsg(s))), collapse = ", "), ")")
    if (length(v)) {
      if (p == "A") vtxt <- paste0(vtxt, " | without VSG: n ", paste(labs, lengths(sv), collapse = "/"),
        "; all-4 ", length(Reduce(intersect, sv)), "; ",
        paste(sapply(mutants, function(mx) paste0("OE∩", mx, " ", pair_text(sv$OE, sv[[mx]], "OE", mx))), collapse = "; "))
      else vtxt <- paste0(vtxt, " | without VSG: n ", paste(labs, lengths(sv), collapse = "/"),
        "; all-3 ", length(Reduce(intersect, sv)), "; ",
        paste(apply(combn(labs, 2), 2, function(x) paste0(x[1], "∩", x[2], " ", pair_text(sv[[x[1]]], sv[[x[2]]], x[1], x[2]))), collapse = "; "))
    }
    rec[["VSG check (descriptive)"]] <- vtxt
    rec[["Related displayed/listed terms (same comparison, focal direction)"]] <- related_terms(rid[i], sets_by_term, keys, labs)
    # explanation of missing focal-direction cells
    expl <- character(0)
    for (j in seq_along(keys)) {
      c <- term_cell(keys[j], d, o, id)
      shown <- c$present && !is.na(c$padj) && c$padj < padj_go
      if (!shown) {
        why <- if (!c$present) "absent from GO table" else
          sprintf("tested, NS (n=%d, padj=%s, wF=%s)", c$n, fmtp(c$padj), fmtp(c$wf))
        expl <- c(expl, sprintf("%s %s: %s; union genes in %s: %s", labs[j], d, why, comps$comparison[comps$key == keys[j]],
                                status_summary(u, keys[j])))
      } else if (!rows$Selected[i]) {
        expl <- c(expl, sprintf("%s %s: significant (padj=%s) but omitted by top-%d rule (rank %d; %d sig. comparison(s))",
                                labs[j], d, fmtp(c$padj), top_n, rows$Rank[i], rows$N_comp[i]))
      }
    }
    rec[["Missing-result explanation"]] <- if (length(expl)) paste(expl, collapse = " | ") else "none (significant in all comparisons)"
    # ID checks
    idc <- sapply(seq_along(keys), function(j) {
      c <- term_cell(keys[j], d, o, id); if (!c$present) return(NA)
      length(unique(c$genes)) == c$n })
    rec[["ID check"]] <- if (all(idc, na.rm = TRUE)) "complete IDs; unique gene-list length = Significant in every comparison" else "MISMATCH"
    gk <- if (p == "A") c(keys, vsOE) else c(keys, "OE", mutants)
    gl <- if (p == "A") c(labs, paste0("v", mutants)) else c(paste0("v", labs), "OEwt", paste0(mutants, "wt"))
    rec[[paste0("Genes by membership {log2FC/padj: ", paste(gl, collapse = "; "), "}")]] <- gene_detail(sets, gk, gl)
    rec
  })
  df <- do.call(rbind, lapply(out, function(x) as.data.frame(x, check.names = FALSE, stringsAsFactors = FALSE)))
  attr(df, "sets") <- sets_by_term
  attr(df, "focal") <- setNames(focal, rid)
  df
}
tabA <- build_panel("A")
tabB <- build_panel("B")
logm("Panel A table: ", nrow(tabA), " terms x ", ncol(tabA), " columns; panel B: ", nrow(tabB), " x ", ncol(tabB))

# ----------------------------------- independent validation of numbers ----
# Recompute pairwise overlaps directly from the workbook strings with a
# different route (membership matrix) and compare with the table values.
n_bad_overlap <- 0L
for (i in seq_len(nrow(tabA))) {
  d <- tabA$Focal_direction[i]
  m <- lapply(setNames(panelA, panelA), function(k) {
    t <- GO[[k]][[d]]$tabs[[tabA$Ontology[i]]]; j <- match(tabA$GO_ID[i], t$GO.ID)
    if (is.na(j)) character(0) else split_ids(t$genes[j]) })
  allg <- unique(unlist(m)); M <- sapply(m, function(g) allg %in% g); if (!length(allg)) next
  M <- matrix(M, ncol = 4, dimnames = list(NULL, panelA))
  ok <- all(sapply(mutants, function(mx) {
    n <- sum(M[, "OE"] & M[, mx])
    n == tabA[[paste0("OE∩", mx, " n")]][i] &&
      identical(pct(n, sum(M[, "OE"])), tabA[[paste0("OE∩", mx, " %OE")]][i]) &&
      identical(pct(n, sum(M[, mx])), tabA[[paste0("OE∩", mx, " %", mx)]][i]) })) &&
    sum(rowSums(M) == 4) == tabA[["All-4 intersection n"]][i] && nrow(M) == tabA[["Union n"]][i]
  if (!ok) { n_bad_overlap <- n_bad_overlap + 1L; logm("      mismatch: ", tabA$Term[i]) }
}
check(n_bad_overlap == 0, sprintf("Panel A overlap counts/percentages recomputed independently via membership matrix (%d terms)", nrow(tabA)))


# ------------------------------------------------------ write workbook ----
write_panel <- function(wb, sheet, df, title) {
  addWorksheet(wb, sheet)
  writeData(wb, sheet, title, startRow = 1, startCol = 1)
  addStyle(wb, sheet, createStyle(textDecoration = "bold", fontSize = 12), rows = 1, cols = 1)
  writeData(wb, sheet, df, startRow = 2)
  grp <- ifelse(grepl("^Enrichment", names(df)), "#FCE4D6",
         ifelse(grepl("^n |^Share|Union|intersection|Unique|Membership|Containment|∩|Pairwise", names(df)), "#E2EFDA",
         ifelse(grepl("status|Direction|Link|direct", names(df), ignore.case = TRUE), "#FFF2CC", "#DCE6F1")))
  for (j in seq_along(grp)) addStyle(wb, sheet, createStyle(textDecoration = "bold", wrapText = TRUE, fgFill = grp[j],
                                                           border = "Bottom", valign = "top"), rows = 2, cols = j)
  addStyle(wb, sheet, createStyle(wrapText = TRUE, valign = "top"), rows = 3:(nrow(df) + 2),
           cols = seq_along(df), gridExpand = TRUE)
  w <- ifelse(names(df) %in% c("Ontology", "Rank", "N_sig_comparisons", "Focal_direction", "Best_padj") |
                grepl("^n |%|n$", names(df)), 10,
       ifelse(names(df) == "Term", 30,
       ifelse(grepl("Genes by membership|Related|explanation|Link|VSG", names(df)), 70, 28)))
  setColWidths(wb, sheet, cols = seq_along(df), widths = w)
  setRowHeights(wb, sheet, rows = 3:(nrow(df) + 2), heights = 150)
  freezePane(wb, sheet, firstActiveRow = 3, firstActiveCol = 4)
}
wb <- createWorkbook()
write_panel(wb, "Panel_A_vs_WT", tabA,
  "Panel A (BSF_GO_vs_WT_main): OE, M15, M16, M17 vs WT. One row per term in the figure ranking (Displayed = Yes: shown; No: significant but omitted by the top-5 rule). Column meanings: README.md")
write_panel(wb, "Panel_B_vs_OE", tabB,
  "Panel B (BSF_GO_mutants_vs_OE_main): M15, M16, M17 vs OE, with links to the same GO term vs WT (panel A comparisons). Column meanings: README.md")
max_cell <- max(sapply(list(tabA, tabB), function(t) max(nchar(as.matrix(t)), na.rm = TRUE)))
check(max_cell < 32767, sprintf("All workbook cells within Excel's 32,767-character limit (longest %d)", max_cell))
saveWorkbook(wb, xlsx_out, overwrite = TRUE)
chk <- lapply(getSheetNames(xlsx_out), function(s) read.xlsx(xlsx_out, s, startRow = 2, check.names = FALSE, sep.names = " "))
check(identical(getSheetNames(xlsx_out), c("Panel_A_vs_WT", "Panel_B_vs_OE")) &&
        nrow(chk[[1]]) == nrow(tabA) && nrow(chk[[2]]) == nrow(tabB) &&
        all(chk[[1]][["OE∩M15 n"]] == tabA[["OE∩M15 n"]]),
      "Workbook re-read: exactly 2 sheets, row counts and overlap values as written")
logm("Wrote ", xlsx_out)

# ------------------------------------------------- report numbers ----
# Every number quoted in the report is taken from the objects above.
S <- function(tab, ont, id, key) attr(tab, "sets")[[paste(ont, id, sep = ":")]][[key]]
PM <- "GO:0005886"; TT <- "GO:0055085"; GT <- "GO:1904659"; TA <- "GO:0022857"; GA <- "GO:0005355"
SCR <- "GO:0003735"; SRS <- "GO:0015935"; CLR <- "GO:0022625"; CSR <- "GO:0022627"
pmA <- lapply(setNames(panelA, panelA), function(k) S(tabA, "CC", PM, k))
pmB <- lapply(setNames(panelB, panelB), function(k) S(tabB, "CC", PM, k))
cnt <- function(b, k, st) sum(get_status(b, k)$status %in% st)
lfc_of <- function(b, k) get_status(b, k)$lfc
lfc_rng <- function(b, k) { x <- lfc_of(b, k); paste(f2(min(x, na.rm = TRUE)), "to", f2(max(x, na.rm = TRUE))) }
gene_state <- function(b, k) { s <- get_status(b, k)
  st <- if (s$status == "lowFC") paste0("lowFC", if (s$lfc > 0) "+" else "-") else s$status
  if (s$status == "absent") "absent" else sprintf("%s, log2FC %s, padj %s", st, f2(s$lfc), fmt_padj(s$padj)) }
oe_only16 <- setdiff(pmA$OE, pmA$M16)
v_all <- unique(unlist(pmA)); nv <- sum(is_vsg(v_all))
pmA_nov <- lapply(pmA, function(s) s[!is_vsg(s)])
# Plasma membrane, panel B: genes lower in Mx than OE (all DOWN in the direct comparison by construction).
# "Smaller increase vs WT" is supported only where the gene is still UP in Mx vs WT.
pm_sup <- lapply(setNames(mutants, mutants), function(mx) {
  b <- pmB[[vsOE[[mx]]]]; up_mx <- b[get_status(b, mx)$status == "UP"]
  list(n = length(b), sup = up_mx, sup_oeUP = sum(get_status(up_mx, "OE")$status == "UP"),
       rest = status_summary(setdiff(b, up_mx), mx), vsg = sum(is_vsg(b)))
})
same_pm <- lapply(setNames(mutants, mutants), function(mx) {
  g <- intersect(pmA$OE, pmA[[mx]]); d <- get_status(g, vsOE[[mx]])
  c(n = length(g), dn = sum(d$status == "DOWN"), up = sum(d$status == "UP")) })
tt <- lapply(setNames(panelA, panelA), function(k) S(tabA, "BP", TT, k))
ta <- lapply(setNames(panelA, panelA), function(k) S(tabA, "MF", TA, k))
gt <- S(tabA, "BP", GT, "OE")
m16_swap_in <- setdiff(tt$M16, tt$OE); m16_swap_out <- setdiff(tt$OE, tt$M16)
m15_extra <- setdiff(ta$M15, ta$OE)
rib <- S(tabA, "MF", SCR, "M15"); rib_all <- unique(c(rib, S(tabA, "CC", SRS, "M15"), S(tabA, "CC", CLR, "M15")))
rib_desc <- function(k) { x <- lfc_of(rib, k)
  sprintf("%s; positive log2FC %d/%d; median %s; range %s", status_summary(rib, k, median_lfc = FALSE), sum(x > 0, na.rm = TRUE), length(rib), f2(median(x, na.rm = TRUE)), lfc_rng(rib, k)) }
rib_terms_max <- function(k) {           # all ribosome-named terms in the Up table of comparison k
  t <- do.call(rbind, lapply(ontologies, function(o) GO[[k]]$Up$tabs[[o]][, c("GO.ID", "Term", "Significant", "p.adj")]))
  t <- t[grepl("ribosom", t$Term, ignore.case = TRUE), ]
  sprintf("%d ribosome-named terms, at most %d DE gene(s) per term, lowest padj %s", nrow(t), max(t$Significant), fmtp(min(t$p.adj)))
}
focal_genes_A <- unique(unlist(attr(tabA, "sets")))
opp_mask <- function(mx) { a <- get_status(focal_genes_A, "OE"); b <- get_status(focal_genes_A, mx)
  (a$status == "UP" & b$status == "DOWN") | (a$status == "DOWN" & b$status == "UP") }
opp <- sapply(mutants, function(mx) sum(opp_mask(mx)))
opp_genes <- unlist(lapply(mutants, function(mx) { g <- focal_genes_A[opp_mask(mx)]
  if (length(g)) sprintf("%s (OE %.2f, %s %.2f)", g, lfc_of(g, "OE"), mx, lfc_of(g, mx)) }))
cath <- S(tabB, "CC", "GO:0005764", "M15vOE"); cath <- cath[grepl("cysteine peptidase", ann_by_base[cath])]
gly <- lapply(setNames(mutants, mutants), function(mx) S(tabB, "MF", "GO:0016757", vsOE[[mx]]))
golgi_same <- all(sapply(mutants, function(mx) setequal(gly[[mx]], S(tabB, "CC", "GO:0000139", vsOE[[mx]]))))
absent_all <- sapply(mutants, function(mx) { up <- BS$OE$base[BS$OE$status == "UP"]; sum(!up %in% BS[[mx]]$base) })
abs_example <- BS$OE["Tb927.11.20410", ]
# Change vs the previous follow-up (merged base IDs): compare per-term gene counts and overlaps.
prev <- lapply(c(A = "Panel_A_vs_WT", B = "Panel_B_vs_OE"), function(sh) read.xlsx(prev_xlsx, sh, startRow = 2, check.names = FALSE, sep.names = " "))
change_txt <- function(p, cur) {
  old <- prev[[p]]; ncol_ <- grep("^n |Union n|intersection n|∩.* n$", names(cur), value = TRUE)
  removed <- setdiff(old$Term[old$Displayed == "Yes"], cur$Term[cur$Displayed == "Yes"])
  added <- setdiff(cur$Term[cur$Displayed == "Yes"], old$Term[old$Displayed == "Yes"])
  both <- intersect(old$GO_ID, cur$GO_ID)
  ch <- unlist(lapply(both, function(g) { a <- old[old$GO_ID == g, ]; b <- cur[cur$GO_ID == g, ]
    d <- ncol_[ncol_ %in% names(a) & sapply(ncol_, function(cl) cl %in% names(a) && !identical(as.numeric(a[[cl]]), as.numeric(b[[cl]])))]
    if (length(d)) sprintf("%s (%s)", b$Term, paste(sprintf("%s %s->%s", d, a[d], b[d]), collapse = ", ")) }))
  # gene-level state summaries (expression values now come from the exact gene)
  scol <- grep("status|direct|Link to panel A|Direction OE|Missing-result", names(cur), value = TRUE)
  sch <- unlist(lapply(both, function(g) { a <- old[old$GO_ID == g, ]; b <- cur[cur$GO_ID == g, ]
    n <- sum(sapply(scol, function(cl) cl %in% names(a) && !identical(as.character(a[[cl]]), as.character(b[[cl]]))))
    if (n) sprintf("%s (%d)", b$Term, n) }))
  sprintf("Displayed terms removed: %s; added: %s. Changed gene counts/overlaps: %s. Terms whose gene-state or missing-result text changed (number of columns; includes small GO padj shifts): %s.",
          if (length(removed)) paste(removed, collapse = "; ") else "none", if (length(added)) paste(added, collapse = "; ") else "none",
          if (length(ch)) paste(ch, collapse = "; ") else "none", if (length(sch)) paste(sch, collapse = "; ") else "none")
}
chgA <- change_txt("A", tabA); chgB <- change_txt("B", tabB)
logm("INFO  vs previous follow-up, panel A: ", chgA)
logm("INFO  vs previous follow-up, panel B: ", chgB)
logm("INFO  focal genes panel A: ", length(focal_genes_A), "; sig opposite OE vs M15/M16/M17: ", paste(opp, collapse = "/"))

# ------------------------------------------------------- report ----
pc <- function(a, b) sprintf("%s%%", pct(a, b))
m17_note <- "All GO workbooks and figures used here are the corrected-ID rerun in `03_go_enrichment_v3_fullID` (topGO 2.64.0, GO.db 3.19.1; method, thresholds and selection rules unchanged; see `../ID_correction_effect.md`)."
L <- c(
"# BSF GO follow-up: genes behind the thesis GO panels",
"",
sprintf("*Generated by `BSF_GO_followup.R` on %s. Panel A = `BSF_GO_vs_WT_main`; panel B = `BSF_GO_mutants_vs_OE_main`. Per-term detail, with gene-level log2FC/padj, is in `BSF_GO_followup.xlsx`.*", format(Sys.Date())),
"",
"**Rules.** GO: figure significance is adjusted P < 0.05 (BH on topGO weight01 Fisher P), with the top five terms per ontology selected exactly as in `GO_figures.R`. The weightFisher <= 0.01 rule applies only to the workbook graphs and is reported separately. Gene states (complete DESeq2 tables): UP/DOWN = padj < 0.05 and |log2FC| > log2(1.5); lowFC+/lowFC- = padj < 0.05 but |log2FC| <= log2(1.5), split by sign; ns = padj >= 0.05; NA; absent = not in that table (unresolved, never 'unchanged').",
"",
sprintf("**Checks and data handling.** %d validation checks passed, %d failed (`run.log`). The selection and plotted values of both panels were reproduced, and every UP/DOWN list equals the complete-table calls. %s", n_pass, n_fail, m17_note),
sprintf("- *Thresholds.* The thesis and DE scripts use padj <= 0.05 and FC >= 1.5 (|log2FC| >= log2(1.5)); this script uses strict inequalities. In all 7 complete tables the two rules give identical calls: no padj lies within %.1e of 0.05 and no |log2FC| within %.1e of log2(1.5). Rounding the cut to 0.585 would change %d call (%s), so the exact log2(1.5) is used.",
        min(thr_rows$min_dist_padj), min(thr_rows$min_dist_lfc), sum(thr_rows$differ_0585),
        paste(comps$comparison[match(thr_rows$key[thr_rows$differ_0585 > 0], comps$key)], collapse = ", ")),
sprintf("- *Gene IDs.* Complete identifiers are used throughout (universe, GO mapping, DE lists, complete tables). Every DE-list gene takes its log2FC/padj from the same ID in its complete table, and all IDs are distinct TriTrypDB-68 genes (except the transgene `snoGrumpy`, which is not in the GO universe). The earlier base-ID merging (64 collision groups) is gone."),
"- *Denominators.* Gene proportions use unique gene IDs for both numerator and denominator: term genes over unique IDs in the DE list, and over GO-eligible IDs (mapped to GO and in the universe). Feature-row counts of the list files are given separately.",
"",
"## 0. Effect of the gene-ID correction on these panels",
"",
paste("- Panel A:", chgA),
paste("- Panel B:", chgB),
"- Gene-level state counts changed where a merged ID had taken its values from a different gene (e.g. `Tb11.0730` is not in the M15/M16 vs WT tables, so it is now 'absent' there). The plasma-membrane, transport and ribosome conclusions are unchanged; all numbers below are from the corrected run.",
"",
"## 1. Plasma membrane (panel A, Up; panel B, Down)",
"",
"*Observations.*",
sprintf("- Union %d genes; %d shared by all four lines. Genes unique to one line: OE %d, M15 %d, M16 %d, M17 %d.",
        length(v_all), length(Reduce(intersect, pmA)), length(setdiff(pmA$OE, unlist(pmA[-1]))), length(setdiff(pmA$M15, unlist(pmA[-2]))),
        length(setdiff(pmA$M16, unlist(pmA[-3]))), length(setdiff(pmA$M17, unlist(pmA[-4])))),
paste0("- Overlap with OE (% of OE / % of mutant): ", paste(sapply(mutants, function(mx) {
  i <- length(intersect(pmA$OE, pmA[[mx]])); sprintf("%s %d (%s / %s)", mx, i, pc(i, length(pmA$OE)), pc(i, length(pmA[[mx]]))) }), collapse = "; "), "."),
sprintf("- The %d OE genes not in the M16 set, in M16 vs WT: %s.", length(oe_only16), status_summary(oe_only16, "M16")),
paste0("- Lower in the mutant than in OE (panel B; all DOWN in the direct comparison), state in mutant vs WT: ",
       paste(sapply(mutants, function(mx) { x <- pm_sup[[mx]]
         sprintf("%s %d genes: %d still UP vs WT (%d of them also UP in OE vs WT); the other %d: %s",
                 mx, x$n, length(x$sup), x$sup_oeUP, x$n - length(x$sup), x$rest) }), collapse = ". "), "."),
paste0("- Genes in both the OE and mutant Up sets that are DOWN in the direct comparison: ",
       paste(sapply(mutants, function(mx) sprintf("%s %d/%d", mx, same_pm[[mx]]["dn"], same_pm[[mx]]["n"])), collapse = ", "),
       "; UP: ", paste(sapply(mutants, function(mx) sprintf("%s %d", mx, same_pm[[mx]]["up"])), collapse = ", "), "."),
sprintf("- VSG: %d/%d union genes are VSG-annotated (OE %d, M15 %d, M16 %d, M17 %d); panel B %d/%d. Without VSG genes: %s, with %d shared by all four.",
        nv, length(v_all), sum(is_vsg(pmA$OE)), sum(is_vsg(pmA$M15)), sum(is_vsg(pmA$M16)), sum(is_vsg(pmA$M17)),
        sum(is_vsg(unique(unlist(pmB)))), length(unique(unlist(pmB))),
        paste(paste(names(pmA_nov), lengths(pmA_nov)), collapse = "/"), length(Reduce(intersect, pmA_nov))),
"",
sprintf("*Interpretation.* Versus WT, the plasma-membrane signal is a largely shared gene set dominated by VSG genes. A smaller increase than in OE is supported only for genes that are UP in the mutant vs WT and DOWN in the mutant vs OE: %s. For the other panel-B genes the data show a decrease relative to OE only. They are not DE, fall below the fold-change cut, are DOWN vs WT, or are absent from the mutant-vs-WT table; no smaller-increase claim is made for them.",
        paste(sapply(mutants, function(mx) sprintf("%s %d of %d", mx, length(pm_sup[[mx]]$sup), pm_sup[[mx]]$n)), collapse = ", ")),
"",
"## 2. Transport (panel A, Down)",
"",
"*Observations.*",
sprintf("- Transmembrane transport (BP), 11 genes: identical in OE and M17. M16 shares 10; it lacks %s (M16 vs WT: %s) and adds %s (OE vs WT: %s). The shared genes are THT1 hexose and glucose transporters.",
        m16_swap_out, gene_state(m16_swap_out, "M16"), m16_swap_in, gene_state(m16_swap_in, "OE")),
sprintf("- Glucose transmembrane transport: the same 2 genes (%s) in all four lines, contained in the broader BP and MF transport sets.", paste(gt, collapse = ", ")),
"- Within each comparison the BP transport and MF transporter-activity sets are identical (OE 11, M15 16, M16 11, M17 11), as are the two glucose terms; all 5 pellicular-membrane genes are glucose transporters within these sets.",
sprintf("- M15: the 16 MF genes = the 11 OE genes + %s (OE vs WT: %s). MF is significant (padj %s). BP transport (padj %s), glucose BP (%s) and glucose MF (%s) are NS at padj < 0.05 but have weightFisher <= 0.01, so they appear only in the workbook graphs. Purine nucleoside transporter activity is significant but omitted by the top-5 rule (rank 7).",
        paste(m15_extra, collapse = ", "), status_summary(m15_extra, "OE"), fmtp(term_cell("M15", "Down", "MF", TA)$padj), fmtp(term_cell("M15", "Down", "BP", TT)$padj),
        fmtp(term_cell("M15", "Down", "BP", GT)$padj), fmtp(term_cell("M15", "Down", "MF", GA)$padj)),
sprintf("- No transport term is significant in the Up direction (MF Up n = %d/%d/%d/%d, padj = 1). Direct vs OE, the 11 OE genes are: M15 %s; M16 %s; M17 %s.",
        term_cell("OE", "Up", "MF", TA)$n, term_cell("M15", "Up", "MF", TA)$n, term_cell("M16", "Up", "MF", TA)$n, term_cell("M17", "Up", "MF", TA)$n,
        status_summary(tt$OE, "M15vOE"), status_summary(tt$OE, "M16vOE"), status_summary(tt$OE, "M17vOE")),
"",
sprintf("*Interpretation.* One shared set of hexose/glucose transporters is reduced in OE and all three mutants (OE vs WT log2FC %s). For M15 the BP term misses adjusted P < 0.05 for the same genes, which is a multiple-testing outcome rather than evidence of no change.", lfc_rng(tt$OE, "OE")),
"",
"## 3. Ribosome (panel A, M15 Up)",
"",
"*Observations.*",
sprintf("- Structural constituent of ribosome (%d genes) contains all %d cytosolic-large-subunit genes and %d of %d small-ribosomal-subunit genes; the small-subunit set contains all %d cytosolic-small-subunit genes (significant, omitted at rank 6). Union of the three displayed terms: %d genes.",
        length(rib), length(S(tabA, "CC", CLR, "M15")), length(intersect(rib, S(tabA, "CC", SRS, "M15"))), length(S(tabA, "CC", SRS, "M15")),
        length(S(tabA, "CC", CSR, "M15")), length(rib_all)),
sprintf("- M15 vs WT: %s.", rib_desc("M15")),
sprintf("- OE vs WT: %s.", rib_desc("OE")),
sprintf("- M16 vs WT: %s.", rib_desc("M16")),
sprintf("- M17 vs WT: %s.", rib_desc("M17")),
sprintf("- Direct M15 vs OE: %s.", status_summary(rib, "M15vOE")),
paste0("- Why M16 has no ribosome cell: the term was tested in the M16 Up GO table but has 0 DE genes (padj = 1). It was neither omitted by selection nor missing from the table; no gene passes both DE thresholds. Other ribosome terms, M16 Up: ", rib_terms_max("M16"), "."),
"",
sprintf("*Interpretation.* All %d genes pass both thresholds only in M15 (log2FC %s). None passes both thresholds in OE, M16 or M17, but the gene-level results differ between them. In M17 all %d log2FC values are positive (median %s) and %d genes reach padj < 0.05 below the FC cut. OE has %d such lowFC+ genes. In M16 the median is %s (range %s).",
        length(rib), lfc_rng(rib, "M15"), sum(lfc_of(rib, "M17") > 0), f2(median(lfc_of(rib, "M17"))), cnt(rib, "M17", "lowFC"),
        cnt(rib, "OE", "lowFC"), f2(median(lfc_of(rib, "M16"))), lfc_rng(rib, "M16")),
"",
"## 4. Other displayed terms (brief)",
"",
paste0(sprintf("- Glycosyltransferase activity%s (panel B, Down): ", if (golgi_same) " / Golgi membrane (identical gene sets)" else ""),
       paste(sapply(mutants, function(mx) sprintf("%s %d genes: OE vs WT %s; %s vs WT %s", mx, length(gly[[mx]]), status_summary(gly[[mx]], "OE"), mx, status_summary(gly[[mx]], mx))), collapse = ". "),
       ". A smaller increase than in OE is supported only for the genes UP in the mutant vs WT. Absent genes are unresolved."),
sprintf("- Lysosome, extracellular space, cysteine-type endopeptidase activity (panel B, M15 Up): mainly %d cysteine peptidase (Clan CA, C1) genes, Tb927.6.960-1060. In OE vs WT they are %s; in M15 vs WT %s. Only the direct comparison passes both thresholds (%s).",
        length(cath), status_summary(cath, "OE"), status_summary(cath, "M15"), status_summary(cath, "M15vOE")),
sprintf("- Response to nutrient / 3-methyl-2-oxobutanoate dehydrogenase activity (panel B, M16 Down): the same 3 branched-chain keto-acid dehydrogenase genes (%s). OE vs WT: %s; M16 vs WT: %s.",
        paste(S(tabB, "BP", "GO:0007584", "M16vOE"), collapse = ", "), status_summary(S(tabB, "BP", "GO:0007584", "M16vOE"), "OE"), status_summary(S(tabB, "BP", "GO:0007584", "M16vOE"), "M16")),
sprintf("- Sterol 24-C-methyltransferase (M15 Up, both panels): 4 genes; M15 vs WT %s; OE vs WT %s.", status_summary(S(tabA, "MF", "GO:0003838", "M15"), "M15"), status_summary(S(tabA, "MF", "GO:0003838", "M15"), "OE")),
{ mr <- lapply(setNames(mutants, mutants), function(mx) S(tabB, "MF", "GO:0003729", vsOE[[mx]]))
  sprintf("- mRNA binding (panel B, shown for M17 Down): M15 %d genes (NS), M16 %d, M17 %d; M15 and M17 share %d. M17 genes in M17 vs WT: %s.",
          length(mr$M15), length(mr$M16), length(mr$M17), length(intersect(mr$M15, mr$M17)), status_summary(mr$M17, "M17")) },
{ pt <- S(tabA, "BP", "GO:0019889", "M17")
  sprintf("- Pteridine metabolic process (panel A, M17 Up; shown only after the ID correction, padj %s): %d genes (%s). OE vs WT %s; M15 vs WT %s; M16 vs WT %s.",
          fmtp(term_cell("M17", "Up", "BP", "GO:0019889")$padj), length(pt), paste(pt, collapse = ", "),
          status_summary(pt, "OE"), status_summary(pt, "M15"), status_summary(pt, "M16")) },
"",
"## 5. Additional questions",
"",
paste0("- **List size.** Plasma membrane as a share of unique Up-list genes / GO-eligible Up genes: ",
       paste(sapply(panelA, function(k) sprintf("%s %d/%d (%s) / %d/%d (%s)", k, length(pmA[[k]]), length(GO[[k]]$Up$sig), pc(length(pmA[[k]]), length(GO[[k]]$Up$sig)),
                                            length(pmA[[k]]), length(GO[[k]]$Up$elig), pc(length(pmA[[k]]), length(GO[[k]]$Up$elig)))), collapse = "; "),
       sprintf(". M16's lower count mainly reflects its shorter Up list (%d vs %d GO-eligible genes in OE). The Up list files have %s feature rows.", length(GO$M16$Up$elig), length(GO$OE$Up$elig),
               paste(sapply(panelA, function(k) paste(k, GO[[k]]$Up$n_rows)), collapse = "/"))),
sprintf("- **VSG.** The plasma-membrane overlap is mostly VSG genes (%d/%d). Without them the four-way core is %d genes. This check is descriptive; GO was not recomputed. Other focal terms contain at most one VSG gene.", nv, length(v_all), length(Reduce(intersect, pmA_nov))),
sprintf("- **Opposite directions.** Among %d panel-A focal genes, significant opposite-direction changes (OE vs mutant, both vs WT): %s (M15/M16/M17)%s. Otherwise shared genes change in the same direction and differ in magnitude; the direct comparison identifies which differences pass both thresholds (sections 1-2).",
        length(focal_genes_A), paste(opp, collapse = "/"), if (length(opp_genes)) paste0(": ", paste(opp_genes, collapse = "; ")) else ""),
"",
"## 6. Exploratory checks (not predefined)",
"",
"- Direct-comparison terms can arise from opposite sub-threshold shifts vs WT, as for the M15 vs OE cysteine-peptidase cluster (section 4).",
sprintf("- Of %d unique OE-vs-WT UP genes, %d/%d/%d are absent from the M15/M16/M17 vs WT tables (e.g. Tb927.11.20410, OE log2FC %.1f). The cause of the filtering is not recorded in the result tables; these genes are unresolved, not unchanged. A possible follow-up is to check the DESeq2 pre-filtering step.",
        sum(BS$OE$status == "UP"), absent_all["M15"], absent_all["M16"], absent_all["M17"], abs_example$lfc),
"",
"## 7. Open points",
"",
"- The previous (merged-ID) GO results and follow-up are preserved in `03_go_enrichment_v2/`.",
"- VSG status uses the product descriptions in the DE lists (regex `VSG|variant surface`).",

"",
"## Proposed Results paragraph",
"",
sprintf("Gene-level inspection showed that the plasma-membrane enrichment in OE and the three mutants relative to WT reflects a largely shared gene set: %d of %d genes were common to all four lines, and %s%% of the M16 and %s%% of the M17 plasma-membrane genes were also in the OE set. Most of these genes (%d of %d) are annotated as VSG or VSG-related. Of the plasma-membrane genes lower in the mutants than in OE, %s remained significantly increased relative to WT, indicating a smaller increase than in OE for these genes. The down-regulated transport terms were driven by the same THT1 hexose- and glucose-transporter genes in OE, M16 and M17 (11 genes, identical in OE and M17). In M15 these genes were also down-regulated, but only the molecular-function term reached adjusted P < 0.05. Ribosomal terms were enriched only in M15, where %d ribosomal-protein genes were modestly increased (log2FC %s). None of these genes met both thresholds in OE, M16 or M17. In M17 all had positive log2FC values (%d with adjusted P < 0.05 below the fold-change threshold); in M16 the median log2FC was %s (range %s).",
        length(Reduce(intersect, pmA)), length(v_all), pct(length(intersect(pmA$OE, pmA$M16)), length(pmA$M16)),
        pct(length(intersect(pmA$OE, pmA$M17)), length(pmA$M17)), nv, length(v_all),
        paste(sapply(mutants, function(mx) sprintf("%d of %d (%s)", length(pm_sup[[mx]]$sup), pm_sup[[mx]]$n, mx)), collapse = ", "),
        length(rib), lfc_rng(rib, "M15"), cnt(rib, "M17", "lowFC"), f2(median(lfc_of(rib, "M16"))), lfc_rng(rib, "M16"))
)
writeLines(L, md_out)
logm("Wrote ", md_out, " (", length(L), " lines, ", sum(nchar(L)), " characters)")

}, warning = function(w) {
  warn_log <<- c(warn_log, conditionMessage(w))
  cat("WARNING: ", conditionMessage(w), "\n", file = log_file, append = TRUE)
  invokeRestart("muffleWarning")
})

# ------------------------------------------------------- summary ----
logm("SUMMARY  checks passed: ", n_pass, "; failed: ", n_fail, "; flags: ", length(flags), "; R warnings: ", length(warn_log))
logm("Outputs in ", out_dir, ": ", paste(list.files(out_dir), collapse = ", "))
logm("Runtime: ", round(as.numeric(difftime(Sys.time(), t_start, units = "secs")), 1), " s")
cat("\n--- sessionInfo() ---\n", file = log_file, append = TRUE)
cat(capture.output(sessionInfo()), sep = "\n", file = log_file, append = TRUE)
if (n_fail > 0) quit(status = 1)
