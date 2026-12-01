#!/usr/bin/env Rscript
# =========================================================
# 02  RNAduplex dG for the WT and M15 window 12-20 hits.
#
# Same input format as the original pipeline
# (snoGRUMPY_OEvsM15_RNAduplex_input.txt): line 1 = antisense
# window (RNA, U), line 2 = Gene_subseq (DNA, T), repeated per
# unique pair; RNAduplex run with default settings (the original
# output has the default "structure i,j : k,l (dG)" format and no
# options are recorded); dG parsed with the regex from
# ../../scripts/02_add_deltaG.R and joined back on
# (Antisense_RNA_5to3, Gene_subseq).
#
# RNAduplex is run once per unique sequence pair, split into
# chunks that run in parallel. A second run with Gene_subseq
# converted T->U checks that the mixed T/U input is read
# identically (ViennaRNA converts T to U internally).
#
# CRLF note: the original input file was written on Windows with
# CRLF line endings, and RNAduplex read each "\r" as an extra
# 10th residue (original output spans read "1,10"). Re-running
# the original input file here reproduces the original output
# byte-for-byte. The primary dG below uses clean 9-nt sequences;
# a third run that appends "\r" to every line reproduces the
# original behaviour and is reported as deltaG_original_CRLF.
# =========================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(parallel)
})

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[1] else "outputs"
n_cores <- if (length(args) >= 2) as.integer(args[2]) else 16L
rnaduplex <- Sys.which("RNAduplex")
stopifnot(nzchar(rnaduplex))
cat("RNAduplex:", rnaduplex, "|", system2(rnaduplex, "--version", stdout=TRUE), "\n")

tab_dir <- file.path(out_dir, "tables")
dup_dir <- file.path(out_dir, "rnaduplex")

read_tsv <- function(f) read.delim(f, stringsAsFactors=FALSE, check.names=FALSE)
hits <- lapply(c("WT", "M15"), function(s)
  read_tsv(file.path(tab_dir, paste0("hits_", s, "_window12_20_noDeltaG.tsv"))))
names(hits) <- c("WT", "M15")

pairs <- bind_rows(hits) %>% select(Antisense_RNA_5to3, Gene_subseq) %>% distinct()
cat("Unique (antisense, target) pairs:", nrow(pairs),
    " WT:", nrow(distinct(hits$WT[, c("Antisense_RNA_5to3", "Gene_subseq")])),
    " M15:", nrow(distinct(hits$M15[, c("Antisense_RNA_5to3", "Gene_subseq")])), "\n")

# ---- original parser (from 02_add_deltaG.R) ----
parse_dG <- function(duplex_lines){
  deltaG <- str_extract(duplex_lines, "\\(-?[0-9\\. ]+\\)")
  deltaG <- gsub("\\(", "", deltaG)
  deltaG <- gsub("\\)", "", deltaG)
  as.numeric(trimws(deltaG))
}

run_chunks <- function(target_col, tag, eol=""){
  chunk_id <- cut(seq_len(nrow(pairs)), breaks=min(n_cores, nrow(pairs)), labels=FALSE)
  res <- mclapply(sort(unique(chunk_id)), function(ci){
    sub <- pairs[chunk_id == ci, ]
    lines <- paste0(as.vector(rbind(sub$Antisense_RNA_5to3, target_col[chunk_id == ci])), eol)
    in_f <- file.path(dup_dir, sprintf("chunks/%s_chunk%02d_input.txt", tag, ci))
    out_f <- file.path(dup_dir, sprintf("chunks/%s_chunk%02d_output.txt", tag, ci))
    writeLines(lines, in_f)
    status <- system2(rnaduplex, stdin=in_f, stdout=out_f)
    if(status != 0) stop("RNAduplex failed on ", in_f)
    out <- readLines(out_f)
    if(length(out) != nrow(sub)) stop("Output/pair count mismatch in ", out_f)
    data.frame(chunk=ci, raw_output=out, stringsAsFactors=FALSE)
  }, mc.cores=n_cores)
  bind_rows(res)
}

dir.create(file.path(dup_dir, "chunks"), showWarnings=FALSE, recursive=TRUE)

# Combined input/output in the original layout, for the record
writeLines(as.vector(rbind(pairs$Antisense_RNA_5to3, pairs$Gene_subseq)),
           file.path(dup_dir, "RNAduplex_input_window12_20_WT_M15.txt"))

t0 <- Sys.time()
raw_mixed <- run_chunks(pairs$Gene_subseq, "mixedTU")
raw_U <- run_chunks(chartr("T", "U", pairs$Gene_subseq), "allU")
raw_crlf <- run_chunks(pairs$Gene_subseq, "originalCRLF", eol="\r")
cat("RNAduplex time:", format(Sys.time()-t0), "\n")

writeLines(raw_mixed$raw_output, file.path(dup_dir, "RNAduplex_output_window12_20_WT_M15.txt"))

mapping <- pairs
mapping$RNAduplex_output <- raw_mixed$raw_output
mapping$deltaG <- parse_dG(raw_mixed$raw_output)
mapping$deltaG_targetU <- parse_dG(raw_U$raw_output)
mapping$RNAduplex_output_original_CRLF <- raw_crlf$raw_output
mapping$deltaG_original_CRLF <- parse_dG(raw_crlf$raw_output)
stopifnot(!any(is.na(mapping$deltaG_original_CRLF)))
stopifnot(!any(is.na(mapping$deltaG)))
n_tu_diff <- sum(mapping$deltaG != mapping$deltaG_targetU |
                   sub("\\s.*", "", raw_mixed$raw_output) != sub("\\s.*", "", raw_U$raw_output))
cat("Pairs whose dG or structure differs between T and U target input:", n_tu_diff, "\n")
stopifnot(n_tu_diff == 0)

write.table(mapping, file.path(dup_dir, "RNAduplex_deltaG_mapping_window12_20_WT_M15.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

# ---- join back to every site ----
for(s in names(hits)){
  h <- hits[[s]] %>% left_join(mapping %>% select(Antisense_RNA_5to3, Gene_subseq, deltaG, deltaG_original_CRLF),
                               by=c("Antisense_RNA_5to3", "Gene_subseq"))
  stopifnot(nrow(h) == nrow(hits[[s]]), !any(is.na(h$deltaG)))
  write.table(h, file.path(tab_dir, paste0("hits_", s, "_window12_20.tsv")),
              sep="\t", quote=FALSE, row.names=FALSE, na="NA")
  cat(s, ": ", nrow(h), " hits; dG<0: ", sum(h$deltaG < 0),
      "; dG>=0: ", sum(h$deltaG >= 0),
      " | original-CRLF dG<0: ", sum(h$deltaG_original_CRLF < 0), "\n", sep="")
}
