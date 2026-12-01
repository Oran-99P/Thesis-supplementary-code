#!/usr/bin/env Rscript
# =========================================================
# 01  Scan snoGrumpy positions 12-20 (WT and M15) against the
#     320 OE-vs-M15 candidate genes.
#
# The scanning logic (allowed_pair, gene extraction, strand
# handling, 9/9 antiparallel match loop, coordinate conversion,
# UTR annotation and Region_type rule) is copied unchanged from
# ../../scripts/01_snoGRUMPY_scan_two_window_sets.R.
# Only changes: local paths, a single window (12-20), two
# sequences, and genes processed in parallel (mclapply). Gene
# order and within-gene hit order are preserved.
# =========================================================

suppressPackageStartupMessages({
  library(Biostrings)
  library(rtracklayer)
  library(readxl)
  library(GenomicRanges)
  library(IRanges)
  library(S4Vectors)
  library(dplyr)
  library(parallel)
})

args <- commandArgs(trailingOnly = TRUE)
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) != 1) stop("Run this script with Rscript.")
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg)))
analysis_root <- normalizePath(file.path(script_dir, "..", ".."))
out_dir <- if (length(args) >= 1) args[1] else file.path(analysis_root, "results")
n_cores <- if (length(args) >= 2) as.integer(args[2]) else 16L

# =========================================================
# FILES (local copies; md5-identical to the files the
# original script referenced)
# =========================================================

input_xlsx <- file.path(analysis_root, "input", "M15_vs_OE_sig_genes.XLSX")
required_path <- function(name) {
  path <- Sys.getenv(name, unset = "")
  if (!nzchar(path) || !file.exists(path)) {
    stop("Set ", name, " to an existing reference file.")
  }
  path
}
genome_fasta_path <- required_path("TBRUCEI_GENOME")
bed_path <- required_path("TBRUCEI_BED")
gff_path <- required_path("TBRUCEI_GFF")

# =========================================================
# snoGRUMPY sequences (88 nt, 5'->3', DNA alphabet)
# =========================================================

sequences <- list(
  WT  = "GCACGTGATGAGAGTATGTTCTTTCTATATACTGATTTGTCCATTGAAGTACACAGATACATATTCATAGACTGTCGTTTCCCTGACC",
  M15 = "GCACGTGATGAGCTTCTCTTCTTTCTATATACTGATTTGTCCATTGAAGTACACAGATACATATTCATAGACTGTCGTTTCCCTGACC"
)

stopifnot(nchar(sequences$WT) == 88, nchar(sequences$M15) == 88)
diff_pos <- which(strsplit(sequences$WT, "")[[1]] != strsplit(sequences$M15, "")[[1]])
stopifnot(identical(diff_pos, c(13L, 14L, 16L, 18L)))
stopifnot(substr(sequences$WT, 12, 20) == "GAGTATGTT",
          substr(sequences$M15, 12, 20) == "GCTTCTCTT")

window_start <- 12
window_end <- 20
window_size <- 9
allow_wobble <- TRUE
max_mismatch <- 0

# =========================================================
# HELPERS (verbatim from the original script)
# =========================================================

allowed_pair <- function(a,b,allow_wobble=TRUE){
  wc <-
    (a=="A"&b=="T") |
    (a=="T"&b=="A") |
    (a=="G"&b=="C") |
    (a=="C"&b=="G")
  if(!allow_wobble){
    return(wc)
  }
  wob <-
    (a=="G"&b=="T") |
    (a=="T"&b=="G")
  wc | wob
}

create_windows <- function(seq_string, start_pos, end_pos, width=9){
  region_seq <- substr(seq_string, start_pos, end_pos)
  out <- list()
  idx <- 1
  for(i in 1:(nchar(region_seq)-width+1)){
    win_seq <- substr(region_seq, i, i+width-1)
    genomic_start <- start_pos+i-1
    genomic_end <- genomic_start+width-1
    out[[idx]] <- data.frame(
      Antisense_window_start_end=paste0(genomic_start, "-", genomic_end),
      Antisense_RNA_5to3=chartr("T", "U", win_seq),
      stringsAsFactors=FALSE)
    idx <- idx+1
  }
  do.call(rbind, out)
}

annotate_hits_with_utr <- function(hits_df, utr_gr){
  if(nrow(hits_df)==0){
    hits_df$Hit_in_UTR <- logical(0)
    hits_df$UTR_type <- character(0)
    return(hits_df)
  }
  hit_gr <- GRanges(
    seqnames=hits_df$Chr,
    ranges=IRanges(start=hits_df$HIT_genomic_coordinate_start,
                   end=hits_df$HIT_genomic_coordinate_end),
    strand=hits_df$Strand)
  ov <- findOverlaps(hit_gr, utr_gr, ignore.strand=FALSE)
  hits_df$Hit_in_UTR <- FALSE
  hits_df$UTR_type <- NA
  if(length(ov)>0){
    qh <- queryHits(ov)
    sh <- subjectHits(ov)
    hits_df$Hit_in_UTR[qh] <- TRUE
    hits_df$UTR_type[qh] <- mcols(utr_gr)$UTR_type[sh]
  }
  hits_df
}

# Per-gene scan: body of the original gene loop, unchanged.
scan_gene <- function(g, antisense_windows){
  all_hits <- list()
  global_i <- 1
  gene_id <- genes_df$gene[g]
  annotation <- genes_df$Annotation[g]
  idx <- which(mcols(gr_genes)$name==gene_id)
  if(length(idx)==0){
    return(NULL)
  }
  gr <- gr_genes[idx[1]]
  chr <- as.character(seqnames(gr))
  gstart <- as.integer(start(gr))
  gend <- as.integer(end(gr))
  strand_gene <- as.character(strand(gr))
  chr_seq <- genome[[chr]]
  dna <- subseq(chr_seq, start=gstart, end=gend)
  if(strand_gene=="-"){
    dna <- reverseComplement(dna)
  }
  gene_str <- toupper(as.character(dna))

  for(w in seq_len(nrow(antisense_windows))){
    antisense_window <- antisense_windows$Antisense_RNA_5to3[w]
    antisense_name <- antisense_windows$Antisense_window_start_end[w]
    antisense_dna <- toupper(chartr("U", "T", antisense_window))
    hit_len <- nchar(antisense_dna)
    antisense_rev <- rev(strsplit(antisense_dna, "")[[1]])

    for(pos in 1:(nchar(gene_str)-hit_len+1)){
      gene_sub <- substr(gene_str, pos, pos+hit_len-1)
      gene_chars <- strsplit(gene_sub, "")[[1]]
      mismatches <- 0
      for(k in seq_len(hit_len)){
        if(!allowed_pair(antisense_rev[k], gene_chars[k], allow_wobble)){
          mismatches <- mismatches+1
          if(mismatches>max_mismatch){
            break
          }
        }
      }
      if(mismatches>0){
        next
      }
      gene_rel_start <- pos
      gene_rel_end <- pos+hit_len-1
      if(strand_gene=="+"){
        genome_start <- gstart+gene_rel_start-1
        genome_end <- gstart+gene_rel_end-1
      }else{
        genome_end <- gend-(gene_rel_start-1)
        genome_start <- gend-(gene_rel_end-1)
      }
      all_hits[[global_i]] <- data.frame(
        gene=gene_id,
        Annotation=annotation,
        Chr=chr,
        Strand=strand_gene,
        Antisense_window_start_end=antisense_name,
        Antisense_RNA_5to3=antisense_window,
        Matched_antisense_subseq_5to3=antisense_window,
        Gene_subseq=gene_sub,
        HIT_gene_coordinate_start=gene_rel_start,
        HIT_gene_coordinate_end=gene_rel_end,
        HIT_genomic_coordinate_start=genome_start,
        HIT_genomic_coordinate_end=genome_end,
        HIT_genomic_coordinate_range=paste0(chr, ":", genome_start, "-", genome_end),
        stringsAsFactors=FALSE)
      global_i <- global_i+1
    }
  }
  bind_rows(all_hits)
}

# =========================================================
# LOAD
# =========================================================

genome <- readDNAStringSet(genome_fasta_path)
names(genome) <- sapply(strsplit(names(genome), " "), `[`, 1)

gr_genes <- import(bed_path, format="BED")
gff <- import(gff_path)
utr_gr <- gff[gff$type %in% c("five_prime_UTR", "three_prime_UTR")]
mcols(utr_gr)$UTR_type <- ifelse(utr_gr$type=="five_prime_UTR", "5UTR", "3UTR")

genes_df <- read_xlsx(input_xlsx)
genes_df$gene <- as.character(genes_df$gene)
genes_df$Annotation <- as.character(genes_df$Annotation)

cat("Candidate genes in input:", nrow(genes_df),
    " unique:", length(unique(genes_df$gene)), "\n")
stopifnot(nrow(genes_df) == 320, !anyDuplicated(genes_df$gene))

# Gene-model bookkeeping (for documentation)
bed_n <- sapply(genes_df$gene, function(x) sum(mcols(gr_genes)$name == x))
gene_models <- data.frame(gene=genes_df$gene, n_BED_records=bed_n)
first_idx <- sapply(genes_df$gene, function(x) which(mcols(gr_genes)$name == x)[1])
gene_models$Chr <- ifelse(is.na(first_idx), NA, as.character(seqnames(gr_genes))[first_idx])
gene_models$BED_start_1based <- ifelse(is.na(first_idx), NA, start(gr_genes)[first_idx])
gene_models$BED_end <- ifelse(is.na(first_idx), NA, end(gr_genes)[first_idx])
gene_models$Strand <- ifelse(is.na(first_idx), NA, as.character(strand(gr_genes))[first_idx])
gene_models$Scanned_length_nt <- gene_models$BED_end - gene_models$BED_start_1based + 1
write.table(gene_models, file.path(out_dir, "tables", "gene_models_scanned.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE, na="NA")
cat("Genes absent from BED (not scanned):", sum(bed_n == 0),
    " genes with >1 BED record:", sum(bed_n > 1), "\n")

# =========================================================
# MAIN
# =========================================================

for(seq_name in names(sequences)){
  antisense_windows <- create_windows(sequences[[seq_name]], window_start, window_end, window_size)
  stopifnot(nrow(antisense_windows) == 1)
  cat("\nSEQUENCE:", seq_name, " window", antisense_windows$Antisense_window_start_end,
      antisense_windows$Antisense_RNA_5to3, "\n")

  t0 <- Sys.time()
  res <- mclapply(seq_len(nrow(genes_df)), scan_gene,
                  antisense_windows=antisense_windows,
                  mc.cores=n_cores, mc.preschedule=FALSE)
  errs <- sapply(res, function(x) inherits(x, "try-error"))
  if(any(errs)) stop("Scan failed for genes: ", paste(genes_df$gene[errs], collapse=", "))
  hits_df <- bind_rows(res)
  cat("Scan time:", format(Sys.time()-t0), "\n")

  hits_df <- annotate_hits_with_utr(hits_df, utr_gr)
  hits_df$Region_type <- ifelse(
    hits_df$Hit_in_UTR==TRUE & hits_df$UTR_type=="3UTR", "3UTR",
    ifelse(hits_df$Hit_in_UTR==TRUE & hits_df$UTR_type=="5UTR", "5UTR", "CDS"))

  # Diagnostic (not used for classification): number of UTR features
  # each hit overlaps, and their types, to document the original
  # "last overlap wins" behaviour.
  hit_gr <- GRanges(hits_df$Chr,
                    IRanges(hits_df$HIT_genomic_coordinate_start, hits_df$HIT_genomic_coordinate_end),
                    strand=hits_df$Strand)
  ov <- findOverlaps(hit_gr, utr_gr, ignore.strand=FALSE)
  hits_df$n_UTR_features_overlapped <- tabulate(queryHits(ov), nbins=length(hit_gr))
  types <- split(mcols(utr_gr)$UTR_type[subjectHits(ov)], queryHits(ov))
  utr_parent <- vapply(as.list(utr_gr$Parent), paste, "", collapse=",")
  ids <- split(utr_parent[subjectHits(ov)], queryHits(ov))
  hits_df$UTR_types_overlapped <- NA_character_
  hits_df$UTR_parent_mRNAs_overlapped <- NA_character_
  hits_df$UTR_types_overlapped[as.integer(names(types))] <-
    sapply(types, function(x) paste(x, collapse=";"))
  hits_df$UTR_parent_mRNAs_overlapped[as.integer(names(ids))] <-
    sapply(ids, function(x) paste(unique(x), collapse=";"))

  hits_df <- left_join(hits_df, genes_df, by=c("gene", "Annotation"))
  hits_df <- hits_df %>% select(
    gene, Annotation, OEvsM15, OEvsM15_log2FoldChange, OEvsM15_FC,
    Chr, Strand, Antisense_window_start_end, Antisense_RNA_5to3,
    Matched_antisense_subseq_5to3, Gene_subseq,
    HIT_gene_coordinate_start, HIT_gene_coordinate_end,
    HIT_genomic_coordinate_start, HIT_genomic_coordinate_end,
    HIT_genomic_coordinate_range, Hit_in_UTR, UTR_type, Region_type,
    n_UTR_features_overlapped, UTR_types_overlapped, UTR_parent_mRNAs_overlapped)
  hits_df <- cbind(Sequence=seq_name, hits_df)

  out_file <- file.path(out_dir, "tables", paste0("hits_", seq_name, "_window12_20_noDeltaG.tsv"))
  write.table(hits_df, out_file, sep="\t", quote=FALSE, row.names=FALSE, na="NA")
  cat(seq_name, ": ", nrow(hits_df), " hits in ", length(unique(hits_df$gene)), " genes\n", sep="")
  cat("Written:", out_file, "\n")
}
