#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
  library(dplyr)
})

# ---------- CONFIG: three independent analyses ----------
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) == 1) dirname(normalizePath(sub("^--file=", "", file_arg))) else getwd()
repo_dir <- normalizePath(file.path(script_dir, "..", ".."), mustWork = FALSE)

analyses <- list(
  list(
    name = "Mut15_vs_WT",
    base_dir = file.path(repo_dir, "PCF", "M15 vs WT"),
    counts_file = file.path(repo_dir, "..", "01_rnaseq_data_processing", "single_end_processing", "counts", "PCF_Dec2025", "Grumpy_Dec2025_UMI_M15_vs_WT_featureCounts_noR3.txt"),
    coldata_file = "colData_mut15.txt",
    mutant_level = "OE_mut15"
  ),
  list(
    name = "Mut16_vs_WT",
    base_dir = file.path(repo_dir, "PCF", "M16 vs WT"),
    counts_file = file.path(repo_dir, "..", "01_rnaseq_data_processing", "single_end_processing", "counts", "PCF_Dec2025", "Grumpy_Dec2025_UMI_M16_vs_WT_featureCounts_noR1.txt"),
    coldata_file = "colData_mut16.txt",
    mutant_level = "OE_mut16"
  ),
  list(
    name = "Mut17_vs_WT",
    base_dir = file.path(repo_dir, "PCF", "M17 vs WT"),
    counts_file = file.path(repo_dir, "..", "01_rnaseq_data_processing", "single_end_processing", "counts", "PCF_Dec2025", "Grumpy_Dec2025_UMI_M!7_vs_WT_featureCounts.txt"),
    coldata_file = "colData_mut17.txt",
    mutant_level = "OE_mut17"
  )
)

# ---------- Helpers ----------
read_featurecounts_counts <- function(counts_path) {
  df <- read.table(counts_path,
                   header = TRUE,
                   sep = "\t",
                   check.names = FALSE,
                   comment.char = "#")
  
  req_cols <- c("Geneid", "Chr", "Start", "End", "Strand", "Length")
  if (!all(req_cols %in% colnames(df))) {
    stop("Counts file does not look like featureCounts output (missing Geneid/Chr/Start/End/Strand/Length).")
  }
  
  rownames(df) <- df$Geneid
  mat <- df[, -(1:6), drop = FALSE]
  mat <- round(as.matrix(mat))
  return(mat)
}

read_coldata <- function(coldata_path) {
  cd <- read.table(coldata_path,
                   header = TRUE,
                   sep = "\t",
                   stringsAsFactors = FALSE,
                   quote = "",
                   comment.char = "")
  
  if (!all(c("SampleID", "Condition") %in% colnames(cd))) {
    stop("colData must contain columns: SampleID and Condition")
  }
  
  rownames(cd) <- cd$SampleID
  cd$Condition <- factor(trimws(cd$Condition))
  cd$Condition <- relevel(cd$Condition, ref = "WT")
  return(cd)
}

make_pca_plot <- function(vst_obj, title_txt) {
  pca_df <- as.data.frame(plotPCA(vst_obj, intgroup = "Condition", returnData = TRUE))
  pca_df$Sample <- rownames(pca_df)
  pc <- round(100 * attr(pca_df, "percentVar")[1:2], 1)
  
  ggplot(pca_df, aes(PC1, PC2, color = Condition)) +
    geom_point(size = 3) +
    geom_text_repel(aes(label = Sample), size = 3) +
    labs(
      title = title_txt,
      x = paste0("PC1 (", pc[1], "%)"),
      y = paste0("PC2 (", pc[2], "%)")
    ) +
    theme_minimal(base_size = 12)
}

run_one_analysis <- function(cfg) {
  message("=== Running: ", cfg$name, " ===")
  
  base_dir <- cfg$base_dir
  counts_path <- file.path(base_dir, cfg$counts_file)
  coldata_path <- file.path(base_dir, cfg$coldata_file)
  mut_level <- cfg$mutant_level
  
  if (!file.exists(counts_path)) stop("Missing counts file: ", counts_path)
  if (!file.exists(coldata_path)) stop("Missing colData file: ", coldata_path)
  
  # Output dir inside the mutant folder
  outdir <- file.path(base_dir, paste0("DESeq2_results_", cfg$name))
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  
  # Load data
  counts_mat <- read_featurecounts_counts(counts_path)
  colData <- read_coldata(coldata_path)
  
  # Align samples
  common <- intersect(colnames(counts_mat), rownames(colData))
  if (length(common) == 0) {
    stop("No overlap between counts column names and colData$SampleID. Check sample naming.")
  }
  
  counts_mat <- counts_mat[, common, drop = FALSE]
  colData <- colData[common, , drop = FALSE]
  stopifnot(all(colnames(counts_mat) == rownames(colData)))
  
  # Make DESeqDataSet (only WT and the mutant should already be in colData)
  dds <- DESeqDataSetFromMatrix(
    countData = counts_mat,
    colData = colData,
    design = ~ Condition
  )
  
  # Filter low counts
  keep <- rowSums(counts(dds)) >= 10
  dds <- dds[keep, ]
  
  # Run DESeq2
  dds <- DESeq(dds)
  
  # PCA
  vst_obj <- vst(dds, blind = TRUE)
  p_pca <- make_pca_plot(vst_obj, paste0("PCA – ", mut_level, " vs WT"))
  pca_file <- file.path(outdir, paste0("PCA_", mut_level, "_vs_WT.png"))
  ggsave(pca_file, p_pca, width = 7, height = 5, dpi = 300)
  
  # Results
  res <- results(dds, contrast = c("Condition", mut_level, "WT"))
  resdf <- as.data.frame(res)
  resdf$gene <- rownames(resdf)
  
  normCounts <- as.data.frame(counts(dds, normalized = TRUE))
  normCounts$gene <- rownames(normCounts)
  
  out <- merge(resdf, normCounts, by = "gene", all.x = TRUE)
  
  # FC definitions (same logic as your original script)
  out$FC <- with(out, sign(log2FoldChange) * 2^abs(log2FoldChange))
  out$FoldChange <- with(out,
                         ifelse(
                           is.na(log2FoldChange),
                           NA_real_,
                           ifelse(
                             log2FoldChange >= 0,
                             2^log2FoldChange,
                             1 / (2^abs(log2FoldChange))
                           )
                         ))
  
  stat_cols <- c("gene", "baseMean", "log2FoldChange", "FC", "FoldChange",
                 "lfcSE", "stat", "pvalue", "padj")
  out <- out[, c(stat_cols, setdiff(colnames(out), stat_cols))]
  
  tag <- paste0(mut_level, "_vs_WT")
  outfile <- file.path(outdir, paste0(tag, "_results-with-normalized.csv"))
  write.csv(out, outfile, row.names = FALSE)
  
  # UP/DOWN + summary (same thresholds as your original)
  res_dir <- file.path(outdir, paste0("Results_", tag))
  if (!dir.exists(res_dir)) dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
  
  up_df <- subset(out, !is.na(padj) & padj <= 0.05 & FC >= 1.5)
  down_df <- subset(out, !is.na(padj) & padj <= 0.05 & FC <= -1.5)
  
  write.csv(up_df, file.path(res_dir, paste0(tag, "_UP.csv")), row.names = FALSE)
  write.csv(down_df, file.path(res_dir, paste0(tag, "_DOWN.csv")), row.names = FALSE)
  
  summary_df <- data.frame(
    Contrast = tag,
    MutantLevel = mut_level,
    N_UP_signif = nrow(up_df),
    N_DOWN_signif = nrow(down_df)
  )
  write.table(summary_df,
              file = file.path(res_dir, paste0(tag, "_summary.txt")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  
  # sessionInfo per analysis
  writeLines(capture.output(sessionInfo()),
             con = file.path(outdir, paste0("sessionInfo_", cfg$name, ".txt")))
  
  message("Done: ", cfg$name)
  message("  Outdir: ", outdir)
}

# ---------- Run all three ----------
for (cfg in analyses) {
  run_one_analysis(cfg)
}

message("All analyses completed.")
