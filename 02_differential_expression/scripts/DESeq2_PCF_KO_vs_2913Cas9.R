#!/usr/bin/env Rscript

# DESeq2 analysis of PCF Grumpy KO versus the 2913Cas9 control.
# Input counts were generated from the paired-end Bar-Ilan RNA-seq data
# using the TriTrypDB release 68 annotation.
#
# Inputs:
#   01_rnaseq_data_processing/pair_end_processing/counts/KO_mRNAonly_counts.txt
#   02_differential_expression/PCF/KO vs 2913Cas9/BIU/colData.txt
#
# Outputs:
#   PCA_KO_vs_2913Cas9.png
#   KO_vs_2913Cas9_results-with-normalized.csv
#   KO_vs_2913Cas9_results_UP.xlsx
#   KO_vs_2913Cas9_results_DOWN.xlsx
#   sessionInfo.txt
#
# Usage:
#   Update base_dir if necessary, then run:
#   Rscript DESeq2_PCF_KO_vs_2913Cas9.R

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
  library(openxlsx)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) == 1) dirname(normalizePath(sub("^--file=", "", file_arg))) else getwd()
repo_dir <- normalizePath(file.path(script_dir, "..", ".."), mustWork = FALSE)
base_dir <- file.path(repo_dir, "PCF", "KO vs 2913Cas9", "BIU")

counts_file <- file.path(
  repo_dir, "..", "01_rnaseq_data_processing", "pair_end_processing", "counts",
  "KO_mRNAonly_counts.txt"
)

coldata_file <- file.path(
  base_dir,
  "colData.txt"
)

outdir <- file.path(
  base_dir,
  "DESeq2_Results_KO_vs_2913Cas9_v68"
)

if (!file.exists(counts_file)) {
  stop("Counts file not found: ", counts_file)
}

if (!file.exists(coldata_file)) {
  stop("Metadata file not found: ", coldata_file)
}

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

counts_df <- read.table(
  counts_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  comment.char = "#"
)

required_count_columns <- c(
  "Geneid",
  "Chr",
  "Start",
  "End",
  "Strand",
  "Length"
)

if (!all(required_count_columns %in% colnames(counts_df))) {
  stop(
    "The counts file does not contain the expected featureCounts ",
    "annotation columns."
  )
}

rownames(counts_df) <- counts_df$Geneid

counts_mat <- round(
  as.matrix(
    counts_df[, -(1:6), drop = FALSE]
  )
)

colData <- read.table(
  coldata_file,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  quote = "",
  comment.char = ""
)

required_metadata_columns <- c(
  "SampleID",
  "Condition"
)

if (!all(required_metadata_columns %in% colnames(colData))) {
  stop("colData must contain SampleID and Condition columns.")
}

colnames(counts_mat) <- gsub(
  "\r",
  "",
  trimws(colnames(counts_mat))
)

colData$SampleID <- gsub(
  "\r",
  "",
  trimws(colData$SampleID)
)

colData$Condition <- gsub(
  "\r",
  "",
  trimws(colData$Condition)
)

# The original metadata used WT for the 2913Cas9 control.
colData$Condition[
  colData$Condition == "WT"
] <- "2913Cas9"

rownames(colData) <- colData$SampleID

common_samples <- intersect(
  colnames(counts_mat),
  rownames(colData)
)

if (length(common_samples) == 0) {
  stop(
    "No matching sample identifiers were found between the counts ",
    "matrix and colData."
  )
}

excluded_count_samples <- setdiff(
  colnames(counts_mat),
  common_samples
)

excluded_metadata_samples <- setdiff(
  rownames(colData),
  common_samples
)

if (length(excluded_count_samples) > 0) {
  warning(
    "Counts columns excluded because they were absent from colData: ",
    paste(excluded_count_samples, collapse = ", ")
  )
}

if (length(excluded_metadata_samples) > 0) {
  warning(
    "Metadata samples excluded because they were absent from counts: ",
    paste(excluded_metadata_samples, collapse = ", ")
  )
}

counts_mat <- counts_mat[
  ,
  common_samples,
  drop = FALSE
]

colData <- colData[
  common_samples,
  ,
  drop = FALSE
]

stopifnot(
  identical(
    colnames(counts_mat),
    rownames(colData)
  )
)

colData$Condition <- factor(
  colData$Condition
)

required_conditions <- c(
  "KO",
  "2913Cas9"
)

if (!all(required_conditions %in% levels(colData$Condition))) {
  stop(
    "Condition must contain both KO and 2913Cas9. Found: ",
    paste(levels(colData$Condition), collapse = ", ")
  )
}

colData$Condition <- relevel(
  colData$Condition,
  ref = "2913Cas9"
)

dds <- DESeqDataSetFromMatrix(
  countData = counts_mat,
  colData = colData,
  design = ~ Condition
)

keep <- rowSums(
  counts(dds)
) >= 10

dds <- dds[
  keep,
]

dds <- DESeq(dds)

vst_dds <- vst(
  dds,
  blind = TRUE
)

pca_df <- as.data.frame(
  plotPCA(
    vst_dds,
    intgroup = "Condition",
    returnData = TRUE
  )
)

pca_df$Sample <- rownames(pca_df)

percent_variance <- round(
  100 * attr(pca_df, "percentVar")[1:2],
  1
)

pca_plot <- ggplot(
  pca_df,
  aes(
    x = PC1,
    y = PC2,
    color = Condition
  )
) +
  geom_point(size = 3) +
  geom_text_repel(
    aes(label = Sample),
    size = 3
  ) +
  labs(
    title = "PCA – PCF Grumpy KO vs 2913Cas9",
    x = paste0(
      "PC1 (",
      percent_variance[1],
      "%)"
    ),
    y = paste0(
      "PC2 (",
      percent_variance[2],
      "%)"
    )
  ) +
  theme_minimal(base_size = 12)

ggsave(
  filename = file.path(
    outdir,
    "PCA_KO_vs_2913Cas9.png"
  ),
  plot = pca_plot,
  width = 7,
  height = 5,
  dpi = 300
)

res <- results(
  dds,
  contrast = c(
    "Condition",
    "KO",
    "2913Cas9"
  )
)

res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)

normalized_counts <- as.data.frame(
  counts(
    dds,
    normalized = TRUE
  )
)

normalized_counts$gene <- rownames(
  normalized_counts
)

output_table <- merge(
  res_df,
  normalized_counts,
  by = "gene",
  all.x = TRUE
)

output_table$FC <- with(
  output_table,
  sign(log2FoldChange) *
    2^abs(log2FoldChange)
)

# Conventional directional fold-change ratio:
# values >= 1 for upregulation and values between 0 and 1 for downregulation.
output_table$FoldChange <- with(
  output_table,
  ifelse(
    is.na(log2FoldChange),
    NA_real_,
    2^log2FoldChange
  )
)

stat_columns <- c(
  "gene",
  "baseMean",
  "log2FoldChange",
  "FC",
  "FoldChange",
  "lfcSE",
  "stat",
  "pvalue",
  "padj"
)

output_table <- output_table[
  ,
  c(
    stat_columns,
    setdiff(
      colnames(output_table),
      stat_columns
    )
  )
]

full_results_file <- file.path(
  outdir,
  "KO_vs_2913Cas9_results-with-normalized.csv"
)

write.csv(
  output_table,
  full_results_file,
  row.names = FALSE
)

significant_results <- output_table[
  !is.na(output_table$padj) &
    output_table$padj <= 0.05,
]

upregulated_genes <- significant_results[
  significant_results$FC >= 1.5,
]

downregulated_genes <- significant_results[
  significant_results$FC <= -1.5,
]

upregulated_file <- file.path(
  outdir,
  "KO_vs_2913Cas9_results_UP.xlsx"
)

downregulated_file <- file.path(
  outdir,
  "KO_vs_2913Cas9_results_DOWN.xlsx"
)

openxlsx::write.xlsx(
  upregulated_genes,
  upregulated_file,
  rowNames = FALSE
)

openxlsx::write.xlsx(
  downregulated_genes,
  downregulated_file,
  rowNames = FALSE
)

writeLines(
  capture.output(
    sessionInfo()
  ),
  con = file.path(
    outdir,
    "sessionInfo.txt"
  )
)

message(
  "Analysis completed. Results saved in: ",
  outdir
)