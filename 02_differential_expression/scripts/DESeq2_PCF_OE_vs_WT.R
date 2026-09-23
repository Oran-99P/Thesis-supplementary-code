#!/usr/bin/env Rscript

# DESeq2 for Grumpy OE vs WT (Dec2025 WIS)
# - Counts file: featureCounts format (first 6 columns are annotation)
# - colData: SampleID, Condition (OE/WT)
# Outputs:
#   - PCA_OE_vs_WT_Dec2025.png
#   - Dec2025_OE_vs_WT-results-with-normalized.csv
#   - Dec2025_OE_vs_WT-results_UP.xlsx
#   - Dec2025_OE_vs_WT-results_DOWN.xlsx

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
  library(dplyr)
  library(openxlsx)
})

# ---- Paths (UPDATED) ----
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) == 1) dirname(normalizePath(sub("^--file=", "", file_arg))) else getwd()
repo_dir <- normalizePath(file.path(script_dir, "..", ".."), mustWork = FALSE)
base_dir <- file.path(repo_dir, "PCF", "OE vs WT")
setwd(base_dir)

counts_file  <- file.path(repo_dir, "..", "01_rnaseq_data_processing", "single_end_processing", "counts", "PCF_Dec2025", "Grumpy_Dec2025_UMI_OE_vs_WT_featureCounts.txt")
coldata_file <- file.path(base_dir, "colData_GRUMPY.txt")

outdir <- file.path(base_dir, "DESeq2_Results_OE_vs_WT_Dec2025")
if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ---- Load counts (featureCounts format) ----
counts_df <- read.table(counts_file,
                        header = TRUE, sep = "\t",
                        check.names = FALSE,
                        comment.char = "#")

req_cols <- c("Geneid","Chr","Start","End","Strand","Length")
if (!all(req_cols %in% colnames(counts_df))) {
  stop("Counts file does not look like featureCounts output (missing Geneid/Chr/Start/End/Strand/Length).")
}

rownames(counts_df) <- counts_df$Geneid
counts_mat <- counts_df[, -(1:6), drop = FALSE]

# Coerce to integer matrix
counts_mat <- round(as.matrix(counts_mat))

# ---- Load colData (SampleID, Condition) ----
colData <- read.table(coldata_file,
                      header = TRUE, sep = "\t",
                      stringsAsFactors = FALSE,
                      quote = "", comment.char = "")

if (!all(c("SampleID","Condition") %in% colnames(colData))) {
  stop("colData must contain columns: SampleID, Condition")
}
rownames(colData) <- colData$SampleID

# ---- Align counts <-> colData ----
common <- intersect(colnames(counts_mat), rownames(colData))
length(common); ncol(counts_mat); nrow(colData)

if (length(common) == 0) {
  stop("No overlap between counts columns and colData$SampleID.")
}

# Keep only overlapping samples and enforce the same order
counts_mat <- counts_mat[, common, drop = FALSE]
colData    <- colData[common, , drop = FALSE]
stopifnot(all(colnames(counts_mat) == rownames(colData)))  # strict alignment

# ---- Factors ----
colData$Condition <- factor(trimws(colData$Condition))

if (!("WT" %in% levels(colData$Condition))) {
  stop("Condition must include level 'WT' (reference).")
}
if (!("OE" %in% levels(colData$Condition))) {
  stop("Condition must include level 'OE'.")
}

colData$Condition <- relevel(colData$Condition, ref = "WT")

# ---- DESeqDataSet (simple design, no batch) ----
dds <- DESeqDataSetFromMatrix(countData = counts_mat,
                              colData   = colData,
                              design    = ~ Condition)

# Filter low counts
keep <- rowSums(counts(dds)) >= 10
dds  <- dds[keep, ]

# Run DESeq
dds <- DESeq(dds)

# ---- PCA (VST, all samples, each sample is a point) ----
vst_dds <- vst(dds, blind = TRUE)

pca_df <- as.data.frame(
  plotPCA(vst_dds, intgroup = "Condition", returnData = TRUE)
)
pca_df$Sample <- rownames(pca_df)

pc <- round(100 * attr(pca_df, "percentVar")[1:2], 1)
xlab_txt <- paste0("PC1 (", pc[1], "%)")
ylab_txt <- paste0("PC2 (", pc[2], "%)")

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Condition)) +
  geom_point(size = 3) +
  geom_text_repel(aes(label = Sample), size = 3) +
  labs(
    title = "PCA – VST counts (Dec2025 OE vs WT)",
    x = xlab_txt, y = ylab_txt
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.background   = element_rect(fill = "white", color = NA),
    panel.background  = element_rect(fill = "white", color = "black"),
    panel.grid.major  = element_line(color = "gray90"),
    panel.grid.minor  = element_line(color = "gray95"),
    axis.text         = element_text(color = "black"),
    axis.title        = element_text(color = "black"),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key        = element_rect(fill = "white", color = NA)
  )

ggsave(file.path(outdir, "PCA_OE_vs_WT_Dec2025.png"),
       plot = p_pca, width = 7, height = 5, dpi = 300)

# ---- DE results: OE vs WT ----
res <- results(dds, contrast = c("Condition", "OE", "WT"))
resdf <- as.data.frame(res)
resdf$gene <- rownames(resdf)

# Add normalized counts
normCounts <- as.data.frame(counts(dds, normalized = TRUE))
normCounts$gene <- rownames(normCounts)

out <- merge(resdf, normCounts, by = "gene", all.x = TRUE)

# FC: signed linear fold-change (negative if down)
out$FC <- with(out, sign(log2FoldChange) * 2^abs(log2FoldChange))

# FoldChange: >= 1 for upregulation and between 0 and 1 for downregulation

out$FoldChange <- with(
  out,
  ifelse(
    is.na(log2FoldChange),
    NA_real_,
    ifelse(
      log2FoldChange >= 0,
      2^log2FoldChange,
      1 / (2^abs(log2FoldChange))
    )
  )
)

stat_cols <- c("gene","baseMean","log2FoldChange","FC","FoldChange",
               "lfcSE","stat","pvalue","padj")
out <- out[, c(stat_cols, setdiff(colnames(out), stat_cols))]

outfile <- file.path(outdir, "Dec2025_OE_vs_WT-results-with-normalized.csv")
write.csv(out, outfile, row.names = FALSE)
message("Wrote: ", outfile)

# ---- Filter by padj <= 0.05 and split to UP/DOWN; save as XLSX ----
sig <- out[!is.na(out$padj) & out$padj <= 0.05, ]

up_genes   <- sig[sig$FC >= 1.5, ]
down_genes <- sig[sig$FC <= -1.5, ]

up_xlsx   <- file.path(outdir, "Dec2025_OE_vs_WT-results_UP.xlsx")
down_xlsx <- file.path(outdir, "Dec2025_OE_vs_WT-results_DOWN.xlsx")

openxlsx::write.xlsx(up_genes,   up_xlsx,   rowNames = FALSE)
openxlsx::write.xlsx(down_genes, down_xlsx, rowNames = FALSE)

message("Wrote UP XLSX:   ", up_xlsx,   " (n = ", nrow(up_genes),   ")")
message("Wrote DOWN XLSX: ", down_xlsx, " (n = ", nrow(down_genes), ")")

# ---- Session info ----
writeLines(capture.output(sessionInfo()),
           con = file.path(outdir, "sessionInfo.txt"))

message("All analyses completed. Results in: ", outdir)
