#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readxl)
  library(openxlsx)
  library(dplyr)
  library(stringr)
})

# =========================================================
# FILES
# =========================================================

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) != 1) stop("Run this script with Rscript.")
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg)))
analysis_dir <- normalizePath(file.path(script_dir, ".."))
base_dir <- file.path(analysis_dir, "results", "files")

frequency_file <- file.path(
  base_dir,
  "frequency.xlsx"
)

annotation_file <- file.path(
  base_dir,
  "snoGRUMPY_position_annotation.xlsx"
)

# =========================================================
# READ FILES
# =========================================================

freq_df <- read_excel(frequency_file)

annot_df <- read_excel(annotation_file)

# =========================================================
# EXTRACT WINDOW START
# =========================================================

freq_df <- freq_df %>%
  mutate(
    Position = as.numeric(str_extract(Window, "^[0-9]+"))
  )

# =========================================================
# MERGE
# =========================================================

plot_df <- annot_df %>%
  left_join(
    freq_df %>%
      select(
        Position,
        Total_hits,
        Unique_genes,
        Hits_in_3UTR,
        Hits_in_5UTR,
        Hits_in_CDS
      ),
    by = "Position"
  )

# =========================================================
# REPLACE NAs WITH 0
# =========================================================

plot_df[is.na(plot_df)] <- 0

# =========================================================
# SAVE
# =========================================================

output_file <- file.path(
  base_dir,
  "snoGRUMPY_binding_landscape.xlsx"
)

write.xlsx(
  plot_df,
  output_file,
  overwrite = TRUE
)

cat("\nDONE\n")
cat("Saved:\n")
cat(output_file)