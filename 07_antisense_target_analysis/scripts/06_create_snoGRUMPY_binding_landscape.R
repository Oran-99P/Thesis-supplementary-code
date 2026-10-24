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

base_dir <- "C:/Users/p8ora/OneDrive/שולחן העבודה/bioinformatics/שנה ד/Labbing/Grumpy/Grumpy_WIS_BSF/OE vs M15/anti_sense/regions_12_31_and_36_82"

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