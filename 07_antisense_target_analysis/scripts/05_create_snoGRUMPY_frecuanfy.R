#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readxl)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})
# =========================================================
# PATHS
# =========================================================

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) != 1) stop("Run this script with Rscript.")
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg)))
analysis_dir <- normalizePath(file.path(script_dir, ".."))
input_file <- file.path(analysis_dir, "results", "files", "frequency.xlsx")
output_dir <- file.path(analysis_dir, "results", "figures")

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# =========================================================
# READ DATA
# =========================================================

df <- read_excel(input_file)

# =========================================================
# ORDER WINDOWS
# =========================================================

df <- df %>%
  mutate(
    start_pos = as.numeric(sub("-.*", "", Window))
  ) %>%
  arrange(start_pos)

# =========================================================
# SIMPLE TOTAL HITS BARPLOT
# =========================================================

p1 <- ggplot(df, aes(x = reorder(Window, start_pos),
                     y = Total_hits)) +
  
  geom_bar(stat = "identity",
           fill = "#3B82F6",
           width = 0.85) +
  
  theme_minimal(base_size = 14) +
  
  labs(
    title = "Potential snoRNA–mRNA interactions",
    x = "9-nt antisense windows",
    y = "Number of hits"
  ) +
  
  theme(
    axis.text.x = element_text(
      angle = 90,
      vjust = 0.5,
      hjust = 1,
      size = 8
    ),
    
    plot.title = element_text(
      face = "bold",
      size = 16
    )
  )

print(p1)

# =========================================================
# STACKED REGION PLOT
# =========================================================

df_long <- df %>%
  select(Window,
         start_pos,
         Hits_in_3UTR,
         Hits_in_5UTR,
         Hits_in_CDS) %>%
  
  pivot_longer(
    cols = starts_with("Hits"),
    names_to = "Region",
    values_to = "Hits"
  )

p2 <- ggplot(df_long,
             aes(x = reorder(Window, start_pos),
                 y = Hits,
                 fill = Region)) +
  
  geom_bar(stat = "identity") +
  
  scale_fill_manual(values = c(
    "Hits_in_3UTR" = "#EF4444",
    "Hits_in_5UTR" = "#10B981",
    "Hits_in_CDS"  = "#6B7280"
  )) +
  
  theme_minimal(base_size = 14) +
  
  labs(
    title = "Distribution of snoRNA hits across transcript regions",
    x = "9-nt antisense windows",
    y = "Number of hits",
    fill = "Region"
  ) +
  
  theme(
    axis.text.x = element_text(
      angle = 90,
      vjust = 0.5,
      hjust = 1,
      size = 8
    ),
    
    plot.title = element_text(
      face = "bold",
      size = 16
    )
  )

print(p2)
# =========================================================
# SAVE FIGURES
# =========================================================

ggsave(
  filename = file.path(output_dir, "Total_hits_barplot.png"),
  plot = p1,
  width = 14,
  height = 6,
  dpi = 300
)

ggsave(
  filename = file.path(output_dir, "Region_distribution_barplot.png"),
  plot = p2,
  width = 14,
  height = 6,
  dpi = 300
)