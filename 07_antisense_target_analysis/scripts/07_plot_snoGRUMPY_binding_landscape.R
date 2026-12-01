#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readxl)
  library(ggplot2)
  library(dplyr)
})

# =========================================================
# FILES
# =========================================================

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) != 1) stop("Run this script with Rscript.")
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg)))
analysis_dir <- normalizePath(file.path(script_dir, ".."))
base_dir <- file.path(analysis_dir, "results", "files")
output_dir <- file.path(analysis_dir, "results", "figures")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

input_file <- file.path(
  base_dir,
  "snoGRUMPY_binding_landscape.xlsx"
)

# =========================================================
# READ DATA
# =========================================================

df <- read_excel(input_file)

# =========================================================
# Y POSITION FOR SEQUENCE
# =========================================================

sequence_y <- -40

# =========================================================
# PLOT
# =========================================================

p <- ggplot(df, aes(x = Position, y = Total_hits)) +
  
  # =====================================================
# BINDING CURVE
# =====================================================

geom_line(
  color = "#D97706",
  linewidth = 1.5
) +
  
  geom_point(
    color = "#D97706",
    size = 2
  ) +
  
  # =====================================================
# SEQUENCE
# =====================================================

geom_text(
  aes(
    y = sequence_y,
    label = nt
  ),
  size = 3.5,
  fontface = "bold",
  color = "black"
) +
  
  # =====================================================
# M15 REGION
# =====================================================

geom_text(
  data = subset(df, Position >= 12 & Position <= 20),
  aes(
    y = sequence_y,
    label = nt
  ),
  color = "red",
  fontface = "bold",
  size = 4
) +
  
  # =====================================================
# C BOX
# =====================================================

annotate(
  "rect",
  xmin = 5.5,
  xmax = 11.5,
  ymin = -90,
  ymax = -60,
  fill = "#EF4444",
  alpha = 0.8
) +
  
  annotate(
    "text",
    x = 8.5,
    y = -105,
    label = "C box",
    color = "#EF4444",
    fontface = "bold",
    size = 5
  ) +
  
  # =====================================================
# D' BOX
# =====================================================

annotate(
  "rect",
  xmin = 31.5,
  xmax = 35.5,
  ymin = -90,
  ymax = -60,
  fill = "#2563EB",
  alpha = 0.8
) +
  
  annotate(
    "text",
    x = 33.5,
    y = -105,
    label = "D' box",
    color = "#2563EB",
    fontface = "bold",
    size = 5
  ) +
  
  # =====================================================
# D BOX
# =====================================================

annotate(
  "rect",
  xmin = 82.5,
  xmax = 86.5,
  ymin = -90,
  ymax = -60,
  fill = "#2563EB",
  alpha = 0.8
) +
  
  annotate(
    "text",
    x = 84.5,
    y = -105,
    label = "D box",
    color = "#2563EB",
    fontface = "bold",
    size = 5
  ) +
  
  # =====================================================
# THEME
# =====================================================

theme_minimal(base_size = 16) +
  
  labs(
    title = "snoGRUMPY binding landscape",
    x = "snoGRUMPY nucleotide position",
    y = "Binding potential (Total hits)"
  ) +
  
  theme(
    panel.grid.minor = element_blank(),
    
    plot.title = element_text(
      face = "bold",
      size = 18
    ),
    
    axis.text.x = element_text(
      size = 10
    )
  ) +
  
  coord_cartesian(
    ylim = c(-120, max(df$Total_hits) * 1.1)
  )

# =========================================================
# SHOW
# =========================================================

print(p)

# =========================================================
# SAVE
# =========================================================

ggsave(
  filename = file.path(
    output_dir,
    "snoGRUMPY_binding_landscape.png"
  ),
  plot = p,
  width = 18,
  height = 7,
  dpi = 300
)