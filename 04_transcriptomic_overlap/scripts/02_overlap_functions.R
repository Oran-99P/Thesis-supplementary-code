# Purpose: core pairwise-overlap engine reused by every PCF/BSF comparison
#   script -- category computation, gene-level annotated tables, workbook
#   export, and the pairwise/3-way Venn diagrams (area-proportional circles,
#   drawn via eulerr::euler() -- see note below).
# Inputs: comparison objects from LOADED (01_load_deg_registry.R).
# Outputs: none directly (defines functions only; callers write files).
# Required packages: eulerr, grid (via 00_config.R).
# Usage: source("02_overlap_functions.R") after 01_load_deg_registry.R.

if (!exists("SCRIPTS_DIR")) {
  .args <- commandArgs(trailingOnly = FALSE)
  .file <- sub("^--file=", "", grep("^--file=", .args, value = TRUE))
  SCRIPTS_DIR <- if (length(.file) == 1) dirname(normalizePath(.file)) else getwd()
}
if (!exists("LOADED")) source(file.path(SCRIPTS_DIR, "01_load_deg_registry.R"))

# One row per gene per comparison, UP and DOWN combined, with a Direction
# column, keyed by the normalized gene ID.
comp_lookup <- function(comp) {
  up <- comp$UP; up$Direction <- "UP"
  down <- comp$DOWN; down$Direction <- "DOWN"
  keep <- c(".norm_gene", "Annotation", "log2FoldChange", "padj", "Direction")
  rbind(up[, keep], down[, keep])
}

# The six required overlap categories between comparison A and comparison
# B. Mutually exclusive and exhaustive over union(A significant, B
# significant) by construction: "significant only in A/B" requires
# absence from the other comparison entirely, so it cannot overlap the
# four relational categories, which all require the gene to be
# significant (UP or DOWN) in both.
pairwise_categories <- function(compA, compB) {
  a_up <- compA$UP$.norm_gene; a_down <- compA$DOWN$.norm_gene
  b_up <- compB$UP$.norm_gene; b_down <- compB$DOWN$.norm_gene
  a_all <- union(a_up, a_down); b_all <- union(b_up, b_down)
  list(
    UP_in_both              = intersect(a_up, b_up),
    DOWN_in_both            = intersect(a_down, b_down),
    UP_in_A_and_DOWN_in_B   = intersect(a_up, b_down),
    DOWN_in_A_and_UP_in_B   = intersect(a_down, b_up),
    Significant_only_in_A   = setdiff(a_all, b_all),
    Significant_only_in_B   = setdiff(b_all, a_all)
  )
}

build_gene_table <- function(genes, lookupA, lookupB, category) {
  if (length(genes) == 0) return(data.frame(GeneID = character(0)))
  genes <- sort(genes)
  dA <- lookupA[match(genes, lookupA$.norm_gene), c("Annotation", "Direction", "log2FoldChange", "padj")]
  dB <- lookupB[match(genes, lookupB$.norm_gene), c("Annotation", "Direction", "log2FoldChange", "padj")]
  data.frame(
    GeneID = genes,
    Annotation_A = dA$Annotation, Direction_A = dA$Direction,
    log2FoldChange_A = dA$log2FoldChange, padj_A = dA$padj,
    Annotation_B = dB$Annotation, Direction_B = dB$Direction,
    log2FoldChange_B = dB$log2FoldChange, padj_B = dB$padj,
    Overlap_category = category,
    stringsAsFactors = FALSE, row.names = NULL
  )
}

# Run one pairwise comparison end to end: compute categories, validate,
# build gene-level tables, and write the comparison workbook. Returns the
# summary rows for later aggregation into the master workbook.
run_pairwise_comparison <- function(keyA, keyB, labelA, labelB, out_dir, workbook_name) {
  compA <- LOADED[[keyA]]; compB <- LOADED[[keyB]]
  if (is.null(compA)) stop("Unknown DEG registry key: ", keyA)
  if (is.null(compB)) stop("Unknown DEG registry key: ", keyB)

  cats <- pairwise_categories(compA, compB)
  for (nm in names(cats)) {
    if (any(duplicated(cats[[nm]]))) {
      stop("Comparison ", labelA, " vs ", labelB, ", category ", nm, ": duplicated GeneID found")
    }
  }
  a_all_n <- length(union(compA$UP$.norm_gene, compA$DOWN$.norm_gene))
  b_all_n <- length(union(compB$UP$.norm_gene, compB$DOWN$.norm_gene))
  total_categorized <- sum(vapply(cats, length, integer(1)))
  expected_total <- length(union(union(compA$UP$.norm_gene, compA$DOWN$.norm_gene),
                                  union(compB$UP$.norm_gene, compB$DOWN$.norm_gene)))
  if (total_categorized != expected_total) {
    stop("Comparison ", labelA, " vs ", labelB, ": category counts (", total_categorized,
         ") do not reconcile with the union of significant genes (", expected_total, ")")
  }

  lookupA <- comp_lookup(compA); lookupB <- comp_lookup(compB)
  gene_tables <- lapply(names(cats), function(nm) build_gene_table(cats[[nm]], lookupA, lookupB, nm))
  names(gene_tables) <- names(cats)

  summary_df <- data.frame(
    Metric = c(paste0(labelA, "_significant_UP"), paste0(labelA, "_significant_DOWN"),
               paste0(labelB, "_significant_UP"), paste0(labelB, "_significant_DOWN"),
               names(cats)),
    Count = c(nrow(compA$UP), nrow(compA$DOWN), nrow(compB$UP), nrow(compB$DOWN),
              vapply(cats, length, integer(1))),
    stringsAsFactors = FALSE
  )

  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  sheets <- c(list(Summary = summary_df), gene_tables)
  write_excel_workbook(sheets, file.path(out_dir, workbook_name))

  invisible(list(labelA = labelA, labelB = labelB, keyA = keyA, keyB = keyB,
                 a_up = nrow(compA$UP), a_down = nrow(compA$DOWN),
                 b_up = nrow(compB$UP), b_down = nrow(compB$DOWN),
                 categories = vapply(cats, length, integer(1)),
                 workbook = file.path(out_dir, workbook_name)))
}

# One figure per pairwise comparison: a 2x2 grid of two-set Venn diagrams
# -- same-direction overlap (A-UP/B-UP, A-DOWN/B-DOWN) in the top row,
# reciprocal overlap (A-UP/B-DOWN, A-DOWN/B-UP) in the bottom row -- so
# same-direction and reciprocal relationships are never combined into one
# ambiguous shape. This overlays two independently computed DEG
# signatures; it is not a direct DESeq2 comparison between the two
# underlying biological groups.
#
# Circle area is drawn proportional to each set's real gene count (via
# eulerr::euler(), which fits circle/overlap areas exactly for two-set
# diagrams), not a fixed/equal circle size -- per project convention,
# these are presented as (area-proportional) Venn diagrams, not "Euler
# diagrams", matching the terminology already standardized elsewhere in
# this thesis.
make_pairwise_figure <- function(compA, compB, labelA, labelB, path_no_ext) {
  panel <- function(setA, setB, nameA, nameB, colA, colB, title) {
    fit <- euler(c(setNames(length(setdiff(setA, setB)), nameA),
                   setNames(length(setdiff(setB, setA)), nameB),
                   setNames(length(intersect(setA, setB)), paste0(nameA, "&", nameB))))
    plot(fit, fills = list(fill = c(colA, colB), alpha = 0.7),
         edges = list(col = "black"), quantities = TRUE,
         main = list(label = title, fontsize = 10))
  }
  a_up <- compA$UP$.norm_gene; a_down <- compA$DOWN$.norm_gene
  b_up <- compB$UP$.norm_gene; b_down <- compB$DOWN$.norm_gene

  overall_title <- wrap_title(
    paste0(labelA, " vs ", labelB, " (overlap of independently computed DEG signatures)"),
    width_chars = 55
  )

  # A dedicated title row (row 1) keeps the overall title from overlapping
  # the panels' own "main" text, which eulerr draws near the top of each
  # panel's own viewport (rows 2-3).
  render <- function() {
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(3, 2, heights = unit(c(0.16, 0.42, 0.42), "npc"))))
    vp <- function(r, c) viewport(layout.pos.row = r, layout.pos.col = c)

    pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1:2))
    grid.text(overall_title, gp = gpar(fontface = "bold", fontsize = 11), just = "center")
    popViewport()

    # Each panel gets a small inset margin so a small circle's own label
    # (which eulerr sometimes places just outside the circle) is not
    # clipped by the panel/image edge.
    inset <- function() viewport(width = 0.92, height = 0.92)

    pushViewport(vp(2, 1)); pushViewport(inset())
    grid.draw(panel(a_up, b_up, paste0(labelA, " UP"), paste0(labelB, " UP"),
                     COL_UP, COL_UP, "Same direction: UP / UP")); popViewport(2)
    pushViewport(vp(2, 2)); pushViewport(inset())
    grid.draw(panel(a_down, b_down, paste0(labelA, " DOWN"), paste0(labelB, " DOWN"),
                     COL_DOWN, COL_DOWN, "Same direction: DOWN / DOWN")); popViewport(2)
    pushViewport(vp(3, 1)); pushViewport(inset())
    grid.draw(panel(a_up, b_down, paste0(labelA, " UP"), paste0(labelB, " DOWN"),
                     COL_UP, COL_DOWN, "Reciprocal: UP / DOWN")); popViewport(2)
    pushViewport(vp(3, 2)); pushViewport(inset())
    grid.draw(panel(a_down, b_up, paste0(labelA, " DOWN"), paste0(labelB, " UP"),
                     COL_DOWN, COL_UP, "Reciprocal: DOWN / UP")); popViewport(2)
  }
  pdf(paste0(path_no_ext, ".pdf"), width = 8, height = 8.8); render(); dev.off()
  png(paste0(path_no_ext, ".png"), width = 8, height = 8.8, units = "in", res = 300); render(); dev.off()
  svg(paste0(path_no_ext, ".svg"), width = 8, height = 8.8); render(); dev.off()
  invisible(paste0(path_no_ext, c(".pdf", ".png", ".svg")))
}

# Three-way UP or DOWN Venn diagram, area-proportional (disjoint-region
# decomposition, as eulerr's named-vector input expects exclusive region
# sizes).
make_three_way_figure <- function(setA, setB, setC, labelA, labelB, labelC, colors, title, path_no_ext) {
  abc <- intersect(intersect(setA, setB), setC)
  ab  <- setdiff(intersect(setA, setB), setC)
  ac  <- setdiff(intersect(setA, setC), setB)
  bc  <- setdiff(intersect(setB, setC), setA)
  a_only <- setdiff(setA, union(setB, setC))
  b_only <- setdiff(setB, union(setA, setC))
  c_only <- setdiff(setC, union(setA, setB))
  fit <- euler(setNames(
    c(length(a_only), length(b_only), length(c_only), length(ab), length(ac), length(bc), length(abc)),
    c(labelA, labelB, labelC, paste0(labelA, "&", labelB), paste0(labelA, "&", labelC),
      paste0(labelB, "&", labelC), paste0(labelA, "&", labelB, "&", labelC))
  ))
  p <- plot(fit, fills = list(fill = colors, alpha = 0.7), edges = list(col = "black"),
            quantities = TRUE, main = list(label = wrap_title(title, width_chars = 45), fontsize = 10))
  save_plot_triplet(p, path_no_ext, width = 6.5, height = 5.8, is_grid = TRUE)
  list(shared_all3 = abc, only_a = a_only, only_b = b_only, only_c = c_only)
}

cat("02_overlap_functions.R loaded.\n")
