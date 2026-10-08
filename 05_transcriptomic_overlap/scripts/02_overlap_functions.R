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

# Two-set panel drawn directly in grid (used by make_pairwise_figure's
# set_labels = "key" mode). Same data as the eulerr panels: circle areas
# are proportional to set sizes and the lens area to the overlap (exact
# for two circles, solved here by bisection, so no random layout). Set
# names go in a color key under the diagram instead of inside it, and
# each count is measured against its region: drawn inside if its text box
# fits with a margin, otherwise placed just above/below the diagram with
# a leader line and dot pointing into the region. Overlap fill = eulerr's
# own Lab mix of the two set colors, so colors match the eulerr panels.
draw_two_set_panel <- function(setA, setB, nameA, nameB, colA, colB, title, alpha) {
  nAB <- length(intersect(setA, setB))
  nA  <- length(setdiff(setA, setB)); nB <- length(setdiff(setB, setA))
  SA <- nA + nAB; SB <- nB + nAB
  rA <- sqrt(SA / pi); rB <- sqrt(SB / pi)
  lens <- function(d) {
    if (d >= rA + rB) return(0)
    if (d <= abs(rA - rB)) return(pi * min(rA, rB)^2)
    a1 <- rA^2 * acos((d^2 + rA^2 - rB^2) / (2 * d * rA))
    a2 <- rB^2 * acos((d^2 + rB^2 - rA^2) / (2 * d * rB))
    a1 + a2 - 0.5 * sqrt((-d + rA + rB) * (d + rA - rB) * (d - rA + rB) * (d + rA + rB))
  }
  if (SA == 0 || SB == 0) {
    d <- 0
  } else if (nAB == 0) {
    d <- (rA + rB) * 1.12                       # disjoint: small visible gap
  } else if (nAB == min(SA, SB)) {
    d <- 0.5 * abs(rA - rB)                     # nested: inner circle off-center
  } else {
    lo <- abs(rA - rB); hi <- rA + rB
    for (i in 1:100) { mid <- (lo + hi) / 2; if (lens(mid) > nAB) lo <- mid else hi <- mid }
    d <- (lo + hi) / 2
  }
  cA <- 0; cB <- d
  R <- max(rA, rB)
  xr <- c(min(cA - rA, cB - rB), max(cA + rA, cB + rB))
  yr <- c(-R, R) + c(-0.45, 0.45) * R           # room above/below for callouts
  # Each region is painted once, opaque, in the color eulerr would show
  # (fill at `alpha` over white), so the overlap does not pick up the set
  # fills underneath it.
  eff <- function(col) {
    v <- alpha * col2rgb(col) / 255 + (1 - alpha)
    rgb(v[1], v[2], v[3])
  }
  colO <- eff(eulerr:::mix_colors(c(colA, colB)))

  # Panel: title row, diagram, key.
  pushViewport(viewport(layout = grid.layout(3, 1, heights = unit(c(0.12, 0.68, 0.2), "npc"))))
  pushViewport(viewport(layout.pos.row = 1))
  grid.text(title, gp = gpar(fontsize = 12))
  popViewport()

  pushViewport(viewport(layout.pos.row = 2))
  pushViewport(viewport(layout = grid.layout(1, 1, widths = unit(diff(xr), "null"),
                                             heights = unit(diff(yr), "null"), respect = TRUE)))
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1, xscale = xr, yscale = yr, clip = "off"))
  circ <- function(cx, r, fill) grid.circle(unit(cx, "native"), unit(0, "native"), unit(r, "native"),
                                             gp = gpar(fill = fill, col = NA))
  th <- seq(0, 2 * pi, length.out = 721)
  inA <- function(x, y, m = 0) sqrt((x - cA)^2 + y^2) <= rA - m
  inB <- function(x, y, m = 0) sqrt((x - cB)^2 + y^2) <= rB - m
  if (SA > 0) circ(cA, rA, eff(colA))
  if (SB > 0) circ(cB, rB, eff(colB))
  if (nAB > 0) {
    pa <- cbind(cA + rA * cos(th), rA * sin(th)); pa <- pa[inB(pa[, 1], pa[, 2]), , drop = FALSE]
    pb <- cbind(cB + rB * cos(th), rB * sin(th)); pb <- pb[inA(pb[, 1], pb[, 2]), , drop = FALSE]
    pts <- rbind(pa, pb); cen <- colMeans(pts)
    pts <- pts[order(atan2(pts[, 2] - cen[2], pts[, 1] - cen[1])), , drop = FALSE]
    grid.polygon(unit(pts[, 1], "native"), unit(pts[, 2], "native"), gp = gpar(fill = colO, col = NA))
  }
  if (SA > 0) grid.circle(unit(cA, "native"), unit(0, "native"), unit(rA, "native"), gp = gpar(fill = NA, col = "black"))
  if (SB > 0) grid.circle(unit(cB, "native"), unit(0, "native"), unit(rB, "native"), gp = gpar(fill = NA, col = "black"))

  # Count anchor = midpoint of the widest stretch of the region along the
  # line of centers; membership tests define each region.
  member <- list(
    A  = function(x, y, m) inA(x, y, m) & !inB(x, y, -m),
    B  = function(x, y, m) inB(x, y, m) & !inA(x, y, -m),
    AB = function(x, y, m) inA(x, y, m) & inB(x, y, m))
  anchor <- function(reg) {
    xs <- seq(xr[1], xr[2], length.out = 2001)
    ok <- member[[reg]](xs, rep(0, length(xs)), 0)
    if (!any(ok)) return(NULL)
    runs <- rle(ok); ends <- cumsum(runs$lengths); starts <- ends - runs$lengths + 1
    k <- which(runs$values)[which.max(runs$lengths[runs$values])]
    mean(xs[c(starts[k], ends[k])])
  }
  qgp <- gpar(fontsize = 11)
  # Optional QA hook: when options(overlap.placement_log = <file>) is set,
  # each count's placement and its anchor point (device inches) are
  # appended there so exported figures can be checked independently.
  log_file <- getOption("overlap.placement_log")
  log_place <- function(reg, n, mode, x, y, tx = NA, ty = NA) {
    if (is.null(log_file)) return(invisible())
    a <- deviceLoc(unit(x, "native"), unit(y, "native"), valueOnly = TRUE)
    t <- if (is.na(tx)) list(x = NA, y = NA) else deviceLoc(unit(tx, "native"), unit(ty, "native"), valueOnly = TRUE)
    cat(paste(gsub("\n", " ", title), reg, n, mode, a$x, a$y, t$x, t$y, sep = "\t"), "\n", file = log_file, append = TRUE, sep = "")
  }
  margin <- convertWidth(unit(0.06, "inches"), "native", valueOnly = TRUE)
  callouts <- list()
  for (reg in c("A", "B", "AB")) {
    n <- c(A = nA, B = nB, AB = nAB)[[reg]]
    if (n == 0) next
    ax <- anchor(reg); if (is.null(ax)) next
    lab <- as.character(n)
    # Text box from fixed font metrics (Helvetica digits are 0.556 em wide;
    # height = full font size), not the device's own measurement, so the
    # inside/callout decision -- and therefore the layout -- is identical
    # in the PDF, PNG and SVG exports.
    w <- convertWidth(unit(nchar(lab) * 0.556 * qgp$fontsize, "points"), "native", valueOnly = TRUE)
    h <- convertHeight(unit(qgp$fontsize, "points"), "native", valueOnly = TRUE)
    bx <- c(seq(ax - w / 2, ax + w / 2, length.out = 7), rep(ax + w / 2, 5),
            seq(ax + w / 2, ax - w / 2, length.out = 7), rep(ax - w / 2, 5))
    by <- c(rep(h / 2, 7), seq(h / 2, -h / 2, length.out = 5), rep(-h / 2, 7), seq(-h / 2, h / 2, length.out = 5))
    if (all(member[[reg]](bx, by, margin))) {
      grid.text(lab, unit(ax, "native"), unit(0, "native"), gp = qgp)
      log_place(reg, n, "inside", ax, 0)
    } else {
      callouts[[length(callouts) + 1]] <- list(lab = lab, x = ax, w = w, h = h, reg = reg)
    }
  }
  # Callouts alternate above/below the diagram; a second one on the same
  # side is pushed sideways so the two never collide.
  side_used <- list(top = NULL, bottom = NULL)
  for (i in seq_along(callouts)) {
    co <- callouts[[i]]
    side <- if (i %% 2 == 1) "top" else "bottom"
    ty <- if (side == "top") R + 0.25 * R else -R - 0.25 * R
    tx <- co$x
    prev <- side_used[[side]]
    if (!is.null(prev) && abs(tx - prev) < co$w * 2) tx <- prev + co$w * 2.5
    tx <- min(max(tx, xr[1] + co$w), xr[2] - co$w)
    side_used[[side]] <- tx
    ly <- if (side == "top") ty - co$h * 0.8 else ty + co$h * 0.8
    grid.segments(unit(tx, "native"), unit(ly, "native"), unit(co$x, "native"), unit(0, "native"),
                  gp = gpar(col = "black", lwd = 0.7))
    grid.points(unit(co$x, "native"), unit(0, "native"), pch = 16, size = unit(0.025, "inches"))
    grid.text(co$lab, unit(tx, "native"), unit(ty, "native"), gp = qgp)
    log_place(co$reg, co$lab, "callout", co$x, 0, tx, ty)
  }
  popViewport(3)

  # Key: one row per set, a swatch in the set's rendered fill + its name,
  # centered as a block (width measured in the key's own font).
  pushViewport(viewport(layout.pos.row = 3))
  key_gp <- gpar(fontsize = 9, fontface = "bold")
  sw <- unit(0.13, "inches"); gap <- unit(0.07, "inches")
  text_w <- max(grobWidth(textGrob(nameA, gp = key_gp)), grobWidth(textGrob(nameB, gp = key_gp)))
  x0 <- unit(0.5, "npc") - 0.5 * (sw + gap + text_w)
  for (i in 1:2) {
    y <- unit(c(0.68, 0.28)[i], "npc")
    grid.rect(x0, y, sw, sw, just = c("left", "centre"),
              gp = gpar(fill = eff(c(colA, colB)[i]), col = "black", lwd = 0.6))
    grid.text(c(nameA, nameB)[i], x0 + sw + gap, y, just = c("left", "centre"), gp = key_gp)
  }
  popViewport(2)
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
#
# `cols` gives the fill for each of the four sets (A/B x UP/DOWN); the
# default reproduces the original single-shade-per-direction figures.
# `set_labels = "key"` draws each panel with draw_two_set_panel() (set
# names in a key under the diagram, counts kept inside their regions or
# called out) instead of eulerr's in-diagram labels, which can run past
# the panel edge or collide; the default ("inside") reproduces the
# original figures.
make_pairwise_figure <- function(compA, compB, labelA, labelB, path_no_ext,
                                 cols = c(A_UP = COL_UP, B_UP = COL_UP,
                                          A_DOWN = COL_DOWN, B_DOWN = COL_DOWN),
                                 alpha = 0.7, set_labels = c("inside", "key")) {
  set_labels <- match.arg(set_labels)
  panel <- function(setA, setB, nameA, nameB, colA, colB, title) {
    fit <- euler(c(setNames(length(setdiff(setA, setB)), nameA),
                   setNames(length(setdiff(setB, setA)), nameB),
                   setNames(length(intersect(setA, setB)), paste0(nameA, "&", nameB))))
    plot(fit, fills = list(fill = c(colA, colB), alpha = alpha),
         edges = list(col = "black"), quantities = TRUE,
         main = list(label = title, fontsize = 10))
  }
  draw_panel <- function(...) {
    if (set_labels == "key") draw_two_set_panel(..., alpha = alpha) else grid.draw(panel(...))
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
    draw_panel(a_up, b_up, paste0(labelA, " UP"), paste0(labelB, " UP"),
                cols[["A_UP"]], cols[["B_UP"]], "Same direction: UP / UP"); popViewport(2)
    pushViewport(vp(2, 2)); pushViewport(inset())
    draw_panel(a_down, b_down, paste0(labelA, " DOWN"), paste0(labelB, " DOWN"),
                cols[["A_DOWN"]], cols[["B_DOWN"]], "Same direction: DOWN / DOWN"); popViewport(2)
    pushViewport(vp(3, 1)); pushViewport(inset())
    draw_panel(a_up, b_down, paste0(labelA, " UP"), paste0(labelB, " DOWN"),
                cols[["A_UP"]], cols[["B_DOWN"]], "Reciprocal: UP / DOWN"); popViewport(2)
    pushViewport(vp(3, 2)); pushViewport(inset())
    draw_panel(a_down, b_up, paste0(labelA, " DOWN"), paste0(labelB, " UP"),
                cols[["A_DOWN"]], cols[["B_UP"]], "Reciprocal: DOWN / UP"); popViewport(2)
  }
  pdf(paste0(path_no_ext, ".pdf"), width = 8, height = 8.8); render(); dev.off()
  png(paste0(path_no_ext, ".png"), width = 8, height = 8.8, units = "in", res = 300); render(); dev.off()
  svg(paste0(path_no_ext, ".svg"), width = 8, height = 8.8); render(); dev.off()
  invisible(paste0(path_no_ext, c(".pdf", ".png", ".svg")))
}

# Three-set panel drawn directly in grid, the 3-way counterpart of
# draw_two_set_panel(). Circle positions come from eulerr's fit (the
# caller fixes the seed, so the layout is reproducible); each of the
# seven regions is cut out exactly with polyclip and painted once,
# opaque, in eulerr's mixed color. Set names go in a one-row color key
# under the diagram. Each count is placed at its region's most interior
# point (farthest from any edge) if its text box fits there with a
# margin, otherwise above/below the diagram with a leader line and dot;
# callouts on the same side are spaced so they never collide. A region
# that exists in the drawing but holds 0 genes is labeled "0".
draw_three_set_panel <- function(counts, cols, alpha, title, key_labels = names(cols)) {
  sets <- names(cols)
  set.seed(1)
  fit <- euler(counts)
  E <- fit$ellipses
  th <- seq(0, 2 * pi, length.out = 721)
  poly <- lapply(sets, function(s) {
    e <- E[s, ]
    list(list(x = e$h + e$a * cos(th) * cos(e$phi) - e$b * sin(th) * sin(e$phi),
              y = e$k + e$a * cos(th) * sin(e$phi) + e$b * sin(th) * cos(e$phi)))
  })
  names(poly) <- sets
  eff <- function(col) { v <- alpha * col2rgb(col) / 255 + (1 - alpha); rgb(v[1], v[2], v[3]) }
  combos <- names(counts)
  region <- function(combo) {
    inc <- strsplit(combo, "&", fixed = TRUE)[[1]]; exc <- setdiff(sets, inc)
    P <- poly[[inc[1]]]
    for (s in inc[-1]) if (length(P)) P <- polyclip::polyclip(P, poly[[s]], "intersection")
    for (s in exc) if (length(P)) P <- polyclip::polyclip(P, poly[[s]], "minus")
    P
  }
  regions <- lapply(combos, region); names(regions) <- combos
  inside <- function(P, x, y) {   # even-odd over the region's contours
    k <- integer(length(x))
    for (cc in P) k <- k + (polyclip::pointinpolygon(list(x = x, y = y), cc) != 0)
    k %% 2 == 1
  }

  allx <- unlist(lapply(poly, function(p) p[[1]]$x)); ally <- unlist(lapply(poly, function(p) p[[1]]$y))
  xr <- range(allx); yr <- range(ally); H <- diff(yr)
  xr <- xr + c(-0.04, 0.04) * diff(xr)
  yr <- yr + c(-0.22, 0.22) * H                 # room above/below for callouts

  pushViewport(viewport(layout = grid.layout(3, 1, heights = unit(c(0.14, 0.76, 0.10), "npc"))))
  pushViewport(viewport(layout.pos.row = 1)); grid.text(title, gp = gpar(fontsize = 12)); popViewport()
  pushViewport(viewport(layout.pos.row = 2))
  pushViewport(viewport(layout = grid.layout(1, 1, widths = unit(diff(xr), "null"),
                                             heights = unit(diff(yr), "null"), respect = TRUE)))
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1, xscale = xr, yscale = yr, clip = "off"))

  for (combo in combos) {
    P <- regions[[combo]]; if (!length(P)) next
    inc <- strsplit(combo, "&", fixed = TRUE)[[1]]
    fill <- eff(if (length(inc) == 1) cols[[inc]] else eulerr:::mix_colors(unname(cols[inc])))
    grid.path(unit(unlist(lapply(P, `[[`, "x")), "native"), unit(unlist(lapply(P, `[[`, "y")), "native"),
              id = rep(seq_along(P), vapply(P, function(cc) length(cc$x), 1L)), rule = "evenodd",
              gp = gpar(fill = fill, col = NA))
  }
  for (s in sets) grid.polygon(unit(poly[[s]][[1]]$x, "native"), unit(poly[[s]][[1]]$y, "native"),
                               gp = gpar(fill = NA, col = "black"))

  qgp <- gpar(fontsize = 11)
  margin <- convertWidth(unit(0.06, "inches"), "native", valueOnly = TRUE)
  log_file <- getOption("overlap.placement_log")
  log_place <- function(reg, n, mode, x, y, tx = NA, ty = NA) {
    if (is.null(log_file)) return(invisible())
    a <- deviceLoc(unit(x, "native"), unit(y, "native"), valueOnly = TRUE)
    t <- if (is.na(tx)) list(x = NA, y = NA) else deviceLoc(unit(tx, "native"), unit(ty, "native"), valueOnly = TRUE)
    cat(paste(gsub("\n", " ", title), reg, n, mode, a$x, a$y, t$x, t$y, sep = "\t"), "\n", file = log_file, append = TRUE, sep = "")
  }
  callouts <- list()
  for (combo in combos) {
    P <- regions[[combo]]; n <- counts[[combo]]
    if (!length(P)) {
      if (n > 0) stop("Region ", combo, " has ", n, " genes but no area in the fitted diagram")
      next
    }
    # Most interior point: grid search, maximizing distance to the region's edges.
    px <- unlist(lapply(P, `[[`, "x")); py <- unlist(lapply(P, `[[`, "y"))
    g <- expand.grid(x = seq(min(px), max(px), length.out = 90), y = seq(min(py), max(py), length.out = 90))
    g <- g[inside(P, g$x, g$y), , drop = FALSE]
    if (!nrow(g)) g <- data.frame(x = mean(px), y = mean(py))
    segs <- do.call(rbind, lapply(P, function(cc) {
      m <- length(cc$x); data.frame(x1 = cc$x, y1 = cc$y, x2 = cc$x[c(2:m, 1)], y2 = cc$y[c(2:m, 1)])
    }))
    dmin <- vapply(seq_len(nrow(g)), function(i) {
      dx <- segs$x2 - segs$x1; dy <- segs$y2 - segs$y1; L <- pmax(dx^2 + dy^2, 1e-12)
      t <- pmin(1, pmax(0, ((g$x[i] - segs$x1) * dx + (g$y[i] - segs$y1) * dy) / L))
      min(sqrt((g$x[i] - segs$x1 - t * dx)^2 + (g$y[i] - segs$y1 - t * dy)^2))
    }, 1)
    ax <- g$x[which.max(dmin)]; ay <- g$y[which.max(dmin)]
    lab <- as.character(n)
    w <- convertWidth(unit(nchar(lab) * 0.556 * qgp$fontsize, "points"), "native", valueOnly = TRUE)
    h <- convertHeight(unit(qgp$fontsize, "points"), "native", valueOnly = TRUE)
    bx <- c(seq(-1, 1, length.out = 7), rep(1, 5), seq(1, -1, length.out = 7), rep(-1, 5)) * (w / 2 + margin)
    by <- c(rep(1, 7), seq(1, -1, length.out = 5), rep(-1, 7), seq(-1, 1, length.out = 5)) * (h / 2 + margin)
    if (all(inside(P, ax + bx, ay + by))) {
      grid.text(lab, unit(ax, "native"), unit(ay, "native"), gp = qgp)
      log_place(combo, n, "inside", ax, ay)
    } else {
      callouts[[length(callouts) + 1]] <- list(lab = lab, combo = combo, x = ax, y = ay, w = w, h = h)
    }
  }
  # Callouts: regions in the upper half go above the diagram, lower half
  # below; on each side labels are ordered by x and pushed apart so they
  # never overlap, then kept within the panel.
  ymid <- mean(range(ally))
  for (side in c("top", "bottom")) {
    cs <- Filter(function(co) (co$y >= ymid) == (side == "top"), callouts)
    if (!length(cs)) next
    cs <- cs[order(vapply(cs, `[[`, 1, "x"))]
    gap <- max(vapply(cs, `[[`, 1, "w")) * 1.8
    tx <- vapply(cs, `[[`, 1, "x")
    for (i in seq_along(tx)[-1]) tx[i] <- max(tx[i], tx[i - 1] + gap)
    over <- tx[length(tx)] - (xr[2] - gap / 2); if (over > 0) tx <- tx - over
    tx <- pmax(tx, xr[1] + gap / 2)
    for (i in seq_along(tx)[-1]) tx[i] <- max(tx[i], tx[i - 1] + gap)
    ty <- if (side == "top") max(ally) + 0.12 * H else min(ally) - 0.12 * H
    for (i in seq_along(cs)) {
      co <- cs[[i]]
      ly <- if (side == "top") ty - co$h * 0.7 else ty + co$h * 0.7
      grid.segments(unit(tx[i], "native"), unit(ly, "native"), unit(co$x, "native"), unit(co$y, "native"),
                    gp = gpar(col = "black", lwd = 0.7))
      grid.points(unit(co$x, "native"), unit(co$y, "native"), pch = 16, size = unit(0.025, "inches"))
      grid.text(co$lab, unit(tx[i], "native"), unit(ty, "native"), gp = qgp)
      log_place(co$combo, co$lab, "callout", co$x, co$y, tx[i], ty)
    }
  }
  popViewport(3)

  # Key: one row, swatch + set name per set, centered.
  pushViewport(viewport(layout.pos.row = 3))
  key_gp <- gpar(fontsize = 10, fontface = "bold")
  sw <- 0.14; gap_in <- 0.07; sep <- 0.35
  tw <- vapply(key_labels, function(l) convertWidth(grobWidth(textGrob(l, gp = key_gp)), "inches", valueOnly = TRUE), 1)
  total <- sum(sw + gap_in + tw) + sep * (length(sets) - 1)
  x <- convertWidth(unit(0.5, "npc"), "inches", valueOnly = TRUE) - total / 2
  for (i in seq_along(sets)) {
    grid.rect(unit(x, "inches"), unit(0.5, "npc"), unit(sw, "inches"), unit(sw, "inches"),
              just = c("left", "centre"), gp = gpar(fill = eff(cols[[i]]), col = "black", lwd = 0.6))
    grid.text(key_labels[i], unit(x + sw + gap_in, "inches"), unit(0.5, "npc"), just = c("left", "centre"), gp = key_gp)
    x <- x + sw + gap_in + tw[i] + sep
  }
  popViewport(2)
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
