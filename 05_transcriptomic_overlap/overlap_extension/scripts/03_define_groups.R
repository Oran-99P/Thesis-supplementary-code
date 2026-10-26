# Purpose: Define the focused BSF overlap groups (agreed plan, 2026-10-26) with
#   identifiers, exact membership rules and backgrounds, before any test is run.
#   Membership uses the approved DE criteria; "only" requires the gene to be
#   tested and not DE (either direction) in the other comparison(s); genes not
#   tested in a defining comparison are kept apart, never treated as non-DE.
#   Section A: OE vs WT with each mutant vs WT. Section B: the three mutants vs
#   WT (incl. strict three-way regions). Section C: the three mutants vs OE.
# Inputs: intermediate/data.rds (script 01)
# Outputs: intermediate/groups.rds (group table, membership list, backgrounds);
#   intermediate/validation_03.rds
# Required packages: none beyond base R
# Usage: Rscript 03_define_groups.R (from scripts/)

if (!exists("REGISTRY")) source("00_config.R")
d <- readRDS(file.path(INTER_DIR, "data.rds")); sets <- d$sets; genes <- d$genes
ALL <- genes$GeneID
st <- function(comp, g = ALL) gene_status(sets, comp, g)
tested_in <- function(comps) Reduce(intersect, lapply(comps, function(c) sets[[c]]$tested))

checks <- list()
add_check <- function(check, detail, pass) {
  checks[[length(checks) + 1]] <<- data.frame(Script = "03", Check = check, Detail = detail,
                                              Result = ifelse(pass, "PASS", "FAIL"), stringsAsFactors = FALSE)
  if (!pass) warning("Validation FAILED: ", check, " | ", detail, call. = FALSE)
}

lbl <- function(comp) sub("_vs_", " vs ", comp)
MUT <- c("M15", "M16", "M17")

backgrounds <- list(); bg_def <- list()
add_bg <- function(id, comps) {
  backgrounds[[id]] <<- tested_in(comps)
  bg_def[[id]] <<- data.frame(Background_ID = id, Defining_comparisons = paste(lbl(comps), collapse = "; "),
                              Definition = paste0("Genes present (tested) in the full DESeq2 table of every listed comparison; snoGrumpy excluded"),
                              Size = length(backgrounds[[id]]), stringsAsFactors = FALSE)
}

groups <- list(); members <- list()
add_group <- function(id, section, label, definition, comps, bg_id, tested, genes_in, note = "") {
  groups[[id]] <<- data.frame(Group_ID = id, Section = section, Label = label, Definition = definition,
                              Defining_comparisons = paste(lbl(comps), collapse = "; "), Background_ID = bg_id,
                              Enrichment_tested = tested, Note = note, stringsAsFactors = FALSE)
  members[[id]] <<- sort(genes_in)
}

# ---- Section A ----
for (m in MUT) {
  mc <- paste0(m, "_vs_WT"); bg <- paste0("BG_A_", m)
  add_bg(bg, c(mc, "OE_vs_WT"))
  g <- backgrounds[[bg]]; a <- st(mc, g); o <- st("OE_vs_WT", g)
  pre <- paste0("A.", m, ".")
  add_group(paste0(pre, "1"), "A", paste0("UP in both ", m, " vs WT and OE vs WT"),
            paste0("UP in ", m, " vs WT and UP in OE vs WT"), c(mc, "OE_vs_WT"), bg, TRUE, g[a == "UP" & o == "UP"])
  add_group(paste0(pre, "2"), "A", paste0("DOWN in both ", m, " vs WT and OE vs WT"),
            paste0("DOWN in ", m, " vs WT and DOWN in OE vs WT"), c(mc, "OE_vs_WT"), bg, TRUE, g[a == "DOWN" & o == "DOWN"])
  add_group(paste0(pre, "3"), "A", paste0("OE-only UP (vs ", m, ")"),
            paste0("UP in OE vs WT; tested and not DE in ", m, " vs WT"), c(mc, "OE_vs_WT"), bg, TRUE, g[o == "UP" & a == "ns"])
  add_group(paste0(pre, "4"), "A", paste0("OE-only DOWN (vs ", m, ")"),
            paste0("DOWN in OE vs WT; tested and not DE in ", m, " vs WT"), c(mc, "OE_vs_WT"), bg, TRUE, g[o == "DOWN" & a == "ns"])
  add_group(paste0(pre, "5"), "A", paste0(m, "-only UP (vs OE)"),
            paste0("UP in ", m, " vs WT; tested and not DE in OE vs WT"), c(mc, "OE_vs_WT"), bg, TRUE, g[a == "UP" & o == "ns"])
  add_group(paste0(pre, "6"), "A", paste0(m, "-only DOWN (vs OE)"),
            paste0("DOWN in ", m, " vs WT; tested and not DE in OE vs WT"), c(mc, "OE_vs_WT"), bg, TRUE, g[a == "DOWN" & o == "ns"])
  add_group(paste0(pre, "7"), "A", paste0("UP in ", m, " vs WT, DOWN in OE vs WT"),
            paste0("UP in ", m, " vs WT and DOWN in OE vs WT"), c(mc, "OE_vs_WT"), bg, FALSE, g[a == "UP" & o == "DOWN"],
            "Opposite direction; descriptive only")
  add_group(paste0(pre, "8"), "A", paste0("DOWN in ", m, " vs WT, UP in OE vs WT"),
            paste0("DOWN in ", m, " vs WT and UP in OE vs WT"), c(mc, "OE_vs_WT"), bg, FALSE, g[a == "DOWN" & o == "UP"],
            "Opposite direction; descriptive only")
  am <- st(mc); ao <- st("OE_vs_WT")
  add_group(paste0(pre, "9a"), "A", paste0("DE in ", m, " vs WT, not tested in OE vs WT"),
            paste0("UP or DOWN in ", m, " vs WT; absent from the OE vs WT table"), c(mc, "OE_vs_WT"),
            "outside joint background", FALSE, ALL[am %in% c("UP", "DOWN") & ao == "not_tested"],
            "Cannot be classified as shared or exclusive; descriptive only")
  add_group(paste0(pre, "9b"), "A", paste0("DE in OE vs WT, not tested in ", m, " vs WT"),
            paste0("UP or DOWN in OE vs WT; absent from the ", m, " vs WT table"), c(mc, "OE_vs_WT"),
            "outside joint background", FALSE, ALL[ao %in% c("UP", "DOWN") & am == "not_tested"],
            "Cannot be classified as shared or exclusive; descriptive only")
}

# ---- Section B: three mutants vs WT ----
bcomps <- paste0(MUT, "_vs_WT")
add_bg("BG_B", bcomps)
g <- backgrounds$BG_B; S <- sapply(bcomps, function(c) st(c, g)); o <- st("OE_vs_WT", g)
for (dir in c("UP", "DOWN")) {
  id <- if (dir == "UP") "B.1" else "B.2"
  all3 <- g[rowSums(S == dir) == 3]
  add_group(id, "B", paste0(dir, " in all three mutants vs WT"), paste0(dir, " in M15, M16 and M17 vs WT"),
            bcomps, "BG_B", TRUE, all3)
  # Strict three-way regions: every mutant is either 'dir' or tested-and-not-DE.
  clean <- rowSums(S == dir | S == "ns") == 3 & rowSums(S == dir) >= 1
  for (combo in list(c(1, 2), c(1, 3), c(2, 3), 1, 2, 3)) {
    inside <- MUT[combo]; outside <- setdiff(MUT, inside)
    sel <- clean & rowSums(S[, combo, drop = FALSE] == dir) == length(combo) & rowSums(S[, -combo, drop = FALSE] == "ns") == length(outside)
    add_group(paste0("B.", dir, ".", paste(inside, collapse = "_"), if (length(inside) == 1) "_only" else ""), "B",
              paste0(dir, " in ", paste(inside, collapse = " and "), " vs WT only"),
              paste0(dir, " in ", paste(inside, collapse = " and "), " vs WT; tested and not DE in ", paste(outside, collapse = " and "), " vs WT"),
              bcomps, "BG_B", FALSE, g[sel], "Strict three-way region; descriptive only")
  }
  other <- g[rowSums(S == dir) >= 1 & !clean]
  add_group(paste0("B.", dir, ".mixed"), "B", paste0(dir, " in at least one mutant vs WT with opposite DE in another"),
            paste0(dir, " in >= 1 mutant vs WT and DE in the opposite direction in another mutant vs WT"),
            bcomps, "BG_B", FALSE, other, "Outside the strict three-way regions; descriptive only")
  add_group(paste0(id, "a"), "B", paste0(dir, " in all three mutants and in OE vs WT"),
            paste0(dir, " in M15, M16, M17 and OE vs WT"), c(bcomps, "OE_vs_WT"), "BG_B", FALSE,
            intersect(all3, ALL[st("OE_vs_WT") == dir]), paste0("Subset of ", id, "; not tested separately (near-duplicate)"))
  add_group(paste0(id, "b"), "B", paste0(dir, " in all three mutants, not ", dir, " in OE vs WT"),
            paste0(dir, " in M15, M16, M17 vs WT; OE vs WT status other than ", dir, " (see Status_OE_vs_WT)"),
            c(bcomps, "OE_vs_WT"), "BG_B", FALSE, setdiff(all3, ALL[st("OE_vs_WT") == dir]), paste0("Subset of ", id, "; descriptive only"))
}
outside_B <- ALL[!ALL %in% g & apply(sapply(bcomps, function(c) st(c)), 1, function(r) any(r %in% c("UP", "DOWN")))]
add_group("B.not_in_background", "B", "DE in a mutant vs WT, not tested in another mutant vs WT",
          "UP or DOWN in >= 1 mutant vs WT; absent from >= 1 other mutant vs WT table", bcomps,
          "outside joint background", FALSE, outside_B, "Cannot be placed in a three-way region; descriptive only")

# ---- Section C: mutants vs OE ----
ccomps <- paste0(MUT, "_vs_OE")
add_bg("BG_C3", ccomps)
g <- backgrounds$BG_C3; S <- sapply(ccomps, function(c) st(c, g))
add_group("C.1", "C", "DOWN in all three mutants vs OE", "DOWN in M15, M16 and M17 vs OE", ccomps, "BG_C3", TRUE, g[rowSums(S == "DOWN") == 3])
add_group("C.1u", "C", "UP in all three mutants vs OE", "UP in M15, M16 and M17 vs OE", ccomps, "BG_C3", FALSE,
          g[rowSums(S == "UP") == 3], "Descriptive only")
for (pr in list(c(1, 2), c(1, 3), c(2, 3))) {
  pc <- ccomps[pr]; bg <- paste0("BG_C_", paste(MUT[pr], collapse = "_")); add_bg(bg, pc)
  gp <- backgrounds[[bg]]; x <- st(pc[1], gp); y <- st(pc[2], gp); tag <- paste(MUT[pr], collapse = "_")
  add_group(paste0("C.2.", tag), "C", paste0("DOWN in both ", MUT[pr[1]], " and ", MUT[pr[2]], " vs OE"),
            paste0("DOWN in ", MUT[pr[1]], " vs OE and DOWN in ", MUT[pr[2]], " vs OE (third mutant not considered)"),
            pc, bg, TRUE, gp[x == "DOWN" & y == "DOWN"],
            "Includes the genes of C.1 (DOWN in all three); pairwise C.2 groups overlap and are not independent findings")
  add_group(paste0("C.2u.", tag), "C", paste0("UP in both ", MUT[pr[1]], " and ", MUT[pr[2]], " vs OE"),
            paste0("UP in ", MUT[pr[1]], " vs OE and UP in ", MUT[pr[2]], " vs OE"), pc, bg, FALSE, gp[x == "UP" & y == "UP"], "Descriptive only")
  add_group(paste0("C.2o.", tag), "C", paste0("Opposite direction in ", MUT[pr[1]], " and ", MUT[pr[2]], " vs OE"),
            paste0("UP in one and DOWN in the other of ", MUT[pr[1]], " vs OE and ", MUT[pr[2]], " vs OE"), pc, bg, FALSE,
            gp[(x == "UP" & y == "DOWN") | (x == "DOWN" & y == "UP")], "Descriptive only")
}
for (j in 1:3) {
  others <- MUT[-j]
  add_group(paste0("C.3.", MUT[j]), "C", paste0(MUT[j], "-only DOWN vs OE"),
            paste0("DOWN in ", MUT[j], " vs OE; tested and not DE in ", paste(others, collapse = " and "), " vs OE"),
            ccomps, "BG_C3", TRUE, g[S[, j] == "DOWN" & rowSums(S[, -j] == "ns") == 2])
  add_group(paste0("C.3u.", MUT[j]), "C", paste0(MUT[j], "-only UP vs OE"),
            paste0("UP in ", MUT[j], " vs OE; tested and not DE in ", paste(others, collapse = " and "), " vs OE"),
            ccomps, "BG_C3", FALSE, g[S[, j] == "UP" & rowSums(S[, -j] == "ns") == 2], "Descriptive only")
}

group_df <- do.call(rbind, groups); rownames(group_df) <- NULL
bg_df <- do.call(rbind, bg_def); rownames(bg_df) <- NULL

# ---- Checks ----
add_check("Number of enrichment-tested groups", sprintf("%d groups x 2 marker sets = %d tests", sum(group_df$Enrichment_tested),
          2 * sum(group_df$Enrichment_tested)), sum(group_df$Enrichment_tested) == 27)
for (id in group_df$Group_ID[group_df$Background_ID %in% names(backgrounds)]) {
  if (!all(members[[id]] %in% backgrounds[[group_df$Background_ID[group_df$Group_ID == id]]]))
    add_check("Group within its background", id, FALSE)
}
add_check("Every in-background group lies within its background", "all groups", TRUE)
add_check("No snoGrumpy in any group or background", "",
          !any(tolower(c(unlist(members), unlist(backgrounds))) == tolower(SNOGRUMPY_ID)))
for (m in MUT) {
  ids <- paste0("A.", m, ".", 1:8)
  u <- unlist(members[ids]); bg <- backgrounds[[paste0("BG_A_", m)]]
  de_bg <- bg[st(paste0(m, "_vs_WT"), bg) %in% c("UP", "DOWN") | st("OE_vs_WT", bg) %in% c("UP", "DOWN")]
  add_check("Section A groups 1-8 are disjoint and cover every DE gene in the background", m,
            !any(duplicated(u)) && setequal(u, de_bg))
  # Link to the approved workbook: strict A.m.1-8 + 9a/9b reproduce the union of DE genes.
  all_de <- union(union(sets[[paste0(m, "_vs_WT")]]$UP, sets[[paste0(m, "_vs_WT")]]$DOWN), union(sets$OE_vs_WT$UP, sets$OE_vs_WT$DOWN))
  add_check("Section A groups 1-9 = all genes in the approved pairwise workbook", m,
            setequal(c(u, members[[paste0("A.", m, ".9a")]], members[[paste0("A.", m, ".9b")]]), all_de))
}
for (dir in c("UP", "DOWN")) {
  ids <- group_df$Group_ID[group_df$Section == "B" & (grepl(paste0("^B\\.", dir, "\\."), group_df$Group_ID) |
                                                      group_df$Group_ID == ifelse(dir == "UP", "B.1", "B.2"))]
  u <- unlist(members[ids]); gB <- backgrounds$BG_B
  any_dir <- gB[apply(sapply(bcomps, function(c) st(c, gB)), 1, function(r) any(r == dir))]
  add_check("Strict three-way regions + mixed are disjoint and cover every gene DE in that direction", dir,
            !any(duplicated(u)) && setequal(u, any_dir))
}
add_check("B.1 / B.2 equal approved three-way 'Shared_all_three' (226 / 14)",
          sprintf("%d / %d", length(members$B.1), length(members$B.2)), length(members$B.1) == 226 && length(members$B.2) == 14)
add_check("C.1 is contained in every pairwise C.2 group", "",
          all(vapply(grep("^C\\.2\\.", names(members), value = TRUE), function(k) all(members$C.1 %in% members[[k]]), logical(1))))

saveRDS(list(group_df = group_df, members = members, backgrounds = backgrounds, bg_df = bg_df), file.path(INTER_DIR, "groups.rds"))
saveRDS(do.call(rbind, checks), file.path(INTER_DIR, "validation_03.rds"))
v <- do.call(rbind, checks)
cat("03:", nrow(group_df), "groups (", sum(group_df$Enrichment_tested), "tested ) | checks:",
    sum(v$Result == "PASS"), "PASS,", sum(v$Result == "FAIL"), "FAIL\n")
print(data.frame(Group = group_df$Group_ID, n = vapply(members, length, 1L), tested = group_df$Enrichment_tested), row.names = FALSE)
