#!/usr/bin/env python3
"""04  WT vs M15 (snoGrumpy positions 12-20) comparison at gene and
target-site level, expression-pattern summaries and exploratory tests.

Inputs (all read-only):
  ../input/M15_vs_OE_sig_genes.XLSX                       320 candidate genes
  outputs/tables/hits_{WT,M15}_window12_20.tsv             from scripts 01-02
  outputs/tables/gene_models_scanned.tsv                   from script 01
  02_differential_expression/BSF/M15 vs OE/...csv          padj etc. for OE vs M15
  ../../M15_vs_OE_sig_genes_all_comparisions.xlsx          WT-comparison context
  02_differential_expression/BSF/{OE vs WT,M15 vs WT}, PCF/M15 vs WT CSVs
                                                           (to verify the context)
Outputs: outputs/tables/*.tsv
"""
import sys
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

base = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
tab = base / "outputs" / "tables"
analysis_root = Path(__file__).resolve().parents[2]   # 07_antisense_target_analysis
thesis = Path(__file__).resolve().parents[3]
de_dir = thesis / "02_differential_expression"
rng_seed = 20261026
n_perm = 100000

# ------------------------------------------------------------------ inputs
cand = pd.read_excel(analysis_root / "input" / "M15_vs_OE_sig_genes.XLSX")
assert len(cand) == 320 and cand["gene"].is_unique
hits = {s: pd.read_csv(tab / f"hits_{s}_window12_20.tsv", sep="\t") for s in ("WT", "M15")}
models = pd.read_csv(tab / "gene_models_scanned.tsv", sep="\t")

de = pd.read_csv(de_dir / "BSF" / "M15 vs OE" / "OE_mut15_vs_OE_results-with-normalized.csv")
de = de[["gene", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj"]]
checks = []


def add(name, expected, observed, ok=None):
    if ok is None:
        ok = expected == observed
    checks.append({"check": name, "expected": expected, "observed": observed,
                   "result": "PASS" if ok else "FAIL"})


g = cand.merge(de, on="gene", how="left", validate="1:1")
add("All 320 candidates found in the M15-vs-OE DESeq2 table", 320, int(g["padj"].notna().sum()))
add("Input log2FC identical to DESeq2 log2FoldChange (|diff|<1e-9)", 320,
    int(np.isclose(g["OEvsM15_log2FoldChange"], g["log2FoldChange"], atol=1e-9).sum()))
add("Input direction matches sign of log2(M15/OE) (DOWN<0, UP>0)", 320,
    int((((g["OEvsM15"] == "DOWN") & (g["log2FoldChange"] < 0)) |
         ((g["OEvsM15"] == "UP") & (g["log2FoldChange"] > 0))).sum()))
add("All candidates padj <= 0.05", 320, int((g["padj"] <= 0.05).sum()))
add("All candidates |FC| >= 1.5", 320, int((g["OEvsM15_FC"].abs() >= 1.5 - 1e-9).sum()))
g = g.drop(columns=["log2FoldChange"]).rename(columns={
    "OEvsM15": "OEvsM15_direction", "baseMean": "OEvsM15_baseMean",
    "lfcSE": "OEvsM15_lfcSE", "pvalue": "OEvsM15_pvalue", "padj": "OEvsM15_padj"})

# ------------------------------------------------------------- site table
key = ["gene", "Chr", "Strand", "HIT_genomic_coordinate_start", "HIT_genomic_coordinate_end"]
site_cols = key + ["HIT_gene_coordinate_start", "HIT_gene_coordinate_end", "Gene_subseq",
                   "Region_type", "n_UTR_features_overlapped", "UTR_types_overlapped"]
w = hits["WT"][site_cols + ["Antisense_RNA_5to3", "deltaG", "deltaG_original_CRLF"]].rename(
    columns={"Antisense_RNA_5to3": "WT_antisense_RNA_5to3", "deltaG": "WT_deltaG",
             "deltaG_original_CRLF": "WT_deltaG_original_CRLF"})
m = hits["M15"][key + ["Antisense_RNA_5to3", "deltaG"]].rename(
    columns={"Antisense_RNA_5to3": "M15_antisense_RNA_5to3", "deltaG": "M15_deltaG"})
for s, d in (("WT", w), ("M15", m)):
    add(f"{s}: no duplicated site keys", 0, int(d.duplicated(key).sum()))
sites = w.merge(m, on=key, how="outer", indicator=True)
# fill site descriptors for M15-only sites from the M15 hit table
m_full = hits["M15"].set_index(key)[site_cols[len(key):]]
idx = sites["_merge"] == "right_only"
for c in site_cols[len(key):]:
    sites.loc[idx, c] = m_full.loc[pd.MultiIndex.from_frame(sites.loc[idx, key]), c].values
sites["Site_status"] = sites["_merge"].map({
    "both": "Retained (same coordinates, WT and M15)",
    "left_only": "WT site lost in M15", "right_only": "Gained in M15"})
sites = sites.drop(columns="_merge")

# partial coordinate overlap between a WT site and an M15 site of the same gene/strand
def overlap_partners(row, other):
    o = other[(other["gene"] == row["gene"]) & (other["Strand"] == row["Strand"]) &
              (other["HIT_genomic_coordinate_start"] <= row["HIT_genomic_coordinate_end"]) &
              (other["HIT_genomic_coordinate_end"] >= row["HIT_genomic_coordinate_start"]) &
              ~((other["HIT_genomic_coordinate_start"] == row["HIT_genomic_coordinate_start"]) &
                (other["HIT_genomic_coordinate_end"] == row["HIT_genomic_coordinate_end"]))]
    return ";".join(f"{a}-{b}" for a, b in zip(o["HIT_genomic_coordinate_start"],
                                               o["HIT_genomic_coordinate_end"]))


sites["Overlapping_site_of_other_sequence_genomic"] = [
    overlap_partners(r, hits["M15"] if r["Site_status"] == "WT site lost in M15" else hits["WT"])
    if r["Site_status"] != "Retained (same coordinates, WT and M15)" else ""
    for _, r in sites.iterrows()]

# nearest site of the other sequence in the same gene (gene-relative nt, start-to-start)
def nearest(row):
    other = hits["M15"] if row["Site_status"] == "WT site lost in M15" else hits["WT"]
    o = other[other["gene"] == row["gene"]]
    if o.empty:
        return np.nan
    dd = (o["HIT_gene_coordinate_start"] - row["HIT_gene_coordinate_start"]).abs()
    return int(dd.min())


sites["Distance_to_nearest_other_sequence_site_nt"] = [
    nearest(r) if r["Site_status"] != "Retained (same coordinates, WT and M15)" else 0
    for _, r in sites.iterrows()]
sites = sites.merge(g[["gene", "Annotation", "OEvsM15_direction", "OEvsM15_log2FoldChange",
                       "OEvsM15_padj"]], on="gene", how="left")
order = ["gene", "Annotation", "OEvsM15_direction", "OEvsM15_log2FoldChange", "OEvsM15_padj",
         "Site_status", "Chr", "Strand", "HIT_gene_coordinate_start", "HIT_gene_coordinate_end",
         "HIT_genomic_coordinate_start", "HIT_genomic_coordinate_end", "Gene_subseq",
         "Region_type", "n_UTR_features_overlapped", "UTR_types_overlapped",
         "WT_antisense_RNA_5to3", "WT_deltaG", "WT_deltaG_original_CRLF",
         "M15_antisense_RNA_5to3", "M15_deltaG",
         "Overlapping_site_of_other_sequence_genomic", "Distance_to_nearest_other_sequence_site_nt"]
sites = sites[order].sort_values(["gene", "HIT_gene_coordinate_start"]).reset_index(drop=True)
for c in ["HIT_gene_coordinate_start", "HIT_gene_coordinate_end", "HIT_genomic_coordinate_start",
          "HIT_genomic_coordinate_end", "n_UTR_features_overlapped"]:
    sites[c] = sites[c].astype(int)
add("Site table rows = WT sites + M15 sites - retained", len(w) + len(m) - int(
    (sites["Site_status"].str.startswith("Retained")).sum()), len(sites))

# --------------------------------------------------------- gene-level table
def per_gene(h, s):
    grp = h.groupby("gene")
    out = pd.DataFrame({
        f"{s}_matches": grp.size(),
        f"{s}_matches_dG_neg": grp["deltaG"].apply(lambda x: int((x < 0).sum())),
        f"{s}_CDS": grp["Region_type"].apply(lambda x: int((x == "CDS").sum())),
        f"{s}_5UTR": grp["Region_type"].apply(lambda x: int((x == "5UTR").sum())),
        f"{s}_3UTR": grp["Region_type"].apply(lambda x: int((x == "3UTR").sum())),
        f"{s}_dG_min": grp["deltaG"].min(),
        f"{s}_dG_median": grp["deltaG"].median(),
        f"{s}_dG_mean": grp["deltaG"].mean().round(3),
    })
    if s == "WT":
        out["WT_matches_dG_neg_original_CRLF"] = grp["deltaG_original_CRLF"].apply(
            lambda x: int((x < 0).sum()))
    return out


gl = g.merge(models[["gene", "Chr", "Strand", "Scanned_length_nt"]], on="gene", how="left")
for s in ("WT", "M15"):
    gl = gl.merge(per_gene(hits[s], s), left_on="gene", right_index=True, how="left")
count_cols = [c for c in gl.columns if c.endswith(("_matches", "_dG_neg", "_CDS", "_5UTR", "_3UTR",
                                                   "_original_CRLF"))]
gl[count_cols] = gl[count_cols].fillna(0).astype(int)
gl["Match_difference_M15_minus_WT"] = gl["M15_matches"] - gl["WT_matches"]
gl["dG_neg_difference_M15_minus_WT"] = gl["M15_matches_dG_neg"] - gl["WT_matches_dG_neg"]
gl["UTR3_difference_M15_minus_WT"] = gl["M15_3UTR"] - gl["WT_3UTR"]
st = sites.groupby(["gene", "Site_status"]).size().unstack(fill_value=0)
for c, lab in (("Retained (same coordinates, WT and M15)", "Sites_retained_same_coordinates"),
               ("WT site lost in M15", "Sites_WT_lost_in_M15"), ("Gained in M15", "Sites_gained_in_M15")):
    gl[lab] = gl["gene"].map(st[c] if c in st else pd.Series(dtype=int)).fillna(0).astype(int)
gl["WT_lost_sites_with_overlapping_M15_site"] = gl["gene"].map(
    sites[(sites["Site_status"] == "WT site lost in M15") &
          (sites["Overlapping_site_of_other_sequence_genomic"] != "")].groupby("gene").size()
).fillna(0).astype(int)


def category(r):
    if r["WT_matches"] > 0 and r["M15_matches"] > 0:
        return "Both"
    if r["WT_matches"] > 0:
        return "WT only"
    if r["M15_matches"] > 0:
        return "M15 only"
    return "Neither"


gl["Match_category"] = gl.apply(category, axis=1)
gl["Both_count_pattern"] = np.where(
    gl["Match_category"] != "Both", "",
    np.where(gl["Match_difference_M15_minus_WT"] > 0, "M15 > WT",
             np.where(gl["Match_difference_M15_minus_WT"] < 0, "M15 < WT", "M15 = WT")))
gl["Both_site_identity"] = np.where(
    gl["Match_category"] != "Both", "",
    np.where(gl["Sites_retained_same_coordinates"] == 0, "No shared coordinates (all sites differ)",
             np.where((gl["Sites_WT_lost_in_M15"] == 0) & (gl["Sites_gained_in_M15"] == 0),
                      "Identical site set", "Partly shared")))
gl["WT_match_density_per_kb"] = (gl["WT_matches"] / gl["Scanned_length_nt"] * 1000).round(4)
gl["M15_match_density_per_kb"] = (gl["M15_matches"] / gl["Scanned_length_nt"] * 1000).round(4)
gl["Density_difference_M15_minus_WT_per_kb"] = (gl["M15_match_density_per_kb"] -
                                               gl["WT_match_density_per_kb"]).round(4)
add("Gene-level table rows", 320, len(gl))
add("Sum WT_matches = WT hits", len(hits["WT"]), int(gl["WT_matches"].sum()))
add("Sum M15_matches = M15 hits", len(hits["M15"]), int(gl["M15_matches"].sum()))
add("CDS+5UTR+3UTR = matches (WT, every gene)", 320,
    int((gl["WT_CDS"] + gl["WT_5UTR"] + gl["WT_3UTR"] == gl["WT_matches"]).sum()))
add("CDS+5UTR+3UTR = matches (M15, every gene)", 320,
    int((gl["M15_CDS"] + gl["M15_5UTR"] + gl["M15_3UTR"] == gl["M15_matches"]).sum()))
add("lost+retained = WT matches, gained+retained = M15 matches (every gene)", 320, int(
    ((gl["Sites_WT_lost_in_M15"] + gl["Sites_retained_same_coordinates"] == gl["WT_matches"]) &
     (gl["Sites_gained_in_M15"] + gl["Sites_retained_same_coordinates"] == gl["M15_matches"])).sum()))

# ------------------------------------------------ WT-comparison context
ctx = pd.read_excel(thesis / "06_antisense_target_analysis" / "M15_vs_OE_sig_genes_all_comparisions.xlsx")
ctx = ctx.rename(columns={
    "OEvsWT_BS": "BSF_OE_vs_WT_class", "OEvsWT_BS_FC": "BSF_OE_vs_WT_FC",
    "OEvsWT_BS_log2FoldChange": "BSF_OE_vs_WT_log2FC_OE_over_WT", "OEvsWT_BS_padj": "BSF_OE_vs_WT_padj",
    "WTvsM15_BS": "BSF_M15_vs_WT_class", "WTvsM15_BS_FC": "BSF_M15_vs_WT_FC",
    "WTvsM15_BS_log2FoldChange": "BSF_M15_vs_WT_log2FC_M15_over_WT", "WTvsM15_BS_padj": "BSF_M15_vs_WT_padj",
    "WTvsM15_PC": "PCF_M15_vs_WT_class", "WTvsM15_PC_FC": "PCF_M15_vs_WT_FC",
    "WTvsM15_PC_log2FoldChange": "PCF_M15_vs_WT_log2FC_M15_over_WT", "WTvsM15_PC_padj": "PCF_M15_vs_WT_padj"})
add("Context workbook genes = the 320 candidates", True, set(ctx["gene"]) == set(cand["gene"]))
for lab, f, col in (
        ("BSF OE vs WT", de_dir / "BSF" / "OE vs WT" / "BSF_WIS_Feb26_OE_vs_WT_Deseq2_results.csv",
         "BSF_OE_vs_WT_log2FC_OE_over_WT"),
        ("BSF M15 vs WT", de_dir / "BSF" / "M15 vs WT" / "BSF_WIS_Feb26_OEmut15_vs_WT_Deseq2_results.csv",
         "BSF_M15_vs_WT_log2FC_M15_over_WT"),
        ("PCF M15 vs WT", de_dir / "PCF" / "M15 vs WT" / "PCF_WIS_OEmut15_vs_WT_Deseq2_results.csv",
         "PCF_M15_vs_WT_log2FC_M15_over_WT")):
    ref = pd.read_csv(f)[["gene", "log2FoldChange", "padj"]]
    x = ctx[["gene", col, col.split("_log2FC")[0] + "_padj"]].merge(ref, on="gene", how="left")
    ok_lfc = np.isclose(x[col], x["log2FoldChange"], atol=1e-9) | (x[col].isna() & x["log2FoldChange"].isna())
    add(f"Context {lab}: log2FC equals DESeq2 CSV (orientation as labelled here)", 320, int(ok_lfc.sum()))
ctx_cols = [c for c in ctx.columns if c.startswith(("BSF_", "PCF_"))]
gl = gl.merge(ctx[["gene"] + ctx_cols], on="gene", how="left")
class_def = []
for p in ("BSF_OE_vs_WT", "BSF_M15_vs_WT", "PCF_M15_vs_WT"):
    for cl, d in gl.groupby(p + "_class", dropna=False):
        class_def.append({"comparison": p, "class": cl, "n_genes": len(d),
                          "padj_min": d[p + "_padj"].min(), "padj_max": d[p + "_padj"].max(),
                          "abs_FC_min": d[p + "_FC"].abs().min(), "abs_FC_max": d[p + "_FC"].abs().max()})
class_def = pd.DataFrame(class_def)

# --------------------------------------------------------- column order
gene_cols = ["gene", "Annotation", "OEvsM15_direction", "OEvsM15_log2FoldChange", "OEvsM15_FC",
             "OEvsM15_baseMean", "OEvsM15_lfcSE", "OEvsM15_pvalue", "OEvsM15_padj",
             "Chr", "Strand", "Scanned_length_nt", "Annotated_3UTR_length_nt", "Match_category",
             "WT_matches", "M15_matches", "Match_difference_M15_minus_WT",
             "WT_matches_dG_neg", "M15_matches_dG_neg", "dG_neg_difference_M15_minus_WT",
             "WT_matches_dG_neg_original_CRLF",
             "WT_CDS", "WT_5UTR", "WT_3UTR", "M15_CDS", "M15_5UTR", "M15_3UTR",
             "UTR3_difference_M15_minus_WT",
             "WT_dG_min", "WT_dG_median", "WT_dG_mean", "M15_dG_min", "M15_dG_median", "M15_dG_mean",
             "Sites_retained_same_coordinates", "Sites_WT_lost_in_M15", "Sites_gained_in_M15",
             "WT_lost_sites_with_overlapping_M15_site", "Both_count_pattern", "Both_site_identity",
             "WT_match_density_per_kb", "M15_match_density_per_kb",
             "Density_difference_M15_minus_WT_per_kb"] + ctx_cols
gl = gl[[c for c in gene_cols if c in gl.columns]]

# ------------------------------------------------------------ summaries
cats = ["WT only", "M15 only", "Both", "Neither"]
cat_rows = []
for c in cats + ["All 320"]:
    d = gl if c == "All 320" else gl[gl["Match_category"] == c]
    cat_rows.append({
        "Match_category": c, "n_genes": len(d),
        "n_UP_in_M15_vs_OE": int((d["OEvsM15_direction"] == "UP").sum()),
        "n_DOWN_in_M15_vs_OE": int((d["OEvsM15_direction"] == "DOWN").sum()),
        "pct_UP": round(100 * (d["OEvsM15_direction"] == "UP").mean(), 1) if len(d) else np.nan,
        "median_log2FC_M15_over_OE": d["OEvsM15_log2FoldChange"].median(),
        "median_abs_log2FC": d["OEvsM15_log2FoldChange"].abs().median(),
        "WT_matches_total": int(d["WT_matches"].sum()), "M15_matches_total": int(d["M15_matches"].sum()),
        "WT_dG_neg_total": int(d["WT_matches_dG_neg"].sum()),
        "M15_dG_neg_total": int(d["M15_matches_dG_neg"].sum()),
        "median_scanned_length_nt": d["Scanned_length_nt"].median()})
cat_tab = pd.DataFrame(cat_rows)

both = gl[gl["Match_category"] == "Both"]
both_tab = both.groupby("Both_count_pattern").agg(
    n_genes=("gene", "size"),
    n_UP=("OEvsM15_direction", lambda x: int((x == "UP").sum())),
    n_DOWN=("OEvsM15_direction", lambda x: int((x == "DOWN").sum())),
    median_log2FC_M15_over_OE=("OEvsM15_log2FoldChange", "median"),
    median_difference_M15_minus_WT=("Match_difference_M15_minus_WT", "median"),
    genes_with_any_shared_coordinate=("Sites_retained_same_coordinates", lambda x: int((x > 0).sum())),
    genes_with_WT_lost_site_overlapping_M15_site=("WT_lost_sites_with_overlapping_M15_site",
                                                   lambda x: int((x > 0).sum()))).reset_index()

region_rows = []
for status in ["WT site lost in M15", "Gained in M15", "Retained (same coordinates, WT and M15)"]:
    d = sites[sites["Site_status"] == status]
    dg = d["WT_deltaG"] if status.startswith("WT") else d["M15_deltaG"]
    region_rows.append({"Site_status": status, "n_sites": len(d), "n_genes": d["gene"].nunique(),
                        "CDS": int((d["Region_type"] == "CDS").sum()),
                        "5UTR": int((d["Region_type"] == "5UTR").sum()),
                        "3UTR": int((d["Region_type"] == "3UTR").sum()),
                        "dG_lt_0": int((dg < 0).sum()) if len(d) else 0,
                        "dG_ge_0": int((dg >= 0).sum()) if len(d) else 0,
                        "dG_median": dg.median() if len(d) else np.nan,
                        "dG_min": dg.min() if len(d) else np.nan,
                        "dG_max": dg.max() if len(d) else np.nan,
                        "n_with_partially_overlapping_site_of_other_sequence":
                            int((d["Overlapping_site_of_other_sequence_genomic"] != "").sum())})
site_summary = pd.DataFrame(region_rows)

# context cross-tabs
ctx_tabs = []
for p in ("BSF_OE_vs_WT_class", "BSF_M15_vs_WT_class", "PCF_M15_vs_WT_class"):
    ct = pd.crosstab([gl["OEvsM15_direction"], gl[p].fillna("NA")], gl["Match_category"]).reindex(
        columns=cats, fill_value=0).reset_index().rename(columns={p: "class"})
    ct.insert(0, "context_comparison", p.replace("_class", ""))
    ctx_tabs.append(ct)
ctx_tab = pd.concat(ctx_tabs, ignore_index=True)

# --------------------------------------------------------- statistics
rng = np.random.default_rng(rng_seed)
tests = []


def perm_chi2(cat, grp):
    obs_tab = pd.crosstab(cat, grp)
    stat = stats.chi2_contingency(obs_tab, correction=False)[0]
    ci = pd.factorize(cat)[0]
    gi = pd.factorize(grp)[0]
    nc, ng = ci.max() + 1, gi.max() + 1
    rows = np.bincount(ci, minlength=nc)
    cols = np.bincount(gi, minlength=ng)
    expct = np.outer(rows, cols) / len(ci)
    perms = np.array([rng.permutation(gi) for _ in range(n_perm)])          # n_perm x N
    codes = ci[None, :] * ng + perms
    counts = np.stack([np.bincount(r, minlength=nc * ng) for r in codes]).reshape(n_perm, nc, ng)
    perm_stats = ((counts - expct) ** 2 / expct).sum(axis=(1, 2))
    cnt = int((perm_stats >= stat - 1e-9).sum())
    return stat, (cnt + 1) / (n_perm + 1)


def bh(pv):
    pv = np.asarray(pv, float)
    n = len(pv)
    o = np.argsort(pv)
    adj = np.minimum.accumulate((pv[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(adj, 1)
    return out


up = gl["OEvsM15_direction"] == "UP"
lfc = gl["OEvsM15_log2FoldChange"]

stat, p = perm_chi2(gl["Match_category"], gl["OEvsM15_direction"])
tests.append({"id": "T1", "question": "Is the WT/M15 match category (WT only, M15 only, Both, Neither) "
              "associated with direction in M15 vs OE (UP/DOWN)?",
              "method": f"Chi-square statistic, permutation p ({n_perm:,} label permutations, seed {rng_seed})",
              "n": 320, "statistic": round(stat, 3), "effect": "see Category_expression", "p": p})

for tid, col, lab in (("T2", "WT_matches", "WT"), ("T3", "M15_matches", "M15")):
    tb = pd.crosstab(gl[col] > 0, up).reindex(index=[True, False], columns=[True, False])
    orr, p = stats.fisher_exact(tb.to_numpy())
    tests.append({"id": tid, "question": f"Is having >=1 {lab} match associated with being UP (vs DOWN) in M15 vs OE?",
                  "method": "Fisher's exact test (two-sided), 2x2", "n": 320, "statistic": np.nan,
                  "effect": f"odds ratio {orr:.2f}; UP among genes with {lab} matches "
                            f"{tb.loc[True, True]}/{tb.loc[True].sum()}, without {tb.loc[False, True]}/{tb.loc[False].sum()}",
                  "p": p})

d_up, d_dn = gl.loc[up, "Match_difference_M15_minus_WT"], gl.loc[~up, "Match_difference_M15_minus_WT"]
u, p = stats.mannwhitneyu(d_up, d_dn, alternative="two-sided")
tests.append({"id": "T4", "question": "Does the match-count difference (M15 - WT) differ between UP and DOWN genes?",
              "method": "Mann-Whitney U (two-sided)", "n": 320, "statistic": u,
              "effect": f"median UP {d_up.median():g} (mean {d_up.mean():.2f}, n={len(d_up)}); "
                        f"median DOWN {d_dn.median():g} (mean {d_dn.mean():.2f}, n={len(d_dn)}); "
                        f"rank-biserial r={1 - 2 * u / (len(d_up) * len(d_dn)):.3f}",
              "p": p})

for tid, col, lab in (
        ("T5", "Match_difference_M15_minus_WT", "match-count difference (M15 - WT)"),
        ("T6", "Density_difference_M15_minus_WT_per_kb", "length-normalised match density difference (M15 - WT, per kb)"),
        ("T7", "dG_neg_difference_M15_minus_WT", "difference in dG<0 matches (M15 - WT)"),
        ("T8", "UTR3_difference_M15_minus_WT", "difference in 3'UTR matches (M15 - WT)")):
    rho, p = stats.spearmanr(gl[col], lfc)
    tests.append({"id": tid, "question": f"Is the {lab} correlated with log2(M15/OE)?",
                  "method": "Spearman rank correlation", "n": 320, "statistic": round(rho, 4),
                  "effect": f"rho = {rho:.3f}", "p": p})

for tid, col, lab in (("T9", "WT_matches", "WT"), ("T10", "M15_matches", "M15")):
    rho, p = stats.spearmanr(gl[col], lfc.abs())
    tests.append({"id": tid, "question": f"Is the number of {lab} matches correlated with the magnitude |log2(M15/OE)|?",
                  "method": "Spearman rank correlation", "n": 320, "statistic": round(rho, 4),
                  "effect": f"rho = {rho:.3f}", "p": p})

groups = [gl.loc[gl["Match_category"] == c, "OEvsM15_log2FoldChange"].abs() for c in cats]
h, p = stats.kruskal(*groups)
tests.append({"id": "T11", "question": "Does the magnitude |log2(M15/OE)| differ among the four match categories?",
              "method": "Kruskal-Wallis", "n": 320, "statistic": round(h, 3),
              "effect": "; ".join(f"{c}: median {x.median():.3f} (n={len(x)})" for c, x in zip(cats, groups)),
              "p": p})

# ---- sensitivity analyses for gene length (match counts scale with length,
#      and UP and DOWN genes differ in length; see length_confounder_check.tsv)
def logit_ll(X, y):
    beta = np.zeros(X.shape[1])
    for _ in range(100):
        mu = 1 / (1 + np.exp(-X @ beta))
        W = mu * (1 - mu)
        step = np.linalg.solve(X.T @ (X * W[:, None]), X.T @ (y - mu))
        beta += step
        if np.abs(step).max() < 1e-10:
            break
    mu = 1 / (1 + np.exp(-X @ beta))
    return float(np.sum(y * np.log(mu) + (1 - y) * np.log(1 - mu))), beta


def partial_spearman(x, y, z):
    rx, ry, rz = (stats.rankdata(v) for v in (x, y, z))
    Z = np.column_stack([np.ones(len(rz)), rz])
    ex = rx - Z @ np.linalg.lstsq(Z, rx, rcond=None)[0]
    ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    r = np.corrcoef(ex, ey)[0, 1]
    df = len(x) - 3
    t = r * np.sqrt(df / (1 - r ** 2))
    return r, 2 * stats.t.sf(abs(t), df)


yv = up.to_numpy().astype(float)
loglen = np.log10(gl["Scanned_length_nt"].to_numpy())
X0 = np.column_stack([np.ones(320), loglen])
X1 = np.column_stack([X0, (gl["M15_matches"] > 0).to_numpy().astype(float)])
ll0, _ = logit_ll(X0, yv)
ll1, b1 = logit_ll(X1, yv)
lr = 2 * (ll1 - ll0)
tests.append({"id": "T12", "question": "Sensitivity for T3: is having >=1 M15 match associated with UP after adjusting for scanned gene length?",
              "method": "Logistic regression UP ~ log10(scanned length) + any M15 match; likelihood-ratio test (1 df)",
              "n": 320, "statistic": round(lr, 3),
              "effect": f"adjusted odds ratio {np.exp(b1[2]):.2f}; log10-length coefficient {b1[1]:.2f}",
              "p": stats.chi2.sf(lr, 1)})

# annotated 3'UTR length per gene (longest summed 3'UTR among the gene's mRNAs; 0 if none)
gff_path = os.environ.get("TBRUCEI_GFF")
if not gff_path or not Path(gff_path).is_file():
    raise RuntimeError("Set TBRUCEI_GFF to the TriTrypDB mRNA-only GFF3 file.")
gff = pd.read_csv(gff_path, sep="\t", comment="#",
                  header=None, usecols=[2, 3, 4, 8], names=["type", "start", "end", "attr"])
u3 = gff[gff["type"] == "three_prime_UTR"].copy()
u3["mRNA"] = u3["attr"].str.extract(r"Parent=([^;]+)")[0]
u3["gene"] = u3["mRNA"].str.replace(r":mRNA.*$", "", regex=True)
u3["len"] = u3["end"] - u3["start"] + 1
utr3_len = u3.groupby(["gene", "mRNA"])["len"].sum().groupby("gene").max()
gl.insert(gl.columns.get_loc("Scanned_length_nt") + 1, "Annotated_3UTR_length_nt",
          gl["gene"].map(utr3_len).fillna(0).astype(int))
add("Genes with an annotated 3'UTR (of 320)", "documented", int((gl["Annotated_3UTR_length_nt"] > 0).sum()), ok=True)

for tid, z, lab in (("T13", "Scanned_length_nt", "scanned gene length"),
                    ("T14", "Annotated_3UTR_length_nt", "annotated 3'UTR length")):
    r, p = partial_spearman(gl["UTR3_difference_M15_minus_WT"], lfc, gl[z])
    tests.append({"id": tid, "question": f"Sensitivity for T8: 3'UTR match difference (M15 - WT) vs log2(M15/OE), controlling for {lab}",
                  "method": "Partial Spearman correlation (ranks, linear adjustment for ranked covariate; t-test, n-3 df)",
                  "n": 320, "statistic": round(r, 4), "effect": f"partial rho = {r:.3f}", "p": p})

bsub = gl[gl["Match_category"] == "Both"]
stat, p = perm_chi2(bsub["Both_count_pattern"], bsub["OEvsM15_direction"])
tests.append({"id": "T15", "question": "Among genes matching both sequences, is the count pattern (M15>WT, =, <) associated with direction?",
              "method": f"Chi-square statistic, permutation p ({n_perm:,} permutations)", "n": len(bsub),
              "statistic": round(stat, 3), "effect": "see Both_count_patterns", "p": p})

yb = (bsub["OEvsM15_direction"] == "UP").to_numpy().astype(float)
Xb0 = np.column_stack([np.ones(len(bsub)), np.log10(bsub["Scanned_length_nt"].to_numpy())])
Xb1 = np.column_stack([Xb0, (bsub["Both_count_pattern"] == "M15 > WT").to_numpy().astype(float),
                       (bsub["Both_count_pattern"] == "M15 < WT").to_numpy().astype(float)])
llb0, _ = logit_ll(Xb0, yb)
llb1, bb = logit_ll(Xb1, yb)
lrb = 2 * (llb1 - llb0)
tests.append({"id": "T16", "question": "Sensitivity for T15: is the count pattern associated with UP after adjusting for scanned gene length?",
              "method": "Logistic regression UP ~ log10(scanned length) + pattern (reference M15 = WT); likelihood-ratio test (2 df)",
              "n": len(bsub), "statistic": round(lrb, 3),
              "effect": f"adjusted OR vs M15=WT: M15>WT {np.exp(bb[2]):.2f}, M15<WT {np.exp(bb[3]):.2f}; "
                        f"median length M15=WT {bsub.loc[bsub['Both_count_pattern'] == 'M15 = WT', 'Scanned_length_nt'].median():.0f} nt, "
                        f"M15>WT {bsub.loc[bsub['Both_count_pattern'] == 'M15 > WT', 'Scanned_length_nt'].median():.0f} nt, "
                        f"M15<WT {bsub.loc[bsub['Both_count_pattern'] == 'M15 < WT', 'Scanned_length_nt'].median():.0f} nt",
              "p": stats.chi2.sf(lrb, 2)})

tests = pd.DataFrame(tests)
primary = tests["id"].isin([f"T{i}" for i in range(1, 12)])
tests.insert(0, "family", np.where(primary, "Primary (T1-T11)", "Length sensitivity / Both-subset (T12-T16)"))
tests["p_BH_within_primary_T1_T11"] = np.nan
tests.loc[primary, "p_BH_within_primary_T1_T11"] = bh(tests.loc[primary, "p"])
tests["p_BH_all_T1_T16"] = bh(tests["p"])
tests["significant_BH_0.05_all"] = tests["p_BH_all_T1_T16"] < 0.05

# confounder: scanned length
rho_len_wt = stats.spearmanr(gl["Scanned_length_nt"], gl["WT_matches"])
rho_len_m15 = stats.spearmanr(gl["Scanned_length_nt"], gl["M15_matches"])
u_len, p_len = stats.mannwhitneyu(gl.loc[up, "Scanned_length_nt"], gl.loc[~up, "Scanned_length_nt"])
confound = pd.DataFrame([
    {"quantity": "Spearman rho, scanned length vs WT matches", "value": round(rho_len_wt[0], 3), "p": rho_len_wt[1]},
    {"quantity": "Spearman rho, scanned length vs M15 matches", "value": round(rho_len_m15[0], 3), "p": rho_len_m15[1]},
    {"quantity": "Median scanned length, UP genes (nt)", "value": gl.loc[up, "Scanned_length_nt"].median(), "p": np.nan},
    {"quantity": "Median scanned length, DOWN genes (nt)", "value": gl.loc[~up, "Scanned_length_nt"].median(), "p": np.nan},
    {"quantity": "Mann-Whitney p, scanned length UP vs DOWN", "value": np.nan, "p": p_len}])

# ------------------------------------------------------------- write
gl = gl[gene_cols]
gl.to_csv(tab / "gene_level_WT_vs_M15_window12_20.tsv", sep="\t", index=False)
sites.to_csv(tab / "site_level_WT_vs_M15_window12_20.tsv", sep="\t", index=False)
cat_tab.to_csv(tab / "summary_match_category_by_expression.tsv", sep="\t", index=False)
both_tab.to_csv(tab / "summary_both_category_count_patterns.tsv", sep="\t", index=False)
site_summary.to_csv(tab / "summary_site_status.tsv", sep="\t", index=False)
ctx_tab.to_csv(tab / "context_WT_comparisons_crosstab.tsv", sep="\t", index=False)
class_def.to_csv(tab / "context_WT_comparison_class_ranges.tsv", sep="\t", index=False)
tests.to_csv(tab / "statistical_tests.tsv", sep="\t", index=False)
confound.to_csv(tab / "length_confounder_check.tsv", sep="\t", index=False)
pd.DataFrame(checks).to_csv(tab / "comparison_integrity_checks.tsv", sep="\t", index=False)

pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 120)
print(pd.DataFrame(checks).to_string(index=False))
print("\n", cat_tab.to_string(index=False))
print("\n", both_tab.to_string(index=False))
print("\n", site_summary.to_string(index=False))
print("\n", tests[["id", "statistic", "effect", "p", "p_BH_within_primary_T1_T11", "p_BH_all_T1_T16"]].to_string(index=False))
print("\n", confound.to_string(index=False))
print("\n", ctx_tab.to_string(index=False))
print("\n", class_def.to_string(index=False))
n_fail = sum(c["result"] == "FAIL" for c in checks)
print(f"\n{len(checks) - n_fail}/{len(checks)} integrity checks PASS")
sys.exit(1 if n_fail else 0)
