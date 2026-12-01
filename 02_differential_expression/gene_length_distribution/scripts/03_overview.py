"""Step 3: cross-comparison overview.

Collects the Tests and Summary sheets of every comparison workbook (read-only)
into overview/All_comparisons_gene_length_overview.xlsx, adds a second BH
correction across ALL tests of all comparisons (p_adj_BH_global; the
per-comparison p_adj_BH is unchanged), and draws one heatmap of the
rank-biserial r of UP vs Non-DE and DOWN vs Non-DE for every metric
(red = DE group tends longer, blue = shorter; * BH<0.05 within comparison).
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
import numpy as np
import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

import config as C
import glib

C.OVERVIEW.mkdir(parents=True, exist_ok=True)
tests, summ = [], []
for cid, (stage, label, *_) in C.COMPARISONS_REGISTRY.items():
    wb = C.COMPDIR / cid / f"{cid}_gene_length_analysis.xlsx"
    for lst, sheet in ((tests, "Tests"), (summ, "Summary")):
        d = pd.read_excel(wb, sheet_name=sheet)
        d.insert(0, "comparison_id", cid); d.insert(1, "life_stage", stage); d.insert(2, "DESeq2_comparison", label)
        lst.append(d)
tests = pd.concat(tests, ignore_index=True)
summ = pd.concat(summ, ignore_index=True)
t = tests.tested.astype(bool)
tests["p_adj_BH_global"] = np.nan
tests.loc[t, "p_adj_BH_global"] = glib.bh(tests.loc[t, "p_value"])
tests["significant_BH_global_0.05"] = tests.p_adj_BH_global < 0.05
tests["n_tests_global_BH_family"] = int(t.sum())

# group sizes (from Summary: total group size of the span metric)
gs = (summ[summ.metric == "transcript_span_nt"]
      .pivot_table(index=["comparison_id", "life_stage", "DESeq2_comparison"], columns="group",
                   values="total_group_size", sort=False).reset_index()[
      ["comparison_id", "life_stage", "DESeq2_comparison", "UP", "DOWN", "DE", "Non-DE"]])

# wide table: one row per comparison x metric
wide = []
for (cid, m), g in tests.groupby(["comparison_id", "metric"], sort=False):
    s = summ[(summ.comparison_id == cid) & (summ.metric == m)].set_index("group")
    r = dict(comparison_id=cid, life_stage=g.life_stage.iloc[0], DESeq2_comparison=g.DESeq2_comparison.iloc[0],
             metric=m, metric_label=g.metric_label.iloc[0])
    for grp in ["Non-DE", "UP", "DOWN", "DE"]:
        r[f"n_valid_{grp}"] = int(s.loc[grp, "n_valid"]); r[f"median_{grp}_nt"] = s.loc[grp, "median_nt"]
    for grp in ["UP", "DOWN", "DE"]:
        x = g[g.group_1 == grp].iloc[0]
        r[f"r_rb_{grp}_vs_NonDE"] = x.rank_biserial_r
        r[f"p_adj_BH_{grp}_vs_NonDE"] = x.p_adj_BH
        r[f"p_adj_BH_global_{grp}_vs_NonDE"] = x.p_adj_BH_global
    wide.append(r)
wide = pd.DataFrame(wide)

readme = pd.DataFrame([
    ("Purpose", "Overview of the gene-length analysis across all PCF and BSF DESeq2 comparisons (KO-WIS excluded by decision; KO = BIU dataset, as in thesis Table 6). Per-comparison detail: comparisons/<id>/<id>_gene_length_analysis.xlsx."),
    ("CONFIDENTIAL", "Unpublished data. Local use only."),
    ("Group_sizes", "UP / DOWN / DE / Non-DE gene counts per comparison (genes in the DE lists incl. any without annotation, e.g. snoGrumpy)."),
    ("Overview_wide", "One row per comparison x metric: n with a valid length and median (nt) per group; rank-biserial r (positive = DE group tends LONGER than Non-DE) and BH-adjusted p (within comparison and global)."),
    ("Tests_all", "All Mann-Whitney tests from the per-comparison workbooks, unchanged, plus p_adj_BH_global = Benjamini-Hochberg across all tests run in all comparisons. p_adj_BH (within comparison, 12 tests max) is the primary value used in the per-comparison figures."),
    ("Summary_all", "All Summary sheets stacked."),
    ("Figure", "overview/Fig_overview_rank_biserial_heatmap.png/.pdf: r for UP vs Non-DE and DOWN vs Non-DE. * = BH < 0.05 within comparison; ** = also BH < 0.05 globally; grey 'n<3' = not tested."),
    ("Caveat", "Associations only. Groups of < 10 genes (low_n_flag) have little power; the same TriTrypDB-68 UTR annotation is used for both life stages."),
], columns=["Item", "Description"])

path = C.OVERVIEW / "All_comparisons_gene_length_overview.xlsx"
with pd.ExcelWriter(path, engine="openpyxl") as xw:
    readme.to_excel(xw, sheet_name="README", index=False)
    gs.to_excel(xw, sheet_name="Group_sizes", index=False)
    wide.to_excel(xw, sheet_name="Overview_wide", index=False)
    tests.to_excel(xw, sheet_name="Tests_all", index=False)
    summ.to_excel(xw, sheet_name="Summary_all", index=False)
wb = load_workbook(path)
for ws in wb.worksheets:
    for c in ws[1]:
        c.font = Font(bold=True); c.fill = PatternFill("solid", fgColor="DDE3EA")
    ws.freeze_panes = "A2"
    for i, col in enumerate(ws.iter_cols(min_row=1, max_row=min(ws.max_row, 200)), 1):
        w = max(len(str(c.value)) if c.value is not None else 0 for c in col)
        ws.column_dimensions[get_column_letter(i)].width = min(max(10, w + 2), 40)
    head = [c.value for c in ws[1]]
    for j, h in enumerate(head, 1):
        if isinstance(h, str) and h.startswith(("p_value", "p_adj")):
            for (c,) in ws.iter_rows(min_row=2, min_col=j, max_col=j):
                c.number_format = "0.00E+00"
        elif isinstance(h, str) and h.startswith(("r_rb", "rank_biserial", "AUC")):
            for (c,) in ws.iter_rows(min_row=2, min_col=j, max_col=j):
                c.number_format = "0.000"
ws = wb["README"]; ws.column_dimensions["B"].width = 140
for row in ws.iter_rows(min_row=2):
    for c in row:
        c.alignment = Alignment(wrap_text=True, vertical="top")
wb.save(path)

# ---------------- heatmap ----------------
INK, INK2 = "#0b0b0b", "#52514e"
cmap = LinearSegmentedColormap.from_list("div", ["#2a78d6", "#f0efec", "#e34948"])
norm = TwoSlopeNorm(vmin=-0.6, vcenter=0, vmax=0.6)
metrics = list(C.METRICS)
cols = [(m, g) for m in metrics for g in ("UP", "DOWN")]
ids = list(C.COMPARISONS_REGISTRY)
fig, ax = plt.subplots(figsize=(10.2, 7.4))
for i, cid in enumerate(ids):
    for j, (m, g) in enumerate(cols):
        x = tests[(tests.comparison_id == cid) & (tests.metric == m) & (tests.group_1 == g)].iloc[0]
        if not x.tested:
            ax.add_patch(plt.Rectangle((j, i), 1, 1, facecolor="white", edgecolor="#c9c8c3", hatch="////", lw=0))
            ax.text(j + 0.5, i + 0.5, "n<3", ha="center", va="center", fontsize=7, color=INK2)
            continue
        r = x.rank_biserial_r
        ax.add_patch(plt.Rectangle((j, i), 1, 1, facecolor=cmap(norm(np.clip(r, -0.6, 0.6))), edgecolor="white", lw=2))
        star = "**" if x["significant_BH_global_0.05"] else "*" if x["significant_BH_0.05"] else ""
        lab = f"{r:+.2f}{star}"
        ax.text(j + 0.5, i + 0.5, lab, ha="center", va="center", fontsize=7.5,
                color="white" if abs(r) > 0.42 else INK, fontweight="bold" if star else "normal")
ax.set_xlim(0, len(cols)); ax.set_ylim(len(ids), 0)
ax.set_xticks(np.arange(len(cols)) + 0.5)
ax.set_xticklabels([g for _, g in cols], fontsize=8.5)
for k, m in enumerate(metrics):
    ax.text(2 * k + 1, -0.35, C.METRICS[m], ha="center", va="bottom", fontsize=9.5, fontweight="bold", color=INK)
    if k:
        ax.axvline(2 * k, color=INK2, lw=1.2)
ax.xaxis.tick_top(); ax.tick_params(axis="x", length=0, pad=1)
n = gs.set_index("comparison_id")
ax.set_yticks(np.arange(len(ids)) + 0.5)
ax.set_yticklabels([f"{C.COMPARISONS_REGISTRY[c][0]} {C.COMPARISONS_REGISTRY[c][1]}   (UP {int(n.loc[c, 'UP'])}, DOWN {int(n.loc[c, 'DOWN'])})"
                    for c in ids], fontsize=8.5)
ax.tick_params(axis="y", length=0)
ax.axhline(7, color=INK2, lw=1.2)
for s in ax.spines.values():
    s.set_visible(False)
sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
cb = fig.colorbar(sm, ax=ax, fraction=0.03, pad=0.02, ticks=[-0.6, -0.3, 0, 0.3, 0.6])
cb.set_label("rank-biserial r vs Non-DE\n(red: tends longer, blue: tends shorter)", fontsize=8.5)
cb.outline.set_visible(False)
fig.text(0.01, 0.015, "* BH < 0.05 within comparison;  ** also BH < 0.05 across all comparisons;  "
         "hatched: not tested (fewer than 3 genes with that length). Colour clipped at |r| = 0.6.",
         fontsize=7.5, color=INK2)
fig.suptitle("Gene-length shifts of DE genes vs Non-DE across DESeq2 comparisons", x=0.01, ha="left",
             fontsize=12, fontweight="bold")
fig.tight_layout(rect=(0, 0.03, 1, 0.95))
for ext in ("png", "pdf"):
    fig.savefig(C.OVERVIEW / f"Fig_overview_rank_biserial_heatmap.{ext}", dpi=300)
plt.close(fig)

pd.set_option("display.width", 250)
print(wide[["comparison_id", "metric", "n_valid_UP", "n_valid_DOWN", "median_Non-DE_nt", "median_UP_nt", "median_DOWN_nt",
            "r_rb_UP_vs_NonDE", "p_adj_BH_UP_vs_NonDE", "r_rb_DOWN_vs_NonDE", "p_adj_BH_DOWN_vs_NonDE"]].round(3).to_string())
