"""Boxplots and ECDFs for one comparison (ported from 07_KO_transplicing/
gene_length_distribution/scripts/07_plots_v2_boxplot_ecdf.py).

Reads the Gene_lengths, Tests and Summary sheets of the comparison's workbook
(read-only). Box statistics on raw nt (linear-interpolation quartiles,
1.5*IQR whiskers, faint outliers), drawn on a log axis; brackets show the
existing BH-adjusted p from Tests. ECDFs are exact step functions.
Changes for small groups: a group with no valid length is shown with n = 0
and no box/curve; groups with < 10 genes also show every gene as a
point; an untested comparison is labelled "not tested (n < 3)".
n and medians are checked against Summary/Tests; any mismatch stops the run.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, NullFormatter
import numpy as np
import pandas as pd

COL = {"Non-DE": "#8a8984", "UP": "#eb6834", "DOWN": "#6250d6", "DE": "#2a78d6"}
TITLES = {"transcript_span_nt": "Transcript span", "cds_length_nt": "CDS length",
          "utr5_length_nt": "5′UTR length", "utr3_length_nt": "3′UTR length"}
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 10,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": INK2,
    "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "figure.facecolor": "white", "axes.facecolor": "white",
    "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.facecolor": "white"})


def fmt_nt(x):
    return f"{x:,.1f}" if abs(x - round(x)) > 1e-9 else f"{x:,.0f}"


def fmt_p(p):
    if p >= 0.001:
        return f"{p:#.2g}"
    m, e = f"{p:.1e}".split("e")
    return f"{m}×10$^{{{int(e)}}}$"


def log_axis(axis):
    axis.set_major_locator(LogLocator(base=10))
    axis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10)))
    axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))
    axis.set_minor_formatter(NullFormatter())


def box_stats(v):
    q1, med, q3 = np.percentile(v, [25, 50, 75])
    iqr = q3 - q1
    lo_f, hi_f = q1 - 1.5 * iqr, q3 + 1.5 * iqr
    inside = v[(v >= lo_f) & (v <= hi_f)]
    return dict(med=med, q1=q1, q3=q3, whislo=inside.min(), whishi=inside.max(),
                fliers=v[(v < lo_f) | (v > hi_f)])


class ComparisonPlots:
    def __init__(self, workbook, outdir, title_prefix):
        self.out = outdir
        self.out.mkdir(parents=True, exist_ok=True)
        self.prefix = title_prefix
        gl = pd.read_excel(workbook, sheet_name="Gene_lengths")
        self.tests = pd.read_excel(workbook, sheet_name="Tests")
        self.summ = pd.read_excel(workbook, sheet_name="Summary")
        main = gl[gl.group != "No_valid_padj"]
        self.mem = {"Non-DE": main[main.group == "Non-DE"], "UP": main[main.group == "UP"],
                    "DOWN": main[main.group == "DOWN"], "DE": main[main.group.isin(["UP", "DOWN"])]}
        self.verify()

    def values(self, group, metric):
        v = self.mem[group][metric].dropna().astype(float).to_numpy()
        assert (v > 0).all()
        return v

    def adj_p(self, metric, g1):
        row = self.tests[(self.tests.metric == metric) & (self.tests.group_1 == g1) & (self.tests.group_2 == "Non-DE")]
        assert len(row) == 1
        return row.iloc[0]

    def verify(self):
        for m in TITLES:
            for g in ["Non-DE", "UP", "DOWN", "DE"]:
                v = self.values(g, m)
                s = self.summ[(self.summ.metric == m) & (self.summ.group == g)].iloc[0]
                assert len(v) == s.n_valid, (m, g)
                if len(v):
                    assert np.isclose(np.median(v), s.median_nt), (m, g)
            for g1 in ["UP", "DOWN", "DE"]:
                t = self.adj_p(m, g1)
                assert t.n_group_1 == len(self.values(g1, m)) and t.n_group_2 == len(self.values("Non-DE", m))

    def p_label(self, m, g1):
        t = self.adj_p(m, g1)
        if pd.isna(t.p_adj_BH):
            return f"{g1} vs Non-DE: not tested (n < 3)"
        return f"{g1} vs Non-DE: adj. p = {fmt_p(t.p_adj_BH)}"

    def boxplot(self, groups, comparisons, fname, title):
        fig, axes = plt.subplots(2, 2, figsize=(9.2, 8.2) if len(groups) == 3 else (7.6, 8.2))
        rng = np.random.default_rng(0)
        for k, (ax, (m, ttl)) in enumerate(zip(axes.flat, TITLES.items())):
            data = {g: self.values(g, m) for g in groups}
            allv = np.concatenate([v for v in data.values() if len(v)])
            lo, hi = np.log10(allv.min()), np.log10(allv.max())
            S = max(hi - lo, 0.5)
            width = 0.46
            for i, g in enumerate(groups, start=1):
                if not len(data[g]):
                    continue
                st = box_stats(data[g])
                c = COL[g]
                ax.add_patch(plt.Rectangle((i - width / 2, st["q1"]), width, st["q3"] - st["q1"],
                                           facecolor=c, alpha=0.22, edgecolor="none", zorder=2))
                ax.add_patch(plt.Rectangle((i - width / 2, st["q1"]), width, st["q3"] - st["q1"],
                                           facecolor="none", edgecolor=c, lw=1.4, zorder=3))
                ax.plot([i - width / 2, i + width / 2], [st["med"]] * 2, color=INK, lw=1.8, zorder=4,
                        solid_capstyle="butt")
                for a, b in [(st["whislo"], st["q1"]), (st["q3"], st["whishi"])]:
                    ax.plot([i, i], [a, b], color=c, lw=1.2, zorder=2)
                for y in (st["whislo"], st["whishi"]):
                    ax.plot([i - width / 4, i + width / 4], [y, y], color=c, lw=1.2, zorder=2)
                f = st["fliers"]
                ax.scatter(i + rng.uniform(-0.07, 0.07, len(f)), f, s=3, color=c, alpha=0.18,
                           linewidths=0, zorder=1, rasterized=len(f) > 400)
                # small groups: show every gene as a point on top of the box
                if len(data[g]) < 10:
                    ax.scatter(i + rng.uniform(-0.07, 0.07, len(data[g])), data[g], s=10, color=c,
                               alpha=0.8, linewidths=0, zorder=5)
                ax.annotate(fmt_nt(st["med"]), (i + width / 2 + 0.03, st["med"]), va="center", ha="left",
                            fontsize=7.5, color=INK, zorder=6,
                            bbox=dict(boxstyle="square,pad=0.12", fc="white", ec="none", alpha=0.85))
            for j, g1 in enumerate(comparisons):
                x2 = groups.index(g1) + 1
                y = 10 ** (hi + S * (0.09 + 0.15 * j))
                tick = 10 ** (hi + S * (0.09 + 0.15 * j - 0.025))
                ax.plot([1, 1, x2, x2], [tick, y, y, tick], color=INK2, lw=0.9)
                ax.text((1 + x2) / 2, y * 10 ** (S * 0.012), self.p_label(m, g1),
                        ha="center", va="bottom", fontsize=7.5, color=INK)
            ax.set_yscale("log")
            ybot = 10 ** (lo - S * 0.05)
            ax.set_ylim(ybot, 10 ** (hi + S * (0.09 + 0.15 * len(comparisons) + 0.02)))
            ax.yaxis.set_major_locator(FixedLocator(
                [10.0 ** e for e in range(int(np.ceil(np.log10(ybot))), int(np.floor(hi)) + 1)]))
            ax.yaxis.set_minor_locator(FixedLocator(
                [d * 10.0 ** e for e in range(int(np.floor(np.log10(ybot))), int(np.floor(hi)) + 1)
                 for d in range(2, 10) if ybot <= d * 10.0 ** e <= allv.max()]))
            ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))
            ax.yaxis.set_minor_formatter(NullFormatter())
            ax.spines["left"].set_bounds(ybot, allv.max())
            ax.set_xlim(0.45, len(groups) + 0.75)
            ax.set_xticks(range(1, len(groups) + 1))
            ax.set_xticklabels([f"{g}\nn = {len(data[g]):,}" for g in groups])
            ax.tick_params(axis="x", length=0)
            for tl in ax.get_xticklabels():
                tl.set_color(INK)
            ax.set_ylabel("Length (nt, log scale)")
            ax.grid(axis="y", which="major", color=GRID, lw=0.6)
            ax.set_axisbelow(True)
            ax.set_title(ttl, loc="left", fontweight="bold")
            ax.text(-0.17, 1.04, "ABCD"[k], transform=ax.transAxes, fontsize=13, fontweight="bold",
                    va="bottom", ha="left")
        fig.suptitle(f"{self.prefix}: {title}", x=0.02, ha="left", fontsize=12, fontweight="bold")
        fig.tight_layout(rect=(0, 0, 1, 0.97), h_pad=2.2, w_pad=2.5)
        for ext in ("png", "pdf"):
            fig.savefig(self.out / f"{fname}.{ext}", dpi=300)
        plt.close(fig)

    def ecdf(self, groups, fname, title):
        fig, axes = plt.subplots(2, 2, figsize=(9.2, 7.6))
        for k, (ax, (m, ttl)) in enumerate(zip(axes.flat, TITLES.items())):
            allv = []
            for g in groups:
                v = np.sort(self.values(g, m))
                if not len(v):
                    ax.plot([], [], color=COL[g], lw=1.8, label=f"{g} (n = 0)")
                    continue
                allv.append(v)
                y = 100 * np.arange(1, len(v) + 1) / len(v)
                ax.step(np.r_[v[0], v], np.r_[0, y], where="post", color=COL[g],
                        lw=1.5 if g == "Non-DE" else 1.8, label=f"{g} (n = {len(v):,})",
                        zorder=3 if g != "Non-DE" else 2)
            allv = np.concatenate(allv)
            ax.set_xscale("log")
            log_axis(ax.xaxis)
            ax.set_xlim(allv.min() / 1.15, allv.max() * 1.15)
            ax.set_ylim(0, 100)
            ax.set_yticks([0, 25, 50, 75, 100])
            ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.0f}%"))
            ax.grid(which="major", color=GRID, lw=0.6)
            ax.set_axisbelow(True)
            ax.set_xlabel("Length (nt, log scale)")
            ax.set_ylabel("Cumulative % of genes")
            ax.set_title(ttl, loc="left", fontweight="bold")
            ax.legend(loc="upper left", frameon=False, fontsize=7.8, handlelength=1.6,
                      borderaxespad=0.2, labelspacing=0.3)
            ax.text(-0.17, 1.04, "ABCD"[k], transform=ax.transAxes, fontsize=13, fontweight="bold",
                    va="bottom", ha="left")
        fig.suptitle(f"{self.prefix}: {title}", x=0.02, ha="left", fontsize=12, fontweight="bold")
        fig.tight_layout(rect=(0, 0, 1, 0.97), h_pad=2.2, w_pad=2.5)
        for ext in ("png", "pdf"):
            fig.savefig(self.out / f"{fname}.{ext}", dpi=300)
        plt.close(fig)

    def all(self):
        self.boxplot(["Non-DE", "UP", "DOWN"], ["UP", "DOWN"], "Fig_boxplot_UP_DOWN_vs_NonDE",
                     "UP and DOWN vs Non-DE")
        self.boxplot(["Non-DE", "DE"], ["DE"], "Fig_boxplot_DE_vs_NonDE", "DE vs Non-DE")
        self.ecdf(["Non-DE", "UP", "DOWN"], "Fig_ECDF_UP_DOWN_vs_NonDE", "cumulative, UP and DOWN vs Non-DE")
        self.ecdf(["Non-DE", "DE"], "Fig_ECDF_DE_vs_NonDE", "cumulative, DE vs Non-DE")
        rows = []
        for m in TITLES:
            for g in ["Non-DE", "UP", "DOWN", "DE"]:
                v = self.values(g, m)
                st = box_stats(v) if len(v) else dict(med=np.nan, q1=np.nan, q3=np.nan, whislo=np.nan, whishi=np.nan, fliers=[])
                rows.append(dict(metric=m, group=g, n_valid=len(v), median_nt=st["med"], Q1_nt=st["q1"],
                                 Q3_nt=st["q3"], whisker_low_nt=st["whislo"], whisker_high_nt=st["whishi"],
                                 n_outliers=len(st["fliers"]),
                                 adj_p_BH_workbook=(self.adj_p(m, g).p_adj_BH if g != "Non-DE" else np.nan)))
        pd.DataFrame(rows).to_csv(self.out / "plotted_values.tsv", sep="\t", index=False)
