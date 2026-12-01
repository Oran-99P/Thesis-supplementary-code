"""Per-comparison core: groups -> gene-length table -> statistics -> workbook.

Ported from 07_KO_transplicing/gene_length_distribution/scripts/01, 03 and 04
(KO vs 2913Cas9 only) and parameterised by comparison. Logic is unchanged
except where noted:
- full tables without an FC column (BSF M15 vs OE) get the signed FC computed
  from log2FoldChange (FC = 2^l if l >= 0, else -2^-l), used only for the
  threshold consistency check and for display;
- a test is run only if both groups have >= MIN_N_TEST valid lengths (the KO
  groups were always large); BH is applied across the tests actually run;
- README facts (multi-exon count, list-vs-rule discrepancies) are computed,
  not hard-coded.

Statistics (as in the KO analysis): quartiles by linear interpolation;
scipy.stats.mannwhitneyu(two-sided, asymptotic, continuity correction,
tie-corrected); rank-biserial r = 2*U_x/(n_x*n_y) - 1 with x = DE/UP/DOWN and
y = Non-DE (r > 0: first group tends LONGER); BH within each comparison.
"""
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from openpyxl import load_workbook
from openpyxl.chart import LineChart, Reference, Series
from openpyxl.styles import Font, Alignment, PatternFill
from openpyxl.utils import get_column_letter

import config as C


def md5(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


def signed_fc(l2fc):
    l2fc = np.asarray(l2fc, float)
    return np.where(l2fc >= 0, 2.0 ** l2fc, -(2.0 ** -l2fc))


# ======================= groups (KO script 01) =======================
def define_groups(full_path, up_path, down_path):
    full = pd.read_csv(full_path)
    up = pd.read_excel(up_path)
    down = pd.read_excel(down_path)

    qc = []
    def add(check, value, note=""):
        qc.append({"check": check, "value": value, "note": note})

    if "FC" not in full.columns:
        full["FC"] = signed_fc(full.log2FoldChange)
        add("full: FC column absent", "computed", "signed FC = 2^log2FC (>=0) or -2^-log2FC (<0)")
    else:
        d = np.nanmax(np.abs(full.FC - signed_fc(full.log2FoldChange)))
        add("full: max |FC - signed 2^log2FC|", float(d))
    if "lfcSE" not in full.columns:
        full["lfcSE"] = np.nan

    for name, df in [("full", full), ("UP", up), ("DOWN", down)]:
        add(f"{name}: rows", len(df))
        add(f"{name}: duplicated gene IDs", int(df["gene"].duplicated().sum()))
        add(f"{name}: missing gene IDs", int(df["gene"].isna().sum()))
        add(f"{name}: IDs with leading/trailing whitespace",
            int((df["gene"].astype(str) != df["gene"].astype(str).str.strip()).sum()))

    up_ids, down_ids, full_ids = set(up.gene), set(down.gene), set(full.gene)
    add("UP ∩ DOWN overlap", len(up_ids & down_ids), ";".join(sorted(up_ids & down_ids)))
    add("UP genes absent from full table", len(up_ids - full_ids), ";".join(sorted(up_ids - full_ids)))
    add("DOWN genes absent from full table", len(down_ids - full_ids), ";".join(sorted(down_ids - full_ids)))

    rule_up = set(full.gene[(full.padj <= C.PADJ_CUTOFF) & (full.FC >= C.FC_UP)])
    rule_down = set(full.gene[(full.padj <= C.PADJ_CUTOFF) & (full.FC <= C.FC_DOWN)])
    add("threshold rule UP count (padj<=0.05 & FC>=1.5)", len(rule_up))
    add("threshold rule DOWN count (padj<=0.05 & FC<=-1.5)", len(rule_down))
    add("UP list vs rule: symmetric difference", len(up_ids ^ rule_up), ";".join(sorted(up_ids ^ rule_up)))
    add("DOWN list vs rule: symmetric difference", len(down_ids ^ rule_down), ";".join(sorted(down_ids ^ rule_down)))

    for name, df in [("UP", up), ("DOWN", down)]:
        m = df[["gene", "log2FoldChange", "padj"]].merge(
            full[["gene", "log2FoldChange", "padj"]], on="gene", suffixes=("_list", "_full"))
        add(f"{name}: max |log2FC difference| list vs full", float(np.abs(m.log2FoldChange_list - m.log2FoldChange_full).max()))
        add(f"{name}: max |padj difference| list vs full", float(np.abs(m.padj_list - m.padj_full).max()))

    valid_padj = full.padj.notna() & np.isfinite(full.padj)
    add("full: genes with missing/invalid padj", int((~valid_padj).sum()),
        "excluded from the main comparison (group No_valid_padj)" if (~valid_padj).sum() else
        "none; the DESeq2 scripts pre-filter genes with total counts < 10, so those genes are absent from the table entirely")

    def group(g, ok):
        if g in up_ids: return "UP"
        if g in down_ids: return "DOWN"
        return "Non-DE" if ok else "No_valid_padj"

    out = full[["gene", "baseMean", "log2FoldChange", "FC", "lfcSE", "pvalue", "padj"]].copy()
    out["group"] = [group(g, ok) for g, ok in zip(out.gene, valid_padj)]
    out["is_DE"] = out.group.isin(["UP", "DOWN"])
    missing = sorted((up_ids | down_ids) - full_ids)
    if missing:
        extra = pd.DataFrame({"gene": missing, "group": ["UP" if g in up_ids else "DOWN" for g in missing]})
        extra["is_DE"] = True
        out = pd.concat([out, extra], ignore_index=True)

    for g in ["UP", "DOWN", "Non-DE", "No_valid_padj"]:
        add(f"group size: {g}", int((out.group == g).sum()))
    add("group size: DE (UP ∪ DOWN)", int(out.is_DE.sum()))
    return out, pd.DataFrame(qc, dtype=object)


# ======================= gene table (KO script 03) =======================
def build_gene_table(groups, ann):
    assert not ann.gene.duplicated().any(), "duplicate gene IDs in annotation table"
    gt = groups.merge(ann, on="gene", how="left", validate="one_to_one")

    def status(r):
        if pd.isna(r.gene_feature_type):
            return "unmatched: gene ID not found in TriTrypDB-68 GFF3"
        if r.gene_feature_type != "protein_coding_gene" or r.n_mRNA_annotated == 0:
            return f"no mRNA: annotated as {r.gene_feature_type}"
        return "matched: protein_coding_gene with mRNA"
    gt["annotation_status"] = gt.apply(status, axis=1)
    gt["multiple_mRNAs_flag"] = gt.n_mRNA_annotated > 1
    gt["utr5_annotated"] = gt.utr5_length_nt.notna()
    gt["utr3_annotated"] = gt.utr3_length_nt.notna()
    gt["structure_flags"] = gt.structure_flags.fillna("")

    assert len(gt) == len(groups) and not gt.gene.duplicated().any(), "not one row per gene"
    for m in C.METRICS:
        v = gt[m].dropna()
        assert (v > 0).all(), f"non-positive length in {m}"
        assert np.allclose(v, np.round(v)), f"non-integer length in {m}"
    matched = gt.annotation_status.str.startswith("matched")
    assert gt.loc[matched, "transcript_span_nt"].notna().all()
    assert gt.loc[matched, "cds_length_nt"].notna().all()
    assert gt.loc[~matched, list(C.METRICS)].isna().all().all(), "unmatched gene has a length"
    assert (gt.loc[matched, "transcript_span_nt"] ==
            gt.loc[matched, "tx_end"] - gt.loc[matched, "tx_start"] + 1).all()
    assert (gt.loc[matched, "cds_plus_utrs_nt"] <= gt.loc[matched, "exon_length_nt"]).all()
    assert (gt.loc[matched, "cds_length_nt"] <= gt.loc[matched, "transcript_span_nt"]).all()
    assert (gt.structure_flags == "").all(), "selected transcripts carry structure flags"
    assert gt.group.isin(["UP", "DOWN", "Non-DE", "No_valid_padj"]).all()

    qc = []
    for _, r in gt.iterrows():
        if not r.annotation_status.startswith("matched"):
            qc.append(dict(gene=r.gene, group=r.group, issue_type="unmatched",
                           detail=r.annotation_status,
                           metrics_affected="all four metrics set to missing"))
            continue
        if r.multiple_mRNAs_flag:
            qc.append(dict(gene=r.gene, group=r.group, issue_type="ambiguous: multiple mRNAs",
                           detail=f"{int(r.n_mRNA_annotated)} mRNAs; selected {r.transcript_id} ({r.transcript_selection})",
                           metrics_affected="all metrics taken from the selected mRNA"))
        if r.n_exon_segments > 1:
            qc.append(dict(gene=r.gene, group=r.group, issue_type="note: multi-exon mRNA",
                           detail=f"{int(r.n_exon_segments)} exon segments; span {int(r.transcript_span_nt)} nt vs summed exons {int(r.exon_length_nt)} nt",
                           metrics_affected="transcript_span_nt is genomic span incl. internal gaps"))
        for col, lab in [("utr5_length_nt", "5'UTR"), ("utr3_length_nt", "3'UTR")]:
            if pd.isna(r[col]):
                qc.append(dict(gene=r.gene, group=r.group, issue_type=f"missing: no {lab} feature",
                               detail=f"selected mRNA {r.transcript_id} has no {lab} feature in the GFF3",
                               metrics_affected=f"{col} left missing (not zero)"))
    qc = pd.DataFrame(qc, columns=["gene", "group", "issue_type", "detail", "metrics_affected"])

    cols = ["gene", "group", "is_DE", "description", "baseMean", "log2FoldChange", "FC",
            "lfcSE", "pvalue", "padj", "annotation_status", "gene_feature_type", "seqid",
            "strand", "gene_start", "gene_end", "gene_span_nt", "transcript_id",
            "n_mRNA_annotated", "multiple_mRNAs_flag", "transcript_selection", "tx_start",
            "tx_end", "transcript_span_nt", "exon_length_nt", "n_exon_segments",
            "cds_length_nt", "n_CDS_segments", "utr5_length_nt", "utr3_length_nt",
            "utr5_annotated", "utr3_annotated"]
    gt = gt[cols].sort_values(["group", "gene"]).reset_index(drop=True)
    int_cols = ["gene_start", "gene_end", "gene_span_nt", "n_mRNA_annotated", "tx_start", "tx_end",
                "transcript_span_nt", "exon_length_nt", "n_exon_segments", "cds_length_nt",
                "n_CDS_segments", "utr5_length_nt", "utr3_length_nt"]
    for c in int_cols:
        gt[c] = gt[c].astype("Int64")
    return gt, qc


# ======================= statistics (KO script 04) =======================
def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    adj = np.empty(n); prev = 1.0
    for rank, i in zip(range(n, 0, -1), o[::-1]):
        prev = min(prev, p[i] * n / rank); adj[i] = prev
    return adj


def group_members(gt):
    main = gt[gt.group != "No_valid_padj"]
    return main, {
        "DE": main[main.group.isin(["UP", "DOWN"])],
        "UP": main[main.group == "UP"],
        "DOWN": main[main.group == "DOWN"],
        "Non-DE": main[main.group == "Non-DE"],
    }


def statistics(gt):
    main, members = group_members(gt)
    summary = []
    for m, label in C.METRICS.items():
        for g in C.GROUPS:
            v = members[g][m].dropna().astype(float).to_numpy()
            n_tot = len(members[g])
            q1, med, q3 = (np.percentile(v, [25, 50, 75]) if len(v) else (np.nan,) * 3)
            summary.append(dict(
                metric=m, metric_label=label, group=g, total_group_size=n_tot,
                n_valid=len(v), n_missing=n_tot - len(v),
                availability_pct=100 * len(v) / n_tot if n_tot else np.nan,
                median_nt=med, Q1_nt=q1, Q3_nt=q3, IQR_nt=q3 - q1,
                mean_nt=v.mean() if len(v) else np.nan,
                sd_nt=v.std(ddof=1) if len(v) > 1 else np.nan,
                min_nt=v.min() if len(v) else np.nan, max_nt=v.max() if len(v) else np.nan))
    summary = pd.DataFrame(summary)

    tests = []
    for m, label in C.METRICS.items():
        for a, b, role in C.COMPARISONS:
            x = members[a][m].dropna().astype(float).to_numpy()
            y = members[b][m].dropna().astype(float).to_numpy()
            row = dict(metric=m, metric_label=label, comparison=f"{a} vs {b}", comparison_role=role,
                       group_1=a, group_2=b, n_group_1=len(x), n_group_2=len(y),
                       median_group_1_nt=np.median(x) if len(x) else np.nan,
                       median_group_2_nt=np.median(y) if len(y) else np.nan)
            row["median_difference_nt"] = row["median_group_1_nt"] - row["median_group_2_nt"]
            if min(len(x), len(y)) >= C.MIN_N_TEST:
                res = stats.mannwhitneyu(x, y, alternative="two-sided", method="asymptotic", use_continuity=True)
                U = float(res.statistic); auc = U / (len(x) * len(y))
                row.update(U_group_1=U, AUC_P_g1_gt_g2=auc, rank_biserial_r=2 * auc - 1,
                           direction=("group_1 tends longer" if auc > 0.5 else "group_1 tends shorter" if auc < 0.5 else "no shift"),
                           p_value=float(res.pvalue), tested=True)
            else:
                row.update(U_group_1=np.nan, AUC_P_g1_gt_g2=np.nan, rank_biserial_r=np.nan,
                           direction=f"not tested (n < {C.MIN_N_TEST})", p_value=np.nan, tested=False)
            row["low_n_flag"] = min(len(x), len(y)) < C.LOW_N_FLAG
            tests.append(row)
    tests = pd.DataFrame(tests)
    t = tests.tested
    tests["p_adj_BH"] = np.nan
    if t.any():
        tests.loc[t, "p_adj_BH"] = bh(tests.loc[t, "p_value"])
        assert np.allclose(tests.loc[t, "p_adj_BH"], stats.false_discovery_control(tests.loc[t, "p_value"], method="bh"))
    tests["significant_BH_0.05"] = tests.p_adj_BH < 0.05
    tests["n_tests_in_BH_family"] = int(t.sum())

    w = C.LOG10_BIN_WIDTH
    bins = []
    for m, label in C.METRICS.items():
        allv = main[m].dropna().astype(float).to_numpy()
        lo = np.floor(np.log10(allv.min()) / w + 1e-9) * w
        hi = np.floor(np.log10(allv.max()) / w + 1e-9) * w + w
        k = int(round((hi - lo) / w))
        edges = 10 ** (lo + w * np.arange(k + 1))
        assert edges[0] <= allv.min() and edges[-1] > allv.max()
        block = pd.DataFrame(dict(metric=m, metric_label=label, bin_index=np.arange(1, k + 1),
                                  bin_lower_nt=edges[:-1], bin_upper_nt=edges[1:]))
        block["bin_label_nt"] = [f"{l:,.0f}–{u:,.0f}" for l, u in zip(edges[:-1], edges[1:])]
        for g in C.GROUPS:
            v = members[g][m].dropna().astype(float).to_numpy()
            idx = np.searchsorted(edges, v, side="right") - 1
            assert ((idx >= 0) & (idx < k)).all()
            cnt = np.bincount(idx, minlength=k)
            block[f"{g}_count"] = cnt
            block[f"{g}_n_valid"] = len(v)
            block[f"{g}_pct"] = 100 * cnt / len(v) if len(v) else np.nan
        bins.append(block)
    bins = pd.concat(bins, ignore_index=True)
    return summary, tests, bins


# ======================= workbook (KO script 04) =======================
def write_workbook(path, cid, stage, label, inputs, gt, qc_ann, qc_grp, summary, tests, bins):
    _, members = group_members(gt)
    n = {g: len(members[g]) for g in C.GROUPS}
    qd = dict(zip(qc_grp.check, qc_grp.value))
    n_disc = int(qd["UP list vs rule: symmetric difference"]) + int(qd["DOWN list vs rule: symmetric difference"])
    n_multi = int(((gt.n_exon_segments > 1) & gt.annotation_status.str.startswith("matched")).sum())
    n_unmatched = int((~gt.annotation_status.str.startswith("matched")).sum())
    n_tested = int(tests.tested.sum())
    readme = [
        ("Purpose", f"Gene-length and UTR-length distributions of genes differentially expressed in {stage} {label} (DESeq2) compared with genes that did not meet the DE criteria. Descriptive/associational only. Same method as the KO-vs-2913Cas9 analysis in 07_KO_transplicing/gene_length_distribution/."),
        ("CONFIDENTIAL", "Unpublished data. Local use only; do not upload or share."),
        ("Comparison ID", cid),
        ("Input: full DESeq2 results", str(inputs["full"])),
        ("Input: UP list (authoritative)", str(inputs["up"])),
        ("Input: DOWN list (authoritative)", str(inputs["down"])),
        ("Input checksums (md5; sources not modified)", " | ".join(f"{md5(p)}  {Path(p).name}" for p in inputs.values())),
        ("Annotation source (all metrics)", f"{C.GFF} — TriTrypDB release 68, T. brucei TREU927 GFF3. Counts were generated against an mRNA-only subset of the same release ({C.COUNT_GTF}), so gene IDs and coordinates are compatible. The same annotation (and therefore the same UTR lengths) is used for BSF and PCF; TriTrypDB UTRs are not life-stage specific."),
        ("Group: UP", f"Genes in the UP workbook (n = {n['UP']})."),
        ("Group: DOWN", f"Genes in the DOWN workbook (n = {n['DOWN']})."),
        ("Group: DE", f"Union of UP and DOWN (n = {n['DE']}); primary comparison group."),
        ("Group: Non-DE", f"Genes with a valid adjusted p-value in the full table that are in neither list (n = {n['Non-DE']}). Not shown to be unchanged — they did not meet the DE criteria, which also depends on detection power."),
        ("Genes without valid padj", f"{int((gt.group == 'No_valid_padj').sum())} in the full table (excluded from all groups). Genes removed by the DESeq2 pre-filter (total counts < 10) are not in the table at all and therefore not part of this universe."),
        ("DE thresholds (consistency check only)", f"Documented rule: padj <= 0.05 and FC >= 1.5 (UP) / FC <= -1.5 (DOWN), signed fold change (02_differential_expression/scripts/README.md). Supplied lists vs rule: {n_disc} discrepancies (see Annotation_QC, section B)."),
        ("Metric: transcript_span_nt", f"Genomic span of the selected mRNA feature: end - start + 1 (GFF 1-based, closed). Includes annotated 5'UTR + CDS + 3'UTR; for the {n_multi} multi-exon mRNAs in this table it also includes internal gaps (summed exon length in exon_length_nt). gene_span_nt is for reference only and not tested."),
        ("Metric: cds_length_nt", "Sum of the merged (non-overlapping) CDS segments of the selected mRNA, including the stop codon as annotated."),
        ("Metric: utr5_length_nt / utr3_length_nt", "Sum of merged five_prime_UTR / three_prime_UTR segments of the selected mRNA. Missing (blank) when the GFF3 has no such feature — never 0, never inferred. Each UTR is analysed using only genes annotated for that UTR."),
        ("Transcript selection", "One mRNA: used directly. >1 mRNA: longest merged CDS, then longest summed exon length, then smallest transcript ID. All four metrics of a gene come from the same selected mRNA."),
        ("Exclusions", f"{n_unmatched} genes have no protein-coding mRNA in the GFF3 (e.g. snoGrumpy, a custom feature of the counting GTF; ncRNA/pseudogene features) — all lengths missing; listed in Annotation_QC."),
        ("Tests", f"Two-sided Mann-Whitney U (scipy.stats.mannwhitneyu, asymptotic, continuity correction, tie-corrected). DE vs Non-DE (primary); UP vs Non-DE and DOWN vs Non-DE (secondary). Run only when both groups have >= {C.MIN_N_TEST} valid lengths; low_n_flag marks tests where the smaller group has < {C.LOW_N_FLAG}. Benjamini-Hochberg across the {n_tested} tests run in this comparison (the overview workbook also gives BH across all comparisons)."),
        ("Effect size and sign", "rank_biserial_r = 2*U_group1/(n1*n2) - 1 = P(X>Y) - P(X<Y), X = first-named group, Y = Non-DE. Positive: first group tends longer; negative: shorter."),
        ("Distribution bins", f"Equal-width bins on log10(length), width {C.LOG10_BIN_WIDTH}, identical boundaries for all groups within a metric; [lower, upper) in nt; percent of genes with a valid measurement in that group."),
        ("Charts", "Editable Excel line charts on the 'Charts' sheet reference Distribution_bins. Boxplots/ECDFs in plots/ are drawn from the Gene_lengths and Tests sheets of this workbook."),
        ("Caveat", "Associations only; no causal claim. Detection power depends on expression and transcript length, and UTR annotation availability can differ between groups."),
    ]
    readme = pd.DataFrame(readme, columns=["Item", "Description"])

    qc_counts = (qc_ann.groupby(["issue_type", "group"]).size().unstack(fill_value=0)
                 .reindex(columns=["UP", "DOWN", "Non-DE"], fill_value=0))
    qc_counts["DE (UP+DOWN)"] = qc_counts.UP + qc_counts.DOWN
    qc_counts["Total"] = qc_counts[["UP", "DOWN", "Non-DE"]].sum(axis=1)
    qc_counts = qc_counts.reset_index()

    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        readme.to_excel(xw, sheet_name="README", index=False)
        gt.to_excel(xw, sheet_name="Gene_lengths", index=False)
        summary.to_excel(xw, sheet_name="Summary", index=False)
        tests.to_excel(xw, sheet_name="Tests", index=False)
        bins.to_excel(xw, sheet_name="Distribution_bins", index=False)
        r = 0
        pd.DataFrame([["A. Annotation issue counts by group"]]).to_excel(xw, sheet_name="Annotation_QC", index=False, header=False, startrow=r)
        qc_counts.to_excel(xw, sheet_name="Annotation_QC", index=False, startrow=r + 1); r += len(qc_counts) + 4
        pd.DataFrame([["B. Identifier and group-definition checks"]]).to_excel(xw, sheet_name="Annotation_QC", index=False, header=False, startrow=r)
        qc_grp.to_excel(xw, sheet_name="Annotation_QC", index=False, startrow=r + 1); r += len(qc_grp) + 4
        pd.DataFrame([["C. Per-gene records: missing, ambiguous and unmatched annotations"]]).to_excel(xw, sheet_name="Annotation_QC", index=False, header=False, startrow=r)
        qc_ann.to_excel(xw, sheet_name="Annotation_QC", index=False, startrow=r + 1)

    wb = load_workbook(path)
    hdr_fill = PatternFill("solid", fgColor="DDE3EA")
    for ws in wb.worksheets:
        for cell in ws[1]:
            cell.font = Font(bold=True); cell.fill = hdr_fill
        ws.freeze_panes = "A2" if ws.title != "Annotation_QC" else None
        for i, col in enumerate(ws.iter_cols(min_row=1, max_row=min(ws.max_row, 200)), 1):
            width = max(len(str(c.value)) if c.value is not None else 0 for c in col)
            ws.column_dimensions[get_column_letter(i)].width = min(max(10, width + 2), 45)
    ws = wb["README"]
    ws.column_dimensions["A"].width = 38; ws.column_dimensions["B"].width = 140
    for row in ws.iter_rows(min_row=2):
        for c in row:
            c.alignment = Alignment(wrap_text=True, vertical="top")
    ws = wb["Annotation_QC"]
    for rr in ws.iter_rows():
        for c in rr:
            if isinstance(c.value, str) and c.value[:3] in ("A. ", "B. ", "C. "):
                c.font = Font(bold=True, size=12)
    for name, cols in [("Summary", ["availability_pct", "median_nt", "Q1_nt", "Q3_nt", "IQR_nt", "mean_nt", "sd_nt"]),
                       ("Distribution_bins", ["bin_lower_nt", "bin_upper_nt"] + [f"{g}_pct" for g in C.GROUPS]),
                       ("Tests", ["AUC_P_g1_gt_g2", "rank_biserial_r"])]:
        ws = wb[name]; head = [c.value for c in ws[1]]
        for col in cols:
            j = head.index(col) + 1
            for (c,) in ws.iter_rows(min_row=2, min_col=j, max_col=j):
                c.number_format = "0.000" if name == "Tests" else "0.00"
    ws = wb["Tests"]; head = [c.value for c in ws[1]]
    for col in ("p_value", "p_adj_BH"):
        j = head.index(col) + 1
        for (c,) in ws.iter_rows(min_row=2, min_col=j, max_col=j):
            c.number_format = "0.00E+00"

    dws = wb["Distribution_bins"]; head = [c.value for c in dws[1]]
    ch = wb.create_sheet("Charts")
    ch["A1"] = "Editable charts built from Distribution_bins (percent of genes with a valid measurement per group; bins equal-width on log10 length, labels in nt)."
    ch["A1"].font = Font(bold=True)
    colors = {"DE": "2A78D6", "Non-DE": "8A8984", "UP": "EB6834", "DOWN": "6250D6"}
    row0 = 3
    for m, mlabel in C.METRICS.items():
        rows = bins.index[bins.metric == m]
        r1, r2 = rows.min() + 2, rows.max() + 2
        for k, (grps, title) in enumerate([(["DE", "Non-DE"], f"{mlabel}: DE vs Non-DE"),
                                            (["UP", "DOWN", "Non-DE"], f"{mlabel}: UP / DOWN vs Non-DE")]):
            c = LineChart(); c.title = title; c.height = 7.5; c.width = 15
            c.y_axis.title = "% of genes with valid length"; c.x_axis.title = f"{mlabel} bin (nt)"
            for g in grps:
                j = head.index(f"{g}_pct") + 1
                nval = int(summary.query("metric == @m and group == @g").n_valid.iloc[0])
                s = Series(Reference(dws, min_col=j, min_row=r1, max_row=r2), title=f"{g} (n={nval})")
                s.graphicalProperties.line.solidFill = colors[g]; s.graphicalProperties.line.width = 22000
                s.smooth = False
                c.series.append(s)
            c.set_categories(Reference(dws, min_col=head.index("bin_label_nt") + 1, min_row=r1, max_row=r2))
            ch.add_chart(c, f"{'A' if k == 0 else 'K'}{row0}")
        row0 += 16
    wb.save(path)


def run_comparison(cid, stage, label, full, up, down, outdir, ann):
    """Run one comparison end to end; returns the workbook path."""
    outdir = Path(outdir); inter = outdir / "intermediate"
    inter.mkdir(parents=True, exist_ok=True)
    groups, qc_grp = define_groups(full, up, down)
    gt, qc_ann = build_gene_table(groups, ann)
    summary, tests, bins = statistics(gt)
    groups.to_csv(inter / "01_gene_groups.tsv", sep="\t", index=False)
    qc_grp.to_csv(inter / "01_group_qc.tsv", sep="\t", index=False)
    gt.to_csv(inter / "03_gene_lengths.tsv", sep="\t", index=False)
    qc_ann.to_csv(inter / "03_annotation_qc.tsv", sep="\t", index=False)
    summary.to_csv(inter / "04_summary.tsv", sep="\t", index=False)
    tests.to_csv(inter / "04_tests.tsv", sep="\t", index=False)
    bins.to_csv(inter / "04_distribution_bins.tsv", sep="\t", index=False)
    wbp = outdir / f"{cid}_gene_length_analysis.xlsx"
    write_workbook(wbp, cid, stage, label, dict(full=full, up=up, down=down),
                   gt, qc_ann, qc_grp, summary, tests, bins)
    return wbp
