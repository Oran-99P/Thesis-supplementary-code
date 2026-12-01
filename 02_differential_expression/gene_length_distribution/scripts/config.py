"""Shared paths, constants and the comparison registry for the gene-length
distribution analysis of all PCF and BSF DESeq2 comparisons.

Method copied from 07_KO_transplicing/gene_length_distribution/ (KO vs
2913Cas9 only); here applied to every comparison in 02_differential_expression.
All paths can be overridden with environment variables.
"""
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUTDIR = Path(os.environ.get("GLD_OUTDIR", HERE.parent))
INTER = OUTDIR / "intermediate"
COMPDIR = OUTDIR / "comparisons"
OVERVIEW = OUTDIR / "overview"

REPO_ROOT = HERE.parents[2]
DE_DIR = Path(os.environ.get("GLD_DE_DIR", REPO_ROOT / "02_differential_expression"))

# TriTrypDB release-68 T. brucei TREU927 GFF3 (same source as the KO analysis).
def required_path(variable):
    value = os.environ.get(variable)
    if not value:
        raise RuntimeError(f"Set {variable} to the required reference file.")
    return Path(value)


GFF = required_path("GLD_GFF")
COUNT_GTF = os.environ.get(
    "GLD_COUNT_GTF", "TriTrypDB-68_mRNAonly_plus_snoGrumpy.gtf"
)

# DE thresholds documented in 02_differential_expression/scripts/README.md
# (identical in all six DESeq2 scripts): padj <= 0.05 and signed FC >= 1.5 / <= -1.5.
PADJ_CUTOFF = 0.05
FC_UP = 1.5
FC_DOWN = -1.5

# id: (life stage, label, folder, full table, UP list, DOWN list)
COMPARISONS_REGISTRY = {
    "BSF_M15_vs_OE": ("BSF", "M15 vs OE", "BSF/M15 vs OE", "OE_mut15_vs_OE_results-with-normalized.csv",
                      "OE_mut15_vs_OE_results_UP.xlsx", "OE_mut15_vs_OE_results_DOWN.xlsx"),
    "BSF_M16_vs_OE": ("BSF", "M16 vs OE", "BSF/M16 vs OE", "OE_mut16_vs_OE_results-with-normalized.csv",
                      "OE_mut16_vs_OE_UP.xlsx", "OE_mut16_vs_OE_DOWN.xlsx"),
    "BSF_M17_vs_OE": ("BSF", "M17 vs OE", "BSF/M17 vs OE", "OE_mut17_vs_OE_results-with-normalized.csv",
                      "OE_mut17_vs_OE_UP.xlsx", "OE_mut17_vs_OE_DOWN.xlsx"),
    "BSF_OE_vs_WT": ("BSF", "OE vs WT", "BSF/OE vs WT", "BSF_WIS_Feb26_OE_vs_WT_Deseq2_results.csv",
                     "Feb26_OE_vs_WT-results_UP.xlsx", "Feb26_OE_vs_WT-results_DOWN.xlsx"),
    "BSF_M15_vs_WT": ("BSF", "M15 vs WT", "BSF/M15 vs WT", "BSF_WIS_Feb26_OEmut15_vs_WT_Deseq2_results.csv",
                      "OE_mut15_vs_WT_UP.xlsx", "OE_mut15_vs_WT_DOWN.xlsx"),
    "BSF_M16_vs_WT": ("BSF", "M16 vs WT", "BSF/M16 vs WT", "BSF_WIS_Feb26_OEmut16_vs_WT_Deseq2_results.csv",
                      "OE_mut16_vs_WT_UP.xlsx", "OE_mut16_vs_WT_DOWN.xlsx"),
    "BSF_M17_vs_WT": ("BSF", "M17 vs WT", "BSF/M17 vs WT", "BSF_WIS_Feb26_OEmut17_vs_WT_Deseq2_results.csv",
                      "OE_mut17_vs_WT_UP.xlsx", "OE_mut17_vs_WT_DOWN.xlsx"),
    "PCF_KO_vs_2913Cas9": ("PCF", "KO vs 2913Cas9 (BIU)", "PCF/KO vs 2913Cas9/BIU",
                           "Dec2025_KO_vs_WT-results-with-normalized.csv",
                           "Dec2025_KO_vs_WT-results_UP.xlsx", "Dec2025_KO_vs_WT-results_DOWN.xlsx"),
    "PCF_OE_vs_WT": ("PCF", "OE vs WT", "PCF/OE vs WT", "PCF_WIS_Dec2025_OE_vs_WT_Deseq2_results.csv",
                     "Dec2025_OE_vs_WT-results_UP_with_annotations.xlsx",
                     "Dec2025_OE_vs_WT-results_DOWN_with_annotations.xlsx"),
    "PCF_M15_vs_WT": ("PCF", "M15 vs WT", "PCF/M15 vs WT", "PCF_WIS_OEmut15_vs_WT_Deseq2_results.csv",
                      "OE_mut15_vs_WT_UP_with_annotations.xlsx", "OE_mut15_vs_WT_DOWN_with_annotations.xlsx"),
    "PCF_M16_vs_WT": ("PCF", "M16 vs WT", "PCF/M16 vs WT", "PCF_WIS_OEmut16_vs_WT_Deseq2_results.csv",
                      "OE_mut16_vs_WT_UP_with_annotations.xlsx", "OE_mut16_vs_WT_DOWN_with_annotations.xlsx"),
    "PCF_M17_vs_WT": ("PCF", "M17 vs WT", "PCF/M17 vs WT", "PCF_WIS_OEmut17_vs_WT_Deseq2_results.csv",
                      "OE_mut17_vs_WT_UP_with_annotations.xlsx", "OE_mut17_vs_WT_DOWN_with_annotations.xlsx"),
}

# Legacy inputs of the original KO gene-length analysis; used only by the
# validation step to prove the generalised code reproduces that workbook.
LEGACY_DIR = Path(os.environ.get("GLD_LEGACY_DIR", REPO_ROOT / "08_KO_transplicing"))
LEGACY_WORKBOOK = LEGACY_DIR / "gene_length_distribution" / "Grumpy_KO_gene_length_analysis.xlsx"

N_WORKERS = int(os.environ.get("GLD_WORKERS", "12"))

# Metric column -> human label. Order defines output order everywhere.
METRICS = {
    "transcript_span_nt": "Transcript span",
    "cds_length_nt": "CDS length",
    "utr5_length_nt": "5′UTR length",
    "utr3_length_nt": "3′UTR length",
}
GROUPS = ["DE", "UP", "DOWN", "Non-DE"]
COMPARISONS = [("DE", "Non-DE", "primary"),
               ("UP", "Non-DE", "secondary"),
               ("DOWN", "Non-DE", "secondary")]
# A Mann-Whitney test is run only when both groups have >= MIN_N_TEST valid
# lengths; groups with < LOW_N_FLAG are flagged as low power.
MIN_N_TEST = 3
LOW_N_FLAG = 10
LOG10_BIN_WIDTH = 0.1
