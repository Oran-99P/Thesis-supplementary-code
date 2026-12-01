"""Step 1 (copied unchanged from 07_KO_transplicing/gene_length_distribution/
scripts/02_extract_annotation_lengths.py; run once, shared by all comparisons):
extract transcript span, CDS, 5'UTR and 3'UTR lengths from the
TriTrypDB release-68 GFF3 (one source for every metric).

Coordinates: GFF3 is 1-based, fully closed, so a segment's length is
end - start + 1. Multipart features are merged (union of intervals) before
summing, so overlapping annotated segments are never double-counted.
UTR lengths come only from explicit five_prime_UTR / three_prime_UTR
features; they are never inferred from neighbouring genes or intergenic gaps.
A transcript without a UTR feature gets NA (not 0) for that UTR.

Transcript selection (TriTrypDB marks no canonical transcript): for genes with
>1 mRNA, choose the mRNA with the longest merged CDS, then the longest merged
exon length, then the lexicographically smallest transcript ID. All length
metrics for a gene come from that one selected mRNA.

Outputs:
  intermediate/01_transcript_lengths.tsv  - every mRNA
  intermediate/01_gene_annotation.tsv     - one row per annotated gene
"""
from collections import defaultdict
from urllib.parse import unquote
import pandas as pd
import config as C

C.INTER.mkdir(parents=True, exist_ok=True)

GENE_TYPES = {"protein_coding_gene", "ncRNA_gene", "pseudogene"}
SUB_TYPES = {"CDS", "exon", "five_prime_UTR", "three_prime_UTR"}

genes = {}                                   # gene_id -> dict
tx = {}                                      # mRNA id -> dict
other_tx_parent = {}                         # non-mRNA transcript -> gene
parts = defaultdict(lambda: defaultdict(list))

with open(C.GFF) as fh:
    for line in fh:
        if line.startswith("#") or not line.strip():
            continue
        c = line.rstrip("\n").split("\t")
        if len(c) != 9:
            continue
        seqid, _, ftype, start, end, _, strand, _, attr = c
        a = dict(kv.split("=", 1) for kv in attr.split(";") if "=" in kv)
        start, end = int(start), int(end)
        if ftype in GENE_TYPES:
            genes[a["ID"]] = dict(gene=a["ID"], gene_feature_type=ftype, seqid=seqid,
                                  strand=strand, gene_start=start, gene_end=end,
                                  description=unquote(a.get("description", "")))
        elif ftype == "mRNA":
            tx[a["ID"]] = dict(transcript_id=a["ID"], gene=a["Parent"], seqid=seqid,
                               strand=strand, tx_start=start, tx_end=end)
        elif ftype in SUB_TYPES:
            for p in a["Parent"].split(","):
                parts[p][ftype].append((seqid, start, end, strand))
        elif "Parent" in a:
            other_tx_parent[a["ID"]] = a["Parent"]


def merged_length(segs):
    """Sum of the union of 1-based closed intervals."""
    if not segs:
        return None, 0
    iv = sorted((s, e) for _, s, e, _ in segs)
    total, cs, ce = 0, *iv[0]
    for s, e in iv[1:]:
        if s <= ce + 1:
            ce = max(ce, e)
        else:
            total += ce - cs + 1
            cs, ce = s, e
    total += ce - cs + 1
    return total, len(segs)


rows = []
for tid, t in tx.items():
    p = parts.get(tid, {})
    r = dict(t)
    r["transcript_span_nt"] = t["tx_end"] - t["tx_start"] + 1
    for ft, col in [("exon", "exon_length_nt"), ("CDS", "cds_length_nt"),
                    ("five_prime_UTR", "utr5_length_nt"), ("three_prime_UTR", "utr3_length_nt")]:
        L, n = merged_length(p.get(ft, []))
        r[col] = L
        r[f"n_{ft}_segments"] = n
    # Structural checks (flags only; nothing is corrected)
    flags = []
    allsegs = [s for ft in SUB_TYPES for s in p.get(ft, [])]
    if any(s[0] != t["seqid"] or s[3] != t["strand"] for s in allsegs):
        flags.append("child_seqid_or_strand_mismatch")
    if any(s[1] < t["tx_start"] or s[2] > t["tx_end"] for s in allsegs):
        flags.append("child_outside_mRNA")
    cds = p.get("CDS", [])
    if cds:
        cmin, cmax = min(s[1] for s in cds), max(s[2] for s in cds)
        for ft, upstream in [("five_prime_UTR", True), ("three_prime_UTR", False)]:
            for _, s, e, _ in p.get(ft, []):
                # upstream in transcript orientation: lower coords on '+', higher on '-'
                left = (t["strand"] == "+") == upstream
                ok = e < cmin if left else s > cmax
                if not ok:
                    flags.append(f"{ft}_wrong_side_of_CDS")
    parts_sum = sum(x or 0 for x in (r["cds_length_nt"], r["utr5_length_nt"], r["utr3_length_nt"]))
    r["cds_plus_utrs_nt"] = parts_sum
    if r["exon_length_nt"] is not None and parts_sum > r["exon_length_nt"]:
        flags.append("CDS+UTR_exceeds_exon_length")
    r["structure_flags"] = ";".join(sorted(set(flags)))
    rows.append(r)

txdf = pd.DataFrame(rows)
for col in ["exon_length_nt", "cds_length_nt", "utr5_length_nt", "utr3_length_nt"]:
    txdf[col] = txdf[col].astype("Int64")
txdf.to_csv(C.INTER / "01_transcript_lengths.tsv", sep="\t", index=False)

# Select one transcript per gene (deterministic rule documented above)
txdf["_cds"] = txdf.cds_length_nt.fillna(-1).astype(int)
txdf["_exon"] = txdf.exon_length_nt.fillna(-1).astype(int)
sel = (txdf.sort_values(["gene", "_cds", "_exon", "transcript_id"],
                        ascending=[True, False, False, True])
       .drop_duplicates("gene", keep="first"))   # whole first row; NOT groupby.first(),
                                                   # which mixes non-null values across transcripts
n_tx = txdf.groupby("gene").size().rename("n_mRNA_annotated")
sel = sel.merge(n_tx, on="gene")
sel["transcript_selection"] = sel.n_mRNA_annotated.map(
    lambda n: "single annotated mRNA" if n == 1 else
    "longest CDS, then longest exon length, then smallest transcript ID")

gdf = pd.DataFrame(genes.values())
gdf["gene_span_nt"] = gdf.gene_end - gdf.gene_start + 1
keep = ["gene", "transcript_id", "n_mRNA_annotated", "transcript_selection",
        "tx_start", "tx_end", "transcript_span_nt", "exon_length_nt", "n_exon_segments",
        "cds_length_nt", "n_CDS_segments", "utr5_length_nt", "n_five_prime_UTR_segments",
        "utr3_length_nt", "n_three_prime_UTR_segments", "cds_plus_utrs_nt", "structure_flags"]
out = gdf.merge(sel[keep], on="gene", how="left")
out["n_mRNA_annotated"] = out.n_mRNA_annotated.fillna(0).astype(int)
out.to_csv(C.INTER / "01_gene_annotation.tsv", sep="\t", index=False)

print("annotated genes by type:\n", gdf.gene_feature_type.value_counts().to_string())
print("mRNAs:", len(txdf), " genes with mRNA:", txdf.gene.nunique(),
      " genes with >1 mRNA:", int((n_tx > 1).sum()))
print("mRNA structure flags:\n", txdf.structure_flags.replace("", "none").value_counts().to_string())
print("mRNAs with >1 exon segment:", int((txdf.n_exon_segments > 1).sum()),
      " >1 CDS segment:", int((txdf.n_CDS_segments > 1).sum()))
