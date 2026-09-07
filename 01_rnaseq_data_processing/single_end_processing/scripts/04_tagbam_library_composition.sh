#!/usr/bin/env bash
# Purpose: QC/library-composition step. Tags each aligned read with the
#   genomic feature type it overlaps (rRNA, snoRNA, mtRNA, CDS, UTRs, tRNA,
#   misc RNA, UsnRNA, other small RNA) using bedtools tag, then produces a
#   per-sample count of reads per feature tag. This is read-count-per-
#   feature QC, not gene-level quantification and not annotation
#   preparation for featureCounts.
# Inputs:  <DATASET_BASE>/02_smalt68_bam/<SAMPLE>/<SAMPLE>.sorted.bam
# Outputs: <DATASET_BASE>/03_tag_list_with_tagbam/<SAMPLE>.tagged.list
# Dependencies: bedtools, samtools
# Usage: ./04_tagbam_library_composition.sh <DATASET_BASE>
#
# Reference: the feature BED files used here (Annot_v9) are a separate,
# older annotation set used only for this QC tagging step -- they are not
# the TriTrypDB release 68 annotation used for gene-level counting
# (07_featurecounts.sh), and are not release-68-versioned themselves.

set -euo pipefail

DATASET_BASE="${1:?Usage: $0 <DATASET_BASE>}"

BEDTOOLS=${BEDTOOLS:-/private/bin/bedtools}
SAMTOOLS=${SAMTOOLS:-/home/private/packages/samtools-1.6/samtools}
ANNOT_DIR=${ANNOT_DIR:-/home/user/tirza/OneDrive/Biomics_Backup/Michaeli/Annot_v9}
MAX_JOBS=${MAX_JOBS:-20}

BAM_DIR="$DATASET_BASE/02_smalt68_bam"
TAG_DIR="$DATASET_BASE/03_tag_list_with_tagbam"
LOG_DIR="$TAG_DIR/logs"

[[ -x "$BEDTOOLS" ]] || { echo "ERROR: bedtools not executable: $BEDTOOLS" >&2; exit 1; }
[[ -x "$SAMTOOLS" ]] || { echo "ERROR: samtools not executable: $SAMTOOLS" >&2; exit 1; }
[[ -d "$BAM_DIR" ]] || { echo "ERROR: BAM directory not found: $BAM_DIR" >&2; exit 1; }

rrna="$ANNOT_DIR/rRNA_v9.bed"
sno="$ANNOT_DIR/snos_v9.bed"
mtrna="$ANNOT_DIR/TB_mtRNA.bed"
cds="$ANNOT_DIR/cds_v9_w_pseudo_corrected.bed"
utr5="$ANNOT_DIR/5p_UTR_v9.bed"
utr3="$ANNOT_DIR/3p_UTR_v9_names.bed"
trna="$ANNOT_DIR/tRNA_v9.bed"
misc="$ANNOT_DIR/misc_RNA_v9.bed"
usnrna="$ANNOT_DIR/UsnRNA_v9.bed"
other="$ANNOT_DIR/Tb_sRNA_todate.bed"
for bed in "$rrna" "$sno" "$mtrna" "$cds" "$utr5" "$utr3" "$trna" "$misc" "$usnrna" "$other"; do
  [[ -s "$bed" ]] || { echo "ERROR: annotation BED not found: $bed" >&2; exit 1; }
done

mkdir -p "$TAG_DIR" "$LOG_DIR"

i=0
for d in "$BAM_DIR"/*; do
  [[ -d "$d" ]] || continue
  sample=$(basename "$d")
  bam="$d/$sample.sorted.bam"
  out="$TAG_DIR/$sample.tagged.list"
  tmp="$TAG_DIR/$sample.tagged.list.tmp.$$"
  log="$LOG_DIR/$sample.tagging.log"

  [[ -s "$bam" ]] || { echo "SKIP (no BAM): $sample"; continue; }
  [[ -s "$out" ]] && { echo "SKIP (done): $sample"; continue; }

  (
    echo "[$(date)] Tagging $sample" > "$log"
    "$BEDTOOLS" tag -i "$bam" \
      -files "$rrna" "$sno" "$mtrna" "$cds" "$utr3" "$utr5" "$trna" "$misc" "$usnrna" "$other" \
      -labels rRNA sno mtRNA cds 3pUTR 5pUTR tRNA misc UsnRNA other_sRNA \
      | "$SAMTOOLS" view \
      | grep -o -E "YB:\S+" \
      | sort | uniq -c \
      > "$tmp"
    mv -f "$tmp" "$out"
    echo "[$(date)] Done $sample" >> "$log"
  ) &

  i=$((i + 1))
  (( i % MAX_JOBS == 0 )) && wait || true
done

wait
echo "[$(date)] All tagging jobs finished."
