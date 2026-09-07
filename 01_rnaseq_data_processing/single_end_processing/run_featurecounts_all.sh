#!/usr/bin/env bash
set -euo pipefail

# tools
FEATURECOUNTS=/home/private/packages/anaconda3_2024.02/bin/featureCounts
GFF_MRNA=/home/user/oranpo/Tbrucei/gff/TriTrypDB-68_mRNAonly_plus_snoGrumpy.gtf

# paths
BASE=/home/user/oranpo/Tbrucei/databases/Grumpy/Sequencing_WIS_10Feb2026
BAMDIR=$BASE/05_umi_dedup_bam
COUNTS=$BASE/06_featureCounts
LOGDIR=$COUNTS/logs

mkdir -p "$COUNTS" "$LOGDIR"

THREADS=12
STRAND=0   # 0=unstranded, 1=stranded, 2=reverse-stranded

# sanity
[[ -x "$FEATURECOUNTS" ]] || { echo "ERROR: featureCounts not executable: $FEATURECOUNTS" >&2; exit 1; }
[[ -s "$GFF_MRNA" ]] || { echo "ERROR: annotation not found/empty: $GFF_MRNA" >&2; exit 1; }

run_fc () {
  local OUTNAME="$1"; shift
  local LOG="$LOGDIR/${OUTNAME%.txt}.log"
  local OUT="$COUNTS/$OUTNAME"

  echo "[$(date)] Running featureCounts -> $OUT"
  echo "BAMs: $*" | tee "$LOG"

  "$FEATURECOUNTS" \
    -T "$THREADS" \
    -s "$STRAND" \
    -t exon -g gene_id \
    -a "$GFF_MRNA" \
    -o "$OUT" \
    "$@" \
    >> "$LOG" 2>&1

  echo "[$(date)] Done: $OUT" | tee -a "$LOG"
}

# ---------- 1) WT vs OE ----------
run_fc Grumpy_Feb26_UMI_PS_vs_OE_featureCounts.txt \
  "$BAMDIR/BS_PS_PAD1_R1.dedup.sorted.bam" \
  "$BAMDIR/BS_PS_PAD1_R2.dedup.sorted.bam" \
  "$BAMDIR/BS_PS_PAD1_R3.dedup.sorted.bam" \
  "$BAMDIR/BS_Grum_OE_R1.dedup.sorted.bam" \
  "$BAMDIR/BS_Grum_OE_R2.dedup.sorted.bam" \
  "$BAMDIR/BS_Grum_OE_R3.dedup.sorted.bam"

# ---------- 2) WT vs M15 ----------
run_fc Grumpy_Feb26_UMI_PS_vs_M15_featureCounts.txt \
  "$BAMDIR/BS_PS_PAD1_R1.dedup.sorted.bam" \
  "$BAMDIR/BS_PS_PAD1_R2.dedup.sorted.bam" \
  "$BAMDIR/BS_PS_PAD1_R3.dedup.sorted.bam" \
  "$BAMDIR/BS_Grum_M15_R1.dedup.sorted.bam" \
  "$BAMDIR/BS_Grum_M15_R2.dedup.sorted.bam" \
  "$BAMDIR/BS_Grum_M15_R3.dedup.sorted.bam"

# ---------- 3) WT vs M16 ----------
run_fc Grumpy_Feb26_UMI_PS_vs_M16_featureCounts.txt \
  "$BAMDIR/BS_PS_PAD1_R1.dedup.sorted.bam" \
  "$BAMDIR/BS_PS_PAD1_R2.dedup.sorted.bam" \
  "$BAMDIR/BS_PS_PAD1_R3.dedup.sorted.bam" \
  "$BAMDIR/BS_Grum_M16_R1.dedup.sorted.bam" \
  "$BAMDIR/BS_Grum_M16_R2.dedup.sorted.bam" \
  "$BAMDIR/BS_Grum_M16_R3.dedup.sorted.bam"

# ---------- 4) WT vs M17 ----------
run_fc Grumpy_Feb26_UMI_PS_vs_M17_featureCounts.txt \
  "$BAMDIR/BS_PS_PAD1_R1.dedup.sorted.bam" \
  "$BAMDIR/BS_PS_PAD1_R2.dedup.sorted.bam" \
  "$BAMDIR/BS_PS_PAD1_R3.dedup.sorted.bam" \
  "$BAMDIR/BS_Grum_M17_R1.dedup.sorted.bam" \
  "$BAMDIR/BS_Grum_M17_R2.dedup.sorted.bam" \
  "$BAMDIR/BS_Grum_M17_R3.dedup.sorted.bam"

echo "[$(date)] All featureCounts runs finished."