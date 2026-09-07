#!/usr/bin/env bash
# Purpose: paired-end gene-level counting for the Grumpy PCF KO vs 2913Cas9
#   control comparison.
# Inputs:  4 sorted, indexed BAMs (2913Cas9 R1/R2, Grumpy PCF KO R1/R2) from
#          02_smalt_paired_end.sh
# Outputs: <OUT_DIR>/grumpy_counts_KO_vs_CAS9_v68.txt (+ .summary), log
# Dependencies: featureCounts (subread) 2.1.1
# Usage: ./03_featurecounts.sh <CAS9_R1_BAM> <CAS9_R2_BAM> <KO_R1_BAM> <KO_R2_BAM> <OUT_DIR>
#
# Provenance note: this script's parameters and structure (including the
# symlink-staging step for short, readable column headers) are taken from
# run_featurecounts_KO_vs_CAS9_v68.sh, the script written to produce this
# comparison's counts. Its intended output directory
# (Sequencing_Grumpy/counts_KO_vs_CAS9_v68/) does not exist on disk, so the
# exact command line actually executed cannot be confirmed from a preserved
# featureCounts output header the way it was for the single-end workflow;
# this is documented as a gap rather than assumed. The parameters below
# (paired-end, -B -C, unstranded, exon/gene_id, release-68 mRNA-only
# annotation with snoGrumpy merged in) match the single-end workflow's
# confirmed parameters and the script as written.

set -euo pipefail

CAS9_R1_BAM="${1:?Usage: $0 <CAS9_R1_BAM> <CAS9_R2_BAM> <KO_R1_BAM> <KO_R2_BAM> <OUT_DIR>}"
CAS9_R2_BAM="${2:?}"
KO_R1_BAM="${3:?}"
KO_R2_BAM="${4:?}"
OUT_DIR="${5:?}"

FEATURECOUNTS=${FEATURECOUNTS:-/home/private/packages/anaconda3_2024.02/bin/featureCounts}
GTF=${GTF:-/home/user/oranpo/Tbrucei/gff/TriTrypDB-68_mRNAonly_plus_snoGrumpy.gtf}
THREADS=${THREADS:-12}

STAGE="$OUT_DIR/stage_bams"
mkdir -p "$OUT_DIR" "$STAGE"

[[ -x "$FEATURECOUNTS" ]] || { echo "ERROR: featureCounts not executable: $FEATURECOUNTS" >&2; exit 1; }
[[ -s "$GTF" ]] || { echo "ERROR: annotation not found: $GTF" >&2; exit 1; }

for bam in "$CAS9_R1_BAM" "$CAS9_R2_BAM" "$KO_R1_BAM" "$KO_R2_BAM"; do
  [[ -s "$bam" ]] || { echo "ERROR: missing BAM: $bam" >&2; exit 1; }
  [[ -s "${bam}.bai" ]] || { echo "ERROR: missing BAM index: ${bam}.bai" >&2; exit 1; }
done

ln -sf "$CAS9_R1_BAM" "$STAGE/CAS9_R1.sorted.bam"
ln -sf "$CAS9_R2_BAM" "$STAGE/CAS9_R2.sorted.bam"
ln -sf "$KO_R1_BAM"   "$STAGE/KO_R1.sorted.bam"
ln -sf "$KO_R2_BAM"   "$STAGE/KO_R2.sorted.bam"
ln -sf "${CAS9_R1_BAM}.bai" "$STAGE/CAS9_R1.sorted.bam.bai"
ln -sf "${CAS9_R2_BAM}.bai" "$STAGE/CAS9_R2.sorted.bam.bai"
ln -sf "${KO_R1_BAM}.bai"   "$STAGE/KO_R1.sorted.bam.bai"
ln -sf "${KO_R2_BAM}.bai"   "$STAGE/KO_R2.sorted.bam.bai"

out="$OUT_DIR/grumpy_counts_KO_vs_CAS9_v68.txt"
log="$OUT_DIR/featureCounts_KO_vs_CAS9_v68.log"

(
  cd "$STAGE"
  "$FEATURECOUNTS" \
    -T "$THREADS" \
    -p -B -C \
    -s 0 \
    -t exon -g gene_id \
    -a "$GTF" \
    -o "$out" \
    CAS9_R1.sorted.bam CAS9_R2.sorted.bam KO_R1.sorted.bam KO_R2.sorted.bam \
    > "$log" 2>&1
)

echo "[$(date)] Done: $out"
