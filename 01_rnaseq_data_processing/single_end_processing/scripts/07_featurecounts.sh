#!/usr/bin/env bash
# Purpose: gene-level counting for one pairwise comparison, using UMI-
#   deduplicated single-end BAMs.
# Input:   sorted, UMI-deduplicated BAM files for the two groups being
#   compared (paths given on the command line)
# Output:  <OUT_DIR>/<OUTPUT_NAME>_featureCounts.txt (+ .summary), log
# Required software: featureCounts (subread) 2.1.1
# Usage: ./07_featurecounts.sh <OUT_DIR> <OUTPUT_NAME> <BAM1> [BAM2 ...]
#   Run once per comparison; see the workflow README for the exact sample
#   sets used for each comparison in each dataset.

set -euo pipefail

OUT_DIR="${1:?Usage: $0 <OUT_DIR> <OUTPUT_NAME> <BAM1> [BAM2 ...]}"
OUTPUT_NAME="${2:?Usage: $0 <OUT_DIR> <OUTPUT_NAME> <BAM1> [BAM2 ...]}"
shift 2
BAMS=("$@")

FEATURECOUNTS=${FEATURECOUNTS:-/home/private/packages/anaconda3_2024.02/bin/featureCounts}
GTF=${GTF:-/home/user/oranpo/Tbrucei/gff/TriTrypDB-68_mRNAonly_plus_snoGrumpy.gtf}
THREADS=${THREADS:-12}
STRAND=${STRAND:-0}   # 0=unstranded, 1=stranded, 2=reverse-stranded

[[ ${#BAMS[@]} -ge 2 ]] || { echo "ERROR: need at least 2 BAM files" >&2; exit 1; }
[[ -x "$FEATURECOUNTS" ]] || { echo "ERROR: featureCounts not executable: $FEATURECOUNTS" >&2; exit 1; }
[[ -s "$GTF" ]] || { echo "ERROR: annotation not found: $GTF" >&2; exit 1; }
for bam in "${BAMS[@]}"; do
  [[ -s "$bam" ]] || { echo "ERROR: missing BAM: $bam" >&2; exit 1; }
done

mkdir -p "$OUT_DIR"
out="$OUT_DIR/${OUTPUT_NAME}_featureCounts.txt"
log="$OUT_DIR/${OUTPUT_NAME}.log"

echo "[$(date)] Running featureCounts -> $out"
"$FEATURECOUNTS" \
  -T "$THREADS" \
  -s "$STRAND" \
  -t exon -g gene_id \
  -a "$GTF" \
  -o "$out" \
  "${BAMS[@]}" \
  > "$log" 2>&1
echo "[$(date)] Done: $out"
