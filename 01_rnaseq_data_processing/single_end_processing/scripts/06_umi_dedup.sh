#!/usr/bin/env bash
# Purpose: remove PCR duplicates using the UMI appended to each read name
#   during UMI extraction (02_umi_extract.sh).
# Inputs:  <DATASET_BASE>/02_smalt68_bam/<SAMPLE>/<SAMPLE>.sorted.bam
# Outputs: <DATASET_BASE>/UMI_DEDUP_SUBDIR/<SAMPLE>.dedup.sorted.bam(.bai)
#          <DATASET_BASE>/UMI_DEDUP_SUBDIR/logs/<SAMPLE>.umi_dedup.log
# Dependencies: umi_tools (conda env), samtools
# Usage: ./06_umi_dedup.sh <DATASET_BASE> <UMI_DEDUP_SUBDIR>
#   UMI_DEDUP_SUBDIR is the batch-specific output directory name (e.g.
#   05_umi_dedup_bam for the February 2026 batch, 06_umi_dedup_bam for the
#   December 2025 batch -- preserved as executed, not renumbered).

set -euo pipefail

DATASET_BASE="${1:?Usage: $0 <DATASET_BASE> <UMI_DEDUP_SUBDIR>}"
DEDUP_SUBDIR="${2:?Usage: $0 <DATASET_BASE> <UMI_DEDUP_SUBDIR>}"

CONDA_SH=${CONDA_SH:-/home/private/packages/anaconda3_2024.02/etc/profile.d/conda.sh}
UMI_ENV=${UMI_ENV:-/home/user/oranpo/tools/umi_tools}
SAMTOOLS=${SAMTOOLS:-/home/private/packages/samtools-1.6/samtools}
MAX_JOBS=${MAX_JOBS:-6}

BAM_DIR="$DATASET_BASE/02_smalt68_bam"
DEDUP_DIR="$DATASET_BASE/$DEDUP_SUBDIR"
LOG_DIR="$DEDUP_DIR/logs"

[[ -s "$CONDA_SH" ]] || { echo "ERROR: conda.sh not found: $CONDA_SH" >&2; exit 1; }
[[ -x "$SAMTOOLS" ]] || { echo "ERROR: samtools not executable: $SAMTOOLS" >&2; exit 1; }
[[ -d "$BAM_DIR" ]] || { echo "ERROR: BAM directory not found: $BAM_DIR" >&2; exit 1; }

mkdir -p "$DEDUP_DIR" "$LOG_DIR"

echo "[$(date)] Starting umi_tools dedup (MAX_JOBS=$MAX_JOBS)"

i=0
for d in "$BAM_DIR"/*; do
  [[ -d "$d" ]] || continue
  sample=$(basename "$d")

  inbam="$d/$sample.sorted.bam"
  outbam="$DEDUP_DIR/$sample.dedup.sorted.bam"
  log="$LOG_DIR/$sample.umi_dedup.log"

  [[ -s "$inbam" ]] || { echo "SKIP (missing): $sample"; continue; }
  [[ -s "$outbam" ]] && { echo "SKIP (done): $sample"; continue; }

  echo "QUEUE: $sample"

  (
    set -euo pipefail
    echo "[$(date)] umi_tools dedup $sample" > "$log"
    bash -lc "
      set -euo pipefail
      source '$CONDA_SH'
      conda activate '$UMI_ENV'
      umi_tools --version

      umi_tools dedup \
        --extract-umi-method=read_id \
        --umi-separator '_' \
        -I '$inbam' \
        -S '$outbam' \
        --output-stats '$DEDUP_DIR/$sample' \
        --log='$log'

      '$SAMTOOLS' quickcheck -v '$outbam'
      '$SAMTOOLS' index '$outbam'
    " >> "$log" 2>&1
    echo "[$(date)] Done $sample" >> "$log"
  ) &

  i=$((i + 1))
  (( i % MAX_JOBS == 0 )) && wait || true
done

wait
echo "[$(date)] All UMI dedup finished."
