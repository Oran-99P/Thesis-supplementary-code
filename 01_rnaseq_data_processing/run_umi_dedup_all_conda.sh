#!/usr/bin/env bash
set -euo pipefail

BASE=/home/user/oranpo/Tbrucei/databases/Grumpy/Sequencing_WIS_10Feb2026
BAMBASE=$BASE/02_smalt68_bam

DEDUPDIR=$BASE/05_umi_dedup_bam
LOGDIR=$DEDUPDIR/logs
mkdir -p "$DEDUPDIR" "$LOGDIR"

MAXJOBS=6
i=0

# tools
CONDA_SH=/home/private/packages/anaconda3_2024.02/etc/profile.d/conda.sh
UMI_ENV=/home/user/oranpo/tools/umi_tools
SAMTOOLS=/home/private/packages/samtools-1.6/samtools

echo "[$(date)] Starting umi_tools dedup (MAXJOBS=$MAXJOBS)"
echo "BAM base: $BAMBASE"
echo "Output:   $DEDUPDIR"
echo "Conda:    $UMI_ENV"
echo

for d in "$BAMBASE"/*; do
  [[ -d "$d" ]] || continue
  S=$(basename "$d")

  INBAM="$d/$S.sorted.bam"
  OUTBAM="$DEDUPDIR/$S.dedup.sorted.bam"
  LOG="$LOGDIR/$S.umi_dedup.log"

  [[ -s "$INBAM" ]] || { echo "Skip (missing): $S"; continue; }
  [[ -s "$OUTBAM" ]] && { echo "Skip (done): $S"; continue; }

#skip broken files
  if [[ $(stat -c%s "$INBAM" 2>/dev/null || echo 0) -lt 1000000 ]]; then
    echo "Skip (tiny <1MB): $S"
    continue
  fi

  echo "Queue: $S"

  (
    set -euo pipefail
    echo "[$(date)] umi_tools dedup $S" > "$LOG"
    echo "IN : $INBAM" >> "$LOG"
    echo "OUT: $OUTBAM" >> "$LOG"

    bash -lc "
      set -euo pipefail
      source '$CONDA_SH'
      conda activate '$UMI_ENV'
      umi_tools --version

      umi_tools dedup \
        --extract-umi-method=read_id \
        --umi-separator '_' \
        -I '$INBAM' \
        -S '$OUTBAM' \
        --output-stats '$DEDUPDIR/$S' \
        --log='$LOG'

      '$SAMTOOLS' quickcheck -v '$OUTBAM'
      '$SAMTOOLS' index '$OUTBAM'
    " >> "$LOG" 2>&1

    echo "[$(date)] Done $S" >> "$LOG"
  ) &

  i=$((i+1))
  (( i % MAXJOBS == 0 )) && wait || true
done

wait
echo "[$(date)] All UMI dedup finished."