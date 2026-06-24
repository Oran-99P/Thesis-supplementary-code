#!/usr/bin/env bash
set -euo pipefail

# ===== paths =====
SMALT=/home/private/packages/smalt-0.7.6-bin/smalt_x86_64
IDX68=/home/user/oranpo/Tbrucei/databases/SMALT/triTrypDB68
SAMTOOLS=/home/private/packages/samtools-1.6/samtools

BASE=/home/user/oranpo/Tbrucei/databases/Grumpy/Sequencing_WIS_10Feb2026
UMI=$BASE/01_UMI_tagged_fastq
ALN=$BASE/02_smalt68_bam
LOGDIR=$BASE/logs/02_smalt68

mkdir -p "$ALN" "$LOGDIR"

# ===== tuning =====
JOBS=5       
THREADS=16   

# ===== helpers =====
timestamp() { date "+%Y-%m-%d %H:%M:%S"; }

# ==== main function =====
run_one() {
  local SAMPLE="$1"

  local INFASTQ_GZ="$UMI/$SAMPLE/${SAMPLE}.R1.umitagged.fastq.gz"
  local INFASTQ="$UMI/$SAMPLE/${SAMPLE}.R1.umitagged.fastq"

  local OUTDIR="$ALN/$SAMPLE"
  local OUTBAM="$OUTDIR/${SAMPLE}.sorted.bam"
  local OUTBAI="${OUTBAM}.bai"
  local FLAGSTAT="$OUTDIR/${SAMPLE}.flagstat.txt"
  local LOG="$LOGDIR/${SAMPLE}.smalt68.log"

  mkdir -p "$OUTDIR"

  # sanity check: if BAM exists and is not tiny, skip
  if [[ -s "$OUTBAM" && -s "$OUTBAI" ]]; then
    local sz
    sz=$(stat -c%s "$OUTBAM" 2>/dev/null || echo 0)
    if [[ "$sz" -lt 1000000 ]]; then
      echo "[$(timestamp)] WARNING: tiny BAM ($sz bytes). Deleting and rerunning: $SAMPLE" | tee -a "$LOG"
      rm -f "$OUTBAM" "$OUTBAI" "$FLAGSTAT"
    else
      echo "[$(timestamp)] SKIP $SAMPLE (bam+bai exist, size=$sz)" | tee -a "$LOG"
      return 0
    fi
  fi

  echo "[$(timestamp)] START $SAMPLE" | tee -a "$LOG"

  # if there is an input
  if [[ -s "$INFASTQ_GZ" ]]; then
    echo "[$(timestamp)] INFASTQ_GZ=$INFASTQ_GZ" | tee -a "$LOG"

  
    gzip -t "$INFASTQ_GZ" 2>>"$LOG" || {
      echo "[$(timestamp)] ERROR: gzip corrupted: $INFASTQ_GZ" | tee -a "$LOG"
      return 1
    }

    # create a temporary uncompressed FASTQ for smalt
    local TMPFASTQ="$OUTDIR/${SAMPLE}.R1.umitagged.fastq"
    cleanup_tmp() { rm -f "$TMPFASTQ"; }
    trap cleanup_tmp RETURN

    zcat "$INFASTQ_GZ" > "$TMPFASTQ"

    echo "[$(timestamp)] Running: smalt map -> samtools view/sort" | tee -a "$LOG"
    "$SMALT" map -n "$THREADS" -f samsoft "$IDX68" "$TMPFASTQ" 2>>"$LOG" \
      | "$SAMTOOLS" view -@ "$THREADS" -bS - 2>>"$LOG" \
      | "$SAMTOOLS" sort -@ "$THREADS" -o "$OUTBAM" - 2>>"$LOG"

  elif [[ -s "$INFASTQ" ]]; then
    echo "[$(timestamp)] INFASTQ=$INFASTQ" | tee -a "$LOG"

    "$SMALT" map -n "$THREADS" -f samsoft "$IDX68" "$INFASTQ" 2>>"$LOG" \
      | "$SAMTOOLS" view -@ "$THREADS" -bS - 2>>"$LOG" \
      | "$SAMTOOLS" sort -@ "$THREADS" -o "$OUTBAM" - 2>>"$LOG"

  else
    echo "[$(timestamp)] ERROR: missing input FASTQ for $SAMPLE" | tee -a "$LOG"
    return 1
  fi

  # sanity check: BAM exists and is not tiny
  if ! "$SAMTOOLS" quickcheck -v "$OUTBAM" 2>>"$LOG"; then
    echo "[$(timestamp)] ERROR: BAM failed quickcheck: $OUTBAM" | tee -a "$LOG"
    return 3
  fi

  # index + flagstat
  "$SAMTOOLS" index "$OUTBAM" 2>>"$LOG"
  "$SAMTOOLS" flagstat "$OUTBAM" > "$FLAGSTAT" 2>>"$LOG"

  # sanity: אם עדיין יצא tiny -> להתריע
  local sz2
  sz2=$(stat -c%s "$OUTBAM" 2>/dev/null || echo 0)
  echo "[$(timestamp)] DONE $SAMPLE | bam_size=$sz2" | tee -a "$LOG"

  if [[ "$sz2" -lt 1000000 ]]; then
    echo "[$(timestamp)] WARNING: BAM still tiny (<1MB). Check log: $LOG" | tee -a "$LOG"
    return 2
  fi

  return 0
}

export -f run_one timestamp
export SMALT IDX68 SAMTOOLS BASE UMI ALN LOGDIR THREADS

# ===== sample list =====
if [[ ! -d "$UMI" ]]; then
  echo "ERROR: UMI dir not found: $UMI" >&2
  exit 1
fi

samples=$(ls -1 "$UMI" | sort)

echo "[$(timestamp)] Found samples:"
printf "%s\n" $samples

echo "[$(timestamp)] Running with JOBS=$JOBS, THREADS=$THREADS"
printf "%s\n" $samples | xargs -P "$JOBS" -I{} bash -lc 'run_one "$@"' _ {}

echo "[$(timestamp)] All done."
