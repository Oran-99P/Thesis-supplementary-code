#!/usr/bin/env bash
# Purpose: align UMI-tagged single-end R1 reads to the TriTrypDB release 68
#   T. brucei TREU927 genome with SMALT, sort, index, and record flagstat.
# Inputs:  <DATASET_BASE>/01_UMI_tagged_fastq/<SAMPLE>/<SAMPLE>.R1.umitagged.fastq.gz
# Outputs: <DATASET_BASE>/02_smalt68_bam/<SAMPLE>/<SAMPLE>.sorted.bam(.bai)
#          <DATASET_BASE>/02_smalt68_bam/<SAMPLE>/<SAMPLE>.flagstat.txt
#          <DATASET_BASE>/logs/03_smalt_align/<SAMPLE>.log
# Dependencies: smalt 0.7.6, samtools 1.6
# Usage: ./03_smalt_align.sh <DATASET_BASE>
#
# Reference: TriTrypDB release 68 T. brucei TREU927 genome, SMALT index
# prefix /home/user/oranpo/Tbrucei/databases/SMALT/triTrypDB68 -- confirmed
# identical in both the December 2025 and February 2026 executed scripts.

set -euo pipefail

DATASET_BASE="${1:?Usage: $0 <DATASET_BASE>}"

SMALT=${SMALT:-/home/private/packages/smalt-0.7.6-bin/smalt_x86_64}
SAMTOOLS=${SAMTOOLS:-/home/private/packages/samtools-1.6/samtools}
SMALT_INDEX=${SMALT_INDEX:-/home/user/oranpo/Tbrucei/databases/SMALT/triTrypDB68}
JOBS=${JOBS:-5}
THREADS=${THREADS:-16}

UMI_DIR="$DATASET_BASE/01_UMI_tagged_fastq"
ALN_DIR="$DATASET_BASE/02_smalt68_bam"
LOG_DIR="$DATASET_BASE/logs/03_smalt_align"

[[ -x "$SMALT" ]] || { echo "ERROR: smalt not executable: $SMALT" >&2; exit 1; }
[[ -x "$SAMTOOLS" ]] || { echo "ERROR: samtools not executable: $SAMTOOLS" >&2; exit 1; }
[[ -f "${SMALT_INDEX}.sma" && -f "${SMALT_INDEX}.smi" ]] || {
  echo "ERROR: SMALT index not found at ${SMALT_INDEX}.sma/.smi" >&2; exit 1; }
[[ -d "$UMI_DIR" ]] || { echo "ERROR: UMI-tagged fastq directory not found: $UMI_DIR" >&2; exit 1; }

mkdir -p "$ALN_DIR" "$LOG_DIR"

timestamp() { date "+%Y-%m-%d %H:%M:%S"; }

run_one() {
  local sample="$1"
  local infastq_gz="$UMI_DIR/$sample/${sample}.R1.umitagged.fastq.gz"
  local outdir="$ALN_DIR/$sample"
  local outbam="$outdir/${sample}.sorted.bam"
  local flagstat="$outdir/${sample}.flagstat.txt"
  local log="$LOG_DIR/${sample}.smalt68.log"

  mkdir -p "$outdir"

  if [[ -s "$outbam" && -s "${outbam}.bai" ]]; then
    echo "[$(timestamp)] SKIP $sample (BAM+BAI already exist)" | tee -a "$log"
    return 0
  fi

  [[ -s "$infastq_gz" ]] || { echo "[$(timestamp)] ERROR: missing input fastq for $sample: $infastq_gz" | tee -a "$log"; return 1; }
  gzip -t "$infastq_gz" 2>>"$log" || { echo "[$(timestamp)] ERROR: corrupt gzip: $infastq_gz" | tee -a "$log"; return 1; }

  echo "[$(timestamp)] START $sample" | tee -a "$log"

  local tmpfastq="$outdir/${sample}.R1.umitagged.fastq"
  trap 'rm -f "'"$tmpfastq"'"' RETURN
  zcat "$infastq_gz" > "$tmpfastq"

  "$SMALT" map -n "$THREADS" -f samsoft "$SMALT_INDEX" "$tmpfastq" 2>>"$log" \
    | "$SAMTOOLS" view -@ "$THREADS" -bS - 2>>"$log" \
    | "$SAMTOOLS" sort -@ "$THREADS" -o "$outbam" - 2>>"$log"

  "$SAMTOOLS" quickcheck -v "$outbam" 2>>"$log" || { echo "[$(timestamp)] ERROR: BAM failed quickcheck: $outbam" | tee -a "$log"; return 1; }
  "$SAMTOOLS" index "$outbam" 2>>"$log"
  "$SAMTOOLS" flagstat "$outbam" > "$flagstat" 2>>"$log"

  echo "[$(timestamp)] DONE $sample" | tee -a "$log"
}

export -f run_one timestamp
export SMALT SAMTOOLS SMALT_INDEX UMI_DIR ALN_DIR LOG_DIR THREADS

samples=$(find "$UMI_DIR" -mindepth 1 -maxdepth 1 -type d -printf '%f\n' | sort)
[[ -n "$samples" ]] || { echo "ERROR: no samples found under $UMI_DIR" >&2; exit 1; }

echo "[$(timestamp)] Running with JOBS=$JOBS, THREADS=$THREADS per job"
printf '%s\n' "$samples" | xargs -P "$JOBS" -I{} bash -c 'run_one "$@"' _ {}

echo "[$(timestamp)] All done."
