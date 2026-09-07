#!/usr/bin/env bash
# Purpose: extract the 8 bp UMI from the 5' end of R1 and append it to the
#   read name, producing a single-end R1 fastq for alignment; R2 is written
#   out only as an unused passthrough file. See the workflow README for a
#   note on how the 8 bp pattern was confirmed.
# Input:   <DATASET_BASE>/00_raw_fastq/<SAMPLE>/<SAMPLE>.R1.fastq.gz (+ .R2.fastq.gz)
# Output:  <DATASET_BASE>/01_UMI_tagged_fastq/<SAMPLE>/<SAMPLE>.R1.umitagged.fastq.gz
#          <DATASET_BASE>/01_UMI_tagged_fastq/<SAMPLE>/<SAMPLE>.R2.passthrough.fastq.gz
#          <DATASET_BASE>/logs/02_umi_extract/<SAMPLE>.log
# Required software: umi_tools
# Usage: ./02_umi_extract.sh <DATASET_BASE> [SAMPLE ...]
#   If no SAMPLE arguments are given, every subdirectory of 00_raw_fastq is processed.

set -euo pipefail

DATASET_BASE="${1:?Usage: $0 <DATASET_BASE> [SAMPLE ...]}"
shift || true

UMI_TOOLS=${UMI_TOOLS:-umi_tools}
THREADS=${THREADS:-4}
BC_PATTERN="NNNNNNNN"

RAW="$DATASET_BASE/00_raw_fastq"
OUT="$DATASET_BASE/01_UMI_tagged_fastq"
LOG="$DATASET_BASE/logs/02_umi_extract"

command -v "$UMI_TOOLS" >/dev/null 2>&1 || { echo "ERROR: umi_tools not found on PATH" >&2; exit 1; }
[[ -d "$RAW" ]] || { echo "ERROR: raw fastq directory not found: $RAW" >&2; exit 1; }

mkdir -p "$OUT" "$LOG"

if [[ $# -eq 0 ]]; then
  mapfile -t SAMPLES < <(find "$RAW" -mindepth 1 -maxdepth 1 -type d -printf '%f\n' | sort)
else
  SAMPLES=("$@")
fi
[[ ${#SAMPLES[@]} -gt 0 ]] || { echo "ERROR: no samples found under $RAW" >&2; exit 1; }

run_one() {
  local sample="$1"
  local r1="$RAW/$sample/${sample}.R1.fastq.gz"
  local r2="$RAW/$sample/${sample}.R2.fastq.gz"
  local outdir="$OUT/$sample"

  [[ -s "$r1" ]] || { echo "ERROR: missing R1 for $sample: $r1" >&2; return 1; }
  [[ -s "$r2" ]] || { echo "ERROR: missing R2 for $sample: $r2" >&2; return 1; }
  gzip -t "$r1" || { echo "ERROR: corrupt gzip: $r1" >&2; return 1; }
  gzip -t "$r2" || { echo "ERROR: corrupt gzip: $r2" >&2; return 1; }

  mkdir -p "$outdir"
  echo "START $sample"

  "$UMI_TOOLS" extract \
    --bc-pattern="$BC_PATTERN" \
    --stdin="$r1" \
    --stdout="$outdir/${sample}.R1.umitagged.fastq.gz" \
    --read2-in="$r2" \
    --read2-out="$outdir/${sample}.R2.passthrough.fastq.gz" \
    --log="$LOG/$sample.log"

  echo "DONE $sample"
}

export -f run_one
export RAW OUT LOG UMI_TOOLS BC_PATTERN

printf '%s\n' "${SAMPLES[@]}" | xargs -I{} -P "$THREADS" bash -c 'run_one "$@"' _ {}
