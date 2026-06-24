#!/usr/bin/env bash
set -euo pipefail

BASE=/home/user/oranpo/Tbrucei/databases/Grumpy/Sequencing_WIS_10Feb2026

RAW=$BASE/00_raw_fastq
OUT=$BASE/01_UMI_tagged_fastq
LOG=$BASE/logs/01_umi_extract

mkdir -p "$OUT" "$LOG"

THREADS=4

run_one() {

  S=$1

  R1=$RAW/$S/${S}.R1.fastq.gz
  R2=$RAW/$S/${S}.R2.fastq.gz

  OUTDIR=$OUT/$S
  mkdir -p "$OUTDIR"

  echo "START $S"

  umi_tools extract \
    --bc-pattern=NNNNNNNN \
    --stdin="$R1" \
    --stdout="$OUTDIR/${S}.R1.umitagged.fastq.gz" \
    --read2-in="$R2" \
    --read2-out="$OUTDIR/${S}.R2.passthrough.fastq.gz" \
    --log="$LOG/$S.log"

  echo "DONE $S"
}

export -f run_one
export BASE RAW OUT LOG

printf "%s\n" \
BS_Grum_M15_R1 \
BS_Grum_M16_R1 \
BS_Grum_M17_R1 \
BS_Grum_OE_R1 \
BS_PS_PAD1_R1 \
| xargs -I{} -P $THREADS bash -c 'run_one "$@"' _ {}
