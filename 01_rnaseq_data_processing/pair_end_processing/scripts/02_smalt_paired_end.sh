#!/usr/bin/env bash
# Purpose: paired-end SMALT alignment of the Bar-Ilan Grumpy KO and
#   2913Cas9 control libraries to the TriTrypDB release 68 T. brucei
#   TREU927 genome, followed by sort, index, flagstat, and a spliced-read
#   (CIGAR N) sanity count.
# Inputs:  <SEQ_DIR>/<SAMPLE>_R1_001.fastq.gz + _R2_001.fastq.gz (or the
#          equivalent bare *_R1/_R2.fastq.gz pattern) -- SEQ_DIR is expected
#          to contain only the relevant samples (e.g. via symlinks), not an
#          entire mixed sequencing-run directory.
# Outputs: <OUT_DIR>/<SAMPLE>.sorted.bam(.bai), <SAMPLE>.flagstat.txt,
#          <SAMPLE>.N_in_CIGAR.txt, <OUT_DIR>/smalt_v68.runlog.txt
# Dependencies: smalt 0.7.6, samtools 1.6
# Usage: ./02_smalt_paired_end.sh <SEQ_DIR> <OUT_DIR>
#
# Reference: TriTrypDB release 68 T. brucei TREU927 genome, confirmed from
# the executed run's own log (smalt_v68.runlog.txt) -- not release 64.

set -euo pipefail

echo "[$(date)] === SMALT paired-end run started (TriTrypDB v68) ==="

SAMTOOLS=${SAMTOOLS:-/home/private/packages/samtools-1.6/samtools}
SMALT=${SMALT:-/home/private/packages/smalt-0.7.6-bin/smalt_x86_64}
REF=${REF:-/home/user/oranpo/Tbrucei/genome/TriTrypDB-68_TbruceiTREU927_Genome.fasta}
SMALT_INDEX=${SMALT_INDEX:-/home/user/oranpo/Tbrucei/databases/SMALT/triTrypDB68}

SEQ_DIR="${1:?Usage: $0 <SEQ_DIR> <OUT_DIR>}"
OUT_DIR="${2:?Usage: $0 <SEQ_DIR> <OUT_DIR>}"

[[ -x "$SMALT" ]] || { echo "ERROR: smalt not executable: $SMALT" >&2; exit 1; }
[[ -x "$SAMTOOLS" ]] || { echo "ERROR: samtools not executable: $SAMTOOLS" >&2; exit 1; }
[[ -f "${SMALT_INDEX}.sma" && -f "${SMALT_INDEX}.smi" ]] || {
  echo "ERROR: SMALT index not found at ${SMALT_INDEX}.sma/.smi" >&2; exit 1; }
[[ -d "$SEQ_DIR" ]] || { echo "ERROR: sequence directory not found: $SEQ_DIR" >&2; exit 1; }

mkdir -p "$OUT_DIR"
log="$OUT_DIR/smalt_v68.runlog.txt"

{
  echo "[$(date)] SEQ_DIR=$SEQ_DIR"
  echo "[$(date)] OUT_DIR=$OUT_DIR"
  echo "[$(date)] REF=$REF"
  echo "[$(date)] SMALT_INDEX=$SMALT_INDEX"
  "$SMALT" version || true
  "$SAMTOOLS" --version | head -n 2 || true
} | tee -a "$log"

mapfile -t r1_files < <(
  { find -L "$SEQ_DIR" -maxdepth 1 -name '*_R1_001.fastq.gz' -print;
    find -L "$SEQ_DIR" -maxdepth 1 -name '*_R1.fastq.gz'     -print; } | sort -u
)
echo "[$(date)] Detected ${#r1_files[@]} R1 files" | tee -a "$log"
[[ ${#r1_files[@]} -gt 0 ]] || { echo "ERROR: no R1 files found in $SEQ_DIR" >&2; exit 1; }

for r1 in "${r1_files[@]}"; do
  base=$(basename "$r1")
  if [[ "$base" == *_R1_001.fastq.gz ]]; then
    sample="${base%_R1_001.fastq.gz}"
    r2="${SEQ_DIR}/${sample}_R2_001.fastq.gz"
  else
    sample="${base%_R1.fastq.gz}"
    r2="${SEQ_DIR}/${sample}_R2.fastq.gz"
  fi

  [[ -e "$r2" ]] || { echo "[$(date)] WARNING: missing R2 for $sample" | tee -a "$log"; continue; }

  if [[ -f "${OUT_DIR}/${sample}.sorted.bam" && -f "${OUT_DIR}/${sample}.sorted.bam.bai" ]]; then
    echo "[$(date)] SKIP $sample (BAM+BAI already exist)" | tee -a "$log"
    continue
  fi

  echo "[$(date)] Mapping $sample ..." | tee -a "$log"
  "$SMALT" map -f sam -n 12 -y 0.8 -r 1 -i 1000 \
    -o "${OUT_DIR}/${sample}.sam" "$SMALT_INDEX" "$r1" "$r2" \
    2>&1 | tee -a "$log"

  echo "[$(date)] Sorting + indexing $sample ..." | tee -a "$log"
  "$SAMTOOLS" view -bS "${OUT_DIR}/${sample}.sam" \
    | "$SAMTOOLS" sort -@8 -m 2G -T "${OUT_DIR}/${sample}.tmp" -o "${OUT_DIR}/${sample}.sorted.bam" - \
    2>&1 | tee -a "$log"
  "$SAMTOOLS" index "${OUT_DIR}/${sample}.sorted.bam" 2>&1 | tee -a "$log"
  rm -f "${OUT_DIR}/${sample}.sam" "${OUT_DIR}/${sample}.tmp"*

  "$SAMTOOLS" flagstat "${OUT_DIR}/${sample}.sorted.bam" > "${OUT_DIR}/${sample}.flagstat.txt"

  if [[ $("$SAMTOOLS" view -c -f 1 "${OUT_DIR}/${sample}.sorted.bam") -eq 0 ]]; then
    echo "[$(date)] ERROR: no paired-in-sequencing reads flagged in ${sample}.sorted.bam" | tee -a "$log"
    exit 1
  fi

  "$SAMTOOLS" view -@4 "${OUT_DIR}/${sample}.sorted.bam" \
    | awk '{print $6}' | grep -c "N" \
    > "${OUT_DIR}/${sample}.N_in_CIGAR.txt" || true

  echo "[$(date)] Done $sample" | tee -a "$log"
done

echo "[$(date)] === SMALT paired-end run finished (TriTrypDB v68) ===" | tee -a "$log"
