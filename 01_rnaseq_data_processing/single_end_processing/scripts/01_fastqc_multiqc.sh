#!/usr/bin/env bash
# Purpose: run FastQC on every fastq.gz file found under a raw-data
#   directory, then aggregate the results with MultiQC.
# Input:   <RAW_FASTQ_DIR> -- searched recursively for *.fastq.gz. Point
#          this at a directory (or a staging directory of symlinks)
#          containing only the thesis-relevant sample fastq files; this
#          script does not itself filter by sample name.
# Output:  <QC_OUTPUT_DIR>/fastqc/*_fastqc.{html,zip}
#          <QC_OUTPUT_DIR>/multiqc/ (MultiQC report + data directory)
#          <QC_OUTPUT_DIR>/fastqc.log, <QC_OUTPUT_DIR>/multiqc.log
# Required software: FastQC 0.12.1 (Java), MultiQC
# Usage: ./01_fastqc_multiqc.sh <RAW_FASTQ_DIR> <QC_OUTPUT_DIR>

set -euo pipefail

RAW_FASTQ_DIR="${1:?Usage: $0 <RAW_FASTQ_DIR> <QC_OUTPUT_DIR>}"
QC_OUTPUT_DIR="${2:?Usage: $0 <RAW_FASTQ_DIR> <QC_OUTPUT_DIR>}"

FASTQC_HOME=${FASTQC_HOME:-/home/user/oranpo/packages/FastQC-0.12.1/FastQC}
THREADS=${THREADS:-12}

[[ -d "$RAW_FASTQ_DIR" ]] || { echo "ERROR: raw fastq directory not found: $RAW_FASTQ_DIR" >&2; exit 1; }
[[ -d "$FASTQC_HOME" ]] || { echo "ERROR: FastQC installation not found: $FASTQC_HOME" >&2; exit 1; }

mapfile -t FASTQ_FILES < <(find -L "$RAW_FASTQ_DIR" -iname "*.fastq.gz" | sort)
[[ ${#FASTQ_FILES[@]} -gt 0 ]] || { echo "ERROR: no .fastq.gz files found under $RAW_FASTQ_DIR" >&2; exit 1; }

echo "Found ${#FASTQ_FILES[@]} fastq.gz files under $RAW_FASTQ_DIR:"
printf '  %s\n' "${FASTQ_FILES[@]}"

FASTQC_DIR="$QC_OUTPUT_DIR/fastqc"
MULTIQC_DIR="$QC_OUTPUT_DIR/multiqc"
mkdir -p "$FASTQC_DIR" "$MULTIQC_DIR"

FASTQC_LOG="$QC_OUTPUT_DIR/fastqc.log"
MULTIQC_LOG="$QC_OUTPUT_DIR/multiqc.log"

# Skip files whose FastQC output already exists (do not rerun completed files).
TO_RUN=()
for f in "${FASTQ_FILES[@]}"; do
  base=$(basename "$f" .fastq.gz)
  if [[ -s "$FASTQC_DIR/${base}_fastqc.zip" && -s "$FASTQC_DIR/${base}_fastqc.html" ]]; then
    echo "SKIP (already done): $f"
  else
    TO_RUN+=("$f")
  fi
done

if [[ ${#TO_RUN[@]} -gt 0 ]]; then
  echo "Running FastQC on ${#TO_RUN[@]} file(s), $THREADS at a time ..." | tee "$FASTQC_LOG"
  # NOTE: invoking FastQCApplication directly (the official `fastqc` Perl
  # launcher can't run in this environment -- FindBin module missing) means
  # --outdir as a plain CLI arg is NOT honored: the real launcher normally
  # translates it into the -Dfastqc.output_dir system property before
  # exec'ing java, and FastQCApplication itself only reads that property,
  # silently defaulting to writing output beside each input file otherwise.
  printf '%s\n' "${TO_RUN[@]}" | xargs -P "$THREADS" -I{} \
    java -Xmx2g -Djava.awt.headless=true -Dfastqc.output_dir="$FASTQC_DIR" \
      -cp "$FASTQC_HOME:$FASTQC_HOME/htsjdk.jar:$FASTQC_HOME/jbzip2-0.9.jar:$FASTQC_HOME/cisd-jhdf5.jar" \
      uk.ac.babraham.FastQC.FastQCApplication \
      {} >> "$FASTQC_LOG" 2>&1
else
  echo "All FastQC outputs already present; nothing to run." | tee "$FASTQC_LOG"
fi

# Locate a working MultiQC: PATH, then the known local install, then the
# interpreter confirmed in this environment to actually have the module.
run_multiqc() {
  if command -v multiqc >/dev/null 2>&1 && multiqc --version >/dev/null 2>&1; then
    multiqc "$@"
    return
  fi
  if [[ -x /home/user/oranpo/.local/bin/multiqc ]] && /home/user/oranpo/.local/bin/multiqc --version >/dev/null 2>&1; then
    /home/user/oranpo/.local/bin/multiqc "$@"
    return
  fi
  if [[ -x /home/private/packages/Anaconda3/bin/python3.9 ]]; then
    /home/private/packages/Anaconda3/bin/python3.9 -m multiqc "$@"
    return
  fi
  echo "ERROR: no working multiqc executable found" >&2
  exit 1
}

echo "Running MultiQC on $FASTQC_DIR ..." | tee "$MULTIQC_LOG"
run_multiqc "$FASTQC_DIR" -o "$MULTIQC_DIR" >> "$MULTIQC_LOG" 2>&1

echo "Done. FastQC: $FASTQC_DIR ; MultiQC: $MULTIQC_DIR"
