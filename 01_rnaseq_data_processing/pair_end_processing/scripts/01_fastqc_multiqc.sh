#!/usr/bin/env bash
# Purpose: run FastQC on paired-end raw fastq files, then aggregate with
#   MultiQC.
# Inputs:  <SEQ_DIR>/*.fastq.gz (a full sequencing-run directory; contains
#          additional, unrelated samples alongside the Grumpy KO or
#          2913Cas9 control files -- see README.md)
# Outputs: <QC_DIR>/*_fastqc.{html,zip}, <QC_DIR>/multiqc_report*.html + multiqc_data/
# Dependencies: FastQC 0.12.1 (Java), MultiQC
# Usage: ./01_fastqc_multiqc.sh <SEQ_DIR> <QC_DIR>
#
# As actually run, this covered every sample in the sequencing batch, not
# only the 4 Grumpy-relevant fastq files -- reproduced here as executed.
# Only the FastQC output for the 4 relevant samples per batch is copied into
# qc_reports/ in this organized workflow (see manifests/).

set -euo pipefail

SEQ_DIR="${1:?Usage: $0 <SEQ_DIR> <QC_DIR>}"
QC_DIR="${2:?Usage: $0 <SEQ_DIR> <QC_DIR>}"

FASTQC_HOME=${FASTQC_HOME:?Set FASTQC_HOME to the FastQC installation directory}
THREADS=${THREADS:-12}

[[ -d "$SEQ_DIR" ]] || { echo "ERROR: sequencing directory not found: $SEQ_DIR" >&2; exit 1; }
[[ -d "$FASTQC_HOME" ]] || { echo "ERROR: FastQC installation not found: $FASTQC_HOME" >&2; exit 1; }
command -v multiqc >/dev/null 2>&1 || { echo "ERROR: multiqc not found on PATH" >&2; exit 1; }

mkdir -p "$QC_DIR"

java -Xmx2g \
  -cp "$FASTQC_HOME:$FASTQC_HOME/htsjdk.jar:$FASTQC_HOME/jbzip2-0.9.jar:$FASTQC_HOME/cisd-jhdf5.jar" \
  uk.ac.babraham.FastQC.FastQCApplication \
  --outdir "$QC_DIR" \
  --threads "$THREADS" \
  "$SEQ_DIR"/*.fastq.gz

multiqc "$QC_DIR" -o "$QC_DIR"
