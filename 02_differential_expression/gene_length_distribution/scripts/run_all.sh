#!/usr/bin/env bash
# Gene-length distribution of DE vs Non-DE genes for all PCF/BSF DESeq2 comparisons.
# Usage: bash scripts/run_all.sh        (~30 s; comparisons run in parallel, GLD_WORKERS=12)
# Paths can be overridden via GLD_DE_DIR, GLD_GFF, GLD_OUTDIR (see config.py).
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-/usr/bin/python3}
for s in 01_extract_annotation_lengths.py 02_run_comparisons.py 03_overview.py \
         04_validate_against_KO_analysis.py 05_validate_outputs.py; do
  echo "== $s"; "$PY" "$s"
done
