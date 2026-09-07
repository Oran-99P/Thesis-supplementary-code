#!/usr/bin/env bash
set -euo pipefail

SAMTOOLS=/home/private/packages/samtools-1.6/samtools
BEDTOOLS=/private/bin/bedtools   # משתמשים ישירות ב-bedtools tag

BASE=/home/user/oranpo/Tbrucei/databases/Grumpy/Sequencing_WIS_10Feb2026
BAMBASE=$BASE/02_smalt68_bam
TAGDIR=$BASE/03_tag_list_with_tagbam
LOGDIR=$TAGDIR/logs
mkdir -p "$TAGDIR" "$LOGDIR"

ANN=/home/user/tirza/OneDrive/Biomics_Backup/Michaeli/Annot_v9
rrna="$ANN/rRNA_v9.bed"
snos="$ANN/snos_v9.bed"
mtRNA="$ANN/TB_mtRNA.bed"
CDS="$ANN/cds_v9_w_pseudo_corrected.bed"
five="$ANN/5p_UTR_v9.bed"
three="$ANN/3p_UTR_v9_names.bed"
tRNA="$ANN/tRNA_v9.bed"
misc="$ANN/misc_RNA_v9.bed"
usnrna="$ANN/UsnRNA_v9.bed"
other="$ANN/Tb_sRNA_todate.bed"

MAXJOBS=20
i=0

echo "[$(date)] Starting bedtools tag (pipe mode)"

# sanity checks (robust)
[[ -x "$BEDTOOLS" ]] || { echo "ERROR: bedtools not executable: $BEDTOOLS" >&2; exit 1; }
"$BEDTOOLS" --version >/dev/null 2>&1 || { echo "ERROR: bedtools not runnable: $BEDTOOLS" >&2; exit 1; }

[[ -x "$SAMTOOLS" ]] || { echo "ERROR: samtools not executable: $SAMTOOLS" >&2; exit 1; }
"$SAMTOOLS" --version >/dev/null 2>&1 || { echo "ERROR: samtools not runnable: $SAMTOOLS" >&2; exit 1; }

for d in "$BAMBASE"/*; do
  [[ -d "$d" ]] || continue

  S=$(basename "$d")
  BAM="$d/$S.sorted.bam"
  OUT="$TAGDIR/$S.tagged.list"
  TMP="$TAGDIR/$S.tagged.list.tmp.$$"
  LOG="$LOGDIR/$S.tagging.log"

  [[ -s "$BAM" ]] || { echo "Skip (no BAM): $S"; continue; }
  [[ -s "$OUT" ]] && { echo "Skip: $S"; continue; }

  echo "Queue: $S"

  (
    echo "[$(date)] Tagging $S" > "$LOG"

    "$BEDTOOLS" tag -i "$BAM" \
      -files "$rrna" "$snos" "$mtRNA" "$CDS" "$three" "$five" "$tRNA" "$misc" "$usnrna" "$other" \
      -labels rRNA sno mtRNA cds 3pUTR 5pUTR tRNA misc UsnRNA other_sRNA \
    | "$SAMTOOLS" view \
    | grep -o -E "YB:\S+" \
    | sort | uniq -c \
    > "$TMP"

    mv -f "$TMP" "$OUT"

    if ! grep -q 'YB:Z:cds' "$OUT"; then
      echo "WARNING: no cds tag (may be OK if few reads overlap CDS)" >> "$LOG"
    fi

    echo "[$(date)] Done $S" >> "$LOG"
  ) &

  i=$((i+1))
  (( i % MAXJOBS == 0 )) && wait || true
done

wait
echo "[$(date)] All tagging jobs finished."