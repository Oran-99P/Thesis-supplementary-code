#!/usr/bin/env bash
# Rerun the corrected-ID GO pipeline end to end (03_go_enrichment_v3_fullID).
# Requires R 4.6.1 at /usr/bin/Rscript, topGO 2.64.0 and GO.db 3.19.1 on GO_R_LIBS (see README.md).
#   GO_R_LIBS=/path/to/GO.db_3.19.1_lib:/path/to/topGO_lib bash scripts/run_all.sh
set -euo pipefail
cd "$(dirname "$0")/.."
: "${GO_R_LIBS:?Set GO_R_LIBS to the library containing GO.db 3.19.1 (first) and topGO}"
export GO_R_LIBS
mkdir -p logs

# 1. GO enrichment, one process per comparison (24 workbooks, ~30 s on 12 cores)
for c in "BSF/OE vs WT" "BSF/M15 vs WT" "BSF/M16 vs WT" "BSF/M17 vs WT" "BSF/M15 vs OE" "BSF/M16 vs OE" "BSF/M17 vs OE" \
         "PCF/OE vs WT" "PCF/M15 vs WT" "PCF/M16 vs WT" "PCF/M17 vs WT" "PCF/KO vs 2913Cas9/BIU"; do
  tag=$(echo "$c" | tr ' /' '__')
  GO_ONLY="^${c}/[^/]+$" /usr/bin/Rscript scripts/GOEnrichment_for_all_Grumpy_fullID.R > "logs/GOEnrichment_${tag}.log" 2>&1 &
done
wait
if grep -L "ALL DONE" logs/GOEnrichment_*.log | grep -q .; then echo "GO enrichment failed; see logs/" >&2; exit 1; fi

# 2. Figures and audit tables (Figures_GO/)
/usr/bin/Rscript scripts/GO_figures_fullID.R > logs/GO_figures_fullID.log 2>&1

# 3. Effect of the ID correction vs 03_go_enrichment_v2
/usr/bin/Rscript scripts/compare_v2_vs_fullID.R > logs/compare_v2_vs_fullID.log 2>&1

# 4. Follow-ups
/usr/bin/Rscript BSF_GO_followup/BSF_GO_followup.R > /dev/null
/usr/bin/Rscript PCF_GO_followup/PCF_GO_followup.R > /dev/null
echo "Done."
