# Purpose: Run the life-stage annotation and marker enrichment of the BSF
#   overlap groups end to end (scripts 01-05).
# Usage: cd scripts && /usr/bin/Rscript run_all.R

source("00_config.R")
for (s in c("01_load_and_validate.R", "02_annotate_overlap_workbooks.R", "03_define_groups.R",
            "04_enrichment.R", "05_master_workbook.R")) {
  cat("\n########", s, "########\n")
  source(s, local = new.env())
}
