# Purpose: Run the Briggs et al. (2021) life-stage marker DB build,
#   BSF enrichment, and figures in order.
# Usage: cd scripts && /usr/bin/Rscript run_all.R

source("00_config_and_utils.R")
for (s in c("01_build_Briggs2021_marker_DB.R",
            "02_hypergeometric_enrichment_BSF.R",
            "03_plot_enrichment.R")) {
  cat("\n########", s, "########\n")
  source(s, local = new.env())
}
