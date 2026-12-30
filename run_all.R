# ==============================================================================
# run_all.R -- the whole analysis, in order
#   Rscript run_all.R                       # the published settings
#   Rscript run_all.R config/config_example.R   # the small bundled example
# ==============================================================================
args <- commandArgs(trailingOnly = TRUE)
config_file <- if (length(args) >= 1) args[1] else "config/config_default.R"
steps <- c("scripts/02_qc_and_structure.R",
           "scripts/03_gwas_full_data.R",
           "scripts/04_run_scenario_I.R",
           "scripts/05_run_scenario_II.R",
           "scripts/06_run_scenario_III.R",
           "scripts/07_summarise_metrics.R",
           "scripts/08_figures.R")
for (s in steps) {
  cat("\n==============================================================\n")
  cat("==  ", s, "\n")
  cat("==============================================================\n")
  status <- system2("Rscript", c(s, config_file))
  if (status != 0) stop("Step failed: ", s)
}
cat("\nAll steps finished.\n")
