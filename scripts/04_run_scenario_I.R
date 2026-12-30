# ==============================================================================
# 04_run_scenario_I.R -- Scenario I: all markers, no association information
#   Rscript scripts/04_run_scenario_I.R [config/config_default.R]
# ==============================================================================
source("R/setup.R")
dat <- ga_brn_setup(commandArgs(trailingOnly = TRUE))
t0 <- Sys.time()
ga_brn_run(dat, cfg, scenario = "I")
cat("Scenario I finished in", round(difftime(Sys.time(), t0, units = "mins"), 1), "minutes\n")
