# ==============================================================================
# 06_run_scenario_III.R -- Scenario III: peak markers kept inside the
# relationship matrix, no fixed marker effects
#   Rscript scripts/06_run_scenario_III.R [config/config_default.R]
# ==============================================================================
source("R/setup.R")
dat <- ga_brn_setup(commandArgs(trailingOnly = TRUE))
t0 <- Sys.time()
ga_brn_run(dat, cfg, scenario = "III")
cat("Scenario III finished in", round(difftime(Sys.time(), t0, units = "mins"), 1), "minutes\n")
