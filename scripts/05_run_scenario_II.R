# ==============================================================================
# 05_run_scenario_II.R -- Scenario II: peak markers as fixed effects,
# relationship matrix from the next `density` markers of the ranking
#   Rscript scripts/05_run_scenario_II.R [config/config_default.R]
# ==============================================================================
source("R/setup.R")
dat <- ga_brn_setup(commandArgs(trailingOnly = TRUE))
t0 <- Sys.time()
ga_brn_run(dat, cfg, scenario = "II")
cat("Scenario II finished in", round(difftime(Sys.time(), t0, units = "mins"), 1), "minutes\n")
