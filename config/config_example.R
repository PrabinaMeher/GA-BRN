# ==============================================================================
# config_example.R -- the small bundled test data set
#
# Runs the whole pipeline end to end in a few minutes on a laptop, so that the
# code can be checked before the full analysis is launched. The numbers it
# produces are NOT the results of the paper: the example data are simulated.
# ==============================================================================

source("config/config_default.R")   # start from the published settings

cfg$pheno_file <- "data/example/pheno_example.txt"
cfg$geno_file  <- "data/example/geno_example.txt"
cfg$map_file   <- "data/example/map_example.txt"

cfg$gwas_backend <- "glm_pc"   # no GAPIT needed
cfg$n_rep        <- 5
cfg$densities    <- c(200, 500)
cfg$nIter        <- 2000
cfg$burnIn       <- 500
cfg$thin         <- 5
cfg$models       <- c("Line", "M1", "M2", "M3")

cfg$results_dir  <- "results/example"
cfg$figures_dir  <- "figures/example"
