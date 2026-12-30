# ==============================================================================
# config_default.R -- the published GA-BRN analysis
#
# Copy this file, change what you need and point the run scripts at the copy:
#   Rscript scripts/04_run_scenario_I.R config/my_config.R
# ==============================================================================

cfg <- list(

  # ---- input files --------------------------------------------------------
  pheno_file = "data/Pheno_rAUDPC_BLUEs.txt",   # Genotype, Environment, rAUDPC
  geno_file  = "data/Genotype_matched_cleaned.txt",
  map_file   = "data/SNP_map_matched.txt",
  trait      = "rAUDPC",

  # ---- marker quality control --------------------------------------------
  maf_min         = 0.05,
  marker_call_min = 0.80,
  line_call_min   = 0.80,

  # ---- cross-validation ---------------------------------------------------
  schemes       = c("CV1", "CV2"),  # CV1 = untested lines, CV2 = sparse testing
  test_fraction = 0.10,
  n_rep         = 100,
  seed_base     = 0L,               # replicate j uses set.seed(seed_base + j)

  # ---- association scan ---------------------------------------------------
  gwas_backend = "blink",   # "blink" (published; needs GAPIT) | "glm_pc" | "none"
  gwas_n_pc    = 3,
  top_k        = 10,        # peak markers taken as the GWAS output
  one_peak_per_chromosome = FALSE,

  # ---- marker densities for Scenarios II and III --------------------------
  # Scenario II uses `density` markers after the peaks are removed; Scenario III
  # uses density + top_k markers, which reproduces the 510 / 1010 / 2010 / 3010 /
  # 5010 sets of the paper.
  densities = c(500, 1000, 2000, 3000, 5000),

  # ---- models -------------------------------------------------------------
  # M1 main effects, M2 + additive x environment, M3 + additive x additive
  models = c("M1", "M2", "M3"),

  # ---- Gibbs sampler ------------------------------------------------------
  nIter  = 12000,   # the published runs used 1000 with a burn-in of 100, which
  burnIn = 2000,    # is too short to trust; see README "MCMC length"
  thin   = 5,

  # ---- metrics ------------------------------------------------------------
  ndcg_k        = 10,
  ndcg_baseline = TRUE,   # expected NDCG@k of a random ranking, for reference

  # ---- computation --------------------------------------------------------
  fast_eigen  = TRUE,   # analytic eigendecomposition for balanced data
  ridge       = 1e-6,
  use_rrblup  = TRUE,
  n_cores     = 1,      # replicates are run in parallel when > 1 (Unix only)

  # ---- output -------------------------------------------------------------
  results_dir      = "results",
  save_predictions = TRUE,
  save_markers     = TRUE
)
