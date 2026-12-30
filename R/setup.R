# ==============================================================================
# setup.R -- load the configuration, the library files and the data
#
# Every run script starts with:
#   source("R/setup.R"); dat <- ga_brn_setup(commandArgs(trailingOnly = TRUE))
# ==============================================================================

ga_brn_load_code <- function(root = ".") {
  for (f in c("utils_io.R", "utils_genomics.R", "utils_metrics.R", "utils_cv.R",
              "utils_gwas.R", "utils_kernels.R", "run_scenario.R")) {
    source(file.path(root, "R", f), local = FALSE)
  }
  invisible(TRUE)
}

#' Load configuration and data
#'
#' @param args command-line arguments; the first is the configuration file and
#'   defaults to config/config_default.R
ga_brn_setup <- function(args = character(0), root = ".") {
  config_file <- if (length(args) >= 1 && nzchar(args[1])) args[1] else
    file.path(root, "config/config_default.R")
  if (!file.exists(config_file)) stop("Configuration file not found: ", config_file)
  message("Configuration: ", config_file)
  source(config_file, local = FALSE)
  if (!exists("cfg")) stop("The configuration file must define an object called cfg.")
  ga_brn_load_code(root)

  if (!requireNamespace("BGLR", quietly = TRUE)) {
    stop("BGLR is required. Run: Rscript scripts/00_install_dependencies.R")
  }

  Y  <- read_phenotypes(cfg$pheno_file, trait = cfg$trait)
  M  <- read_genotypes(cfg$geno_file)
  GM <- read_map(cfg$map_file)

  message("Marker quality control:")
  q <- qc_markers(M, maf_min = cfg$maf_min,
                  marker_call_min = cfg$marker_call_min,
                  line_call_min = cfg$line_call_min)
  dat <- align_data(Y, q$M, GM, trait = cfg$trait)

  ensure_dir(cfg$results_dir)
  utils::write.csv(q$cascade, file.path(cfg$results_dir, "marker_qc_cascade.csv"),
                   row.names = FALSE)
  utils::write.csv(dat$report, file.path(cfg$results_dir, "data_alignment_report.csv"),
                   row.names = FALSE)
  print(dat$report, row.names = FALSE)

  assign("cfg", cfg, envir = .GlobalEnv)
  dat
}

#' Run a scenario, in parallel over replicates when cfg$n_cores > 1
#'
#' Parallel runs write one metrics file per worker, which
#' scripts/07_summarise_metrics.R reads together with the serial files.
ga_brn_run <- function(dat, cfg, scenario, overwrite = FALSE) {
  if (isTRUE(cfg$n_cores > 1) && .Platform$OS.type == "unix") {
    reps <- seq_len(cfg$n_rep)
    chunks <- split(reps, cut(seq_along(reps), cfg$n_cores, labels = FALSE))
    parallel::mclapply(seq_along(chunks), function(i) {
      cfg_i <- cfg
      cfg_i$results_dir <- file.path(cfg$results_dir, sprintf("part_%02d", i))
      run_scenario_subset(dat, cfg_i, scenario, chunks[[i]], overwrite = overwrite)
    }, mc.cores = cfg$n_cores)
    invisible(cfg$results_dir)
  } else {
    run_scenario(dat, cfg, scenario, out_dir = cfg$results_dir, overwrite = overwrite)
  }
}

#' Run only the listed replicates of a scenario (used by the parallel path)
run_scenario_subset <- function(dat, cfg, scenario, reps, overwrite = FALSE) {
  cfg_sub <- cfg
  out_dir <- cfg$results_dir
  ensure_dir(out_dir)
  f_metrics <- file.path(out_dir, sprintf("metrics_scenario_%s.csv", scenario))
  f_preds   <- file.path(out_dir, sprintf("predictions_scenario_%s.csv", scenario))
  f_markers <- file.path(out_dir, sprintf("markers_scenario_%s.csv", scenario))
  if (overwrite) unlink(c(f_metrics, f_preds, f_markers))
  densities <- if (scenario == "I") NA_integer_ else cfg$densities
  for (scheme in cfg$schemes) for (density in densities) for (rep_id in reps) {
    res <- run_replicate(dat, cfg_sub, scenario = scenario,
                         density = if (is.na(density)) ncol(dat$M) else density,
                         rep_id = rep_id, scheme = scheme)
    if (is.na(density)) res$metrics$density <- NA
    append_csv(res$metrics, f_metrics)
    if (!is.null(res$predictions)) append_csv(res$predictions, f_preds)
    if (isTRUE(cfg$save_markers) && !is.null(res$markers))
      append_csv(res$markers, f_markers)
    message(sprintf("scenario %s | %s | density %s | rep %d", scenario, scheme,
                    ifelse(is.na(density), "all", density), rep_id))
  }
  invisible(f_metrics)
}
