# ==============================================================================
# run_scenario.R -- the GA-BRN engine
#
# One replicate of one scenario at one marker density:
#   1. draw the CV1 or CV2 partition
#   2. compute training-set BLUEs            (test records excluded)
#   3. run the association scan on those BLUEs (test lines excluded under CV1)
#   4. choose the marker set the scenario prescribes
#   5. build the reaction-norm kernels and fit the nested Bayesian models
#   6. score the masked records with PCC, RMSE, NDCG@10 and the bias slope
#
# Scenarios
#   I   : every quality-controlled marker in the genomic relationship matrix;
#         no marker is given a fixed effect. Baseline.
#   II  : the top-k peak markers enter as fixed effects and the relationship
#         matrix is built from the next `density` markers of the ranking,
#         with the peaks excluded.
#   III : no fixed marker effects; the relationship matrix is built from the
#         top (density + k) markers, so the peaks sit inside the kernel.
#
# Scenario II minus Scenario III isolates the effect of releasing the peak
# markers from shrinkage; Scenario III minus Scenario I isolates the effect of
# enriching the relationship matrix for trait-associated markers.
# ==============================================================================

#' Marker set for one scenario and density
select_markers <- function(scenario, ranked, GM, all_snps, density, top_k,
                           one_per_chromosome = FALSE) {
  sp <- split_peaks(ranked, GM, top_k = top_k,
                    one_per_chromosome = one_per_chromosome)
  switch(
    as.character(scenario),
    "I"   = list(grm_snps = all_snps, fixed_snps = character(0)),
    "II"  = list(grm_snps = utils::head(sp$rest, density), fixed_snps = sp$peaks),
    "III" = list(grm_snps = utils::head(ranked$SNP, density + top_k),
                 fixed_snps = character(0)),
    stop("scenario must be I, II or III")
  )
}

#' Fit one replicate
#'
#' @return list(metrics = one row per model, predictions = test-record table,
#'              markers = the marker set used)
run_replicate <- function(dat, cfg, scenario, density, rep_id, scheme) {
  Y <- dat$Y; M <- dat$M; GM <- dat$GM; trait <- dat$trait

  part <- make_partition(Y, scheme = scheme, rep_id = rep_id,
                         test_fraction = cfg$test_fraction,
                         seed_base = cfg$seed_base)

  # ---- marker selection, from the training records only --------------------
  if (scenario == "I") {
    ranked <- data.frame(SNP = colnames(M), P.value = NA_real_,
                         stringsAsFactors = FALSE)
    sel <- list(grm_snps = colnames(M), fixed_snps = character(0))
    n_gwas_lines <- NA_integer_
  } else {
    tr_lines <- training_lines(Y, part)
    bl <- blues_from_records(Y, trait = trait, idx = part$train_idx)
    bl <- bl[intersect(names(bl), rownames(M))]
    ranked <- run_gwas(y = as.numeric(bl), M = M[names(bl), , drop = FALSE], GM = GM,
                       backend = cfg$gwas_backend, n_pc = cfg$gwas_n_pc,
                       maf_min = cfg$maf_min, seed = cfg$seed_base + rep_id)
    sel <- select_markers(scenario, ranked, GM, colnames(M), density,
                          cfg$top_k, cfg$one_peak_per_chromosome)
    n_gwas_lines <- length(bl)
  }
  if (length(sel$grm_snps) < 2) stop("Fewer than two markers left for the relationship matrix.")

  # ---- kernels --------------------------------------------------------------
  # The relationship matrix uses the genotypes of all lines: it carries no
  # phenotypic information, and the test lines must be related to the training
  # lines for a prediction to exist at all. Only the CHOICE of markers above
  # depends on phenotypes, and that choice was made without the test records.
  G <- grm(M[, sel$grm_snps, drop = FALSE], use_rrblup = cfg$use_rrblup)
  G <- G[levels(Y$Genotype), levels(Y$Genotype)]
  need <- unique(unlist(lapply(cfg$models, function(m)
    switch(m, Line = "Line", M1 = "Add", M2 = c("Add", "GE"), M3 = c("Add", "GE", "GG")))))
  kern <- build_kernels(Y, G, fast = cfg$fast_eigen && dat$balanced,
                        ridge = cfg$ridge, need = need)

  X_fixed <- NULL
  if (length(sel$fixed_snps)) {
    ZG <- stats::model.matrix(~ Y$Genotype - 1)
    X_fixed <- ZG %*% M[levels(Y$Genotype), sel$fixed_snps, drop = FALSE]
    colnames(X_fixed) <- sel$fixed_snps
  }
  eta_all <- make_eta(kern, X_fixed)

  # ---- fit ------------------------------------------------------------------
  y_full <- Y[[trait]]
  tst <- part$test_idx
  metrics <- list(); preds <- list()

  for (model in cfg$models) {
    yNA <- y_full; yNA[tst] <- NA
    pfx <- file.path(tempdir(), sprintf("bglr_%s_%s_%s_%d_%s_", scenario, density,
                                        scheme, rep_id, model))
    fm <- BGLR::BGLR(y = yNA, ETA = eta_all[[model]], nIter = cfg$nIter,
                     burnIn = cfg$burnIn, thin = cfg$thin, saveAt = pfx,
                     verbose = FALSE)
    unlink(list.files(dirname(pfx), pattern = basename(pfx), full.names = TRUE))

    obs <- y_full[tst]; pred <- fm$yHat[tst]
    m <- evaluate(obs, pred, env = as.character(Y$Environment[tst]),
                  k = cfg$ndcg_k, ndcg_baseline = cfg$ndcg_baseline)
    metrics[[model]] <- cbind(
      data.frame(scenario = scenario, density = density, scheme = scheme,
                 model = model, rep = rep_id,
                 n_test = length(tst), n_test_lines = length(part$test_lines),
                 n_grm_snps = length(sel$grm_snps),
                 n_fixed_snps = length(sel$fixed_snps),
                 n_gwas_lines = n_gwas_lines,
                 varE = fm$varE, stringsAsFactors = FALSE), m)

    if (isTRUE(cfg$save_predictions)) {
      preds[[model]] <- data.frame(
        scenario = scenario, density = density, scheme = scheme, model = model,
        rep = rep_id, Genotype = as.character(Y$Genotype[tst]),
        Environment = as.character(Y$Environment[tst]),
        Observed = obs, Predicted = pred, stringsAsFactors = FALSE)
    }
  }

  list(metrics = do.call(rbind, metrics),
       predictions = if (length(preds)) do.call(rbind, preds) else NULL,
       # Scenario I keeps every marker, so there is nothing informative to log;
       # for II and III the peak markers and the head of the ranking are kept,
       # which is what shows how stable the selection is across replicates.
       markers = if (scenario == "I") NULL else data.frame(
         scenario = scenario, density = density, scheme = scheme, rep = rep_id,
         role = c(rep("fixed", length(sel$fixed_snps)),
                  rep("grm_top", min(cfg$top_k, length(sel$grm_snps)))),
         SNP = c(sel$fixed_snps, utils::head(sel$grm_snps, cfg$top_k)),
         stringsAsFactors = FALSE))
}

#' Run a scenario over densities, CV schemes and replicates
#'
#' Results are appended to csv files after every replicate, so an interrupted
#' run can be resumed: replicates already present in the metrics file are
#' skipped unless `overwrite = TRUE`.
run_scenario <- function(dat, cfg, scenario, out_dir = cfg$results_dir,
                         overwrite = FALSE) {
  ensure_dir(out_dir)
  f_metrics <- file.path(out_dir, sprintf("metrics_scenario_%s.csv", scenario))
  f_preds   <- file.path(out_dir, sprintf("predictions_scenario_%s.csv", scenario))
  f_markers <- file.path(out_dir, sprintf("markers_scenario_%s.csv", scenario))
  if (overwrite) unlink(c(f_metrics, f_preds, f_markers))

  done <- if (file.exists(f_metrics)) utils::read.csv(f_metrics) else NULL
  densities <- if (scenario == "I") NA_integer_ else cfg$densities

  for (scheme in cfg$schemes) {
    for (density in densities) {
      for (rep_id in seq_len(cfg$n_rep)) {
        if (!is.null(done) && nrow(done) &&
            any(done$scheme == scheme & done$rep == rep_id &
                (if (is.na(density)) is.na(done$density) else done$density %in% density))) {
          next
        }
        t0 <- Sys.time()
        res <- run_replicate(dat, cfg, scenario = scenario,
                             density = if (is.na(density)) ncol(dat$M) else density,
                             rep_id = rep_id, scheme = scheme)
        if (is.na(density)) res$metrics$density <- NA
        append_csv(res$metrics, f_metrics)
        if (!is.null(res$predictions)) append_csv(res$predictions, f_preds)
        if (isTRUE(cfg$save_markers) && !is.null(res$markers))
          append_csv(res$markers, f_markers)
        message(sprintf("[%s] scenario %s | %s | density %s | rep %d/%d | %.1f s",
                        format(Sys.time(), "%H:%M:%S"), scenario, scheme,
                        ifelse(is.na(density), "all", density), rep_id, cfg$n_rep,
                        as.numeric(difftime(Sys.time(), t0, units = "secs"))))
      }
    }
  }
  invisible(f_metrics)
}
