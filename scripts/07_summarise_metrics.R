# ==============================================================================
# 07_summarise_metrics.R -- summaries, significance tests, gain decomposition
#   Rscript scripts/07_summarise_metrics.R [config/config_default.R]
#
# Reads every metrics_scenario_*.csv under cfg$results_dir (including the
# part_* folders written by a parallel run) and produces:
#   metrics_summary.csv          mean and standard error per cell
#   tests_models.csv             Tukey HSD across models with compact letters
#   tests_scenarios_paired.csv   paired t-tests between scenarios
#   gain_decomposition.csv       how much of the I -> II gain comes from
#                                enriching the relationship matrix (I -> III)
#                                and how much from releasing the peak markers
#                                from shrinkage (III -> II)
#
# A caution that belongs in any text built on these files: the replicates are
# resampled from one data set, so they are not independent. The p-values are
# therefore anti-conservative and should be read as a ranking device, with the
# effect sizes carrying the interpretation.
# ==============================================================================

source("R/setup.R")
args <- commandArgs(trailingOnly = TRUE)
config_file <- if (length(args) >= 1 && nzchar(args[1])) args[1] else "config/config_default.R"
source(config_file); ga_brn_load_code(".")

files <- list.files(cfg$results_dir, pattern = "^metrics_scenario_.*\\.csv$",
                    recursive = TRUE, full.names = TRUE)
if (!length(files)) stop("No metrics files found in ", cfg$results_dir)
m <- do.call(rbind, lapply(files, utils::read.csv, stringsAsFactors = FALSE))
m <- unique(m)
message("Read ", nrow(m), " rows from ", length(files), " file(s).")

metric_cols <- intersect(c("PCC_pooled", "RMSE_pooled", "NDCG_pooled", "Bias_pooled",
                           "PCC_withinEnv", "RMSE_withinEnv", "NDCG_withinEnv",
                           "NDCG_random"), names(m))

se <- function(x) stats::sd(x, na.rm = TRUE) / sqrt(sum(is.finite(x)))
key <- c("scenario", "density", "scheme", "model")

summ <- do.call(rbind, lapply(split(m, interaction(m[key], drop = TRUE)), function(d) {
  out <- d[1, key]
  out$n_rep <- nrow(d)
  for (cc in metric_cols) {
    out[[paste0(cc, "_mean")]] <- mean(d[[cc]], na.rm = TRUE)
    out[[paste0(cc, "_se")]]   <- se(d[[cc]])
  }
  out
}))
rownames(summ) <- NULL
summ <- summ[order(summ$scheme, summ$scenario, summ$density, summ$model), ]
utils::write.csv(summ, file.path(cfg$results_dir, "metrics_summary.csv"), row.names = FALSE)

# ---- Tukey HSD across models, within scenario x density x scheme -------------
tests_models <- list()
for (s in unique(m$scenario)) for (sch in unique(m$scheme)) {
  dens <- unique(m$density[m$scenario == s])
  for (dd in dens) {
    d <- m[m$scenario == s & m$scheme == sch &
             (if (is.na(dd)) is.na(m$density) else m$density %in% dd), ]
    if (length(unique(d$model)) < 2) next
    d$model <- factor(d$model)
    fit <- stats::aov(PCC_pooled ~ model, data = d)
    tk <- stats::TukeyHSD(fit)$model
    letters_ <- NA_character_
    if (requireNamespace("multcompView", quietly = TRUE)) {
      pv <- tk[, "p adj"]; names(pv) <- rownames(tk)
      cl <- multcompView::multcompLetters(pv)$Letters
      letters_ <- paste(names(cl), cl, sep = "=", collapse = "; ")
    }
    tests_models[[length(tests_models) + 1]] <- data.frame(
      scenario = s, density = dd, scheme = sch,
      comparison = rownames(tk), diff = tk[, "diff"],
      lwr = tk[, "lwr"], upr = tk[, "upr"], p_adj = tk[, "p adj"],
      compact_letters = letters_, row.names = NULL, stringsAsFactors = FALSE)
  }
}
if (length(tests_models))
  utils::write.csv(do.call(rbind, tests_models),
                   file.path(cfg$results_dir, "tests_models.csv"), row.names = FALSE)

# ---- paired t-tests between scenarios, replicate by replicate ----------------
# Replicate j uses the same partition in every scenario, so the comparison is
# paired and the test is a paired t-test on the 100 differences.
paired <- list()
pair_up <- function(a, b, sch, model, dd) {
  da <- m[m$scenario == a & m$scheme == sch & m$model == model &
            (if (a == "I") TRUE else m$density %in% dd), ]
  db <- m[m$scenario == b & m$scheme == sch & m$model == model &
            (if (b == "I") TRUE else m$density %in% dd), ]
  if (!nrow(da) || !nrow(db)) return(NULL)
  reps <- intersect(da$rep, db$rep)
  if (length(reps) < 3) return(NULL)
  x <- da$PCC_pooled[match(reps, da$rep)]
  y <- db$PCC_pooled[match(reps, db$rep)]
  tt <- stats::t.test(y, x, paired = TRUE)
  data.frame(scheme = sch, model = model, density = dd,
             from = a, to = b, n_rep = length(reps),
             mean_from = mean(x), mean_to = mean(y),
             difference = unname(tt$estimate),
             relative_gain_pct = 100 * (mean(y) - mean(x)) / mean(x),
             t = unname(tt$statistic), df = unname(tt$parameter),
             p_value = tt$p.value, stringsAsFactors = FALSE)
}
for (sch in unique(m$scheme)) for (model in unique(m$model)) for (dd in cfg$densities) {
  paired[[length(paired) + 1]] <- pair_up("I", "II", sch, model, dd)
  paired[[length(paired) + 1]] <- pair_up("I", "III", sch, model, dd)
  paired[[length(paired) + 1]] <- pair_up("III", "II", sch, model, dd)
}
paired <- do.call(rbind, paired)
if (!is.null(paired))
  utils::write.csv(paired, file.path(cfg$results_dir, "tests_scenarios_paired.csv"),
                   row.names = FALSE)

# ---- decomposition of the Scenario I -> II gain ------------------------------
if (!is.null(paired)) {
  dec <- list()
  for (sch in unique(paired$scheme)) for (model in unique(paired$model))
    for (dd in unique(paired$density)) {
      g_total <- paired$difference[paired$from == "I" & paired$to == "II" &
                                     paired$scheme == sch & paired$model == model &
                                     paired$density == dd]
      g_grm   <- paired$difference[paired$from == "I" & paired$to == "III" &
                                     paired$scheme == sch & paired$model == model &
                                     paired$density == dd]
      g_fixed <- paired$difference[paired$from == "III" & paired$to == "II" &
                                     paired$scheme == sch & paired$model == model &
                                     paired$density == dd]
      if (!length(g_total) || !length(g_grm) || !length(g_fixed)) next
      dec[[length(dec) + 1]] <- data.frame(
        scheme = sch, model = model, density = dd,
        gain_total = g_total, gain_from_enriched_GRM = g_grm,
        gain_from_fixed_peaks = g_fixed,
        share_enriched_GRM_pct = 100 * g_grm / g_total,
        share_fixed_peaks_pct = 100 * g_fixed / g_total,
        stringsAsFactors = FALSE)
    }
  if (length(dec))
    utils::write.csv(do.call(rbind, dec),
                     file.path(cfg$results_dir, "gain_decomposition.csv"),
                     row.names = FALSE)
}

cat("\nBest cell per scheme (pooled PCC):\n")
for (sch in unique(summ$scheme)) {
  d <- summ[summ$scheme == sch, ]
  b <- d[which.max(d$PCC_pooled_mean), ]
  cat(sprintf("  %s: scenario %s, density %s, model %s, PCC = %.3f (SE %.3f)\n",
              sch, b$scenario, ifelse(is.na(b$density), "all", b$density), b$model,
              b$PCC_pooled_mean, b$PCC_pooled_se))
}
cat("\nSummaries written to", cfg$results_dir, "\n")
