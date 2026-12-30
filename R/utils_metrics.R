# ==============================================================================
# utils_metrics.R -- predictive ability, error and ranking metrics
# ==============================================================================

#' Pearson correlation between observed and predicted values
pcc <- function(obs, pred) {
  ok <- is.finite(obs) & is.finite(pred)
  if (sum(ok) < 3) return(NA_real_)
  stats::cor(obs[ok], pred[ok])
}

#' Root mean squared error
rmse <- function(obs, pred) {
  ok <- is.finite(obs) & is.finite(pred)
  if (!any(ok)) return(NA_real_)
  sqrt(mean((obs[ok] - pred[ok])^2))
}

#' Regression slope of observed on predicted (1 = unbiased)
bias_slope <- function(obs, pred) {
  ok <- is.finite(obs) & is.finite(pred)
  if (sum(ok) < 3 || stats::var(pred[ok]) == 0) return(NA_real_)
  unname(stats::coef(stats::lm(obs[ok] ~ pred[ok]))[2])
}

#' Normalised discounted cumulative gain at rank k
#'
#' rAUDPC is a disease score, so a LOW value is the desirable phenotype. The
#' relevance (gain) fed to the DCG is therefore the resistance score
#'   g_i = 1 - rAUDPC_i
#' and the candidate ranking is by ASCENDING predicted rAUDPC, i.e. the k lines
#' the model calls most resistant. Reported as a percentage.
#'
#' @param obs observed trait values (rAUDPC, low = resistant)
#' @param pred predicted trait values on the same scale
#' @param k size of the selected fraction
#' @param gain_fun function turning an observed trait value into a gain;
#'   the default 1 - y is the transformation used in the published analysis
ndcg_at_k <- function(obs, pred, k = 10, gain_fun = function(y) 1 - y) {
  ok <- is.finite(obs) & is.finite(pred)
  obs <- obs[ok]; pred <- pred[ok]
  n <- length(obs)
  if (n == 0) return(NA_real_)
  k <- min(k, n)
  disc <- 1 / log2(seq_len(k) + 1)
  g <- gain_fun(obs)
  dcg  <- sum(g[order(pred, decreasing = FALSE)][seq_len(k)] * disc)  # model ranking
  idcg <- sum(sort(g, decreasing = TRUE)[seq_len(k)] * disc)          # ideal ranking
  if (!is.finite(idcg) || idcg == 0) return(NA_real_)
  100 * dcg / idcg
}

#' Expected NDCG@k of a random ranking, by permutation
#'
#' The gain 1 - rAUDPC is bounded well away from zero, which gives NDCG a high
#' floor. This baseline makes that floor explicit so that an NDCG of, say, 80%
#' can be read against what random selection would already achieve.
ndcg_random_baseline <- function(obs, k = 10, n_perm = 200, seed = 1L,
                                 gain_fun = function(y) 1 - y) {
  obs <- obs[is.finite(obs)]
  if (!length(obs)) return(NA_real_)
  set.seed(seed)
  mean(vapply(seq_len(n_perm), function(i)
    ndcg_at_k(obs, stats::runif(length(obs)), k = k, gain_fun = gain_fun),
    numeric(1)), na.rm = TRUE)
}

#' All metrics for one test set
#'
#' Metrics are computed on the pooled test records and, in addition, within each
#' environment and then averaged, because pooling across environments lets the
#' between-environment mean difference inflate the correlation.
evaluate <- function(obs, pred, env, k = 10, ndcg_baseline = TRUE) {
  envs <- unique(env)
  per_env <- lapply(envs, function(e) {
    i <- env == e
    data.frame(PCC = pcc(obs[i], pred[i]), RMSE = rmse(obs[i], pred[i]),
               NDCG = ndcg_at_k(obs[i], pred[i], k), Bias = bias_slope(obs[i], pred[i]))
  })
  per_env <- do.call(rbind, per_env)
  out <- data.frame(
    PCC_pooled  = pcc(obs, pred),
    RMSE_pooled = rmse(obs, pred),
    NDCG_pooled = ndcg_at_k(obs, pred, k),
    Bias_pooled = bias_slope(obs, pred),
    PCC_withinEnv  = mean(per_env$PCC, na.rm = TRUE),
    RMSE_withinEnv = mean(per_env$RMSE, na.rm = TRUE),
    NDCG_withinEnv = mean(per_env$NDCG, na.rm = TRUE),
    Bias_withinEnv = mean(per_env$Bias, na.rm = TRUE)
  )
  if (ndcg_baseline) out$NDCG_random <- ndcg_random_baseline(obs, k = k)
  out
}
