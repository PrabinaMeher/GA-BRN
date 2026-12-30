# ==============================================================================
# utils_cv.R -- cross-validation partitions
# ==============================================================================

#' Build the test-record index for one replicate
#'
#' CV1 ("newly developed lines"): a random sample of lines is drawn and ALL of
#'   their records are masked, so the test lines are unobserved in every
#'   environment.
#' CV2 ("sparse testing"): a random sample of records is drawn within each
#'   environment, so a test line is usually observed in the other environments.
#'
#' The seed is derived from the replicate number and the scheme, so a replicate
#' uses the same partition in every scenario, at every marker density and for
#' every model. Scenario comparisons are therefore paired by replicate, which
#' is what the paired t-test in `07_summarise_metrics.R` assumes.
make_partition <- function(Y, scheme = c("CV1", "CV2"), rep_id = 1L,
                           test_fraction = 0.20, seed_base = 0L) {
  scheme <- match.arg(scheme)
  set.seed(seed_base + rep_id)          # same convention as the original scripts
  if (scheme == "CV1") {
    geno_levels <- levels(Y$Genotype)
    test_lines <- sample(geno_levels,
                         size = max(1, round(test_fraction * length(geno_levels))),
                         replace = FALSE)
    tst <- which(Y$Genotype %in% test_lines)
  } else {
    tst <- integer(0)
    for (e in levels(Y$Environment)) {
      idx <- which(Y$Environment == e)
      tst <- c(tst, sample(idx, size = max(1, round(test_fraction * length(idx))),
                           replace = FALSE))
    }
    test_lines <- unique(as.character(Y$Genotype[tst]))
  }
  list(test_idx = sort(tst), test_lines = test_lines,
       train_idx = setdiff(seq_len(nrow(Y)), tst),
       scheme = scheme, rep_id = rep_id)
}

#' Lines that contribute at least one training record
#'
#' These are the only lines a within-fold GWAS may use. Under CV1 this excludes
#' the test lines entirely; under CV2 a test line still contributes its records
#' from the other environments, which is inherent to sparse testing.
training_lines <- function(Y, part) {
  sort(unique(as.character(Y$Genotype[part$train_idx])))
}
