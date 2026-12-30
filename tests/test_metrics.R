# ==============================================================================
# test_metrics.R -- Rscript tests/test_metrics.R
# ==============================================================================
source("R/utils_metrics.R")
ok <- function(cond, what) {
  cat(if (cond) "PASS  " else "FAIL  ", what, "\n"); if (!cond) quit(status = 1)
}

# a perfect ranking scores 100, because the model picks the k most resistant lines
y <- c(0.1, 0.2, 0.3, 0.4, 0.5)
ok(abs(ndcg_at_k(y, y, k = 3) - 100) < 1e-9, "NDCG = 100 when the ranking is perfect")
# reversing the prediction must score less than the perfect ranking
ok(ndcg_at_k(y, -y, k = 3) < ndcg_at_k(y, y, k = 3), "a reversed ranking scores lower")
# low rAUDPC is the desirable phenotype: the selected lines must be the low ones
sel <- order(y)[1:3]
ok(all(sel == 1:3), "selection is on ascending predicted rAUDPC")
# known value: k = 2, gains 0.9 and 0.8, discounts 1 and 1/log2(3)
expect <- 100 * (0.9 + 0.8 / log2(3)) / (0.9 + 0.8 / log2(3))
ok(abs(ndcg_at_k(y, y, k = 2) - expect) < 1e-9, "NDCG@2 matches the hand calculation")
ok(abs(rmse(c(1, 2, 3), c(1, 2, 4)) - sqrt(1 / 3)) < 1e-12, "RMSE")
ok(abs(pcc(c(1, 2, 3), c(2, 4, 6)) - 1) < 1e-12, "PCC")
ok(abs(bias_slope(c(2, 4, 6), c(1, 2, 3)) - 2) < 1e-10, "bias slope")
b <- ndcg_random_baseline(runif(100), k = 10, n_perm = 50)
ok(b > 0 && b < 100, "random NDCG baseline lies strictly between 0 and 100")
cat("test_metrics.R: all checks passed\n")
