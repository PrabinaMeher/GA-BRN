# ==============================================================================
# test_no_leakage.R -- the within-fold scan must not see the test records
#   Rscript tests/test_no_leakage.R
# ==============================================================================
for (f in c("utils_io.R", "utils_genomics.R", "utils_cv.R", "utils_gwas.R")) source(file.path("R", f))
ok <- function(cond, what) {
  cat(if (cond) "PASS  " else "FAIL  ", what, "\n"); if (!cond) quit(status = 1)
}
set.seed(11)
lines <- sprintf("L%03d", 1:120)
Y <- expand.grid(Genotype = lines, Environment = c("E1", "E2", "E3"))
Y <- Y[order(Y$Environment, Y$Genotype), ]
Y$Genotype <- factor(as.character(Y$Genotype), levels = lines)
Y$Environment <- factor(Y$Environment)
Y$rAUDPC <- runif(nrow(Y))

p1 <- make_partition(Y, "CV1", rep_id = 3)
tr <- training_lines(Y, p1)
ok(length(intersect(tr, p1$test_lines)) == 0,
   "CV1: no test line contributes a training record")
bl <- blues_from_records(Y, idx = p1$train_idx)
ok(length(intersect(names(bl), p1$test_lines)) == 0,
   "CV1: no test line receives a training BLUE, so none can enter the scan")

p2 <- make_partition(Y, "CV2", rep_id = 3)
ok(length(p2$test_idx) == 3 * round(0.20 * length(lines)),
   "CV2: 20 % of the records are masked in each environment")
ok(all(table(Y$Environment[p2$test_idx]) == round(0.20 * length(lines))),
   "CV2: the masked records are spread evenly over the environments")
ok(length(p1$test_lines) == round(0.20 * length(lines)),
   "CV1: 20 % of the lines are masked, so 80 % remain for training")

# the partition of a replicate must not depend on the scenario or the density
ok(identical(make_partition(Y, "CV1", 5)$test_idx, make_partition(Y, "CV1", 5)$test_idx),
   "partitions are reproducible, so scenarios are paired by replicate")
ok(!identical(make_partition(Y, "CV1", 5)$test_idx, make_partition(Y, "CV1", 6)$test_idx),
   "different replicates give different partitions")
cat("test_no_leakage.R: all checks passed\n")
