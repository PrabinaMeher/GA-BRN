# ==============================================================================
# test_kernels.R -- the fast analytic eigendecomposition must equal the direct
# record-level one. Rscript tests/test_kernels.R
# ==============================================================================
for (f in c("utils_io.R", "utils_genomics.R", "utils_kernels.R")) source(file.path("R", f))
ok <- function(cond, what) {
  cat(if (cond) "PASS  " else "FAIL  ", what, "\n"); if (!cond) quit(status = 1)
}
set.seed(7)
n_line <- 40; n_env <- 3; n_snp <- 120
lines <- sprintf("L%02d", seq_len(n_line))
M <- matrix(rbinom(n_line * n_snp, 2, 0.4), n_line, n_snp,
            dimnames = list(lines, sprintf("S%03d", seq_len(n_snp))))
Y <- expand.grid(Genotype = lines, Environment = paste0("E", seq_len(n_env)))
Y <- Y[order(Y$Environment, Y$Genotype), ]
Y$Genotype <- factor(as.character(Y$Genotype), levels = lines)
Y$Environment <- factor(Y$Environment)
Y$rAUDPC <- runif(nrow(Y))
G <- grm(M, use_rrblup = FALSE)

fast   <- build_kernels(Y, G, fast = TRUE)
direct <- build_kernels(Y, G, fast = FALSE, ridge = 0)

recon <- function(k) k$V %*% diag(k$d, length(k$d), length(k$d)) %*% t(k$V)
for (nm in c("Line", "Add", "GE", "GG")) {
  d <- max(abs(recon(fast[[nm]]) - recon(direct[[nm]])))
  ok(d < 1e-8, sprintf("kernel %s: fast and direct agree (max |diff| = %.2e)", nm, d))
  ok(max(abs(crossprod(fast[[nm]]$V) - diag(ncol(fast[[nm]]$V)))) < 1e-8,
     sprintf("kernel %s: fast eigenvectors are orthonormal", nm))
}
# K_GE must be block diagonal by environment
ZE <- model.matrix(~ Y$Environment - 1)
ZG <- model.matrix(~ Y$Genotype - 1)
KGE_direct <- (ZG %*% G %*% t(ZG)) * tcrossprod(ZE)
ok(max(abs(recon(fast$GE) - KGE_direct)) < 1e-8, "K_GE equals Z_g G Z_g' o Z_e Z_e'")
cat("test_kernels.R: all checks passed\n")
