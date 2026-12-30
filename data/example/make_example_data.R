# ==============================================================================
# make_example_data.R -- simulate the bundled example data set
#   Rscript data/example/make_example_data.R
# 200 lines, 1200 markers on 7 chromosomes, 10 QTL, three environments with a
# reaction norm, h2 chosen to give an entry-mean heritability near 0.36, which
# is the value estimated for the real spot blotch trial. The files have exactly
# the format the pipeline expects, so they double as a format specification.
# ==============================================================================
set.seed(20261230)
n_line <- 200; n_snp <- 1200; n_qtl <- 10; n_chr <- 7
envs <- c("E1", "E2", "E3")

# founder-like structure: two subpopulations with drifted frequencies
p1 <- runif(n_snp, 0.1, 0.9); p2 <- pmin(pmax(p1 + rnorm(n_snp, 0, 0.12), 0.05), 0.95)
grp <- rep(1:2, each = n_line / 2)
M <- matrix(0L, n_line, n_snp)
for (j in seq_len(n_snp)) {
  p <- ifelse(grp == 1, p1[j], p2[j])
  M[, j] <- rbinom(n_line, 2, p)
}
# wheat lines are inbred: force to 0/2 with a little residual heterozygosity
M[M == 1] <- ifelse(runif(sum(M == 1)) < 0.9, 2L * rbinom(sum(M == 1), 1, 0.5), 1L)
lines <- sprintf("GID%06d", seq_len(n_line))
snps <- unlist(lapply(seq_len(n_chr), function(k)
  sprintf("%dA_%d", k, sort(sample(1e6:7e8, n_snp / n_chr)))))
snps <- snps[seq_len(n_snp)]
dimnames(M) <- list(lines, snps)

qtl <- sort(sample(n_snp, n_qtl))
beta <- rnorm(n_qtl, 0, 1) * c(3, 2, rep(1, n_qtl - 2))   # two larger effects
g <- scale(M[, qtl, drop = FALSE]) %*% beta
poly <- scale(M) %*% rnorm(n_snp, 0, 0.05)
g <- as.numeric(scale(g + poly))

env_mean <- c(E1 = 0.34, E2 = 0.41, E3 = 0.41)
env_slope <- c(E1 = 0.8, E2 = 1.2, E3 = 1.0)      # reaction norm: g x E
h2 <- 0.45
sd_g <- 0.08
rows <- do.call(rbind, lapply(envs, function(e) {
  gy <- env_mean[e] + env_slope[e] * sd_g * g
  y <- gy + rnorm(n_line, 0, sd_g * sqrt((1 - h2) / h2))
  data.frame(Genotype = lines, Environment = e, rAUDPC = round(pmin(pmax(y, 0.01), 0.99), 4),
             stringsAsFactors = FALSE)
}))

dir.create("data/example", recursive = TRUE, showWarnings = FALSE)
write.table(rows, "data/example/pheno_example.txt", sep = "\t", row.names = FALSE, quote = FALSE)
geno <- data.frame(Taxa = lines, M, check.names = FALSE)
write.table(geno, "data/example/geno_example.txt", sep = "\t", row.names = FALSE, quote = FALSE)
map <- data.frame(SNP = snps,
                  Chromosome = rep(paste0(1:n_chr, "A"), each = n_snp / n_chr)[seq_len(n_snp)],
                  Position = as.integer(sub(".*_", "", snps)))
write.table(map, "data/example/map_example.txt", sep = "\t", row.names = FALSE, quote = FALSE)
write.csv(data.frame(SNP = snps[qtl], effect = beta),
          "data/example/true_qtl.csv", row.names = FALSE)
cat("Example data written:", n_line, "lines,", n_snp, "markers,", length(envs), "environments\n")
