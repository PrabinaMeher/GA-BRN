# ==============================================================================
# 02_qc_and_structure.R -- marker quality control and population structure
#   Rscript scripts/02_qc_and_structure.R [config/config_default.R]
# Writes the filtering cascade, the MAF distribution, the principal components
# of the marker matrix and the distribution of off-diagonal kinship.
# ==============================================================================

source("R/setup.R")
dat <- ga_brn_setup(commandArgs(trailingOnly = TRUE))
ensure_dir(cfg$results_dir); ensure_dir(cfg$figures_dir)

M <- dat$M
p <- colMeans(M) / 2
maf <- pmin(p, 1 - p)
write.csv(data.frame(SNP = colnames(M), MAF = maf),
          file.path(cfg$results_dir, "marker_maf.csv"), row.names = FALSE)

G <- grm(M, use_rrblup = cfg$use_rrblup)
write.csv(data.frame(
  statistic = c("mean diagonal", "mean off-diagonal", "sd off-diagonal",
                "5th percentile off-diagonal", "95th percentile off-diagonal"),
  value = c(mean(diag(G)), mean(G[lower.tri(G)]), sd(G[lower.tri(G)]),
            quantile(G[lower.tri(G)], 0.05), quantile(G[lower.tri(G)], 0.95))),
  file.path(cfg$results_dir, "kinship_summary.csv"), row.names = FALSE)

ev <- eigen(G, symmetric = TRUE)
var_exp <- ev$values / sum(ev$values)
pcs <- data.frame(Genotype = rownames(G), ev$vectors[, 1:5])
names(pcs)[-1] <- paste0("PC", 1:5)
write.csv(pcs, file.path(cfg$results_dir, "kinship_pca.csv"), row.names = FALSE)
write.csv(data.frame(PC = 1:10, variance_explained = var_exp[1:10]),
          file.path(cfg$results_dir, "kinship_pca_variance.csv"), row.names = FALSE)

grDevices::png(file.path(cfg$figures_dir, "Fig_marker_quality.png"),
               width = 2400, height = 900, res = 300)
op <- par(mfrow = c(1, 3), mar = c(4, 4, 2, 1))
hist(maf, breaks = 40, col = "grey80", border = "white",
     main = "Minor allele frequency", xlab = "MAF")
hist(G[lower.tri(G)], breaks = 60, col = "grey80", border = "white",
     main = "Off-diagonal kinship", xlab = "Genomic relationship")
plot(pcs$PC1, pcs$PC2, pch = 16, cex = 0.5, col = "#3C5488",
     xlab = sprintf("PC1 (%.1f%%)", 100 * var_exp[1]),
     ylab = sprintf("PC2 (%.1f%%)", 100 * var_exp[2]),
     main = "Population structure")
par(op); grDevices::dev.off()

cat("Quality control summaries written to", cfg$results_dir, "\n")
