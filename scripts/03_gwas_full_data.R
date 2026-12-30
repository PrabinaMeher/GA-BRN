# ==============================================================================
# 03_gwas_full_data.R -- the descriptive genome-wide scan on all lines
#   Rscript scripts/03_gwas_full_data.R [config/config_default.R]
#
# This scan is for the Manhattan and Q-Q plots and for the table of peak
# markers. It must NOT be used to choose the markers of a cross-validated
# prediction: the prediction scripts re-run the scan inside every training set
# (R/utils_gwas.R), because a scan on all lines has already seen the phenotypes
# of the lines that are later predicted.
# ==============================================================================

source("R/setup.R")
dat <- ga_brn_setup(commandArgs(trailingOnly = TRUE))
ensure_dir(cfg$results_dir); ensure_dir(cfg$figures_dir)

Y <- dat$Y; M <- dat$M; GM <- dat$GM

# across-environment BLUEs, and one scan per environment as well
bl <- blues_from_records(Y, trait = cfg$trait)
scans <- list(BLUE = as.numeric(bl[rownames(M)]))
for (e in levels(Y$Environment)) {
  ye <- setNames(Y[[cfg$trait]][Y$Environment == e],
                 as.character(Y$Genotype[Y$Environment == e]))
  scans[[e]] <- as.numeric(ye[rownames(M)])
}

all_res <- list()
for (nm in names(scans)) {
  message("Scan: ", nm)
  res <- run_gwas(scans[[nm]], M, GM, backend = cfg$gwas_backend,
                  n_pc = cfg$gwas_n_pc, maf_min = cfg$maf_min)
  res$trait <- nm
  res$Chromosome <- GM$Chromosome[match(res$SNP, GM$SNP)]
  res$Position   <- GM$Position[match(res$SNP, GM$SNP)]
  res$FDR_BH <- p.adjust(res$P.value, method = "BH")
  res$bonferroni_threshold <- 0.05 / nrow(res)
  write.csv(res, file.path(cfg$results_dir, sprintf("GWAS_%s.csv", nm)), row.names = FALSE)
  all_res[[nm]] <- res
  write.csv(head(res[, c("SNP", "Chromosome", "Position", "P.value", "FDR_BH")],
                 cfg$top_k),
            file.path(cfg$results_dir, sprintf("GWAS_%s_top%d.csv", nm, cfg$top_k)),
            row.names = FALSE)
}

# Manhattan and Q-Q plots for the across-environment scan
res <- all_res$BLUE
res <- res[order(res$Chromosome, res$Position), ]
res$idx <- seq_len(nrow(res))
chr <- factor(res$Chromosome)
grDevices::png(file.path(cfg$figures_dir, "Fig_GWAS_BLUE.png"),
               width = 2800, height = 1100, res = 300)
op <- par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
plot(res$idx, -log10(res$P.value), pch = 16, cex = 0.35,
     col = c("#3C5488", "#E64B35")[1 + as.integer(chr) %% 2],
     xlab = "Marker (ordered by chromosome)", ylab = expression(-log[10](p)),
     main = "Genome-wide scan, across-environment BLUE", xaxt = "n")
at <- tapply(res$idx, chr, mean)
axis(1, at = at, labels = levels(chr), las = 2, cex.axis = 0.6)
abline(h = -log10(0.05 / nrow(res)), lty = 2)
obs <- -log10(sort(res$P.value))
exp_ <- -log10(ppoints(length(obs)))
plot(exp_, obs, pch = 16, cex = 0.35, col = "#3C5488",
     xlab = expression(Expected~-log[10](p)), ylab = expression(Observed~-log[10](p)),
     main = "Q-Q plot"); abline(0, 1, lty = 2)
par(op); grDevices::dev.off()

cat("GWAS tables and plots written to", cfg$results_dir, "and", cfg$figures_dir, "\n")
