# ==============================================================================
# 03_gwas_full_data.R -- the descriptive genome-wide scan on all lines
#   Rscript scripts/03_gwas_full_data.R [config/config_default.R]
#
# This scan is descriptive: it produces the table of marker effects and p-values
# for the whole panel, and the list of peak markers. It must NOT be used to choose the markers of a cross-validated
# prediction: the prediction scripts re-run the scan inside every training set
# (R/utils_gwas.R), because a scan on all lines has already seen the phenotypes
# of the lines that are later predicted.
# ==============================================================================

source("R/setup.R")
dat <- ga_brn_setup(commandArgs(trailingOnly = TRUE))
ensure_dir(cfg$results_dir)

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

cat("GWAS tables written to", cfg$results_dir, "\n")
