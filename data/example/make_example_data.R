# ==============================================================================
# make_example_data.R -- a hypothetical spot blotch data set in the exact
# format the pipeline expects
#
#   Rscript data/example/make_example_data.R
#
# Nothing here is real data. The numbers are simulated, but the files, the
# columns, the coding and the ranges imitate the study: an augmented field
# design with a repeated check, double-digit Saari-Prescott scores on several
# dates in three environments, days to heading, and a numerically coded
# genotype matrix with its map.
#
# Four files are written:
#   raw_disease_scores_example.csv  plot x scoring date, double-digit scores
#   pheno_example.txt               ADJUSTED rAUDPC, one value per line per
#                                   environment, produced from the raw file by
#                                   scripts/01_compute_blues.R
#   geno_example.txt                200 lines x 1200 markers, coded 0/1/2
#   map_example.txt                 marker, chromosome, position
#   truth_line_values.csv           the simulated line values and the causal
#                                   markers, for checking what the pipeline
#                                   recovers; a real data set has no such file
#
# The simulation deliberately builds in everything stage one has to remove:
# a bed effect, an effect of days to heading, and plot error.
# ==============================================================================

set.seed(20261230)

n_line <- 200; n_snp <- 1200; n_qtl <- 10; n_chr <- 7
plots_per_bed <- 25            # 24 test entries and one check plot
check_name <- "Sonalika"
envs <- c("E1", "E2", "E3")
env_label <- c(E1 = "BISA Pusa 2021-22", E2 = "BISA Pusa 2025-26",
               E3 = "BHU Varanasi 2025-26")

# ------------------------------------------------------------------ genotypes
# Two mildly differentiated subpopulations, then inbred lines: wheat breeding
# lines are nearly homozygous, so most calls are 0 or 2 with a little residual
# heterozygosity.
p1 <- runif(n_snp, 0.1, 0.9)
p2 <- pmin(pmax(p1 + rnorm(n_snp, 0, 0.12), 0.05), 0.95)
grp <- rep(1:2, each = n_line / 2)
M <- matrix(0L, n_line, n_snp)
for (j in seq_len(n_snp)) M[, j] <- rbinom(n_line, 2, ifelse(grp == 1, p1[j], p2[j]))
het <- which(M == 1)
M[het] <- ifelse(runif(length(het)) < 0.9, 2L * rbinom(length(het), 1, 0.5), 1L)

lines <- sprintf("GID%06d", seq_len(n_line))
snps <- unlist(lapply(seq_len(n_chr), function(k)
  sprintf("%dA_%d", k, sort(sample(1e6:7e8, ceiling(n_snp / n_chr))))))[seq_len(n_snp)]
dimnames(M) <- list(lines, snps)

# a few markers of larger effect on a polygenic background
qtl <- sort(sample(n_snp, n_qtl))
beta <- rnorm(n_qtl, 0, 1) * c(3, 2, rep(1, n_qtl - 2))
g <- as.numeric(scale(scale(M[, qtl, drop = FALSE]) %*% beta +
                        scale(M) %*% rnorm(n_snp, 0, 0.05)))
names(g) <- lines

# ----------------------------------------------- line value in each environment
# A reaction norm: the environments differ in mean disease pressure and in how
# strongly the genetic differences are expressed.
sd_g      <- 0.035
env_mean  <- c(E1 = 0.34, E2 = 0.41, E3 = 0.41)
env_slope <- c(E1 = 0.8,  E2 = 1.2,  E3 = 0.75)
h2_plot   <- 0.18                       # on a plot basis; chosen so that the
                                        # entry-mean heritability of the finished
                                        # phenotype lands near 0.36
truth <- do.call(rbind, lapply(envs, function(e) data.frame(
  Genotype = lines, Environment = e,
  line_value = env_mean[e] + env_slope[e] * sd_g * g, stringsAsFactors = FALSE)))

# --------------------------------------------------------- field layout and plots
n_bed <- ceiling(n_line / (plots_per_bed - 1))
layout <- do.call(rbind, lapply(envs, function(e) {
  ord <- sample(lines)                       # a fresh randomisation per environment
  bed <- rep(seq_len(n_bed), each = plots_per_bed - 1)[seq_along(ord)]
  test <- data.frame(Environment = e, Genotype = ord, Bed = bed,
                     stringsAsFactors = FALSE)
  chk <- data.frame(Environment = e, Genotype = check_name,
                    Bed = seq_len(n_bed), stringsAsFactors = FALSE)
  d <- rbind(test, chk)
  d <- d[order(d$Bed), ]
  d$Plot <- ave(d$Bed, d$Bed, FUN = seq_along)
  d
}))

bed_effect <- stats::setNames(rnorm(n_bed * length(envs), 0, 0.030),
                              paste(rep(envs, each = n_bed), seq_len(n_bed)))
dthd_mean <- c(E1 = 78, E2 = 82, E3 = 76)
dthd_slope <- -0.0032          # later heading, lower disease: escape, not resistance

layout$line_value <- truth$line_value[match(paste(layout$Genotype, layout$Environment),
                                            paste(truth$Genotype, truth$Environment))]
layout$line_value[layout$Genotype == check_name] <- 0.55   # the check is susceptible
layout$DTHD <- round(rnorm(nrow(layout), dthd_mean[layout$Environment], 4))
layout$bed_eff <- bed_effect[paste(layout$Environment, layout$Bed)]
layout$plot_value <- layout$line_value + layout$bed_eff +
  dthd_slope * (layout$DTHD - dthd_mean[layout$Environment]) +
  rnorm(nrow(layout), 0, sd_g * sqrt((1 - h2_plot) / h2_plot))
layout$plot_value <- pmin(pmax(layout$plot_value, 0.02), 0.95)

# ------------------------------------------------- the epidemic, scored on dates
# Scoring windows of 13 to 16 days, four scorings, a logistic epidemic. The
# severity curve of a plot is scaled so that the relative AUDPC it produces is
# the plot value simulated above, which is what stage one has to recover.
dates <- list(E1 = as.Date("2022-02-18") + c(0, 5, 10, 15),
              E2 = as.Date("2026-02-20") + c(0, 4, 9, 14),
              E3 = as.Date("2026-02-15") + c(0, 5, 9, 13))

raw <- do.call(rbind, lapply(seq_len(nrow(layout)), function(i) {
  e <- layout$Environment[i]
  d <- as.numeric(dates[[e]] - dates[[e]][1])
  w <- 1 / (1 + exp(-0.45 * (d - stats::median(d))))        # epidemic shape
  wbar <- sum((head(w, -1) + tail(w, -1)) / 2 * diff(d)) / sum(diff(d))
  sev <- pmin(100 * layout$plot_value[i] * w / wbar, 99)
  # back to the double-digit scale: S = (D1/9) * (D2/9) * 100
  d1 <- pmin(9, pmax(0, round(9 * sqrt(sev / 100) + rnorm(length(sev), 0, 0.25))))
  d2 <- pmin(9, pmax(0, round(9 * sqrt(sev / 100) + rnorm(length(sev), 0, 0.25))))
  data.frame(Environment = e, Site = unname(env_label[e]),
             Genotype = layout$Genotype[i], Bed = layout$Bed[i],
             Plot = layout$Plot[i], Date = format(dates[[e]]),
             D1 = d1, D2 = d2, DTHD = layout$DTHD[i], stringsAsFactors = FALSE)
}))

out_dir <- "data/example"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(raw, file.path(out_dir, "raw_disease_scores_example.csv"), row.names = FALSE)

geno <- data.frame(Taxa = lines, M, check.names = FALSE)
write.table(geno, file.path(out_dir, "geno_example.txt"), sep = "\t",
            row.names = FALSE, quote = FALSE)
map <- data.frame(SNP = snps,
                  Chromosome = rep(paste0(1:n_chr, "A"), each = ceiling(n_snp / n_chr))[seq_len(n_snp)],
                  Position = as.integer(sub(".*_", "", snps)))
write.table(map, file.path(out_dir, "map_example.txt"), sep = "\t",
            row.names = FALSE, quote = FALSE)
truth$line_value <- round(truth$line_value, 4)
write.csv(truth, file.path(out_dir, "truth_line_values.csv"), row.names = FALSE)
write.csv(data.frame(SNP = snps[qtl], effect = round(beta, 4)),
          file.path(out_dir, "true_qtl.csv"), row.names = FALSE)

# ------------------------------- stage one: raw scores to the adjusted phenotype
# The phenotype file the models read is produced by the pipeline itself, not by
# this script, so the example demonstrates the whole chain.
status <- system2("Rscript", c("scripts/01_compute_blues.R",
                               file.path(out_dir, "raw_disease_scores_example.csv"),
                               file.path(out_dir, "stage_one"), check_name))
src <- file.path(out_dir, "stage_one", "Pheno_rAUDPC_BLUEs.txt")
if (status == 0 && file.exists(src)) {
  file.copy(src, file.path(out_dir, "pheno_example.txt"), overwrite = TRUE)
  ph <- read.table(file.path(out_dir, "pheno_example.txt"), header = TRUE)
  key <- paste(ph$Genotype, ph$Environment)
  tv <- truth$line_value[match(key, paste(truth$Genotype, truth$Environment))]
  r_rec <- cor(ph$rAUDPC, tv)
  lm_obs <- tapply(ph$rAUDPC, ph$Genotype, mean)
  lm_tru <- tapply(tv, ph$Genotype, mean)
  cat(sprintf(paste0("\nStage one against the simulated truth: r = %.3f per record, ",
                     "%.3f for the line means.\nThe ceiling is set by the heritability ",
                     "printed above, so these are the values to expect, not 1.\n"),
              r_rec, cor(lm_obs, lm_tru)))
} else {
  warning("scripts/01_compute_blues.R could not be run; writing the simulated ",
          "line values directly as pheno_example.txt.")
  ph <- data.frame(Genotype = truth$Genotype, Environment = truth$Environment,
                   rAUDPC = round(truth$line_value +
                                    rnorm(nrow(truth), 0, 0.03), 4))
  write.table(ph, file.path(out_dir, "pheno_example.txt"), sep = "\t",
              row.names = FALSE, quote = FALSE)
}

cat(sprintf("Example data written to %s: %d lines, %d markers, %d environments, %d beds\n",
            out_dir, n_line, n_snp, length(envs), n_bed))
