# ==============================================================================
# 01_compute_blues.R -- plot-level disease scores to the analysis phenotype
#
#   Rscript scripts/01_compute_blues.R data/raw_disease_scores.csv results
#
# Stage one of the two-stage analysis. It turns repeated double-digit
# Saari-Prescott scores into one adjusted rAUDPC value per line and
# environment, which is what every model in this repository takes as input.
#
# Expected columns of the raw file (one row per plot and scoring date):
#   Environment  environment code (E1, E2, E3)
#   Genotype     line identifier; the repeated check carries its own name
#   Bed          bed (incomplete block) of the augmented design
#   Plot         plot number within the bed
#   Date         scoring date (yyyy-mm-dd) or days after sowing
#   Severity     disease severity in percent, already converted from the
#                double-digit score as S = (D1/9) * (D2/9) * 100
#   DTHD         days to heading of the plot (one value per plot, repeated)
#
# If the double-digit scores are in the file instead, give D1 and D2 and set
# convert_double_digit <- TRUE below.
#
# The steps are the ones described in the Methods: AUDPC by the trapezoidal
# rule, relative AUDPC by dividing by the maximum attainable area, adjustment
# for bed through the repeated check, and regression on days to heading to
# remove escape through late heading.
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
raw_file   <- if (length(args) >= 1) args[1] else "data/raw_disease_scores.csv"
out_dir    <- if (length(args) >= 2) args[2] else "results"
check_name <- if (length(args) >= 3) args[3] else "Sonalika"

convert_double_digit <- FALSE
adjust_for_dthd      <- TRUE
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

raw <- read.csv(raw_file, stringsAsFactors = FALSE)

# Severity in percent. If the file carries the double-digit score instead, the
# first digit D1 is the height the disease has reached on the plant and the
# second D2 its severity on the affected leaves, so that
#   S = (D1 / 9) * (D2 / 9) * 100
if (convert_double_digit || !"Severity" %in% names(raw)) {
  if (!all(c("D1", "D2") %in% names(raw)))
    stop("The raw file needs either a Severity column or the D1 and D2 columns.")
  raw$Severity <- (raw$D1 / 9) * (raw$D2 / 9) * 100
}

# ---- 1. AUDPC and relative AUDPC per plot ------------------------------------
# Scoring dates become days counted from the first scoring of that environment,
# so environments whose windows differ in length stay comparable.
to_days <- function(x) {
  if (is.numeric(x)) x - min(x, na.rm = TRUE)
  else as.numeric(as.Date(x) - min(as.Date(x), na.rm = TRUE))
}
raw$day <- unsplit(lapply(split(raw$Date, raw$Environment), to_days),
                   raw$Environment)

audpc_one <- function(d) {
  d <- d[order(d$day), ]
  if (nrow(d) < 2) return(c(AUDPC = NA_real_, rAUDPC = NA_real_))
  dt <- diff(d$day)
  sev <- (utils::head(d$Severity, -1) + utils::tail(d$Severity, -1)) / 2
  audpc <- sum(sev * dt)
  # maximum attainable area over the same window: 100 % severity throughout
  c(AUDPC = audpc, rAUDPC = audpc / (100 * sum(dt)))
}

plot_key <- interaction(raw$Environment, raw$Bed, raw$Plot, raw$Genotype, drop = TRUE)
plots <- do.call(rbind, lapply(split(raw, plot_key), function(d) {
  a <- audpc_one(d)
  data.frame(Environment = d$Environment[1], Genotype = d$Genotype[1],
             Bed = d$Bed[1], Plot = d$Plot[1],
             DTHD = if ("DTHD" %in% names(d)) d$DTHD[1] else NA_real_,
             AUDPC = a[["AUDPC"]], rAUDPC = a[["rAUDPC"]],
             stringsAsFactors = FALSE)
}))
rownames(plots) <- NULL

# ---- 2. Bed adjustment through the repeated check -----------------------------
# In an augmented design the test lines are unreplicated, so the bed effect has
# to come from the check, which appears in every bed.
#
# The check value of a bed is not the bed effect: it is the bed effect plus the
# plot error of that one check plot. With a single check plot per bed the two
# cannot be separated, and subtracting the raw check deviation can easily put in
# more noise than it takes out. What is subtracted here is therefore a shrunk
# estimate,
#       bed effect = w * (check of the bed - mean of the checks)
#       w = var(bed) / ( var(bed) + var(plot error) )
# with var(plot error) estimated, conservatively, by the variance of the test
# plots within a bed -- conservative because that variance also contains the
# genetic differences between the lines of the bed, so w is if anything too
# small. w = 1 reproduces the usual raw subtraction, w = 0 means the checks
# carry no usable bed signal. The weights are written to bed_adjustment.csv:
# report them, because they say how much of the design the check could recover.
bed_report <- list()
adj <- do.call(rbind, lapply(split(plots, plots$Environment), function(d) {
  e <- d$Environment[1]
  chk <- d[d$Genotype == check_name, ]
  tst <- d[d$Genotype != check_name, ]
  if (nrow(chk) < 3 || length(unique(chk$Bed)) < 3) {
    warning("Check '", check_name, "' is present in fewer than three beds in ", e,
            "; no bed adjustment applied.")
    d$rAUDPC_adj <- d$rAUDPC
    bed_report[[e]] <<- data.frame(Environment = e, n_check_plots = nrow(chk),
                                   var_check = NA, var_within_bed = NA, weight = 0)
    return(d)
  }
  bed_mean   <- tapply(chk$rAUDPC, chk$Bed, mean, na.rm = TRUE)
  n_per_bed  <- tapply(chk$rAUDPC, chk$Bed, function(x) sum(is.finite(x)))
  grand_mean <- mean(bed_mean, na.rm = TRUE)

  var_check <- stats::var(bed_mean, na.rm = TRUE)
  within <- tapply(tst$rAUDPC, tst$Bed, stats::var)
  var_err <- mean(within, na.rm = TRUE) / mean(n_per_bed, na.rm = TRUE)
  var_bed <- max(0, var_check - var_err)
  w <- if (var_bed + var_err > 0) var_bed / (var_bed + var_err) else 0

  bed_eff <- w * (bed_mean - grand_mean)
  d$rAUDPC_adj <- d$rAUDPC - ifelse(is.na(bed_eff[as.character(d$Bed)]), 0,
                                    bed_eff[as.character(d$Bed)])
  bed_report[[e]] <<- data.frame(Environment = e, n_check_plots = nrow(chk),
                                 var_check = var_check, var_within_bed = var_err,
                                 weight = w)
  d
}))
bed_report <- do.call(rbind, bed_report)
print(bed_report, row.names = FALSE)
write.csv(bed_report, file.path(out_dir, "bed_adjustment.csv"), row.names = FALSE)

# ---- 3. Regression on days to heading ----------------------------------------
# rAUDPC and days to heading are negatively correlated, so late lines can look
# resistant through escape. The residual of rAUDPC on DTHD removes the part of
# the variation that heading date explains, within each environment.
dthd_report <- NULL
if (adjust_for_dthd && any(is.finite(adj$DTHD))) {
  dthd_report <- do.call(rbind, lapply(split(adj, adj$Environment), function(d) {
    ok <- is.finite(d$DTHD) & is.finite(d$rAUDPC_adj)
    if (sum(ok) < 10) return(NULL)
    fit <- lm(rAUDPC_adj ~ DTHD, data = d[ok, ])
    data.frame(Environment = d$Environment[1], n = sum(ok),
               r = cor(d$DTHD[ok], d$rAUDPC_adj[ok]),
               slope = coef(fit)[2],
               p = summary(fit)$coefficients[2, 4],
               r2 = summary(fit)$r.squared, row.names = NULL)
  }))
  print(dthd_report, row.names = FALSE)
  adj <- do.call(rbind, lapply(split(adj, adj$Environment), function(d) {
    ok <- is.finite(d$DTHD) & is.finite(d$rAUDPC_adj)
    if (sum(ok) < 10) { d$rAUDPC_final <- d$rAUDPC_adj; return(d) }
    fit <- lm(rAUDPC_adj ~ DTHD, data = d[ok, ])
    d$rAUDPC_final <- NA_real_
    d$rAUDPC_final[ok] <- mean(d$rAUDPC_adj[ok]) + residuals(fit)
    d$rAUDPC_final[!ok] <- d$rAUDPC_adj[!ok]
    d
  }))
} else {
  adj$rAUDPC_final <- adj$rAUDPC_adj
}

# ---- 4. One value per line and environment -----------------------------------
test_lines <- adj[adj$Genotype != check_name, ]
pheno <- stats::aggregate(rAUDPC_final ~ Genotype + Environment, data = test_lines,
                          FUN = mean, na.rm = TRUE)
names(pheno)[3] <- "rAUDPC"
pheno <- pheno[order(pheno$Environment, pheno$Genotype), c("Genotype", "Environment", "rAUDPC")]

write.table(pheno, file.path(out_dir, "Pheno_rAUDPC_BLUEs.txt"), sep = "\t",
            row.names = FALSE, quote = FALSE)
write.csv(plots, file.path(out_dir, "plot_level_rAUDPC.csv"), row.names = FALSE)
if (!is.null(dthd_report))
  write.csv(dthd_report, file.path(out_dir, "dthd_regression.csv"), row.names = FALSE)

# ---- 5. Entry-mean heritability ----------------------------------------------
# y = mu + Environment (fixed) + Genotype (random). Genotype x Environment is
# not fitted: the augmented design gives one plot per line per environment, so
# the interaction is confounded with the residual.
if (requireNamespace("lme4", quietly = TRUE)) {
  d <- pheno; d$Genotype <- factor(d$Genotype); d$Environment <- factor(d$Environment)
  fit <- lme4::lmer(rAUDPC ~ Environment + (1 | Genotype), data = d)
  vc <- as.data.frame(lme4::VarCorr(fit))
  vg <- vc$vcov[vc$grp == "Genotype"]; ve <- vc$vcov[vc$grp == "Residual"]
  n_env <- nlevels(d$Environment)
  H2 <- vg / (vg + ve / n_env)
  h2 <- data.frame(sigma2_G = vg, sigma2_e = ve, n_env = n_env, H2_entry_mean = H2)
  print(h2, row.names = FALSE)
  write.csv(h2, file.path(out_dir, "heritability.csv"), row.names = FALSE)
}

cat("\nWrote", file.path(out_dir, "Pheno_rAUDPC_BLUEs.txt"), "with", nrow(pheno),
    "records for", length(unique(pheno$Genotype)), "lines in",
    length(unique(pheno$Environment)), "environments.\n")
