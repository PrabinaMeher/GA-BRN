# ==============================================================================
# utils_gwas.R -- stage-one BLUEs and the within-training-set GWAS
#
# The association scan that ranks the markers is re-estimated INSIDE every
# training set. Running it once on all lines and then cross-validating would
# let the phenotypes of the test lines choose the markers, which inflates
# predictive ability; that is the single most important difference between this
# implementation and a naive one.
# ==============================================================================

#' Across-environment BLUEs for a set of records
#'
#' Fits y = mu + Environment + Genotype with both terms fixed and returns the
#' genotype means averaged over the environments present, i.e. the emmeans of
#' Genotype. Only records in `idx` are used, so passing the training index gives
#' training-set BLUEs.
blues_from_records <- function(Y, trait = "rAUDPC", idx = NULL) {
  d <- if (is.null(idx)) Y else Y[idx, , drop = FALSE]
  d <- droplevels(d)
  d$y <- d[[trait]]
  if (nlevels(d$Environment) < 2) {
    agg <- stats::aggregate(y ~ Genotype, data = d, FUN = mean)
    return(stats::setNames(agg$y, as.character(agg$Genotype)))
  }
  fit <- stats::lm(y ~ Environment + Genotype, data = d)
  genos <- levels(d$Genotype)
  envs  <- levels(d$Environment)
  grid <- expand.grid(Genotype = factor(genos, levels = genos),
                      Environment = factor(envs, levels = envs))
  grid$pred <- stats::predict(fit, newdata = grid)
  bl <- stats::aggregate(pred ~ Genotype, data = grid, FUN = mean)
  stats::setNames(bl$pred, as.character(bl$Genotype))
}

#' Association scan with a fixed-effect model corrected by principal components
#'
#' Dependency-free implementation of the Q model: every marker is tested in
#'   y = mu + PC1..PCq + marker
#' after projecting y and the markers onto the space orthogonal to the
#' covariates, which gives exactly the t statistic of the per-marker regression
#' but in one pass of matrix algebra.
gwas_glm_pc <- function(y, M, n_pc = 3, maf_min = 0.05) {
  stopifnot(length(y) == nrow(M))
  keep <- is.finite(y)
  y <- y[keep]; M <- M[keep, , drop = FALSE]

  p <- colMeans(M) / 2
  maf <- pmin(p, 1 - p)
  usable <- which(is.finite(maf) & maf >= maf_min & apply(M, 2, stats::var) > 0)
  if (!length(usable)) stop("gwas_glm_pc(): no marker passes the MAF filter.")

  X0 <- cbind(Intercept = 1, if (n_pc > 0) marker_pcs(M, n_pc) else NULL)
  qr0 <- qr(X0)
  resid_of <- function(V) V - X0 %*% qr.coef(qr0, V)
  y_r <- drop(resid_of(matrix(y, ncol = 1)))
  M_r <- resid_of(M[, usable, drop = FALSE])

  n <- length(y); df <- n - ncol(X0) - 1
  sxx <- colSums(M_r^2)
  sxy <- drop(crossprod(M_r, y_r))
  beta <- sxy / sxx
  sse <- sum(y_r^2) - beta * sxy
  se <- sqrt((sse / df) / sxx)
  tstat <- beta / se
  pval <- 2 * stats::pt(abs(tstat), df = df, lower.tail = FALSE)

  out <- data.frame(SNP = colnames(M)[usable], effect = beta, se = se,
                    t = tstat, P.value = pval, maf = maf[usable],
                    stringsAsFactors = FALSE)
  out[order(out$P.value), , drop = FALSE]
}

#' Association scan with BLINK through GAPIT
#'
#' This is the scan used in the published analysis. GAPIT is not on CRAN; see
#' scripts/00_install_dependencies.R. GAPIT writes into the working directory,
#' so the call is made inside a temporary folder and the files are discarded.
gwas_blink <- function(y, M, GM, n_pc = 3, maf_min = 0.05) {
  if (!requireNamespace("GAPIT", quietly = TRUE)) {
    stop("GAPIT is not installed; use gwas_backend = \"glm_pc\" or install GAPIT ",
         "(see scripts/00_install_dependencies.R).")
  }
  taxa <- rownames(M)
  pheno <- data.frame(Taxa = taxa, trait = as.numeric(y), stringsAsFactors = FALSE)
  GD <- data.frame(Taxa = taxa, M, check.names = FALSE, stringsAsFactors = FALSE)
  GMs <- GM[match(colnames(M), GM$SNP), c("SNP", "Chromosome", "Position")]
  GMs$Chromosome <- as.numeric(factor(GMs$Chromosome))   # GAPIT wants numeric chromosomes

  wd <- getwd(); tmp <- tempfile("gapit_"); dir.create(tmp)
  on.exit({ setwd(wd); unlink(tmp, recursive = TRUE) }, add = TRUE)
  setwd(tmp)
  res <- GAPIT::GAPIT(Y = pheno, GD = GD, GM = GMs, model = "BLINK",
                      PCA.total = n_pc, SNP.MAF = maf_min, file.output = FALSE)
  gwas <- res$GWAS
  if (is.null(gwas)) stop("GAPIT returned no GWAS table.")
  names(gwas)[names(gwas) %in% c("P.value", "P.value ")] <- "P.value"
  gwas <- gwas[, intersect(c("SNP", "Chromosome", "Position", "P.value", "maf", "effect"),
                           names(gwas)), drop = FALSE]
  gwas[order(gwas$P.value), , drop = FALSE]
}

#' Run the configured association scan and return markers ranked by p-value
#'
#' @param backend "glm_pc", "blink", or "none" (random ranking, for the
#'   permutation control described in the README)
run_gwas <- function(y, M, GM, backend = c("glm_pc", "blink", "none"),
                     n_pc = 3, maf_min = 0.05, seed = 1L) {
  backend <- match.arg(backend)
  res <- switch(
    backend,
    glm_pc = gwas_glm_pc(y, M, n_pc = n_pc, maf_min = maf_min),
    blink  = gwas_blink(y, M, GM, n_pc = n_pc, maf_min = maf_min),
    none   = { set.seed(seed)
               data.frame(SNP = sample(colnames(M)),
                          P.value = sort(stats::runif(ncol(M))),
                          stringsAsFactors = FALSE) }
  )
  res$rank <- seq_len(nrow(res))
  res
}

#' Split a ranked marker list into the top-k peak markers and the remainder
#'
#' @param ranked data.frame from run_gwas, ordered by p-value
#' @param top_k number of peak markers treated as the GWAS output (10 in the
#'   published analysis)
#' @param one_per_chromosome if TRUE, keep only the most significant marker per
#'   chromosome before taking the top k, so the k peaks are not k markers in one
#'   linkage block. BLINK already removes markers in strong LD with a peak, so
#'   the default follows the published pipeline and leaves this off.
split_peaks <- function(ranked, GM, top_k = 10, one_per_chromosome = FALSE) {
  r <- ranked
  if (one_per_chromosome) {
    chrom <- GM$Chromosome[match(r$SNP, GM$SNP)]
    r_top <- r[!duplicated(chrom), , drop = FALSE]
  } else {
    r_top <- r
  }
  peaks <- utils::head(r_top$SNP, top_k)
  list(peaks = peaks, rest = setdiff(ranked$SNP, peaks))
}
