# ==============================================================================
# utils_genomics.R -- marker quality control and genomic relationship matrices
# ==============================================================================

#' Marker quality control
#'
#' Filters markers on call rate and minor allele frequency and, optionally,
#' lines on call rate. Remaining missing genotypes are mean-imputed per marker,
#' which is the imputation implied by rrBLUP::A.mat(impute.method = "mean").
#'
#' @return list(M = filtered and imputed matrix, cascade = data.frame of counts)
qc_markers <- function(M, maf_min = 0.05, marker_call_min = 0.80,
                       line_call_min = 0.80, verbose = TRUE) {
  cascade <- data.frame(step = "input", markers = ncol(M), lines = nrow(M),
                        stringsAsFactors = FALSE)

  if (line_call_min > 0) {
    line_call <- rowMeans(!is.na(M))
    M <- M[line_call >= line_call_min, , drop = FALSE]
    cascade <- rbind(cascade, data.frame(
      step = sprintf("line call rate >= %.2f", line_call_min),
      markers = ncol(M), lines = nrow(M)))
  }

  marker_call <- colMeans(!is.na(M))
  M <- M[, marker_call >= marker_call_min, drop = FALSE]
  cascade <- rbind(cascade, data.frame(
    step = sprintf("marker call rate >= %.2f", marker_call_min),
    markers = ncol(M), lines = nrow(M)))

  p <- colMeans(M, na.rm = TRUE) / 2
  maf <- pmin(p, 1 - p)
  M <- M[, !is.na(maf) & maf >= maf_min, drop = FALSE]
  cascade <- rbind(cascade, data.frame(
    step = sprintf("MAF >= %.2f", maf_min), markers = ncol(M), lines = nrow(M)))

  mono <- apply(M, 2, function(x) length(unique(x[!is.na(x)])) < 2)
  M <- M[, !mono, drop = FALSE]
  cascade <- rbind(cascade, data.frame(
    step = "polymorphic", markers = ncol(M), lines = nrow(M)))

  n_na <- sum(is.na(M))
  if (n_na > 0) {
    col_means <- colMeans(M, na.rm = TRUE)
    idx <- which(is.na(M), arr.ind = TRUE)
    M[idx] <- col_means[idx[, "col"]]
  }
  cascade <- rbind(cascade, data.frame(
    step = sprintf("mean-imputed (%d calls)", n_na),
    markers = ncol(M), lines = nrow(M)))

  if (verbose) print(cascade, row.names = FALSE)
  list(M = M, cascade = cascade)
}

#' Genomic relationship matrix (VanRaden method 1)
#'
#' Uses rrBLUP::A.mat when available -- that is what the published analysis
#' used -- and otherwise an equivalent base-R implementation. Allele frequencies
#' are always computed from the matrix that is passed in, so when this is called
#' on a training set only, no test-set information enters the matrix.
#'
#' @param M numeric matrix, lines x markers, coded 0/1/2, no missing values
grm <- function(M, use_rrblup = TRUE) {
  if (!is.matrix(M) || ncol(M) == 0) stop("grm(): need a matrix with at least one marker.")
  if (anyNA(M)) stop("grm(): missing genotypes must be imputed first (see qc_markers).")
  if (use_rrblup && requireNamespace("rrBLUP", quietly = TRUE)) {
    # rrBLUP expects -1/0/1 coding
    G <- rrBLUP::A.mat(M - 1, impute.method = "mean", return.imputed = FALSE)
    dimnames(G) <- list(rownames(M), rownames(M))
    return(G)
  }
  p <- colMeans(M) / 2
  W <- sweep(M, 2, 2 * p, "-")
  denom <- 2 * sum(p * (1 - p))
  G <- tcrossprod(W) / denom
  dimnames(G) <- list(rownames(M), rownames(M))
  G
}

#' Add a small ridge to the diagonal so a kernel is positive definite
add_ridge <- function(K, eps = 1e-6) {
  diag(K) <- diag(K) + eps
  K
}

#' Principal components of a marker matrix, used as GWAS covariates
marker_pcs <- function(M, n_pc = 3) {
  if (n_pc <= 0) return(NULL)
  Ms <- scale(M, center = TRUE, scale = FALSE)
  Ms[is.na(Ms)] <- 0
  sv <- svd(Ms, nu = n_pc, nv = 0)
  PC <- sv$u[, seq_len(n_pc), drop = FALSE] %*% diag(sv$d[seq_len(n_pc)], n_pc, n_pc)
  rownames(PC) <- rownames(M)
  colnames(PC) <- paste0("PC", seq_len(n_pc))
  PC
}
