# ==============================================================================
# utils_kernels.R -- reaction-norm kernels and BGLR linear predictors
#
# Record-level kernels, with Z_g the lines incidence matrix and Z_e the
# environments incidence matrix:
#   K_Line = Z_g Z_g'                   lines, independent of the markers
#   K_G    = Z_g G Z_g'                 additive genomic
#   K_E    = Z_e Z_e'                   environments
#   K_GE   = K_G o K_E                  additive x environment (reaction norm)
#   K_GG   = Z_g (G o G) Z_g'           additive x additive epistasis
# where o is the Hadamard product (Jarquin et al. 2014, Theor Appl Genet
# 127:595-607).
# ==============================================================================

#' Eigendecomposition of a kernel, keeping the leading eigenvalues
eigen_kernel <- function(K, tol = 1e-8) {
  ev <- eigen(K, symmetric = TRUE)
  keep <- ev$values > tol * max(ev$values)
  list(V = ev$vectors[, keep, drop = FALSE], d = ev$values[keep])
}

#' All reaction-norm kernels for one replicate
#'
#' With balanced data (every line in every environment) the record-level kernels
#' are obtained from the much smaller line-level matrices analytically, which
#' turns an n_record^3 eigendecomposition into an n_line^3 one -- a factor of
#' n_env^3 (27 with three environments). `fast = FALSE` builds the record-level
#' kernels directly; tests/test_kernels.R checks that the two agree.
#'
#' @param G line-level additive genomic relationship matrix, rows in the order
#'   of levels(Y$Genotype)
#' @return list of eigen structures (V, d) ready for BGLR's RKHS model
build_kernels <- function(Y, G, fast = TRUE, ridge = 1e-6, tol = 1e-8,
                          need = c("Line", "Add", "GE", "GG")) {
  genos <- levels(Y$Genotype)
  envs  <- levels(Y$Environment)
  stopifnot(identical(rownames(G), genos))
  n <- nrow(Y)
  out <- list()

  if (fast) {
    # requires: balanced, and records ordered by environment then genotype
    ok <- all(table(Y$Genotype, Y$Environment) == 1) &&
      all(vapply(envs, function(e)
        identical(as.character(Y$Genotype[Y$Environment == e]), genos), logical(1)))
    if (!ok) stop("build_kernels(fast = TRUE): data must be balanced and ordered ",
                  "by Environment then Genotype; use align_data() or fast = FALSE.")
    r <- length(envs)
    expand_block <- function(V) {
      # U = Z_g V / sqrt(r): one copy of V per environment, stacked
      U <- matrix(0, nrow = n, ncol = ncol(V))
      for (i in seq_along(envs)) {
        rows <- which(Y$Environment == envs[i])
        U[rows, ] <- V
      }
      U / sqrt(r)
    }
    block_diag <- function(V) {
      # eigenvectors of a kernel that is block diagonal by environment
      U <- matrix(0, nrow = n, ncol = ncol(V) * r)
      for (i in seq_along(envs)) {
        rows <- which(Y$Environment == envs[i])
        cols <- ((i - 1) * ncol(V) + 1):(i * ncol(V))
        U[rows, cols] <- V
      }
      U
    }
    if ("Line" %in% need) {
      e <- eigen_kernel(diag(1, length(genos)), tol)
      out$Line <- list(V = expand_block(e$V), d = r * e$d)
    }
    eG <- eigen_kernel(G, tol)
    if ("Add" %in% need) out$Add <- list(V = expand_block(eG$V), d = r * eG$d)
    if ("GE" %in% need)  out$GE  <- list(V = block_diag(eG$V), d = rep(eG$d, r))
    if ("GG" %in% need) {
      eGG <- eigen_kernel(G * G, tol)
      out$GG <- list(V = expand_block(eGG$V), d = r * eGG$d)
    }
  } else {
    ZG <- stats::model.matrix(~ Y$Genotype - 1)
    ZE <- stats::model.matrix(~ Y$Environment - 1)
    KG <- add_ridge(ZG %*% G %*% t(ZG), ridge)
    if ("Line" %in% need) out$Line <- eigen_kernel(add_ridge(tcrossprod(ZG), ridge), tol)
    if ("Add"  %in% need) out$Add  <- eigen_kernel(KG, tol)
    if ("GE"   %in% need) out$GE   <- eigen_kernel(add_ridge(KG * tcrossprod(ZE), ridge), tol)
    if ("GG"   %in% need) out$GG   <- eigen_kernel(add_ridge(ZG %*% (G * G) %*% t(ZG), ridge), tol)
  }
  out$ZE <- stats::model.matrix(~ Y$Environment - 1)
  out
}

#' Linear predictors (BGLR ETA lists) for the four nested models
#'
#' Line : environments + a line effect that ignores the markers (baseline)
#' M1   : environments + additive genomic (main effects)
#' M2   : M1 + additive x environment
#' M3   : M2 + additive x additive
#'
#' `X_fixed` holds the peak markers of Scenario II and is added as a fixed
#' effect to every model; it is NULL in Scenarios I and III.
make_eta <- function(kern, X_fixed = NULL) {
  base <- list(Env = list(X = kern$ZE, model = "FIXED"))
  if (!is.null(X_fixed)) base$SigSNP <- list(X = X_fixed, model = "FIXED")
  rk <- function(k) list(V = kern[[k]]$V, d = kern[[k]]$d, model = "RKHS")
  list(
    Line = c(base, list(Line = rk("Line"))),
    M1   = c(base, list(Add = rk("Add"))),
    M2   = c(base, list(Add = rk("Add"), GE = rk("GE"))),
    M3   = c(base, list(Add = rk("Add"), GE = rk("GE"), GG = rk("GG")))
  )
}
