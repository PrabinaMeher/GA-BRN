# ==============================================================================
# utils_io.R -- reading, checking and aligning the three input files
# GA-BRN: GWAS-Assisted Bayesian Reaction Norm prediction of spot blotch
# ==============================================================================

#' Read the long-format phenotype file
#'
#' Expected columns: Genotype, Environment, and the trait (default "rAUDPC").
#' One record per Genotype x Environment combination.
read_phenotypes <- function(path, trait = "rAUDPC") {
  stopifnot(file.exists(path))
  Y <- utils::read.table(path, header = TRUE, sep = "", stringsAsFactors = FALSE)
  required <- c("Genotype", "Environment", trait)
  missing_cols <- setdiff(required, colnames(Y))
  if (length(missing_cols)) {
    stop("Phenotype file is missing column(s): ", paste(missing_cols, collapse = ", "))
  }
  Y$Genotype    <- as.character(Y$Genotype)
  Y$Environment <- as.character(Y$Environment)
  Y[[trait]]    <- as.numeric(Y[[trait]])
  n_missing <- sum(is.na(Y[[trait]]))
  if (n_missing > 0) {
    message("Dropping ", n_missing, " record(s) with a missing trait value.")
    Y <- Y[!is.na(Y[[trait]]), , drop = FALSE]
  }
  dup <- duplicated(Y[, c("Genotype", "Environment")])
  if (any(dup)) {
    stop(sum(dup), " duplicated Genotype x Environment record(s) found. ",
         "The pipeline expects one BLUE per line per environment.")
  }
  Y
}

#' Read a numerically coded genotype matrix
#'
#' First column holds the line identifier (Taxa/GID), remaining columns are
#' markers coded 0/1/2 (counts of one allele). Returns a numeric matrix with
#' line identifiers as row names.
read_genotypes <- function(path, id_col = 1L) {
  stopifnot(file.exists(path))
  if (requireNamespace("data.table", quietly = TRUE)) {
    dt <- data.table::fread(path, header = TRUE, check.names = FALSE,
                            data.table = FALSE)
  } else {
    dt <- utils::read.table(path, header = TRUE, sep = "\t", check.names = FALSE,
                            stringsAsFactors = FALSE)
  }
  ids <- as.character(dt[[id_col]])
  M <- as.matrix(dt[, -id_col, drop = FALSE])
  storage.mode(M) <- "numeric"
  rownames(M) <- ids
  if (anyDuplicated(ids)) stop("Duplicated line identifiers in the genotype file.")
  rng <- range(M, na.rm = TRUE)
  if (rng[1] < 0 || rng[2] > 2) {
    stop("Genotypes must be coded 0/1/2; observed range ",
         rng[1], " to ", rng[2], ".")
  }
  M
}

#' Read the marker map (SNP, Chromosome, Position)
read_map <- function(path) {
  stopifnot(file.exists(path))
  GM <- utils::read.table(path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  colnames(GM)[1:3] <- c("SNP", "Chromosome", "Position")
  GM$SNP <- as.character(GM$SNP)
  GM
}

#' Align phenotypes, genotypes and map on the common set of lines and markers
#'
#' Returns a list with the aligned objects and a short report of what was
#' dropped, which is written to the results folder for the record.
align_data <- function(Y, M, GM, trait = "rAUDPC") {
  common_lines <- sort(intersect(unique(Y$Genotype), rownames(M)))
  if (length(common_lines) < 20) {
    stop("Only ", length(common_lines), " line(s) are shared between the ",
         "phenotype and genotype files; check the identifiers.")
  }
  common_snps <- intersect(colnames(M), GM$SNP)
  if (length(common_snps) == 0) stop("No marker name is shared by the genotype file and the map.")

  report <- data.frame(
    item = c("lines in phenotype file", "lines in genotype file", "lines used",
             "markers in genotype file", "markers in map", "markers used",
             "environments", "records used"),
    value = c(length(unique(Y$Genotype)), nrow(M), length(common_lines),
              ncol(M), nrow(GM), length(common_snps),
              length(unique(Y$Environment)),
              sum(Y$Genotype %in% common_lines)),
    stringsAsFactors = FALSE
  )

  Y <- Y[Y$Genotype %in% common_lines, , drop = FALSE]
  M <- M[common_lines, common_snps, drop = FALSE]
  GM <- GM[match(common_snps, GM$SNP), , drop = FALSE]

  Y <- Y[order(Y$Environment, Y$Genotype), , drop = FALSE]
  Y$Genotype    <- factor(Y$Genotype, levels = common_lines)
  Y$Environment <- factor(Y$Environment)
  rownames(Y) <- NULL

  tab <- table(Y$Genotype, Y$Environment)
  balanced <- all(tab == 1)
  if (!balanced) {
    message("Note: the data are not fully balanced; ",
            sum(tab == 0), " Genotype x Environment cell(s) are empty. ",
            "The fast eigen path is disabled automatically.")
  }

  list(Y = Y, M = M, GM = GM, lines = common_lines, snps = common_snps,
       balanced = balanced, report = report, trait = trait)
}

#' Create a directory if it does not exist (quietly)
ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

#' Append rows to a csv file, writing the header only once
append_csv <- function(df, path) {
  ensure_dir(dirname(path))
  write_header <- !file.exists(path)
  utils::write.table(df, path, sep = ",", row.names = FALSE,
                     col.names = write_header, append = !write_header,
                     quote = FALSE)
  invisible(path)
}
