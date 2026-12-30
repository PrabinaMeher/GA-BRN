# ==============================================================================
# 00_install_dependencies.R
# Rscript scripts/00_install_dependencies.R
# ==============================================================================

repos <- "https://cloud.r-project.org"

required <- c(
  "BGLR",         # Bayesian reaction norm models
  "rrBLUP",       # VanRaden genomic relationship matrix (A.mat)
  "data.table"    # fast reading of the genotype matrix
)
optional <- c(
  "ggplot2", "dplyr", "tidyr", "patchwork",  # figures
  "emmeans",                                  # stage-one BLUEs with a check
  "lme4", "multcompView"                      # heritability, compact letters
)

install_if_absent <- function(pkgs) {
  todo <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(todo)) install.packages(todo, repos = repos)
}

install_if_absent(required)
install_if_absent(optional)

# ---- GAPIT -------------------------------------------------------------------
# GAPIT3 provides BLINK, the association model used in the paper. It is not on
# CRAN. Either line below installs it; the source() route is the one the GAPIT
# authors document.
if (!requireNamespace("GAPIT", quietly = TRUE)) {
  message("GAPIT is not installed. To install it, run ONE of:\n",
          "  source('https://zzlab.net/GAPIT/GAPIT.library.R'); ",
          "source('https://zzlab.net/GAPIT/gapit_functions.txt')\n",
          "  remotes::install_github('jiabowang/GAPIT', dependencies = TRUE)\n",
          "Without GAPIT, set cfg$gwas_backend <- 'glm_pc' to use the ",
          "dependency-free association scan in R/utils_gwas.R.")
}

cat("\nInstalled versions\n")
for (p in c(required, optional, "GAPIT")) {
  v <- tryCatch(as.character(utils::packageVersion(p)), error = function(e) "not installed")
  cat(sprintf("  %-14s %s\n", p, v))
}
cat("\n"); print(sessionInfo()$R.version$version.string)
