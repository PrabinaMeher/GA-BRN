# ==============================================================================
# 08_figures.R -- figures from metrics_summary.csv
#   Rscript scripts/08_figures.R [config/config_default.R]
#
# Fig_accuracy_by_density  PCC against marker density, one panel per CV scheme,
#                          one line per model, Scenario II and III, with the
#                          Scenario I baseline as a horizontal band
# Fig_gain_decomposition   the I -> III and III -> II components of the gain
# Fig_ndcg_by_density      NDCG@10 with the random-ranking baseline
# Base graphics only, so the figures are produced wherever R runs.
# ==============================================================================

source("R/setup.R")
args <- commandArgs(trailingOnly = TRUE)
config_file <- if (length(args) >= 1 && nzchar(args[1])) args[1] else "config/config_default.R"
source(config_file); ga_brn_load_code(".")
ensure_dir(cfg$figures_dir)

summ <- utils::read.csv(file.path(cfg$results_dir, "metrics_summary.csv"),
                        stringsAsFactors = FALSE)
pal <- c(Line = "#7E6148", M1 = "#3C5488", M2 = "#00A087", M3 = "#E64B35")

plot_metric <- function(metric, ylab, file, add_random = FALSE) {
  schemes <- unique(summ$scheme)
  grDevices::png(file.path(cfg$figures_dir, file),
                 width = 1400 * length(schemes), height = 2400, res = 300)
  op <- par(mfrow = c(2, length(schemes)), mar = c(4.2, 4.4, 2.6, 1))
  for (sc in c("II", "III")) for (sch in schemes) {
    d <- summ[summ$scenario == sc & summ$scheme == sch, ]
    base <- summ[summ$scenario == "I" & summ$scheme == sch, ]
    if (!nrow(d)) { plot.new(); next }
    ym <- d[[paste0(metric, "_mean")]]; ys <- d[[paste0(metric, "_se")]]
    ylim <- range(c(ym - ys, ym + ys, base[[paste0(metric, "_mean")]]), na.rm = TRUE)
    ylim <- ylim + c(-0.03, 0.05) * diff(ylim)
    plot(NA, xlim = range(d$density), ylim = ylim, xlab = "Markers in the relationship matrix",
         ylab = ylab, main = sprintf("Scenario %s, %s", sc, sch), log = "x")
    for (b in seq_len(nrow(base))) {
      abline(h = base[[paste0(metric, "_mean")]][b], lty = 3,
             col = pal[base$model[b]])
    }
    for (mo in unique(d$model)) {
      di <- d[d$model == mo, ]; di <- di[order(di$density), ]
      y <- di[[paste0(metric, "_mean")]]; s <- di[[paste0(metric, "_se")]]
      arrows(di$density, y - s, di$density, y + s, angle = 90, code = 3,
             length = 0.02, col = pal[mo])
      lines(di$density, y, col = pal[mo], lwd = 2)
      points(di$density, y, col = pal[mo], pch = 16)
    }
    if (add_random && "NDCG_random_mean" %in% names(d))
      abline(h = mean(d$NDCG_random_mean, na.rm = TRUE), lty = 2, col = "grey40")
    legend("bottomright", legend = names(pal), col = pal, lwd = 2, pch = 16,
           bty = "n", cex = 0.7)
  }
  par(op); grDevices::dev.off()
  message("Wrote ", file.path(cfg$figures_dir, file))
}

plot_metric("PCC_pooled", "Predictive ability (PCC)", "Fig_accuracy_by_density.png")
plot_metric("NDCG_pooled", "NDCG@10 (%)", "Fig_ndcg_by_density.png", add_random = TRUE)
plot_metric("RMSE_pooled", "RMSE", "Fig_rmse_by_density.png")

dec_file <- file.path(cfg$results_dir, "gain_decomposition.csv")
if (file.exists(dec_file)) {
  dec <- utils::read.csv(dec_file, stringsAsFactors = FALSE)
  grDevices::png(file.path(cfg$figures_dir, "Fig_gain_decomposition.png"),
                 width = 2600, height = 1200, res = 300)
  op <- par(mfrow = c(1, length(unique(dec$scheme))), mar = c(4.2, 4.4, 2.6, 1))
  for (sch in unique(dec$scheme)) {
    d <- dec[dec$scheme == sch, ]
    cells <- paste(d$model, d$density, sep = "\n")
    mat <- rbind(`enriched relationship matrix (I to III)` = d$gain_from_enriched_GRM,
                 `peak markers as fixed effects (III to II)` = d$gain_from_fixed_peaks)
    colnames(mat) <- cells
    barplot(mat, beside = FALSE, col = c("#3C5488", "#E64B35"), border = NA,
            las = 2, cex.names = 0.5, ylab = "Gain in PCC over Scenario I",
            main = sprintf("Decomposition of the gain, %s", sch))
    legend("topleft", legend = rownames(mat), fill = c("#3C5488", "#E64B35"),
           bty = "n", cex = 0.7)
  }
  par(op); grDevices::dev.off()
  message("Wrote ", file.path(cfg$figures_dir, "Fig_gain_decomposition.png"))
}
