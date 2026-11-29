# Two-panel figure for the manuscript's calibration + Bayesian-density story.
# Reads the CSVs written by run_phase3_calibration.R; the Bayesian density and
# interval come from the package's bayesianPhasePosterior(). Base graphics only
# (matches plotCalibration()'s own style in R/confidence.R).
# Run from the project root: Rscript benchmarks/plot_calibration_bayesian_figure.R

pkgload::load_all(".", quiet = TRUE)

calDf   <- utils::read.csv("benchmarks/results/phase3_calibration_GSE54650_timetable.csv")
calNaiveDf <- utils::read.csv("benchmarks/results/phase3_calibration_GSE54650_timetable_naive.csv")
residDf <- utils::read.csv("benchmarks/results/phase3_residuals_GSE54650_timetable.csv")

# Panel B example: one real Liver sample + its real bootstrap CI + the Bayesian
# interval from the bundled Liver model's residual pool (as in
# run_bayesian_ci_benchmark.R).
ex <- residDf[residDf$tissue == "Liv" & residDf$sample == "GSM1321202", ]
period <- 24
point <- ex$phase

livModel <- circaTime:::.referenceModels[["Mmusculus.Liv.timetable.microarray"]]
post <- bayesianPhasePosterior(point, livModel@residualPool, level = 0.8, nGrid = 721)
kappaLiv <- post$kappa
grid <- post$density[[1]]$phase
dens <- post$density[[1]]$density
bayesLo <- post$credible_lo
bayesHi <- post$credible_hi

bootLo <- ex$phase_lo
bootHi <- ex$phase_hi

# interval overlap (Jaccard) - both intervals are non-wrapping for this sample
interLo <- max(bayesLo, bootLo); interHi <- min(bayesHi, bootHi)
overlapLen <- max(0, interHi - interLo)
unionLen <- (bayesHi - bayesLo) + (bootHi - bootLo) - overlapLen
jaccard <- overlapLen / unionLen

drawFigure <- function() {
  graphics::par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2, 1))

  # --- Panel A: calibration curve ---
  graphics::plot(calDf$nominal, calDf$empirical,
    type = "b", pch = 19, col = "steelblue4", lwd = 2,
    xlim = c(0, 1), ylim = c(0, 1),
    xlab = "Nominal coverage", ylab = "Empirical coverage"
  )
  graphics::mtext("a", side = 3, adj = 0, line = 0.5, font = 2, cex = 1.2)
  graphics::abline(0, 1, lty = 2, col = "grey50")
  # Naive (no-residualPool) curve: full 5-level rerun of the same CV/bootstrap
  # design, via run_phase3_calibration_naive.R (benchmarks/results/*_naive.csv).
  graphics::lines(calNaiveDf$nominal, calNaiveDf$empirical, type = "b", pch = 4, col = "firebrick", lwd = 2)
  graphics::legend("bottomright", bty = "n", cex = 0.8,
    legend = c("residual-pool bootstrap", "no residual pool", "identity"),
    pch = c(19, 4, NA), lty = c(1, 1, 2), col = c("steelblue4", "firebrick", "grey50"))

  # --- Panel B: Bayesian posterior density with both intervals overlaid ---
  graphics::plot(grid, dens, type = "l", lwd = 2, col = "darkorange3",
    xlab = "Phase (h)", ylab = "Posterior density"
  )
  graphics::mtext("b", side = 3, adj = 0, line = 0.5, font = 2, cex = 1.2)
  graphics::abline(v = point, lty = 3, col = "grey40")
  graphics::segments(bootLo, 0, bootHi, 0, lwd = 6, col = grDevices::adjustcolor("steelblue4", 0.6))
  graphics::segments(bayesLo, -graphics::par("usr")[4] * 0.02, bayesHi, -graphics::par("usr")[4] * 0.02,
    lwd = 6, col = grDevices::adjustcolor("darkorange3", 0.6), xpd = TRUE)
  graphics::legend("topright", bty = "n", cex = 0.8,
    legend = c("bootstrap 80% CI", "Bayesian 80% credible", sprintf("overlap (Jaccard) = %.2f", jaccard)),
    lty = c(1, 1, NA), lwd = c(6, 6, NA), col = c("steelblue4", "darkorange3", NA))
}

grDevices::png("benchmarks/results/phase3_calibration_bayesian_figure.png",
                width = 1100, height = 550, res = 120)
drawFigure()
grDevices::dev.off()

dir.create("paper/figures", showWarnings = FALSE, recursive = TRUE)
grDevices::cairo_pdf("paper/figures/Fig2.pdf", width = 1100 / 120, height = 550 / 120)
drawFigure()
grDevices::dev.off()
grDevices::png("paper/figures/Fig2.png", width = 1100, height = 550, res = 120)
drawFigure()
grDevices::dev.off()

cat("Wrote benchmarks/results/phase3_calibration_bayesian_figure.png\n")
cat("Wrote paper/figures/Fig2.pdf and .png\n")
cat(sprintf("bootstrap CI: [%.2f, %.2f]h (width %.2fh)\n", bootLo, bootHi, bootHi - bootLo))
cat(sprintf("bayes CI:     [%.2f, %.2f]h (width %.2fh)\n", bayesLo, bayesHi, bayesHi - bayesLo))
cat(sprintf("sample %s kappa=%.1f\n", ex$sample, kappaLiv))
cat(sprintf("Jaccard overlap: %.3f\n", jaccard))
