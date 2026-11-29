# Cross-platform transfer figure (all four engines, both directions). Reads only the
# CSVs written by run_transfer_benchmark_common_genes.R; base graphics.
# Run from the project root: Rscript benchmarks/plot_transfer_figure.R

d <- utils::read.csv("benchmarks/results/revision_transfer_common_genes.csv")
p <- utils::read.csv("benchmarks/results/revision_transfer_common_genes_persample.csv")
R <- stats::aggregate(pred ~ direction + method + tissue, data = p,
                      FUN = function(x) Mod(mean(exp(1i * x / 24 * 2 * pi))))

tissues <- c("Adr", "Aor", "Bstm", "BFat", "Cer", "Hrt", "Hyp", "Kid", "Liv", "Lun", "Mus", "WFat")
methods <- c("timetable", "taufisher", "zeitzeiger", "timesignatr")
labels <- c("Timetable", "tauFisher", "ZeitZeiger", "TimeSignature")
panels <- c(microarray_to_rnaseq = "A. Microarray to RNA-seq",
            rnaseq_to_microarray = "B. RNA-seq to microarray")
pal <- grDevices::hcl.colors(100, "Blues 3", rev = TRUE)

drawFigure <- function() {
  graphics::par(mfrow = c(1, 2), mar = c(6, 4, 3, 1))
  for (dd in names(panels)) {
    pick <- function(df, col) outer(tissues, methods, Vectorize(function(t, m) {
      df[[col]][df$direction == dd & df$tissue == t & df$method == m]
    }))
    mae <- pick(d, "circular_mae")
    const <- pick(R, "pred") > 0.9
    flip <- rev(seq_along(tissues))
    graphics::image(seq_along(methods), seq_along(tissues), t(mae[flip, ]),
                    col = pal, zlim = c(0, 7), axes = FALSE, xlab = "", ylab = "",
                    main = panels[[dd]])
    graphics::axis(1, seq_along(methods), labels, las = 2, cex.axis = 0.85)
    graphics::axis(2, seq_along(tissues), tissues[flip], las = 1, cex.axis = 0.85)
    for (i in seq_along(tissues)) for (j in seq_along(methods)) {
      v <- mae[flip[i], j]
      graphics::text(j, i, paste0(sprintf("%.2f", v), if (const[flip[i], j]) "*" else ""),
                     cex = 0.75, col = if (v > 3.8) "white" else "black")
    }
    graphics::box()
  }
}

grDevices::pdf("paper/figures/fig_transfer.pdf", width = 9, height = 5.2)
drawFigure()
invisible(grDevices::dev.off())
grDevices::png("paper/figures/fig_transfer.png", width = 1350, height = 780, res = 150)
drawFigure()
invisible(grDevices::dev.off())
cat("Wrote paper/figures/fig_transfer.pdf and .png\n")
