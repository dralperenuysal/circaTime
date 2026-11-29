# Summary statistics for run_transfer_benchmark_common_genes.R. Post hoc analysis.
# Run from the project root: Rscript benchmarks/run_transfer_statistics.R
# near_constant: mean resultant length of a tissue's predicted phases > 0.9 (the true
# phases are evenly spread, resultant length ~0, in both test sets).

d <- utils::read.csv("benchmarks/results/revision_transfer_common_genes.csv")
p <- utils::read.csv("benchmarks/results/revision_transfer_common_genes_persample.csv")

R <- stats::aggregate(pred ~ direction + method + tissue, data = p,
                      FUN = function(x) Mod(mean(exp(1i * x / 24 * 2 * pi))))
rows <- list()
for (dd in unique(d$direction)) {
  sub <- d[d$direction == dd, ]
  mat <- sapply(split(sub, sub$method), function(z) z$circular_mae[order(z$tissue)])
  others <- setdiff(colnames(mat), "timetable")
  pv <- sapply(others, function(m) {
    stats::wilcox.test(mat[, "timetable"], mat[, m], paired = TRUE, exact = FALSE)$p.value
  })
  fr <- stats::friedman.test(mat)
  for (m in colnames(mat)) {
    rows[[paste(dd, m)]] <- data.frame(
      direction = dd, method = m, n_tissues = nrow(mat),
      mean_mae = mean(mat[, m]), median_mae = stats::median(mat[, m]),
      near_constant_tissues = sum(R$pred[R$direction == dd & R$method == m] > 0.9),
      friedman_chisq = unname(fr$statistic), friedman_p = fr$p.value,
      p_holm_vs_timetable = if (m == "timetable") NA else stats::p.adjust(pv, "holm")[[m]]
    )
  }
}
out <- do.call(rbind, rows)
utils::write.csv(out, "benchmarks/results/revision_transfer_common_genes_statistics.csv",
                 row.names = FALSE)
print(out, row.names = FALSE, digits = 4)
