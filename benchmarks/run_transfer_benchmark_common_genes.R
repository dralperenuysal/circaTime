# Cross-platform transfer benchmark with circaTime >= 1.1.4, whose transferPhase()
# fits each engine only on genes also present in the test set (gene NAMES only; no
# test values or labels). Companion to run_transfer_benchmark.R, whose committed
# results were produced before that change (3 engines returned all-NA).
#
# Not part of the package build (.Rbuildignore). Does not overwrite the original
# results. Run from the project root:
#   Rscript benchmarks/run_transfer_benchmark_common_genes.R [outDir [tissue ...]]
# Settings match run_transfer_benchmark.R, plus a tauFisher seed.

suppressMessages({
  library(pkgload)
  library(SummarizedExperiment)
})
pkgload::load_all(".", quiet = TRUE)

args <- commandArgs(trailingOnly = TRUE)
outDir <- if (length(args) >= 1) args[1] else "benchmarks/results"

seMicro <- readRDS("benchmarks/data/GSE54650_se.rds")
seRnaseq <- readRDS("benchmarks/data/GSE54651_se.rds")

tissues <- intersect(unique(seMicro$tissue), unique(seRnaseq$tissue))
if (length(args) >= 2) tissues <- intersect(tissues, args[-1])
stopifnot(length(tissues) > 0)

engineArgs <- list(
  timetable = list(fit = list(nGenes = 100, minCor = 0.5)),
  taufisher = list(fit = list(method = c("JTK", "LS"), thres = 1.01,
                              nrep = 1, numbasis = 5, seed = 1)),
  zeitzeiger = list(),
  timesignatr = list(fit = list(seed = 1))
)

directions <- list(
  list(name = "microarray_to_rnaseq", trainSe = seMicro, testSe = seRnaseq),
  list(name = "rnaseq_to_microarray", trainSe = seRnaseq, testSe = seMicro)
)

dir.create(outDir, showWarnings = FALSE, recursive = TRUE)
summaryPath <- file.path(outDir, "revision_transfer_common_genes.csv")
persamplePath <- file.path(outDir, "revision_transfer_common_genes_persample.csv")

results <- list()
residuals <- list()
for (dir in directions) {
  for (tis in tissues) {
    trainT <- dir$trainSe[, dir$trainSe$tissue == tis]
    testT <- dir$testSe[, dir$testSe$tissue == tis]
    for (m in names(engineArgs)) {
      message(sprintf("[%s] %s %s %s", format(Sys.time()), dir$name, tis, m))
      # transferPhase() catches fit/predict errors itself: NA predictions,
      # n_failed > 0 and the error text in the log.
      tb <- transferPhase(
        trainT, testT,
        truth_col = "phase", methods = m,
        train_assay_name = "logExpr", test_assay_name = "logExpr",
        engineArgs = engineArgs[m]
      )
      key <- paste(dir$name, tis, m)
      results[[key]] <- cbind(direction = dir$name, tissue = tis, tb$summary)
      residuals[[key]] <- cbind(direction = dir$name, tissue = tis, tb$residuals)
      # rewritten after every fit so a crash keeps the finished part
      write.csv(do.call(rbind, results), summaryPath, row.names = FALSE)
      write.csv(do.call(rbind, residuals), persamplePath, row.names = FALSE)
    }
  }
}

summaryDf <- do.call(rbind, results)
rownames(summaryDf) <- NULL
print(summaryDf, row.names = FALSE)
cat("\nMean circular MAE over tissues with predictions (see n_tissues):\n")
ok <- summaryDf[summaryDf$n > 0, ]
print(merge(
  stats::aggregate(circular_mae ~ direction + method, data = ok, FUN = mean),
  stats::setNames(
    stats::aggregate(tissue ~ direction + method, data = ok, FUN = length),
    c("direction", "method", "n_tissues")
  )
), row.names = FALSE)
cat("\n")
print(sessionInfo())
