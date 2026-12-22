# independentRefs.R  R arm of runIndependentReferences.m (fractal-noise validation).
# Usage:  Rscript independentRefs.R generate  <manifest.csv> <outdir>
#         Rscript independentRefs.R surrogate <manifest.csv> <outdir>
# generate: one CSV per manifest row whose language is R; shallow long-memory noise of exponent a0 = alpha - 2k in (-1, 1), integrated k times (cumsum), so alpha = a0 + 2k:
#   longmemo::simFGN0(n, H)          fGn, H = (a0 + 1) / 2
#   fracdiff::fracdiff.sim(n, d)     ARFIMA(0, d, 0), d = a0 / 2
#   arfima::arfima.sim(n, dfrac, dint)  ARFIMA(0, d, 0) with k integrations done by the package itself
# surrogate: nonlinearTseries::FFTsurrogate of each source (one column CSV).
# Seeds: set.seed with the seed of the manifest row (setCellStream.m says where it comes from).
args <- commandArgs(TRUE)
mode <- args[1]; manifestFile <- args[2]; outdir <- args[3]
suppressMessages({library(longmemo); library(fracdiff); library(arfima); library(nonlinearTseries)})
manifest <- read.csv(manifestFile, stringsAsFactors = FALSE, colClasses = c(file = "character"))
save <- function(X, file) write.table(X, file, sep = ",", row.names = FALSE, col.names = FALSE)

generate <- function(generator, alpha, n) {
  k <- floor((alpha + 1) / 2)                 # number of integrations
  a0 <- alpha - 2 * k                         # exponent before them, in (-1, 1)
  if (generator == "arfima")                  # integrates by itself
    return(as.numeric(arfima.sim(n, model = list(dfrac = a0 / 2, dint = k)))[seq_len(n)])
  x <- switch(generator,
    longmemo_fgn = simFGN0(n, H = (a0 + 1) / 2),
    fracdiff = fracdiff.sim(n, d = a0 / 2)$series,
    stop("unknown generator: ", generator))
  for (j in seq_len(k)) x <- cumsum(x)
  x
}

if (mode == "generate") {
  manifest <- manifest[manifest$language == "R", ]
  for (i in seq_len(nrow(manifest))) {
    r <- manifest[i, ]
    set.seed(r$seed)
    X <- replicate(r$series, generate(r$generator, r$alpha, r$N))
    stopifnot(nrow(X) == r$N, ncol(X) == r$series)
    save(X, file.path(outdir, r$file))
  }
  cat(sprintf("R generate: %d files\n", nrow(manifest)))
} else if (mode == "surrogate") {
  methodDir <- file.path(outdir, "nonlinearTseries_fft")
  dir.create(methodDir)
  for (i in seq_len(nrow(manifest))) {
    r <- manifest[i, ]
    x <- scan(file.path(dirname(manifestFile), r$file), quiet = TRUE)
    set.seed(r$rSeed)
    save(as.numeric(FFTsurrogate(x, n.samples = 1)), file.path(methodDir, r$file))
  }
  cat(sprintf("R surrogate: %d sources\n", nrow(manifest)))
} else stop("mode must be generate or surrogate")
