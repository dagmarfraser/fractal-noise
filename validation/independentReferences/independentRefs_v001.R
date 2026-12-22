# independentRefs_v001.R  R arm of runIndependentReferences_v001.m (fractal-noise validation).
# Usage:  Rscript independentRefs_v001.R generate  <manifest.csv> <outdir>
#         Rscript independentRefs_v001.R surrogate <sourcedir>    <outdir>
# generate: shallow long-memory noise of exponent a0 = alpha - 2k in (-1, 1), integrated k times (cumsum), so alpha = a0 + 2k:
#   longmemo::simFGN0(n, H)          fGn, H = (a0 + 1) / 2
#   fracdiff::fracdiff.sim(n, d)     ARFIMA(0, d, 0), d = a0 / 2
#   arfima::arfima.sim(n, dfrac, dint)  ARFIMA(0, d, 0) with k integrations done by the package itself
# surrogate: nonlinearTseries::FFTsurrogate of each source (one column CSV).
# Seeds: set.seed per manifest row and generator, and per source (from the file name).
a <- commandArgs(TRUE)
suppressMessages({library(longmemo); library(fracdiff); library(arfima); library(nonlinearTseries)})
w <- function(X, f) write.table(X, f, sep = ",", row.names = FALSE, col.names = FALSE)
if (a[1] == "generate") {
  man <- read.csv(a[2], stringsAsFactors = FALSE); dir.create(a[3], showWarnings = FALSE, recursive = TRUE)
  for (i in seq_len(nrow(man))) {
    r <- man[i, ]; k <- floor((r$alpha + 1) / 2); a0 <- r$alpha - 2 * k; n <- r$N
    integ <- function(x) { for (j in seq_len(k)) x <- cumsum(x); x }
    gens <- list(longmemo_fgn = function() integ(simFGN0(n, H = (a0 + 1) / 2)),
                 fracdiff = function() integ(fracdiff.sim(n, d = a0 / 2)$series),
                 arfima = function() as.numeric(arfima.sim(n, model = list(dfrac = a0 / 2, dint = k)))[seq_len(n)])
    for (g in seq_along(gens)) {
      set.seed((r$seed + 7919 * g) %% .Machine$integer.max)
      X <- replicate(r$reps, gens[[g]]())
      stopifnot(nrow(X) == n, ncol(X) == r$reps)
      w(X, file.path(a[3], sprintf("%s__%s.csv", names(gens)[g], r$cell)))
    }
  }
  cat(sprintf("R generate: %d cells\n", nrow(man)))
} else if (a[1] == "surrogate") {
  dir.create(file.path(a[3], "nonlinearTseries_fft"), showWarnings = FALSE, recursive = TRUE)
  files <- sort(list.files(a[2], pattern = "\\.csv$"))
  for (f in files) {
    x <- scan(file.path(a[2], f), quiet = TRUE)
    set.seed(sum(utf8ToInt(f) * seq_along(utf8ToInt(f))) %% .Machine$integer.max)
    w(as.numeric(FFTsurrogate(x, n.samples = 1)), file.path(a[3], "nonlinearTseries_fft", f))
  }
  cat(sprintf("R surrogate: %d sources\n", length(files)))
} else stop("mode must be generate or surrogate")
