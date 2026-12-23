# Comparison with code written by others, in Python and R

`runIndependentReferences.m` compares the toolbox with generators and surrogate methods from other packages. MATLAB writes the inputs, the Python and R scripts here run the other packages, and MATLAB scores everything the same way: `estimateWhittleAlpha` over 1-20 Hz, and, for surrogates, the noise of the first and second differences after a 10 Hz low-pass, as in `tabletSmoothing/checkSurrogateDerivatives`. Each run is compared with the two files in `expected/`.

## Generators

Alpha 2, 2.5, 3.5, 4.5, 5.5 and 6.5 (odd integers have no exact reference), fs 133 and 240 Hz, 1000 and 3000 samples, 200 series per cell and three master seeds. Ranges are over all cells and seeds.

| Generator | Package | Median estimate minus nominal alpha, over all cells | SD, 3000 samples |
|---|---|---|---|
| `noiseXu`, default Phi 0.99 | this toolbox | -0.12 to -0.02 | 0.09 to 0.14 |
| `noiseXu`, Phi 1 | this toolbox | -0.12 to +0.01 | 0.09 to 0.14 |
| Exact reference (Davies-Harte fGn, integrated) | `validation/exactReference` | -0.17 to +0.02 | 0.09 to 0.14 |
| `powerlaw_psd_gaussian` (Timmer and König 1995) | colorednoise (Python) | -0.05 to +0.02 | 0.08 to 0.14 |
| `sim_powerlaw` (Timmer and König 1995, spectral rotation) | NeuroDSP (Python) | -0.04 to +0.05 | 0.09 to 0.14 |
| `sim_frac_brownian_motion`, alpha 2 and 2.5 only (its range) | NeuroDSP (Python) | -0.15 to +0.00 | 0.09 to 0.13 |
| `simFGN0`, integrated | longmemo (R) | -0.17 to +0.01 | 0.09 to 0.14 |
| `fracdiff.sim`, integrated | fracdiff (R) | -0.11 to +0.01 | 0.08 to 0.14 |
| `arfima.sim` with `dint` | arfima (R) | -0.11 to +0.02 | 0.09 to 0.14 |

The estimator refused none of the 120,000 series. Every generator gave the exponent it was asked for to within 0.18, up to alpha 6.5. The integrated references do not have an exact power law near the top of the band (the difference operator bends it), which is why they and longmemo read up to 0.17 low at alpha 3.5 and 5.5; colorednoise and `sim_powerlaw` shape the spectrum directly and read within 0.06. Full table: `expected/runIndependentReferences_generators.csv`.

## Surrogates

Sources: 50 exact references per alpha (fs 133 Hz, 3000 samples), and each axis of each public tablet recording (Cook et al. controls, 188 axes; Hickman et al. placebo day, 718 axes), with the tracing frequency stripped (`harmonicTemplate`, K = 1). Everything is run with three master seeds, and the table gives the lowest and highest result. Median surrogate alpha minus source alpha, and for the tablets the share of surrogates whose velocity and acceleration noise are within 5% of the source's:

| Method | Exact ref. alpha 2 | 3.5 | 4.5 | 6.5 | Cook controls | Hickman placebo | Tablets: velocity, acceleration within 5% |
|---|---|---|---|---|---|---|---|
| `fftnoise` (bundled; Grinsted) | -0.03 to +0.01 | -1.40 to -1.35 | -2.50 to -2.48 | -4.48 to -4.46 | -2.49 to -2.48 | -2.74 | 28%, 3 to 4%; 38%, 8% |
| nolitsa `ft` | -0.01 | -1.40 to -1.36 | -2.51 to -2.47 | -4.46 to -4.43 | -2.50 to -2.48 | -2.75 to -2.70 | 28%, 3 to 4%; 38%, 8% |
| nolitsa `iaaft` | -0.03 to -0.00 | -1.40 to -1.37 | -2.51 to -2.44 | -4.50 to -4.44 | -2.53 to -2.49 | -2.80 to -2.78 | 22 to 24%, 0 to 1%; 36 to 37%, 5 to 6% |
| nolitsa `ft` on its `mismatch()` segment | -0.00 to +0.02 | -1.41 to -1.32 | -2.52 to -2.45 | -4.50 to -4.42 | -1.05 to -1.04 | -1.45 to -1.42 | 79%, 44 to 45%; 80%, 47 to 48% |
| nonlinearTseries `FFTsurrogate` | -0.02 to +0.01 | -1.38 to -1.35 | -2.52 to -2.43 | -4.49 to -4.44 | -2.49 | -2.76 to -2.71 | 28%, 4%; 38%, 8% |
| `shapeNoise` | -0.02 to -0.00 | -0.01 to +0.05 (39 to 45 of 50) | -0.08 to +0.07 (11 to 13 of 50) | no surrogate (0 of 50) | -0.00 to +0.01 (187 to 188 of 188) | -0.02 to -0.01 (694 to 697 of 718) | 100%, 100%; 100%, 99.6 to 99.9% |

The comparison is not like for like. The other methods get one draw each, whatever it looks like. `shapeNoise` draws up to 20 times and is scored only when it accepts a draw, so part of its accuracy is selection; the numbers in brackets say how often it returned one. The nearest like-for-like comparison is nolitsa `ft` on its `mismatch()` segment, which also matches the ends.

Every method that randomises the phases of the whole series, in MATLAB, Python or R, loses the steep exponent: from alpha 3.5 upwards the surrogate reads 1.3 to 4.5 lower, and its acceleration noise is tens to thousands of times that of the source. This is the end mismatch (Schreiber and Schmitz 2000). Choosing the best-matched segment first (nolitsa's `mismatch()`, Ehlers et al. 1998) helps on the tablet recordings but not on the steep references. Whenever `shapeNoise` returns a surrogate, its exponent is within 0.3 of the source's (that is how a draw is selected), and on the tablets its velocity and acceleration noise are within 10%. On the exact references the velocity noise is within 3%; the acceleration noise is within 5% for every surrogate up to alpha 2.5 and for 82 to 90% at 3.5, where the largest difference was 21%. On steep noise with no low-frequency break it often returns none, with an error rather than a wrong surrogate: it made 39 to 45 of 50 at alpha 3.5, 11 to 13 at 4.5, 0 to 2 at 5.5 and none at 6.5 (see the `shapeNoise` help). The tablet surrogates are the first repeat of `tabletSmoothing/checkRealAcceptance`, draw for draw. Full table: `expected/runIndependentReferences_surrogates.csv`.

[walkthrough.md](walkthrough.md) explains each Python and R call for MATLAB users: its settings, the nearest MATLAB function, what to check, and which choices are ours rather than the packages' defaults. Corrections are welcome.

## Run it

Python with colorednoise, neurodsp and nolitsa; R with longmemo, fracdiff, arfima and nonlinearTseries. The versions behind `expected/` are in `versions.txt`; other versions may change the numbers. Signal Processing Toolbox is needed for the low-pass; the Parallel Computing Toolbox is optional. About 13 minutes with 10 workers. Every series and surrogate has its own random stream or seed, listed in the two manifests the run writes (see `tabletSmoothing/setCellStream`).

```matlab
runIndependentReferences("path/to/python", "path/to/Rscript", ...
    CookFolder="path/to/Paper Version_FINAL", HickmanFolder="path/to/Study 2")   % data folders: see tabletSmoothing/README.md
```

Without the two folders only the generators and the exact-reference surrogates are run, and the comparison with `expected/` will report a difference.

## References

- Timmer, J., & König, M. (1995). On generating power law noise. *Astronomy and Astrophysics*, 300, 707-710.
- Ehlers, C. L., Havstad, J., Prichard, D., & Theiler, J. (1998). Low doses of ethanol reduce evidence for nonlinear structure in brain activity. *Journal of Neuroscience*, 18(18), 7474-7486.
- Schreiber, T., & Schmitz, A. (2000). Surrogate time series. *Physica D*, 142(3-4), 346-382.
- Packages: colorednoise (Patzelt), NeuroDSP (Cole et al. 2019, *Journal of Open Source Software*, 4(36), 1272), nolitsa (Mannattil), longmemo (Beran, Maechler), fracdiff (Fraley, Maechler), arfima (Veenstra), nonlinearTseries (Garcia).
