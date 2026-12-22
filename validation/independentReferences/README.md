# Comparison with code written by others, in Python and R

`runIndependentReferences_v001.m` compares the toolbox with generators and surrogate methods from other packages. MATLAB writes the inputs, the Python and R scripts here run the other packages, and MATLAB scores everything the same way: `estimateWhittleAlpha` over 1-20 Hz, and, for surrogates, the noise of the first and second differences after a 10 Hz low-pass, as in `tabletSmoothing/checkSurrogateDerivatives_v001`. Each run is compared with the two files in `expected/`.

## Generators

Alpha 2, 2.5, 3.5, 4.5, 5.5 and 6.5 (odd integers have no exact reference), fs 133 and 240 Hz, 1000 and 3000 samples, 200 series per cell.

| Generator | Package | Median estimate minus nominal alpha, over all cells | SD, 3000 samples |
|---|---|---|---|
| `noiseXu`, default Phi 0.99 | this toolbox | -0.11 to -0.02 | 0.09 to 0.13 |
| `noiseXu`, Phi 1 | this toolbox | -0.10 to -0.01 | 0.09 to 0.13 |
| Exact reference (Davies-Harte fGn, integrated) | `validation/exactReference` | -0.16 to +0.01 | 0.08 to 0.13 |
| `powerlaw_psd_gaussian` (Timmer and König 1995) | colorednoise (Python) | -0.03 to +0.02 | 0.09 to 0.13 |
| `sim_powerlaw` (Timmer and König 1995, spectral rotation) | NeuroDSP (Python) | -0.04 to +0.03 | 0.09 to 0.13 |
| `sim_frac_brownian_motion`, alpha 2 and 2.5 only (its range) | NeuroDSP (Python) | -0.14 to -0.01 | 0.09 to 0.13 |
| `simFGN0`, integrated | longmemo (R) | -0.16 to +0.02 | 0.09 to 0.14 |
| `fracdiff.sim`, integrated | fracdiff (R) | -0.10 to +0.00 | 0.09 to 0.15 |
| `arfima.sim` with `dint` | arfima (R) | -0.09 to +0.00 | 0.09 to 0.14 |

The estimator refused none of the 40,000 series. Every generator gave the exponent it was asked for to within 0.16, up to alpha 6.5. The integrated references do not have an exact power law near the top of the band (the difference operator bends it), which is why they and longmemo read up to 0.16 low at alpha 3.5 and 5.5; colorednoise and `sim_powerlaw` shape the spectrum directly and read within 0.04. Full table: `expected/runIndependentReferences_v001_generators.csv`.

## Surrogates

Sources: 50 exact references per alpha (fs 133 Hz, 3000 samples), and each axis of each public tablet recording (Cook et al. controls, 188 axes; Hickman et al. placebo day, 718 axes), with the tracing frequency stripped (`harmonicTemplate`, K = 1). Median surrogate alpha minus source alpha, and for the tablets the share of surrogates whose velocity and acceleration noise are within 5% of the source's:

| Method | Exact ref. alpha 2 | 3.5 | 4.5 | 6.5 | Cook controls | Hickman placebo | Tablets: velocity, acceleration within 5% |
|---|---|---|---|---|---|---|---|
| `fftnoise` (bundled; Grinsted) | -0.02 | -1.39 | -2.48 | -4.46 | -2.48 | -2.71 | 27%, 3%; 38%, 10% |
| nolitsa `ft` | -0.01 | -1.40 | -2.51 | -4.50 | -2.51 | -2.73 | 27%, 4%; 38%, 9% |
| nolitsa `iaaft` | +0.00 | -1.35 | -2.53 | -4.46 | -2.51 | -2.76 | 22%, 1%; 36%, 5% |
| nolitsa `ft` on its `mismatch()` segment | -0.02 | -1.39 | -2.50 | -4.46 | -0.98 | -1.46 | 80%, 44%; 80%, 49% |
| nonlinearTseries `FFTsurrogate` | +0.01 | -1.37 | -2.46 | -4.46 | -2.47 | -2.70 | 27%, 4%; 38%, 9% |
| `shapeNoise` | -0.02 | +0.02 (41 of 50) | -0.02 (12 of 50) | no surrogate (0 of 50) | -0.00 (187 of 188) | -0.02 (688 of 718) | 100%, 100%; 100%, 100% |

Every method that randomises the phases of the whole series, in MATLAB, Python or R, loses the steep exponent: from alpha 3.5 upwards the surrogate reads 1.4 to 4.5 lower, and its acceleration noise is tens to thousands of times that of the source. This is the end mismatch (Schreiber and Schmitz 2000). Choosing the best-matched segment first (nolitsa's `mismatch()`, Ehlers et al. 1998) helps on the tablet recordings but not on the steep references. `shapeNoise` keeps the exponent and the derivative noise whenever it returns a surrogate. On steep noise with no low-frequency break it often returns none, with an error rather than a wrong surrogate: 41 of 50 at alpha 3.5, 12 of 50 at 4.5 and none above (see the `shapeNoise` help). The tablet counts differ slightly from `tabletSmoothing/checkRealAcceptance_v001` (688 against 690 of 718) because the seeds differ. Full table: `expected/runIndependentReferences_v001_surrogates.csv`.

[walkthrough.md](walkthrough.md) explains each Python and R call for MATLAB users: its settings, the nearest MATLAB function, what to check, and which choices are ours rather than the packages' defaults. Corrections are welcome.

## Run it

Python with colorednoise, neurodsp and nolitsa; R with longmemo, fracdiff, arfima and nonlinearTseries. The versions behind `expected/` are in `versions_v001.txt`; other versions may change the numbers. Signal Processing Toolbox is needed for the low-pass; the Parallel Computing Toolbox is optional. About 4 minutes with 10 workers.

```matlab
runIndependentReferences_v001("path/to/python", "path/to/Rscript", ...
    CookFolder="path/to/Paper Version_FINAL", HickmanFolder="path/to/Study 2")   % data folders: see tabletSmoothing/README.md
```

Without the two folders only the generators and the exact-reference surrogates are run, and the comparison with `expected/` will report a difference.

## References

- Timmer, J., & König, M. (1995). On generating power law noise. *Astronomy and Astrophysics*, 300, 707-710.
- Ehlers, C. L., Havstad, J., Prichard, D., & Theiler, J. (1998). Low doses of ethanol reduce evidence for nonlinear structure in brain activity. *Journal of Neuroscience*, 18(18), 7474-7486.
- Schreiber, T., & Schmitz, A. (2000). Surrogate time series. *Physica D*, 142(3-4), 346-382.
- Packages: colorednoise (Patzelt), NeuroDSP (Cole et al. 2019, *Journal of Open Source Software*, 4(36), 1272), nolitsa (Mannattil), longmemo (Beran, Maechler), fracdiff (Fraley, Maechler), arfima (Veenstra), nonlinearTseries (Garcia).
