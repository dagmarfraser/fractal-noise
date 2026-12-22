# The Python and R calls, explained for MATLAB users

This page goes through every call `runIndependentReferences` makes to a Python or R package. For each call it gives the settings used, the nearest MATLAB equivalent, and what to check to be sure the package was used correctly. The toolbox authors work in MATLAB. We used each package as its documentation describes, with its defaults wherever we could. The non-default choices are listed under "Choices that are ours" below. If you maintain one of these packages, or use it more than we do, and see a call that does not do what we say, please open an issue on the [fractal-noise repository](https://github.com/dagmarfraser/fractal-noise/issues). We will correct the script and the numbers.

## How the three languages fit together

MATLAB does all the scoring, so differences between packages cannot come from a different estimator.

1. MATLAB writes a manifest (generator, alpha, fs, N, number of series and seed; for surrogates, the file and seeds of each source) and, for surrogates, one CSV per source series.
2. `independentRefs.py` and `independentRefs.R` read those files, call their packages, and write CSVs.
3. MATLAB reads every CSV and scores it with `estimateWhittleAlpha` over 1-20 Hz. For surrogates it also compares the velocity and acceleration noise.

Each external program is started with `system(...)` (see `runChecked` in the MATLAB file), and a nonzero exit stops the run. The package versions are written to `versions.txt` at the start of each run; those behind `expected/` are in `versions.txt`.

## Generators

alpha is the exponent of the power spectrum, P(f) proportional to 1/f^alpha. Some packages use other parameters, and the conversion is given for each.

| Call (language) | Settings | Nearest MATLAB | What to check |
|---|---|---|---|
| `colorednoise.powerlaw_psd_gaussian(alpha, N, random_state=seed)` (Python) | Exponent given directly as alpha. `fmin` left at its default, 0. `random_state` only sets the seed. | `noiseXu(N, alpha, 1, fs)`, or the bundled `fftnoise` given a 1/f^alpha amplitude | The package's own docstring: "exponent ... S(f) = (1 / f)**beta". The median estimate is within 0.03 of alpha in every cell. |
| `neurodsp.sim.sim_powerlaw(n_seconds, fs, exponent=-alpha)` (Python) | NeuroDSP writes the spectrum as f^exponent, so exponent = -alpha. `f_range=None` (its default: no filter). | as above | The docstring: "P(f)=f^exponent", made by "spectrally rotating white noise" (Timmer and König 1995, like colorednoise). Within 0.04 in every cell. |
| `neurodsp.sim.sim_frac_brownian_motion(n_seconds, fs, exponent=-alpha)` (Python) | Only at alpha 2 and 2.5. Its docstring gives exponent = -(2 hurst + 1) with the Hurst parameter between 0 and 1, so it covers exponents -1 to -3; higher alphas were not run (at -3 itself it stopped with a numerical error in our smoke test). `hurst` left at its default (None, so the exponent is used). | `exactRefSeries(N, alpha)` with alpha in (1, 3) | Within 0.14 of alpha. |
| `longmemo::simFGN0(n, H)`, summed k times (R) | Fractional Gaussian noise with H = (alpha0 + 1)/2, where alpha0 = alpha - 2k lies between -1 and 1 and k = floor((alpha + 1)/2). `cumsum` k times raises the exponent by 2k. No other settings. | `exactRefSeries(N, alpha)`, which does the same with Davies-Harte fGn and `cumsum` | Gives almost the same biases as the MATLAB exact references (-0.16 at the worst cell for both), as it should if both are right. |
| `fracdiff::fracdiff.sim(n, d = alpha0/2)$series`, summed k times (R) | ARFIMA(0, d, 0); d = alpha0/2 because an ARFIMA spectrum falls as f^-2d at low frequencies. `ar`, `ma`, `n.start` and the innovations left at their defaults (no AR or MA terms, Gaussian innovations, the package's default burn-in). | none in the toolbox; the closest is `exactRefSeries` | Within 0.10 of alpha. |
| `arfima::arfima.sim(n, model = list(dfrac = alpha0/2, dint = k))` (R) | The same ARFIMA(0, d, 0), but the package integrates k times itself (`dint`), so we do not `cumsum`. Everything else at its defaults. Returns exactly n values. | as above | Within 0.09 of alpha. Agreement with `fracdiff`, which we integrate ourselves, checks the integration step both ways. |

## Surrogates

Each method gets one series and returns one surrogate of the same length. `nolitsa_mismatch_ft` is the exception: it is compared with the segment it was made from.

| Call (language) | Settings | Nearest MATLAB | What to check |
|---|---|---|---|
| `nolitsa.surrogates.ft(x)` (Python) | No options. Keeps the amplitude of every Fourier coefficient and randomises the phases. | `fftnoise(fft(x), 1)` (bundled, Grinsted) | Its median change in alpha agrees with `fftnoise` to within 0.04 in every row of the surrogate table. Two independent codes for the same algorithm should agree, and they do. |
| `nolitsa.surrogates.iaaft(x)` (Python) | Defaults: `maxiter=1000`, `atol=1e-8`, `rtol=1e-10`. Iterated amplitude-adjusted surrogate: keeps the values of x as well as, nearly, its spectrum. We use the first output (the surrogate) and ignore the iteration count and error. | none in the toolbox | Within 0.06 of `fftnoise` in every row, as expected for Gaussian-like series. |
| `nolitsa.surrogates.mismatch(x)`, then `ft` of that segment (Python) | Defaults: `weight=0.5`, `neigh=3`, and its own choice of length (the largest power of 2, 3, 5, 7 or 11 that fits). See the first item under "Choices that are ours" for the one exception. Finds the segment whose two ends match best (Ehlers et al. 1998). | `shapeNoise` does a related search for a segment whose ends meet, inside its own algorithm | The segment ends it chose are written to `mismatch_ends.csv` and used by MATLAB, so both sides compare the same samples. |
| `nonlinearTseries::FFTsurrogate(x, n.samples = 1)` (R) | `n.samples = 1` asks for one surrogate; no other options. Phase randomisation, like `ft`. | `fftnoise` | Its median change in alpha agrees with `fftnoise` to within 0.03 in every row. |

## Choices that are ours

These go beyond the packages' defaults. Each one could change a number.

- **`mismatch` length.** When nolitsa's default length is the whole series, or leaves fewer than its 3 end samples spare, `mismatch` has no segment to compare and stops with an error. We then use the next smaller length from the same list. This was needed for some tablet recordings.
- **Integration.** For longmemo and fracdiff we sum the series k times ourselves (`cumsum` in R), to reach alpha above 1. This is the standard construction (an integrated fGn or ARFIMA). arfima does the same through its `dint` option.
- **Length.** NeuroDSP takes a duration, not a number of samples. We ask for (N + 2)/fs seconds and keep the first N samples, so rounding cannot give one sample too few.
- **Seeds.** Each generator and cell, and each surrogate source, gets its own seed, drawn from a MATLAB random stream that belongs to it and written in the manifest, so a rerun gives the same numbers. colorednoise does not use NumPy's global seed, so it is given `random_state` drawn from it.
- **Scoring.** All series are scored by this toolbox's `estimateWhittleAlpha`, not by each package's own estimator.

## References

- Ehlers, C. L., Havstad, J., Prichard, D., & Theiler, J. (1998). Low doses of ethanol reduce evidence for nonlinear structure in brain activity. *Journal of Neuroscience*, 18(18), 7474-7486. https://doi.org/10.1523/JNEUROSCI.18-18-07474.1998
- Timmer, J., & König, M. (1995). On generating power law noise. *Astronomy and Astrophysics*, 300, 707-710.
