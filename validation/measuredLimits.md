# Measured limits of the toolbox functions

The help of each function states its limits in a line or two. The measurements behind those lines are here, with the script that made each one. Up to v2.0.0 they were in the help text itself.

"Exact references" are k-fold integrated fractional Gaussian noise (`exactReference/exactRefSeries.m`): the exponent is known and there is no low-frequency break.

## estimateWhittleAlpha

**Accuracy.** Within 0.08 of the in-band slope for alpha -1.5 to 9.5 (exact references, band 1-20 Hz). An error when the estimate reaches `AlphaBounds` [-2 10]: 45% of series at alpha -2 and 33% at alpha 10. On exact references and on `noiseXu` output at fs 133 and 240 Hz, N 1000 and 3000, alpha 2.5 to 6.5, it is within 0.11 of the nominal exponent.

**Why not a whole-record spectrum.** Multitaper spectra of the whole record, and IRASA computed on them, are biased at steep alpha when the noise has no low-frequency break: on exact references they read 2 too low to 4 too high at alpha 4 to 6.5, depending on fs and N.

**Why the Hann taper** (`compareHannTaper.m`). If the rough DFA exponent gives a differencing order k that is one too low, the differenced series is still non-stationary, and an untapered periodogram leaks low-frequency power into the band. With k forced one too low, the median bias is -0.43 to -0.48 without the taper and within 0.03 with it. The price is about 1.4 times the standard deviation when k is right. This is the textbook trade: the untapered estimate is consistent only for d < 1 (alpha < 2), and the cosine bell extends that to d < 1.5 at a variance factor of 35/18 (Velasco 1999, pp. 93-94, 97, 101). Tapering and low-frequency trimming of differenced data are both needed under smooth trends (Hurvich, Lang and Soulier 2005).

**Sampling error** (`reportToleranceTable.py`). For an untapered local Whittle estimate from m frequencies near zero, the estimate of H has asymptotic variance 1/(4m) (Robinson 1995, Theorem 2), so SD(alpha) = 1/sqrt(m), because alpha = 2H - 1. Tapering inflates the variance. Hurvich and Chen (2000) obtain 1.5/(4m) for their own complex-valued taper. For a full cosine-bell (Hann) taper on the undifferenced series, using all Fourier frequencies from the second upward, Velasco (1999, p. 101, remark after Theorem 6, and Equation 10) gives a factor of 35/18 (1.94), that is (35/18)/(4m), for d < 3/2 and no drift. That remark does not cover this estimator: here the taper follows k differences and the periodogram is recoloured, k comes from the data, and the band is fixed in Hz and starts above the lowest frequencies. Measured on exact references (fs 120-300 Hz, N 1000 and 3000, band 1-20 Hz), the variance of alpha is 1.92 times 1/sum(nu.^2), with nu = log(lambda) - mean(log(lambda)) (median of 32 conditions, range 1.73 to 2.07), and the SD is about twice 1/sqrt(m). The factor agrees with 35/18, but it is a measurement and not a result of Velasco's theorem.

**Peaks** (`checkWhittlePeak.m`, `calibratePeakCheck.m`). With a 10 Hz sine added to exact references (amplitude a fraction of the SD of the series, band 1-20 Hz), the median moved from 2.52 to 1.01 at 10% for alpha 2.5, and from 4.52 to -0.64 at 1% for alpha 4.5. `estimateIRASA` with `Prewhiten` = k stayed within 0.18 of the peak-free value. The peak check gave no warning in 16,800 peak-free series (exact references, `noiseXu` with and without its break, white noise). It catches the peaks that bias steep series (alpha 4.5 and 6.5: every 10 and 18 Hz sine from 0.3% of the SD, and from 0.1% at fs 240). On shallow series, and at low frequencies, it catches only larger peaks, and some missed peaks still bias the estimate by up to 0.85 (alpha 2.5, 18 Hz, 1%; fs 133, N 1000). It cannot see a broad bump.

**At least 120 samples** (`checkShortSeries.m`). Exact references, alpha -0.5 to 5.5, fs 120 Hz, 1-20 Hz, 1500 series per cell over three master seeds. "Right k" is the percentage of series, averaged over alpha, in which the DFA chose floor((alpha + 1)/2). The errors are the largest root mean square error over alpha and master seed.

| Samples | Right k (%) | Error, k from the DFA | Error, right k given |
|---|---|---|---|
| 100-109 | 33 | 1.00-1.03 | 0.50-0.57 |
| 110-119 | 42-44 | 0.77-0.84 | 0.50-0.51 |
| 120 | 58 | 0.54 | 0.49 |
| 150 | 76 | 0.51 | 0.53 |
| 200 | 86 | 0.40 | 0.42 |
| 300 | 94 | 0.36 | 0.36 |
| 500 | 98 | 0.31 | 0.31 |

Below 110 samples k was 0 whatever the exponent. From 120 a wrong k costs little (at most 0.09 at 120 and 0.01 from 130), and the short band sets the error.

## shapeNoise

**Range.** `rangeEvidence.md` has the tables. Alpha there is the exponent of the generator, because failure follows it and not the slope in the band. Real recordings: `tabletSmoothing/checkRealAcceptance.m`.

**Noise with a break.** `noiseXu` with `Phi` 0.99 is accepted in at least 98% of series up to an in-band slope of 4.5, 92% at 4.5-5, 81% at 5-5.5, 70% at 5.5-6 and 43% at 6-7.

**AlphaTol 0.3** (`reportToleranceTable.py`). About 2 standard deviations of `estimateWhittleAlpha` over 1-20 Hz (1.1 to 3.5 across fs 120-300 Hz and N 1000-3000). If draws centre on the target, 20 draws accept at least 99% of channels for any standard deviation up to 1.1, so repeated failure points to surrogates centred away from the target.

**MinLength 120** (`rangeEvidence.md`). The DFA inside `estimateWhittleAlpha`, which runs on the series before differencing, needs 120 samples (100 when these grids were run). On the high-alpha exact-reference grid, 120 removed all 2674 `segmentAlpha` failures with too few samples for the DFA; those series now end in `noSegment`. Of the 355 with fewer than 10 frequencies in the band, 155 remain (8 at 240 Hz, 147 at 300 Hz), because 10 frequencies in 1-20 Hz take about 150 samples at 300 Hz. Failure rates rose by at most 2.6 percentage points over `MinLength` 32.

**The segment rules** (`compareSegmentRules.m`; theory, for independent Gaussian steps). The largest wrap-around step each rule allows, in RMS steps of the segment:

| Samples | `"detect"` | `"budget"`, 1% | `"tol"`, 1 |
|---|---|---|---|
| 120 | 2.64 | 1.09 | 1 |
| 1000 | 3.29 | 3.16 | 1 |
| 3000 | 3.59 | 5.48 | 1 |

`"tol"` passes 68.3% of ordinary steps at every length.

**The kinematic band** (`bandChoice.md`). On exact references at fs 120 and 133 Hz, 1-20 Hz had less bias and scatter than 1-10 Hz. At fs 100 its bias reaches about 0.1.

**The 1.x construction** (`checkShapeNoiseLegacyVsEndMatched.m`, `checkShapeNoiseMechanism.m`). 1-27% of its surrogates were more than 0.5 too shallow at alpha 3 to 6.

## noiseXu

**The start of a series** (`computeNoiseXuSettling.m`; theory). With `Phi` 0.99 the expected SD reaches 90% of its final value at sample 83, 217 and 279 for alpha 2, 4 and 5.

## harmonicContent

`checkHarmonicFalseRate.m`: how often noise without harmonics reaches the default `Cut` of 2 at harmonic 1. 3000 series per cell over three master seeds, N 3000, fs 100 Hz, f0 1 Hz, percentage of series:

| alpha | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| `noiseXu`, default `Phi` 0.99 (break at 0.16 Hz) | 17.3 | 15.6 | 12.0 | 10.5 | 8.5 |
| `noiseXu`, `Phi` 1 (no break) | 17.3 | 15.5 | 11.8 | 5.0 | 0.4 |

The `Cut` of 2 is our own convention, not a published threshold.

## summariseShapeNoiseBatch

**At least 90 channels** (`computeBatchPower.m`, exact). The chance of the warning when the true share is 85%, with the default `Margin` and `Level`, is at least 80% for 82 to 85 channels and for every size from 90 to 140. It goes up and down with the size because a count has steps.

The 99% standard comes from exact references (alpha 0.5 to 4.5, fs 133 and 240 Hz, N 1000 and 3000), where at least 99% of channels that pass the segment rule are accepted within `MaxDraw` = 20.

## estimateIRASA

`irasaOptions/checkIRASAOptions.m` and `reportIRASAOptions.py`: N 3000, band 1-20 Hz, fs 100 and 240 Hz, alpha 1.5 to 5.5, 10 series per cell, no peaks; measured 2026-12-22 with `Resampling="irasa"`, and `"legacy"` on the same series.

- The default (multitaper, no prewhitening) depends on the noise and not only on alpha. With a low-frequency break (`noiseXu`, default `Phi`) it is within 0.12 up to alpha 5.5.
- On break-free noise (exact references, or `noiseXu` with `Phi` = 1) it overshoots from alpha 3.5 at fs 240 (+0.6 to +0.7 at 3.5, +1.7 at 4.5, +1.2 to +1.8 at 5.5), and it collapses at alpha 5.5, fs 100 (-1.9).
- `PSD="welch"` alone reduces this but does not remove it (+0.3 to +0.5 at alpha 4.5 and above).
- `Prewhiten` = k, with either spectrum, keeps the bias within 0.29 on all three generators (`estimateWhittleAlpha`: 0.22 on the same series).
- `"legacy"` gives nearly the same figures on these peak-free series (at most 0.19 apart in any cell with Welch and 0.09 with `Prewhiten`; with the default spectrum up to 0.45 apart, on break-free noise from alpha 3.5, where neither is reliable; prewhitened worst case 0.23). What separates the two is peak removal, which these series do not test: under `"legacy"` a 10 Hz sine 14.9 dB above the raw spectrum stays 14.7 dB above `pFractal` (see `tests/testEstimateIRASA.m`).

## checkSpectralKnee

`checkTemplateKnee.m`: in break-free noise (`noiseXu`, `Phi` = 1, alpha 2 to 5, fs 133 Hz) stripping a 1 Hz template made the verdict "strong" in 4795 of 4800 series (three master seeds; the other five were 4 "marginal" and 1 "none"), against 0 to 13% per cell without it.
