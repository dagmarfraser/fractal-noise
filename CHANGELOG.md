# Changelog

`fractalnoise` follows semantic versioning. Scripts are edited in place and git keeps the earlier versions. Up to v2.0.0, files in `validation/` and
`release/` carried their own number (`_v001`, `_v002`, ...); entries for v2.0.0 and earlier use those names.

## v2.1.1 -- 2026-12-23

- New `installRelease.m`, attached to the release beside the toolbox file. It lists the earlier versions it finds,
  asks before it replaces them, installs the new one and checks which copy MATLAB calls. Its tests are `release/testInstallRelease.m`; they need a separate MATLAB
  setup, described there, so `runtests("tests")` does not include them.
- The toolbox file now has the ID under which MATLAB File Exchange knows this toolbox. File Exchange refuses any other.
  MATLAB sees the new ID as another toolbox, so if you installed v2.1.0 or earlier from GitHub, use `installRelease.m` or
  uninstall the old version first. MATLAB can otherwise keep both and go on using the old one.
- Nothing in `toolbox/` has changed.

## v2.1.0 -- 2026-12-23

Four results change: `f0` when it is estimated from two or more channels, `sigmaEst` of `estimateIRASA`, its estimates from a series whose mean is not zero, and which samples `harmonicTemplate` returns with `Crop=false` or `EndAnchored=false`. Everything else a function returns is the same, apart from the new errors and warnings listed here.

- `estimateWhittleAlpha` now refuses series of fewer than 120 samples (it was 100), with the same error `estimateWhittleAlpha:short`. Between 100 and
  119 samples its DFA had only one or two box sizes, so the differencing order it chose was arbitrary. `shapeNoise` with its default `MinLength` of
  120 is not affected; with a smaller `MinLength`, segments of 100 to 119 samples now end in `shapeNoise:segmentAlpha`.
- `harmonicTemplate` and `harmonicContent` estimate `f0` (when you give `F0Band`) from the power spectra of all channels added together. Before, the
  channels' own peaks were averaged when they agreed within 20%, and otherwise the larger peak decided, so `f0` could fall between two peaks. One
  channel gives the same `f0` as before. On the 453 public tablet recordings the choice moves `f0` in 119, by at most two steps of the
  frequency grid in 110 of them, and the exponent of the residual by a median of 0 (5th to 95th percentile within 0.04; new
  `validation/tabletSmoothing/checkF0Rule`).
- `sigmaEst` of `estimateIRASA` was sqrt(2) times (about 1.41) too large. It is now the square root of the integral of the one-sided spectrum, so it is
  close to the SD of steep noise. If you used the old value as the size of simulated noise, that noise was 1.41 times too large. The exponent is not
  affected. `Resampling="legacy"` keeps the old value, to reproduce earlier results.
- `estimateIRASA` removes the mean of `x` first. Before, a constant offset leaked into the band and raised the exponent: by up to 0.76 for an offset of
  100 times the SD. The mean of the noise itself matters too when the slope is steep and nothing limits the low frequencies: on break-free noise
  single estimates move by up to 0.14 at alpha 2.5, 0.41 at 3.5 and 1.2 at 5.5, and the accuracy table in `validation/measuredLimits.md` is measured
  again. The default was already unreliable there. With a low-frequency break they move by less than 0.1. With `Prewhiten` the offset never mattered. `Resampling="legacy"` keeps the
  old behaviour.
- `harmonicTemplate` returns only samples that have a residual. A sample that no window weights came back as exactly 0, and only `info.Covered` said so.
  With `Crop=false` the output is now shorter than the input (the first and last sample are left out), and with `EndAnchored=false` it stops at the
  last whole window. `info.index` says which samples you have. Results with the default settings are the same, except on short, slowly sampled
  records whose last sample was such a zero.
- New warnings `harmonicTemplate:f0AtBandEdge` and `harmonicContent:f0AtBandEdge`, when an estimated `f0` is the first or last frequency in `F0Band`. On
  steep noise that is the edge of the band and not a peak.
- New warning `harmonicTemplate:shortWindow`, when the record is shorter than `Window` cycles of `f0` and the window shrinks to fit.
- New warning `estimateIRASA:FieldTripFailed`, when FieldTrip is found but its analysis fails. Only `ftInfo.message` said so before.
- `shapeNoiseWrapper` now stops when `K` or `Window` is given without `F0` or `F0Band` (new error `shapeNoiseWrapper:f0Required`), or when `F0Band` holds one NaN
  (`harmonicTemplate:f0Band`). These used to skip the template silently, so the surrogate was made from the whole movement.
- `noiseXu` stops with the new error `noiseXu:nonFinite` when the numbers overflow (extreme `alpha`). It used to return NaN.
- New warning `estimateWhittleAlpha:peakCheckIncomplete`. The peak check needs 13 frequencies in the band to test them all; with 10 it tested none and
  said nothing. `shapeNoise` passes the warning on for its segment. The estimates are the same, and `PeakCheck=false` silences it.
- New warning `shapeNoise:peakCheckNotRun`. When you gave a target alpha and the exponent of the segment could not be estimated, the peak check did not run
  and nothing said so: `info.peakInBand` was false, as if the check had passed. The surrogate is the same. `PeakCheck=false` silences it.
- The toolbox functions are rewritten to be easier to read: smaller local functions, descriptive names, one statement per line, and help that gives the
  purpose, inputs, outputs, limits and one example. Function names, argument order and defaults are the same. 1,523 calls covering every function,
  option and error gave the same outputs, warnings, error messages and next random number, bit for bit. The measurements that filled the help are now
  in `validation/measuredLimits.md`.
- Corrected in the `shapeNoise` help: the level q(n) is not close to 2 ln n (6.96 against 9.57 at n = 120), so the help gives its values; the wrap adds at
  most 3.0%, 1.1% and 0.4% of the first-difference energy at 280, 1000 and 3000 samples, not 4%, 1.4% and 0.5%; and the statement about real recordings
  cited scripts that use synthetic noise only. It now names two public datasets and the script that checks them. The code always used the exact q.
  Corrected in the `harmonicTemplate` help: the length of the cropped residual was wrong; `info.index` gives the samples it covers.
- The `shapeNoise` help also says more about its choices and limits: what the join criterion assumes, why the exponent differs between draws, that draws
  vary less than independent repeats of the noise, and that a jump in acceleration at the join can pass.
- Random numbers in `validation/tabletSmoothing` and `validation/independentReferences`: every draw now has its own random stream, set by what it is and
  not by its place in the run (new `setCellStream`). `checkRealAcceptance` and `checkSurrogateDerivatives` repeat everything 300 times over three master
  seeds, and `runIndependentReferences` runs once per seed. The results quoted here and in the READMEs are medians and ranges.
- `Method="legacy"` of `shapeNoise` stays in this release. It may be removed in v3.0.0.
- The `checkSpectralKnee` help now opens with when not to trust the verdict, and corrects the credit: Preston et al. (2026) warn that IRASA
  assumes no knee but contain no knee test, PyRASA is the closest published method, and the AIC cut-offs are ours. The knee
  model has the form of the generalised Gauss-Markov spectrum (Xu 2019, eq. 8) well below fs/2. Donoghue et al. (2020, eq. 3) use a related form that
  agrees with it only at a slope of 2. On 100 `noiseXu` series per slope, all with a real knee, the two forms gave the same verdict in every series at
  slopes 2 to 5 and in 81% at slope 1.
- The `harmonicContent` help says how often noise without harmonics passes at harmonic 1 with the default `Cut` of 2: 17, 16, 12, 11 and 9% of series
  at alpha 0 to 4 (new `validation/checkHarmonicFalseRate.m`).
- The `noiseXu` help says that a series starts from rest, what `amplitude` measures on steep noise, and where in Xu (2019) the default `Phi` comes from.
- File names: the `_v001`, `_v002`, ... suffixes are gone from `validation/` and `release/`, and older copies that a later version replaced are removed
  (git keeps them). Most files only lost the suffix. New names: `checkShapeNoiseEndMatched_v001` is `checkShapeNoiseLegacyVsEndMatched`, `_v005` is
  `checkShapeNoiseLowAlpha` and `_v006` is `checkShapeNoiseHighAlpha`; `reportToleranceTable_v001` is `computeToleranceTable`. `checkNyquistKernel` now runs
  the settings of both its earlier versions, and `runCheckShapeNoiseMinLength` takes any `MINLENGTH`.
- New `validation/tabletSmoothing`: looks for a smoothing filter in the noise of two published tablet datasets (133 Hz), with simulated recordings and
  the bundled temperature series as checks. Validation scripts, not toolbox functions. The README section "What your recording device does" says
  how to check your own.
- Corrected: `pinknoise` is in Audio Toolbox, not Signal Processing Toolbox (README, guide and the `shapeNoise:PinknoiseUnavailable` message).
- Corrected: `WhyHomebrewIRASA` still said the bias of `estimateIRASA` had not been re-measured since the v2.0.0 fix. It was, on 2026-11-21; the page now
  gives the result. `CompareFftnoiseVsShapedXu` called the direct multitaper slope a "genuinely independent" check, which the `estimateIRASA` help denies.
- Tab completion (`functionSignatures.json`) now offers `PeakCheck`, `PeakFalseAlarm` and `Margin`.
- `GettingStarted` now covers `convertScalingExponent`; the two comparison examples pass `AlphaBand`, so they no longer warn about the default band.
- README rewritten for clarity, with the same code and numbers. The comparison with published temperature analyses moved to
  `validation/centralEnglandTemperature.md`. Corrected: without their toolbox, the 1.x `"pinknoise"` and `"dsp"` carriers raise an error; the README and
  guide said they warn.
- Tests: the eight comparisons with the original research code moved from `tests/` to `validation/researchCode`, with instructions and a link to that code
  (they were skipped for anyone without it). The variables `FRACTALNOISE_LEGACY_SRC` and `FRACTALNOISE_REQUIRE_LEGACY` are no longer used, and
  `validation/runSuiteWithLegacySource_v001.m` is removed. Two knee tests that borrowed the old noise generator now use `noiseXu`.
- `validation/tabletSmoothing`: two more checks on the same public recordings, each compared with a file in `expected/`. `harmonicRatioTablets` gives
  how far harmonics 1 to 4 rise above the noise; `checkSurrogateDerivatives` checks that `shapeNoise` surrogates keep the velocity and acceleration
  noise of the recordings. `loadTabletEllipses` reads either group of either study; its defaults are the groups used here.
- Replaced: the real-data acceptance of `shapeNoise` ("97.0% of 7948 axes", in its help and in `validation/rangeEvidence.md`)
  pooled datasets that are not public. The help now gives two public datasets separately, from the new `validation/tabletSmoothing/checkRealAcceptance`:
  188 of 188 axes (Cook et al., controls) and 694 of 718 (Hickman et al., placebo), medians of 300 repeats (ranges 187-188 and 685-700). The entries for v2.0.0 below keep the old figure as history.
- Band advice corrected (README "Choosing the band", `shapeNoise` help): it told users below fs 160 Hz to pick a lower band than 1-20 Hz. On exact
  references at fs 120 and 133 Hz, 1-20 Hz has less bias and scatter than 1-10 Hz (new `validation/bandChoice.md`, with the runner, comparison
  script and grid outputs). Also new: a floor, bump or device filter inside the band biases any single exponent, and a surrogate should be compared
  with the segment it was built from.
- Tests: `shapeNoise` surrogates are now checked for random phases (against the segment, between seeds, between channels), exact amplitudes, the end
  measures and their levels, and that the segment is the longest that obeys its rule, under all three rules. Twelve deliberate faults of this
  kind passed the earlier tests; all are now caught. One test covers every public function with only the toolbox on the path.
- README, `GettingStarted` and the examples: `checkSpectralKnee` is shown on alpha 2 noise and no longer on a template residual; new "Upgrading from
  2.0"; 100 surrogates in the batch example, enough for a decision; `WhyHomebrewIRASA` lists the two faults fixed here; the `fftnoise` example says
  that the cause is a record whose ends do not meet, and cites Brookshire (2022), Rangarajan and Ding (2000) and Eke et al. (2002).
- Validation scripts: `checkSurrogateDerivatives` judges each axis on its own instead of the mean of two; `checkTemplateKnee` uses one random stream per
  series and three master seeds; `compareTabletFilters` also counts the recordings in which the best filter leads by a BIC of 10 or more. Only documented
  refusals of a toolbox function (new `tabletSmoothing/refusalId`) count as "no surrogate"; any other error stops the script. A missing expected file, a
  gap in a recording, or only one of the two data folders is an error.
- New `validation/checkTemplateAlpha`: stripping the movement of the README's worked story lowers the exponent of the noise by 0.13 to 0.14 (median).
- Removed 42 development files from `validation/` that no page, test or script relies on: all of `v10`, `v1l` and `irasaXcheck`, parts of `stage1`
  and `env`, six saved run logs, `proposal_ShortSegmentDFA.md` and `reportRealPeaks.py`. They stay in the git history. What reproduces the estimator calibration (`stage1/runStage1`) is kept, with its package versions.
- `checkSpectralKnee` help: says which bend it tests, and warns that `harmonicTemplate` makes that bend by itself (new
  `validation/checkTemplateKnee`: "strong" in 4795 of 4800 break-free series after a 1 Hz template, 0 to 13% without it).
- Corrected: `CompareFftnoiseVsShapedXu` linked `fftnoise` to the wrong File Exchange entry (32104); it is 32111.
- Removed the promise of an automatic choice of K in v2.1.0. K stays the user's decision.
- New `validation/independentReferences`: compares the toolbox with generators and surrogate methods written by others (colorednoise, NeuroDSP and
  nolitsa in Python; longmemo, fracdiff, arfima and nonlinearTseries in R), scored the same way in MATLAB and compared with files in `expected/`. Every
  generator gives the exponent asked for to within 0.18 up to alpha 6.5; every whole-series phase surrogate, in any language, loses 1.3 to 4.5 of a
  steep exponent, while `shapeNoise` keeps it whenever it returns a surrogate.
- New `validation/independentReferences/walkthrough.md`: each Python and R call explained for MATLAB users, with its settings, the nearest MATLAB
  function, what to check, and the choices that are not the packages' defaults. Linked from the main README; corrections invited.
- Tests on GitHub now cache the MATLAB install between runs (`cache: true` in the setup step).

## v2.0.0 -- 2026-11-22

### New: `convertScalingExponent` (2026-11-22)

- Converts between the spectral exponent alpha, the long-memory parameter d (alpha/2), the DFA exponent ((alpha + 1)/2), the Hurst
  exponent H and the fractal (Hausdorff) dimension D. H and D require `Class="fGn"` (stationary, -1 < alpha < 1: alpha = 2H - 1, D of
  the cumulative sum = 2 - H) or `Class="fBm"` (1 < alpha < 3: alpha = 2H + 1, D = 2 - H); a missing class
  (`convertScalingExponent:classRequired`) or a value outside the class's range or on an odd-integer boundary
  (`convertScalingExponent:outOfRange`) is an error. `testConvertScalingExponent` (8 tests); mutants V1-V8.
- README, HadCET: the windowed template also removes variability slower than about `Window` cycles, so long-memory questions use
  monthly anomalies (alpha 0.39, H 0.70 over 1-50 years, 1659-2025), compared with the published CET analyses (Rypdal, Østvand & Rypdal 2013: H 0.65 +/- 0.07 on deseasonalised monthly CET; González-Hidalgo et al. 2020: H 0.72-0.80 on annual CET; citations checked against the papers 2026-11-22, `compareCETPublished_v001.m`).
  Validation: `exploreHadCET_v001.m`, `compareScalingExponents_v001.m`, `checkWhittleBandEdge_v001.m`, `checkNyquistKernel_v001.m`.
- Band edge: at fs 100 an upper edge of 20 Hz (40% of Nyquist) biased alpha by up to about 0.1 and the sine kernel did not remove it (`checkNyquistKernel_v002.m`). README "Choosing the band" and the `shapeNoise` help advise an upper edge below about 25% of Nyquist; the `"kinematic"` band exceeds that below fs 160 Hz. The lambda kernel is kept.

### Generality: `shapeNoise` for data that are not hand movement, and `harmonicTemplate`

An API audit (2026-11-17) found the defaults tied to the first use case (hand-movement residuals, Hz).

- `shapeNoise` `AlphaBand`: no longer a silent `[1 20]` Hz. Not giving it uses the kinematic band `[1, min(20, fs/2 - 1)]` and warns
  (`shapeNoise:defaultAlphaBand`); `AlphaBand="kinematic"` selects the same band silently; any other band is `[fLow fHigh]` in the units of `fs`
  and must satisfy `0 < fLow < fHigh < fs/2` (`shapeNoise:alphaBand`). `fs` may be in any consistent unit of cycles per unit time (monthly data: `fs = 12`).
- `shapeNoise` `CheckUncovered` (default `true`): `false` switches off the zero-tail error (`shapeNoise:zeroTail`) for records where long exact-zero stretches are genuine.
- New `harmonicTemplate(x, fs, f0, K)`: the windowed harmonic-regression template (constant, trend and K harmonics of f0 in Hann-weighted windows of `Window` cycles,
  overlap-add, end-anchored final window) whose residual `shapeNoise` takes. f0 is given or estimated within `F0Band`. A record shorter than one window is an error
  (`harmonicTemplate:tooShort`), not a zero residual. It is a template, not a selector: K and Window are the caller's decision; selection rules and diagnostics are planned for v2.1.0.
- New `shapeNoiseWrapper` (optional `harmonicTemplate`, then `shapeNoise`, in one call) and `cetNoiseWrapper`, a worked example on the monthly Central England Temperature series (fs = 12 per year, annual cycle removed, explicit band). The HadCET file is bundled in `toolbox/examples/data` under the Open Government Licence v3.0 with the Met Office attribution and the Parker, Legg & Folland (1992) citation; `testWrappers` has 15 tests.
- K is required (2026-11-21). `shapeNoiseWrapper` (whenever F0 or F0Band is given) and `cetNoiseWrapper` (unless `LoadOnly`) no longer default
  K, the number of harmonics stripped (it was 1 and 2). A missing K is an error, `shapeNoiseWrapper:KRequired` or `cetNoiseWrapper:KRequired`,
  whose message points to `harmonicContent`; there is no default and no warning. `harmonicContent` stays the per-record diagnostic, and the README
  has a short workflow, "Choosing K for your data" (worked on HadCET 1900-2025: K = 2). The information-criterion selector stays planned for v2.1.0.
  Known-answer and fail-loud tests in `testWrappers`; two new mutants (W4, W5) restore a default K, and both are killed.
- `shapeNoise` `MinLength` default is 120 (was 32), 2026-11-21. Shorter segments were often too short for `estimateWhittleAlpha`. Rerunning
  every validation grid with 120 (`validation/rangeEvidence_v002.md`; v001 kept): the too-short `segmentAlpha` failures disappear and
  those series end in `noSegment` instead; failure rates rise by at most 2.6 percentage points (none up to alpha 2.25); surrogate
  quality and real-residual acceptance (97.0% of 7948 axes) are unchanged. A record shorter than 120 samples is now an error
  (`shapeNoise:short`); pass `MinLength` lower only if you check the exponent yourself. Test `testDefaultMinLengthIs120`; mutant S8.
- `estimateIRASA` accuracy re-measured under the default `Resampling="irasa"` (2026-11-21, `validation/irasaOptions/checkIRASAOptions_v002`,
  legacy run on the same series). The help RANGE now gives these figures: on peak-free noise the default and legacy agree within 0.19;
  with `Prewhiten` the worst bias is +/-0.29 (was +/-0.23 under legacy); the advice is unchanged.
- README and documentation, 2026-11-21: the README follows one worked story (a recorded movement, choosing K, the template, the exponent,
  the knee check, a batch of surrogates and `summariseShapeNoiseBatch`), its quick start runs as written without a warning, installation
  points to File Exchange and the GitHub Release, and the example paths are corrected. `GettingStarted` covers the template, K and the batch
  summary. New test `testReadmeAndExamples` runs every README code block, example and documentation page and checks their stated results.
- `KneeCheckWorkedExample` now uses synthetic spectra only (its per-dataset real-data table is held for v2.1.0). Two statements were wrong and
  are corrected: `alphaWide` is the fixed power-law fit over the wide band, not a knee-aware exponent (with a knee inside the band it is biased
  too); and the "no knee" case now uses break-free noise (`Phi=1`), because the default `noiseXu` break at about 0.0016*fs is a real knee that
  `checkSpectralKnee` detects under the fixed IRASA.
- Tests, 2026-11-21: known-answer tests for `estimateWhittleAlpha` (DFA pre-estimate, differencing order and accuracy on exact references,
  search-bound and too-few-bins errors, and the Hann variance factor sqrt(35/18)), `estimateIRASA` (sigma of unit white noise; no hump left
  after removing a peak) and `checkSpectralKnee` (break-free noise gives the pure +2 penalty; knee located below and inside the band; a
  marginal verdict). `runMutationChecks` gains 20 mutants for `noiseXu`, `estimateWhittleAlpha`, `estimateIRASA` and `checkSpectralKnee`
  (64 in all) and copies `validation/exactReference` so the exact-reference tests run on each mutant. The source-equivalence tests against
  the original research code pass (`validation/runSuiteWithLegacySource_v001.m`).
- `estimateWhittleAlpha` help, 2026-11-21: why the Hann taper is kept (with k one too low the untapered estimate is 0.43-0.48 too low,
  the tapered one within 0.03; the price is about 1.4 times the SD when k is right; `validation/compareHannTaper_v001.m`; Velasco 1999,
  Hurvich, Lang & Soulier 2005), pinned by `testHannTaperProtectsAgainstUnderDifferencing`. New PEAKS section: a rhythmic peak inside the
  band biases the estimate badly, usually without an error (a 10 Hz sine of 1% of the SD moves alpha 4.5 to -0.64), while `estimateIRASA`
  with `Prewhiten` stays within 0.18 (`validation/checkWhittlePeak_v001.m`).
- Peak check, 2026-11-21. `estimateWhittleAlpha` warns `estimateWhittleAlpha:peakInBand` when a bin is far above the mean of its
  neighbours (up to 12 either side, leaving out +/-2) once the fitted slope is flattened; the estimate is unchanged. The threshold is
  set from theory (the ratio is F(2, 2n) with no peak; n shrunk by the Hann factor 18/35) so that a false warning has chance
  `PeakFalseAlarm` (1e-4) per call; nothing is tuned on data. New outputs `info.peakRatio`, `peakThreshold`, `peakHz`; `PeakCheck=false`
  turns it off. `shapeNoise` runs it once per channel on the segment (not in every draw) and records `info.peakInBand` and `info.peakHz`.
  Calibration (`validation/calibratePeakCheck_v002.m`): no false warning in 16,800 peak-free series; steep series' peaks caught from
  0.1-0.3% of the SD; shallow series and low-frequency peaks only when larger, and some missed peaks still bias by up to 0.85. On the
  real residuals (read-only count, aggregates only) 1.3% of axes warn at K = 1, most at the 2nd harmonic of f0, and 0.9% at K = 4.
  Tests in `testEstimateWhittleAlpha` and `testShapeNoise`; mutants P1-P6.
- New `harmonicContent(x, fs, f0)`: the content rule as a diagnostic. Per harmonic k it returns the amplitude over the noise between harmonics; K is the highest k, counted up from 1, whose ratio is at least `Cut` (2), never below 1, with `info.noHarmonic` flagging when even harmonic 1 is below the cut. It is not a selector of record: an information-criterion rule was tried in the source project and failed its acceptance test, so it is not included; that and a stacked-spectrum plot are planned for v2.1.0. `testHarmonicContent` has 11 tests.
- `shapeNoise` info now reports the band used (`info.AlphaBand`); `cetNoiseWrapper` takes `File=` to use a newer HadCET download.
- Mutation checks: `validation/runMutationChecks.m` applies 21 one-line deliberate bugs (drop the Hann weights, ignore an option, loosen a bound, ...) to a temporary copy and checks that the tests fail. First run: 15 of 22 killed; the survivors showed untested bounds, the zero-tail threshold, the kinematic band edge, channel averaging and the missing-month guard (and one equivalent mutant, a redundant detrend, which was removed from the code). Tests were added for each; now 21 of 21 killed. The repository is never modified by the script.
- Help text: the measured range of `shapeNoise` on exact references (see Range below and `validation/rangeEvidence_v001.md`), independent channel phases, and a search cost that can reach O(N^2).
- New `summariseShapeNoiseBatch`: acceptance share, per-draw acceptance and tries across many `shapeNoise` calls. It warns (`shapeNoise:lowAcceptance`) only when acceptance is significantly below a 95% margin (exact one-sided binomial, level 0.01, at least 90 channels), and never errors. The 95% is a conventional margin chosen after the real-data acceptance results were seen; it is not an independent derivation. The 99% design standard from exact references is reported alongside for information and does not warn. The `shapeNoise:noAcceptedDraw` warning now names `AlphaTol` and `MaxDraw`.
- Tests: `testHarmonicTemplate` (10, including parity with the project runner's template for two axes) and `testShapeNoiseGenericity` (5).

### Breaking: `estimateIRASA` now performs IRASA

**Bug.** Up to v1.2.0 the resampled copies were labelled with their true
rates (`fs*h`, `fs/h`) and interpolated back onto the original Hz axis.
Every copy then estimated the same spectrum at the same frequencies, so
an oscillatory peak never moved and the median over `Hset` removed
nothing. The result was a `pmtm` (or Welch) slope fit. On a 10 Hz sine
over alpha-1.5 noise the peak stood 14.7 dB above its neighbours in
`pFractal`, against 14.9 dB in the raw spectrum
(`review/checkIRASAPeakRemoval_v001.m`, R2025b). The noise-only tests
could not see it, because on peak-free noise the exponent is unaffected.

**Fix.** The default, `Resampling="irasa"`, is the Wen & Liu (2016)
method: resampled copies are analysed at the nominal rate `fs`, peaks
move to `f0*h` and `f0/h`, and the median rejects them (same signal:
1.5 dB with `pmtm`, 1.4 dB with Welch).

**What changes for callers**

- Exponents on signals with peaks differ from 1.x, and are now correct.
  On peak-free signals they agree with 1.x.
- The band must satisfy `fHigh*max(Hset) < fs/2`; otherwise the call
  errors (`estimateIRASA:irasaBand`).
- `pFractal` is NaN from `fs/(2*max(Hset))` upward, so `sigmaEst` covers
  a narrower range and is smaller.
- With `Prewhiten=k`, each `h` column is recoloured by its own gain
  before the median.
- `Resampling="legacy"` reproduces 1.x bit for bit and warns on every
  call (`estimateIRASA:legacyResampling`). It is not IRASA.

### Breaking: `shapeNoise` builds an end-matched random-phase surrogate

**Problem.** `shapeNoise` copied `abs(fft(resid))` onto the carrier's
phase. For a steep series whose ends do not meet, that magnitude is
mostly end-mismatch leakage (f^-2) above the lowest bins (Schreiber &
Schmitz 2000, Sec. 4.5). The surrogate stayed steep only when the
carrier's own end jump supplied matching phases. With the `"xu"`
carrier, 3 to 25% of surrogates between alpha 3 and 6 came out more
than 0.5 shallower than `resid` (fs 133, N 3000). At alpha 4, carriers
in the bottom third for end mismatch gave 58% shallow surrogates and the
rest 1% or none (`validation/checkShapeNoiseMechanism_v001.m`). Medians
were unaffected, which is why mean-based checks did not show it. On real
template-subtracted movement residuals the same construction left the
surrogate's filtered velocity and curvature noise 14-30% short of the
residual's for two of five datasets.

A differenced-domain swap tried on this branch (`Prewhiten`) fixed the
exponent on synthetic noise but failed on real residuals: the surrogate
was 98-100% integration drift and its derivative noise 4-13% of the
residual's. It was never released and has been removed.

**Fix.** The default, `Method="endMatched"`:

1. Find the longest length L at which every channel has a segment whose
   wrap-around step, and each wrapped second difference, is no larger
   than the largest expected among the segment's own steps:
   q(n) = chi2inv(1 - 1/n, 1), about 2 ln n, times the mean squared step
   (`SegmentRule="detect"`, no tolerance to choose; the wrap then adds at
   most q(L-1)/(L-1) of the first-difference energy, about 1.4% at
   L 1000). `SegmentRule="budget"` (e.g. `SegmentBudget=0.01`) and
   `"tol"` (`FairShareTol`, wrap <= Tol x mean terms) are options. These
   are the rules of the pre-registration's `endToEndSegment_v006`.
   Segment measures adapted from Schreiber & Schmitz 2000, Eqs. 16-17 (theirs divide by the
   total variance and compare the two end slopes once; ours divide by the mean squared step,
   test each side of the join and add the limit);
   longest-first search after Nakamura, Small & Hirata 2006. Each channel takes its own best
   segment of that length.
2. Put uniformly random phases on that segment's amplitude spectrum,
   remove the mean, scale to its std.
3. Accept a draw when its `estimateWhittleAlpha` exponent is within
   `AlphaTol` (0.3) of the target; up to `MaxDraw` (20) draws.

On real hand-movement residuals the surrogate's filtered
velocity and acceleration noise is 1.00-1.02 of the residual's. On
synthetic noise (`validation/checkShapeNoiseEndMatched_v001.m`):
100 noiseXu references per cell, alpha 0.5-6, fs 133 N 3000 and fs 240
N 1000. Legacy: 1-27% of surrogates more than 0.5 shallower than the
reference at alpha 3-6 (27% at alpha 3.5, N 3000; 22% at alpha 4,
N 1000). End-matched (default rule): all but one built surrogate was
accepted within 20 draws, first- and second-difference noise 1.00 of the segment's
(median), none shallow (the selection step guarantees the exponent, so
that column is a check of the code, not of the method). Median L/N 0.97
at alpha 3, 0.84 at 5 and 0.70 at 6 (N 3000); 0.91, 0.56 and 0.52 at
N 1000. One reference in 100 at alpha 3.5, N 1000, had no accepted draw.

**Range.** Measured against known truth on exact references with no
low-frequency break (fs 120, 133, 240, 300 Hz; N 1000 and 3000; band 1-20
Hz; 200 series per cell; default `MinLength` 120; `validation/rangeEvidence_v002.md`). Share of
series that fail: at most 1.3% for alpha -0.75 to 2.5 (3.5% in the worst
configuration), 8% at 2.75, 25-51% from 2.95 to 4, 69-81% at 4.25 to 4.5,
92% at 4.75 and 96-100% from 4.95 to 6.75. These are errors
(`shapeNoise:noSegment`, or `shapeNoise:segmentAlpha` if a segment's exponent
cannot be estimated), not quietly shortened or substituted.
Series with a low-frequency break or leak reach further: noiseXu with Phi
0.99 is accepted in at least 98% of series up to an in-band slope of 4.5,
and real movement residuals after stripping K = 1 harmonic in 97.0% of
7948 axes (93.7% above alpha 5); against `MinLength` 32 no axis moved between accepted and failed.

**What changes for callers**

- The output has L rows, not `numel(resid)`; `info.L` and `info.Lfrac`
  say how long. Whatever you add it to must have length L.
- `resid` may be N-by-C (e.g. two movement axes); all channels share L.
- `alpha` is the selection target. `[]` uses each segment's own
  `estimateWhittleAlpha` exponent over `AlphaBand` (default 1-20 Hz).
- New second output `info` (segment, wrap terms, target, draws,
  accepted, achieved gap, estimator failures).
- A channel with no accepted draw is NaN, with the warning
  `shapeNoise:noAcceptedDraw`.
- Estimator failures during selection count as rejected draws and are
  reported (`info.nEstFail`, warning `shapeNoise:estimateFailed`).
- A run of three or more exact zeros at either end of `resid` is an
  error (`shapeNoise:zeroTail`): an uncovered template tail would
  otherwise be taken as part of the segment. Pass only the covered
  residual.
- `PhaseSource` applies only to `Method="legacy"`.
- `Method="legacy"` reproduces 1.x, and the source `shapeXu_local`, bit
  for bit, and warns on every call (`shapeNoise:legacyConstruction`).

### `checkSpectralKnee`

- New `Resampling` option, passed through to `estimateIRASA`; default
  `"irasa"`.
- The automatic upper band edge is now `0.95*fs/(2*max(Hset))`
  (previously `fs/2.2`, kept only under `"legacy"`).

### Tests

New: default is `"irasa"`; `"legacy"` warns; peak removed under the
default and kept under `"legacy"` (both PSDs); agreement on peak-free
noise; steep break-free noise with `Prewhiten`; the NaN mask; the band
error; three `checkSpectralKnee` tests for the new option; `shapeNoise`
end-matched tests (same output as the research source for the same
seed; exponent and first/second-difference noise held at alpha 4; segment
bookkeeping; two channels share L; reproducible with a seed; zero tail,
constant channel, alpha size and PhaseSource errors; no accepted draw
gives NaN and warns; legacy warns). Tests that pin
1.x numbers call `"legacy"` explicitly.

### Documentation

`doc/WhyHomebrewIRASA` rewritten: its earlier argument rested on three
estimators agreeing, two of which were the same computation, so the
"verified alpha -2 to 6" claim is withdrawn. `doc/GettingStarted` updated
(links point to the shipped .m pages; gains `estimateWhittleAlpha`).
README rewritten to lead with what the toolbox is for, with an
"Upgrading from 1.x" section. `examples/CompareFftnoiseVsShapedXu` gains
reference and Whittle columns, prints line breaks, and compares
`fftnoise` with the end-matched surrogate. `examples/CompareNoiseGenerators`
compares the end-matched and legacy constructions.
`validation/checkShapeNoiseEndMatched_v001.m` replaces the legacy-only
alpha check.

### Test infrastructure

- Source-equivalence tests take the research source from the environment
  variable `FRACTALNOISE_LEGACY_SRC` (FieldTrip from
  `FRACTALNOISE_FIELDTRIP`) instead of a hard-coded personal path. Set but
  missing is a fatal error; unset is logged and the filter message names
  the variable; `FRACTALNOISE_REQUIRE_LEGACY=1` makes an unset source fatal.
- Validation scripts pin `estimateIRASA` to `Resampling="legacy"`, the
  method their recorded results came from.
- `functionSignatures.json` passes `validateFunctionSignaturesJSON` (10
  messages fixed).

### Project and JOSS housekeeping

- `CONTRIBUTING.md`, a support section in the README, `CITATION.cff` and
  `.zenodo.json` (with ORCID); Zenodo archives each GitHub release.
- Continuous integration: GitHub Actions runs the full suite on MATLAB
  R2025b with the Signal Processing Toolbox.

## v1.2.0 -- 2026-11-09

### New: `estimateWhittleAlpha`

Spectral exponent by prewhitened, band-limited local Whittle (Robinson
1995): difference k times (k from a DFA-3 pre-estimate, or given as `K`),
Hann periodogram, recolour, Whittle objective. Base MATLAB only. Errors
loudly on non-finite, constant or too-short input, a band with too few
bins, or an optimiser stuck on its bound. Bias within about +/-0.2 to
alpha 6.5 on exact references and on `noiseXu` output
(`validation/stage1`, `validation/irasaOptions`).

### `noiseXu`: `Phi = 1` now allowed

`Phi` range widened from (0, 1) to (0, 1]. `Phi = 1` is plain fractional
integration with no GGM break; its estimator readings match exact
integrated fGn (`validation/irasaOptions/checkIRASAOptions_v001`). The
default stays 0.99, so existing calls are unchanged. Help text now states
the break frequency, (1 - Phi)*fs/(2*pi), and drops the old "verified to
6" claim.

### `estimateIRASA`: `PSD` and `Prewhiten` options

`PSD="welch"` swaps every internal PSD from pmtm to Hann-window Welch.
`Prewhiten=k` differences k times before IRASA and recolours the result.
Defaults (`"pmtm"`, 0) are bit-identical to v1.1.0. Reason: on break-free
spectra the default overshoots from alpha 3.5 at fs 240 (+1.7 to +2.1 at
alpha 4.5) and collapses at alpha 5.5, fs 100; on noise with a
low-frequency break (what `noiseXu` makes by default, and what earlier
benchmarks used) it is within +/-0.1. Welch alone halves the error;
`Prewhiten` removes it (within +/-0.23 throughout). The help text's RANGE
section replaces the v1.1.0 "verified [-2, 6]" claim, and notes that
`ComparePMTM` shares the default's PSD and so is not an independent check.

## v1.1.0 -- 2026-07-15

### Naming rationale confirmed against a second MathWorks option: `fractalcoef`

The original v1.0.0 naming rationale (below) positioned `fractalnoise`
against `dsp.ColoredNoise`. Checked directly this release whether
`fractalcoef` (Sensor Fusion and Tracking Toolbox) offered a genuinely
different alpha range, since MathWorks documentation itself uses the
term "fractal noise" for this function. It does not: `fractalcoef`'s own
citation is Kasdin, N. J. (1995), *Discrete Simulation of Colored Noise
and Stochastic Processes and 1/f^alpha Power Law Noise Generation*,
Proceedings of the IEEE -- the identical algorithm `dsp.ColoredNoise` is
built on, just returned as raw filter coefficients (`Numerator`/
`Denominator` for `filter()`) rather than wrapped as a System object.
Its alpha range is `(0, 2)`, open -- narrower than `dsp.ColoredNoise`'s
`[-2, 2]`, not wider or different. This strengthens rather than
complicates the original naming case: two independent MathWorks
toolboxes cap out at the same boundary because they implement the same
1995 method, confirming `noiseXu`'s Xu (2019) GGM fractional-
differencing approach (range `[-2, 7]`, numerically stable) fills a
genuine gap rather than duplicating an existing MATLAB option under a
different name. See `README.md`, "Where `noiseXu` sits relative to
MathWorks' own options."

### `ComparePMTM` added to `estimateIRASA.m`

New name-value option, sixth output `pmInfo` matching `ftInfo`'s shape
(`available`, `alphaPM`, `gapHBPM`, `message`). Motivated by a direct
challenge: validating an unsteady noise generator against an estimator's
unverified range is dangerous unless the check is genuinely independent,
not just agreement between two variants of the same mechanism.
`CompareFieldTrip` shares the resampling-median step with the homebrew
estimator, so HB-vs-FT agreement alone cannot rule out both sharing a
blind spot; `ComparePMTM` is a direct log-log pmtm slope fit with no
resampling step at all -- the genuinely independent check. Reuses the
PSD `estimateIRASACore` already computes internally (previously
discarded), so it costs no extra `pmtm` call. Three new tests added,
including a source-equivalence check confirming the underlying PSD is
bit-identical (AbsTol 1e-12) to a direct `pmtm(x,4,[],fs)` call.

### Test suite decoupled from a hardcoded legacy machine path

Every test method except the one genuine source-equivalence test
(`testMatchesSourceForSameSeed`) was calling `generateCustomNoise_v004`
purely to generate a synthetic signal with known alpha -- reaching
across the toolbox's own boundary to a `PowerLawSimulationPreReg`
function hardcoded to one specific machine's path, when the toolbox's
own `noiseXu` (Item 1's extraction of that exact function) already
provides the same thing. Swapped every such call to `noiseXu`. Verified
via a full fresh-path run (`restoredefaultpath`, only the toolbox
directory added): 23 passed, 0 failed, 9 correctly filtered (7 legacy
source-equivalence tests self-filtering as designed, one FieldTrip and
one DSP-System-Toolbox optional-dependency test filtering on the side
that doesn't apply to this particular machine's base install).

### `.mlx` documentation converted to the plain-text Live Code (`.m`) format

Since R2025a, the Live Editor supports a genuinely plain-text alternative
to `.mlx` (custom `%[text]`/`%[output]`/`%[appendix]` comment markup),
solving the git-diffability problem `.mlx`'s binary zip format always
had. All four existing `.mlx` docs/examples (`GettingStarted`,
`WhyHomebrewIRASA`, `CompareNoiseGenerators`, `KneeCheckWorkedExample`)
converted via the Live Editor's own Save As (`export()` does NOT produce
this format -- confirmed empirically, it silently falls back to the old
publish-style `%%` markup instead). Old `.mlx` files removed.

**This raises the toolbox's minimum MATLAB release from `R2021a` to
`R2025a`** -- the plain-text Live Code format did not exist before
R2025a. The four core functions themselves have no new syntax
requirements; the bump is driven entirely by the documentation format.

### New example: `examples/CompareFftnoiseVsShapedXu.m`

Demonstrates the fftnoise-vs-shaped_xu divergence directly: above target
alpha~3, `fftnoise` (phase-randomised surrogate) plateaus near alpha~2.7
regardless of target, while `shapeNoise(...,PhaseSource="xu")` continues
tracking the target. Checked with all three of `estimateIRASA`'s methods
simultaneously (HB/FT/PM), citing Brookshire (2022, *Nature Human
Behaviour*) as the rationale for not trusting a single method's
agreement with itself, especially in a noise regime (alpha 3-5+) well
outside `dsp.ColoredNoise`'s supported range. Authored directly in the
plain-text Live Code format (no existing `.mlx` to convert).

### `functionSignatures.json` updated

`estimateIRASA`'s entry was missing `ComparePMTM` from inputs and
`pmInfo` from outputs after the above change -- caught by inspection,
not automatically. Fixed; validated as syntactically correct JSON.

### Repackaged

`release/Fractal Noise Toolbox.mltbx` rebuilt: version 1.0.0 -> 1.1.0,
`MinimumMatlabRelease` R2021a -> R2025a, `ToolboxGettingStartedGuide`
repointed from `doc/GettingStarted.mlx` to `doc/GettingStarted.m`, same
GUID preserved (`f070d0f9-6828-49e2-9178-1861e71f6fe2`) so this is not
treated as a different toolbox on reinstall. Verified genuinely
functional post-repackage, same discipline as v1.0.0: dev folder removed
from path, installed into a clean environment, all four core functions
smoke-tested from the installed Add-On location (not the dev copy,
confirmed via `which`), `ComparePMTM` specifically exercised and
returning sane output, `installedToolboxes` confirmed correct
name/version/GUID, then uninstalled and dev path explicitly restored.

## v1.0.0 -- 2026-07-02

First release. Four core functions, delivered from `PowerLawSimulationPreReg`
session 52 (named `noisetools` during development; renamed to `fractalnoise`
before release -- see "Naming" below):

- `noiseXu.m` -- extracted from `XuNoise_v002.m`, with
  `generateCustomNoise_v004.m`'s wrapper interface folded in
- `shapeNoise.m` -- generalised from `shapeXu_local` (a private local
  function inside `generateLoopClosureNoise_v003.m`), with the phase
  carrier made pluggable (`PhaseSource`: `"xu"`, `"white"`, `"pinknoise"`,
  `"dsp"`, or a custom function handle)
- `estimateIRASA.m` -- wraps `iraAlphaSigma_v003.m`, with an optional
  FieldTrip cross-validation panel gated behind `CompareFieldTrip`
- `checkSpectralKnee.m` -- generalised from `checkLorentzianKnee_v001.m`'s
  per-trial fitting core into a clean single-trial function

Plus `external/fftnoise/` (Aslak Grinsted, 2011, BSD-2, unmodified), a
full `doc/`/`examples/` set (four `.mlx` files), `functionSignatures.json`
for editor tab-completion, and a 29-test suite across five files
(`tests/test*.m`).

### Naming

Developed under the working name `noisetools`. Renamed to `fractalnoise`
before release: the original name implied a narrower, `dsp.ColoredNoise`-
adjacent scope than the toolbox actually has (generation AND estimation
AND diagnostics of fractal/1-over-f noise, not just an extension of one
MathWorks class that only one of four functions optionally touches).
`fractalnoise` also ties directly to `pFractal`, the term already used
throughout `estimateIRASA`/`checkSpectralKnee`, and matches
`external/fftnoise/`'s lowercase-concatenated naming convention.

### Three real bugs found and fixed

All three were only caught once real dependencies were actually tested
against, rather than just their absence -- every test had passed against
the "tool not installed" degraded-mode paths before these were found:

1. `shapeNoise.m`'s `"dsp"` carrier referenced the class as
   `dsp.colorednoise`; the correct name is `dsp.ColoredNoise` (case-
   sensitive) -- the lowercase name silently doesn't exist, so this
   branch always fell through to the "unavailable" error even with the
   toolbox installed. Also redesigned to use `dsp.ColoredNoise`'s
   continuous `InverseFrequencyPower` property (range [-2,2], clamped
   with a warning outside it) rather than snapping to three fixed noise
   colours.
2. `estimateIRASA.m`'s FieldTrip comparison panel built its
   `ftData`/`ftCfg` structs with double-quoted MATLAB `string` values;
   FieldTrip's internal validation requires char vectors specifically
   and errors on `string` input. Also added `ftData.sampleinfo` to avoid
   two benign-but-noisy reconstruction warnings FieldTrip otherwise
   emits every call.
3. **Most serious:** `estimateIRASA.m` was never actually self-contained.
   It called `iraAlphaSigma_v003` directly -- a `PowerLawSimulationPreReg`
   function documented as the extraction origin but never actually
   copied into the toolbox, directly contradicting the toolbox's stated
   design goal of not depending on that project. Every test had passed
   because the test file's setup always added `PowerLawSimulationPreReg`'s
   legacy functions directory to path alongside the toolbox directory,
   for its own source-equivalence comparisons -- masking the hidden
   dependency. Fixed by inlining the algorithm as a local function.
   `tests/testToolboxSelfContained.m` was added specifically to catch
   this class of bug going forward: it adds ONLY the toolbox directory
   to path and confirms all four public functions still work.

### Citations added

- Xu, C. (2019). An Easy Algorithm to Generate Colored Noise Sequences.
  The Astronomical Journal, 157(3), 127.
- Wen, H., & Liu, Z. (2016). Separating Fractal and Oscillatory
  Components in the Power Spectrum of Neurophysiological Signal. Brain
  Topography, 29(1), 13-26. https://doi.org/10.1007/s10548-015-0448-0
- Preston, M., Smith, S. & Voytek, B. (2026). Potential mechanisms and
  functional significance of aperiodic neural activity. Nature Human
  Behaviour.
- Grinsted, A. (2011). `fftnoise.m` (bundled unmodified, BSD-2).

### `examples/KneeCheckWorkedExample.mlx` strengthened

Initially demonstrated the diagnostic against `noiseXu(..., Phi=0.99)` as
an approximation of the real Hickman-like sub-floor knee -- reasonable,
but only qualitative, and covered just one of the three scenarios
`checkSpectralKnee` distinguishes. Rebuilt to construct synthetic
residuals with an *exact, known* Lorentzian spectrum: the target
magnitude `(kneeHz^2+f^2)^(-alpha/4)` is computed analytically at every
FFT bin, then handed to the bundled `fftnoise.m` to randomise phase
while preserving that exact magnitude. This lets recovered `kneeHz` and
`alpha` be checked against genuine ground truth (not possible with real
data, where the true values are unknown), and covers all three
scenarios: sub-floor knee (matches the real Hickman result), in-band
knee (the actual bias-risk case, not observed in any of the five real
datasets, now quantified: a naive fit straddling a known knee at
alpha=4.5 recovers ~4.05-4.08, a real ~0.4-unit bias), and no knee at
all.

### Packaged as `.mltbx`

Built via `matlab.addons.toolbox.ToolboxOptions` + `packageToolbox`
(fully scripted, no GUI needed) to `release/Fractal Noise Toolbox.mltbx`.
Caught `.DS_Store` sneaking into the auto-detected file list before
packaging -- filtered out, and added to `.gitignore` (built from
MathWorks' own `mathworks/gitignore` MATLAB template plus
`fractalnoise`-specific entries) so it can't happen again silently.
Verified genuinely functional, not just "a file exists": installed into
a clean environment (dev folder removed from path first, so functions
resolved from the installed Add-On location, not the dev copy), ran all
four core functions successfully, confirmed correct name/version/GUID
via `installedToolboxes`, then uninstalled to leave the environment as
found. Installing via `.mltbx` also resolves the `external/fftnoise/`
path gap automatically (the packager adds all subfolders to path on
install) -- unlike the raw dev `addpath(toolbox/)` workflow, which needs
the manual extra `addpath` `KneeCheckWorkedExample.mlx` adds for itself.
