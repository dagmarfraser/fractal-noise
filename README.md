# fractalnoise

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24447648.svg)](https://doi.org/10.5281/zenodo.24447648)
[![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=dagmarfraser/fractal-noise&file=toolbox/doc/GettingStarted.m)

**Make, measure, illuminate and replicate 1/f^alpha noise in MATLAB, from the frantic noise of alpha -2 to the gentle susurrus of alpha 7.**

The noise in real movement is often far steeper than the pink and brown noise most tools are built for. This toolbox:

- **makes** noise with the spectral exponent you ask for (alpha -2 to 7), to simulate data or to test an analysis pipeline: `x = noiseXu(3000, 4.5, 1, 240);`
- **measures** the exponent of a signal (checked on exact references from alpha -1.5 to 9.5): `alpha = estimateWhittleAlpha(x, 240, 1, 20);`
- **illuminates** what else is in the spectrum: rhythms, harmonics, and a knee where the power law bends: `r = checkSpectralKnee(y, 240);` (for slopes up to about 3)
- **replicates** the noise in your own recordings, as random surrogates with the same spectrum, to serve as a null model (see the [worked story](#a-worked-story-from-a-recorded-movement-to-a-null-model)).

When it can't give you a sound answer, it is built to say so.

**Why the noise matters.** A pattern in a recording can come from the person, from the noise, or from the device. Telling them apart starts with the noise. Steep noise drifts and wanders, so it can look like structure, and a check against white or pink noise will not reveal that. The comparison noise must keep the data's own structure: when shuffling in time destroys it, aperiodic noise can pass for a rhythm (Brookshire, 2022). An exponent measured from a recording describes all of it, device included, and not the person alone.

The toolbox is intended for movement science and motor control, psychophysics and physiology, and for anyone who needs noise steeper than brown (alpha 2), where most of MATLAB's own generators stop.

> **Coming from 1.x?** v2.0.0 fixed `estimateIRASA` and `shapeNoise`, so their results can differ. See [Upgrading from 1.x](#upgrading-from-1x).

## Quick start

Install "Fractal Noise Toolbox" from the Add-On Explorer, or see [Installation](#installation). Every code block in this README runs as written, from top to bottom, in one MATLAB session; `tests/testReadmeAndExamples.m` checks this.

```matlab
rng(1);
x = noiseXu(3000, 4.5, 1.0, 240);                  % alpha 4.5, unit SD, 240 Hz
[a, k] = estimateWhittleAlpha(x, 240, 1, 20)       % exponent over 1-20 Hz, and the differencing order used
aI = estimateIRASA(x, 240, 1, 20, Prewhiten=k)     % IRASA on the same band, safe at steep alpha
[s, info] = shapeNoise(x, 240, [], AlphaBand="kinematic");   % a random-phase surrogate with the same exponent (length info.L)
y = noiseXu(3000, 2, 1.0, 240);                    % shallower noise, alpha 2, for the next line
r = checkSpectralKnee(y, 240);  r.verdict           % "strong": noiseXu's default levels off below about 0.0016*fs
```

## A worked story: from a recorded movement to a null model

The toolbox was built to answer one question: does a pattern seen in a recorded movement exceed what noise alone would produce? Answering it requires noise that resembles the movement's own. The steps below use a synthetic stand-in for one axis of a traced ellipse, so they run anywhere. With your own data, start from the position trace.

```matlab
% 1. The record: a 1.2 Hz movement with a second harmonic, plus steep noise (240 Hz, 12.5 s).
fs = 240;  t = (0:1/fs:12.5)';
rng(1);
pos = 2*sin(2*pi*1.2*t) + 0.5*sin(2*pi*2.4*t + 0.7) + noiseXu(numel(t), 3.5, 0.05, fs, Phi=1);

% 2. How many harmonics stand out above the noise? Look at the ratios, not only the count.
[K, hc] = harmonicContent(pos, fs, 1.2);
hc.ratio(1:4)                                    % harmonics 1 and 2 stand far above the noise beside them; 3 and 4 do not, so K = 2

% 3. Strip the periodic part. What is left is the noise you want to model.
res = harmonicTemplate(pos, fs, 1.2, K);

% 4. Measure it: the exponent over 1-20 Hz.
alphaRes = estimateWhittleAlpha(res, fs, 1, 20)

% 5. Many surrogates of the residual: random phases, same exponent and derivative noise.
infos = cell(1, 100);
for i = 1:100
    [sur, infos{i}] = shapeNoise(res, fs, [], AlphaBand="kinematic");
end
S = summariseShapeNoiseBatch(infos);             % warns only if acceptance is significantly low
fprintf("%d of %d surrogates accepted\n", S.nAccepted, S.nChannels)
```

The output reads as follows.

- **Step 2.** `harmonicContent` counts the harmonics that stand out, here K = 2. Read [Choosing K for your data](#choosing-k-for-your-data) before relying on a single count.
- **Step 4.** `alphaRes` is the exponent of the residual, here 3.2. The noise that went in had 3.5; one estimate scatters, and the template takes some of the low-frequency noise with it: over 600 such records the exponent of the residual was lower by 0.13 to 0.14 (`validation/checkTemplateAlpha.m`). Do not run `checkSpectralKnee` on a residual of `harmonicTemplate`: the template removes power at and below the tracing frequency, which makes the very bend it looks for.
- **Step 5.** Each surrogate is a fresh draw of noise like the residual's. To test a pattern, compute your statistic on the movement and on the surrogates, and compare. If the statistic needs the movement itself, add each surrogate back to the template first. `summariseShapeNoiseBatch` reports whether the surrogates were built reliably across the batch.

If `shapeNoise` warns `estimateWhittleAlpha:peakInBand`, a narrow peak remains in the residual. It is often a harmonic, in which case raise K. `info.peakInBand` records it for each channel.

`shapeNoiseWrapper` performs steps 3 and 5 in one call: `[sur, info] = shapeNoiseWrapper(pos, fs, F0=1.2, K=K, AlphaBand="kinematic")`. The help of `shapeNoise` states, under RANGE, how steep a record it can handle.

## What's in it

| Function | What it does | Needs |
|---|---|---|
| `noiseXu` | Generates 1/f^alpha noise by fractional differencing (Xu 2019), alpha -2 to 7 | Base MATLAB |
| `estimateWhittleAlpha` | Estimates the exponent over a band (prewhitened local Whittle); the one to use at steep alpha | Base MATLAB |
| `estimateIRASA` | Estimates the exponent and magnitude of the scale-free part, with rhythmic peaks removed (Wen & Liu 2016) | Signal Processing Toolbox |
| `checkSpectralKnee` | Compares a spectrum with a knee with a plain power law. Not for residuals of `harmonicTemplate` | Signal Processing Toolbox |
| `harmonicContent` | Shows how many harmonics stand above the noise between them | Base MATLAB |
| `harmonicTemplate` | Removes the periodic part of a record and returns the residual | Base MATLAB |
| `shapeNoise` | Builds a random-phase surrogate of a residual, and keeps it only if its exponent matches | Base MATLAB |
| `shapeNoiseWrapper` | Runs `harmonicTemplate` (optional) and then `shapeNoise` in one call | Base MATLAB |
| `cetNoiseWrapper` | Does the same for the bundled Central England Temperature series, as an example that is not movement | Base MATLAB |
| `summariseShapeNoiseBatch` | Reports how reliably a batch of surrogates was accepted | Base MATLAB |
| `convertScalingExponent` | Converts between alpha, the Hurst exponent H, d, the DFA exponent and the fractal dimension D | Base MATLAB |

Some options need more. The FieldTrip cross-check in `estimateIRASA` needs FieldTrip, and gives a warning and a result flagged as unavailable without it. The 1.x noise carriers of `shapeNoise` (`Method="legacy"`) need Audio Toolbox (`"pinknoise"`) or DSP System Toolbox (`"dsp"`), and raise an error without them. Nothing is substituted silently.

## Choosing K for your data

K is the number of harmonics of the fundamental frequency f0 that the template removes. Too few leave movement in the "noise"; too many carve notches into it. There is therefore no default: `shapeNoiseWrapper`, whenever it strips a template, and `cetNoiseWrapper` raise an error if K is missing (`shapeNoiseWrapper:KRequired`, `cetNoiseWrapper:KRequired`).

`harmonicContent` informs the choice but does not make it for you.

1. **Establish f0.** Supply it if you know it, or let `harmonicContent` estimate it within a band (`F0Band=[fLow fHigh]`).
2. **Inspect the harmonics.** In `[Kc, info] = harmonicContent(x, fs, f0)`, `info.ratio(k)` is the amplitude of harmonic k relative to the noise beside it. Kc is the last harmonic, counting up from 1, whose ratio reaches `Cut` (2). If `info.noHarmonic` is true, not even the fundamental stands out: Kc is then 1 only because it cannot be lower, and you may not need a template at all.
3. **Choose K.** Treat Kc as a starting point. With many records, consider the spread of Kc rather than a single value.
4. **Check that your result does not depend on it.** Repeat the analysis with neighbouring values, for example Kc - 1, Kc and Kc + 1. If anything you report changes with K, report the results for each value.

The bundled Central England Temperature series gives a worked example (tested in `tests/testWrappers.m`):

```matlab
cet = cetNoiseWrapper(LoadOnly=true, FirstYear=1900, LastYear=2025);   % monthly, fs = 12 per year
[Kc, info] = harmonicContent(cet.value, 12, 1);   % f0 = 1 per year: ratios 73.8, 6.0, then 0.56 at the third harmonic, so Kc = 2
n = cetNoiseWrapper(FirstYear=1900, LastYear=2025, K=Kc);
```

### What the template also removes

The template is fitted in windows of `Window` cycles, 4 years in this example, so it also removes variability slower than about 4 years. That suits a null model at shorter timescales, but not a question about long memory. Over periods of 2 to 50 years the residual looks strongly anti-persistent (alpha about -1), which is a product of the template and not of the climate. To study long memory, remove only the mean of each calendar month and fit a low band:

```matlab
cet = cetNoiseWrapper(LoadOnly=true);   % 1659 onwards
anom = cet.value;
for m = 1:12, s = cet.month == m;  anom(s) = anom(s) - mean(anom(s)); end
alphaCET = estimateWhittleAlpha(anom, 12, 0.02, 1);   % periods of 1 to 50 years: alpha 0.39
H = convertScalingExponent(alphaCET, "alpha", "H", Class="fGn");   % 0.70
```

The value H = 0.70 agrees with published analyses of the same series. [Long memory in the Central England Temperature series](validation/centralEnglandTemperature.md) gives the comparison and explains when alpha, H, d, the DFA exponent and D can be converted into one another.

## Which estimator to use

| Your signal | Use |
|---|---|
| Steep (alpha above about 3), or of unknown steepness | `estimateWhittleAlpha` |
| Contains, or may contain, rhythmic peaks to be ignored (a remaining harmonic, tremor, mains hum) | `estimateIRASA`, with `Prewhiten=k` if it may also be steep |
| Both | Both, and compare: `[~, k] = estimateWhittleAlpha(x, 240, 1, 20); estimateIRASA(x, 240, 1, 20, Prewhiten=k)` |

- **`estimateWhittleAlpha`** differences the series k times, with k taken from a preliminary DFA estimate, so that low-frequency power cannot leak into the band. It then fits a local Whittle likelihood. On exact reference series it is within 0.08 of the in-band slope for alpha -1.5 to 9.5 (`validation/rangeEvidence.md`). It raises an error rather than return a value at its search bounds. A peak inside the band biases it; when it finds a narrow one, it warns (`estimateWhittleAlpha:peakInBand`).
- **`estimateIRASA`** resamples the signal by a set of factors, so that rhythmic peaks move while the scale-free background stays in place, and takes the median. Its spectra leak at steep alpha: without `Prewhiten`, noise that has no low-frequency break can be misread by several units. `Prewhiten=k` removes that error. The band must satisfy `fHigh*max(Hset) < fs/2`, which is `fHigh < fs/3.8` with the default `Hset`.

### Choosing the band

`estimateWhittleAlpha` assumes a power law near zero frequency, so its bias grows as the upper edge of the band approaches the Nyquist frequency. The biases below were measured on synthetic series with a known exponent (50 per condition; exact references, ARFIMA and `noiseXu`).

| Sampling | Upper edge | Bias in alpha |
|---|---|---|
| 12 per year, 4404 points (as the monthly temperature series) | 5 per year (83% of Nyquist) | up to 0.45 |
| The same | 1 per year (band 0.02-1) | within 0.03 |
| 100 Hz | 20 Hz (40% of Nyquist) | up to about 0.1 |
| The same | 10 Hz or below | within about 0.08 |
| 240 Hz | 20 Hz (17% of Nyquist) | within 0.07 |

The scripts are `validation/checkWhittleBandEdge.m` and `validation/checkNyquistKernel.m`. The second also shows that a sine kernel, `|2 sin(lambda/2)|^-alpha`, does not remove the bias at 20 Hz.

The `"kinematic"` band is [1, min(20, fs/2 - 1)] Hz. At fs 120 and 133 Hz, common rates for drawing tablets, it is still the better choice: on the exact references of the `shapeNoise` grids its largest bias was 0.04, against 0.06 for 1-10 Hz, and alpha scattered less (SD 0.16 against 0.27-0.29 for 1000 samples). See [`validation/bandChoice.md`](validation/bandChoice.md). At 100 Hz, where 20 Hz is 40% of Nyquist, the bias reaches about 0.1 (table above).

A single exponent assumes one straight line over the band. A flat noise floor, a broad bump or a device filter inside the band makes it misleading, whatever the band, and the peak check finds only narrow peaks. Plot the spectrum before you trust the number.

A surrogate has the noise of the segment it was built from, which can differ from the whole record. To compare the two, use `resid(info.i0:info.i1)`, not `resid`.

### What your recording device does

A tablet, its driver or the recording software may smooth the signal before you see it. Smoothing inside or near the band makes the noise look steeper, and the peak check does not detect it, because it looks for narrow peaks. To check, plot the spectrum of the residual up to fs/2, take the median over many recordings, and look for regularly spaced dips: a moving average of n samples has its zeros at multiples of fs/n. [`validation/tabletSmoothing`](validation/tabletSmoothing/README.md) is a worked example on two published tablet datasets, in which a 6-sample moving average described 83 of 94 and 112 of 129 recordings best.

## What `noiseXu` generates (read this before using alpha > 2)

`noiseXu` implements Xu's generalized Gauss-Markov recursion, x = (1 - Phi*B)^(-alpha/2) w, with Phi = 0.99 by default.

- For alpha up to 2 this is a 1/f^alpha process above a low-frequency break at f_b = (1 - Phi)*fs/(2*pi), about 0.0016*fs. Below the break the spectrum flattens.
- For alpha above 2 it is Xu's range-limited approximation of a steeper power law, again with a break. The generator is numerically stable to alpha = 7.
- `Phi = 1` removes the break (plain fractional integration). Use it to test an estimator on break-free data.
- The output is rescaled to the standard deviation you ask for. At steep alpha most of that variance is slow drift, so the power inside any fixed band depends on record length and alpha as well as on the standard deviation.

The break makes spectral estimators look better on default `noiseXu` output than on break-free data. That the generator is stable does not mean that a given estimator can recover alpha from its output.

## Where `noiseXu` sits among MATLAB options

| | Method | Alpha range | Requires |
|---|---|---|---|
| `randn` | White noise | 0 | Base MATLAB |
| `pinknoise` | Pink noise | 1 | Audio Toolbox |
| `dsp.ColoredNoise` | Kasdin (1995) filter recursion | [-2, 2] | DSP System Toolbox |
| `fractalcoef` | Kasdin (1995), raw filter coefficients | (0, 2) | Sensor Fusion and Tracking Toolbox |
| `wfbm` | Fractional Brownian motion | (1, 3) | Wavelet Toolbox |
| `noiseXu` | Xu (2019) fractional differencing | [-2, 7] stable; break-free with `Phi = 1` | Base MATLAB |

## Upgrading from 2.0

Four results change in v2.1.0. The [CHANGELOG](CHANGELOG.md) gives the reasons and sizes.

- **`f0` found from two or more channels** (`F0Band` given to `harmonicTemplate`, `harmonicContent` or `shapeNoiseWrapper`) now comes from the summed power spectrum of the channels. One channel gives the same `f0` as before.
- **`sigmaEst` of `estimateIRASA`** is smaller by a factor of sqrt(2). It is now the standard deviation of the fractal part. `Resampling="legacy"` keeps the old value.
- **`estimateIRASA` removes the mean first.** Its estimates change when the mean is not zero, or when the noise is steep and has no low-frequency break. `Prewhiten` was not affected.
- **`harmonicTemplate` with `Crop=false` or `EndAnchored=false`** returns only the samples that have a residual. `info.index` says which.

`estimateWhittleAlpha` now needs at least 120 samples (it was 100). The CHANGELOG lists the new errors and warnings.

## Upgrading from 1.x

### `estimateIRASA`

Up to v1.2.0 the resampled copies were labelled with their true sampling rates, so peaks never moved and none were removed. The function now performs IRASA.

- On signals without peaks the exponent is unchanged. On signals with peaks it differs, and is correct.
- `sigmaEst` is smaller than before, and a band that reaches above `fs/(2*max(Hset))` raises an error, because the valid range stops there.
- `Resampling="legacy"` reproduces a 1.x result exactly, and warns on every call.

### `shapeNoise`

A Fourier surrogate of a record whose ends do not meet spreads the end jump across all frequencies. As a result, 1-27% of 1.x surrogates at alpha 3-6 were more than 0.5 shallower than the signal they came from. `shapeNoise` now finds the longest segment whose ends meet, puts random phases on its amplitude spectrum, and redraws until the exponent is within 0.3 of the target.

- **Output length.** The surrogate has L rows, not `numel(resid)`. Add it to something of length L.
- **Second output.** `info` gives the segment (`i0`, `i1`, `L`, `Lfrac`), the target and achieved exponent, and the number of draws. A channel with no accepted draw is returned as NaN, with a warning.
- **Target.** `alpha` is now the target for the selection step. Pass `[]` to use the segment's own exponent.
- **Band.** Without `AlphaBand` the function uses [1 20] and warns (`shapeNoise:defaultAlphaBand`), because that band assumes movement data in Hz. Pass `AlphaBand="kinematic"` to accept it, or `[fLow fHigh]` in the units of `fs` (see [Choosing the band](#choosing-the-band)).
- **Short records.** A record shorter than `MinLength` (120 samples) is an error (`shapeNoise:short`). Lower `MinLength` only if you check the exponent yourself.
- **Steep records.** Some have no segment whose ends meet, and `shapeNoise` then raises an error. On exact references with no low-frequency break this happens, or no draw is accepted, for at most 1.3% of series at alpha -0.75 to 2.5, 25-51% at 2.95 to 4, and 96-100% from 4.95. Series with a break do much better (RANGE in the `shapeNoise` help; `validation/rangeEvidence.md`).
- **Uncovered ends.** A run of exact zeros at either end, such as an uncovered template tail, is an error. Pass only the part the template covered.
- **Old behaviour.** `Method="legacy"` reproduces 1.x bit for bit and warns on every call. `PhaseSource` applies only there.

## Installation

**Toolbox file (recommended).** Install "Fractal Noise Toolbox" from [MATLAB File Exchange (184251)](https://www.mathworks.com/matlabcentral/fileexchange/184251) through the Add-On Explorer. Or download `Fractal.Noise.Toolbox.mltbx` and `installRelease.m` from the repository's [GitHub Releases](https://github.com/dagmarfraser/fractal-noise/releases) into one folder, and run `installRelease("Fractal.Noise.Toolbox.mltbx")` there. It lists the earlier versions it finds and asks before it replaces them. After a double-click, MATLAB can keep both versions and go on using the old one. Restart MATLAB afterwards. Either way also puts `external/fftnoise/` on the path.

**Source folder.** From the folder into which you cloned the repository:
```matlab
addpath(fullfile(pwd, "toolbox"));
addpath(fullfile(pwd, "toolbox", "external", "fftnoise"));   % only if you need fftnoise
```

The documentation requires MATLAB R2025a or later (plain-text Live Code format). The functions may run on older releases, but this is untested.

## Examples and documentation

- `toolbox/doc/GettingStarted.m`: a short tour of every function.
- `toolbox/doc/WhyHomebrewIRASA.m`: what `estimateIRASA` does, the v2.0.0 fix, and what has been checked.
- `toolbox/examples/CompareFftnoiseVsShapedXu.m`: what randomising the Fourier phases of a whole record (`fftnoise`) does when the record is steep and its ends do not meet, and how `shapeNoise` picks a stretch whose ends do.
- `toolbox/examples/CompareNoiseGenerators.m`: `noiseXu`, the end-matched `shapeNoise` and its 1.x construction side by side, and when to use which.
- `toolbox/examples/KneeCheckWorkedExample.m`: `checkSpectralKnee` against synthetic spectra with a known knee.

## Testing

From the folder into which you cloned the repository:
```matlab
results = runtests(fullfile(pwd, "tests"));
```

The tests cover recovery of known exponents, peak removal, surrogate fidelity at steep alpha, error paths and optional dependencies. They also check that the toolbox works with only its own folder on the path, and they run every code block in this README, every example and every documentation page. `validation/runMutationChecks.m` checks that the tests catch deliberate one-line bugs. The suite runs on GitHub for every push to `main` and every pull request.

A test that needs a product you do not have, such as FieldTrip, is reported as filtered. [`validation/researchCode`](validation/researchCode/README.md) holds eight further checks that compare the functions with the research code they came from.

## Validation

`validation/` holds the scripts behind the accuracy statements above. They include exact reference series (k-fold integrated Davies-Harte fGn, alpha up to 7, analytic spectra) and an estimator calibration in MATLAB, Python and R. Large run outputs are not in git. [`validation/tabletSmoothing`](validation/tabletSmoothing/README.md) applies the toolbox to real recordings: it looks for a smoothing filter in two published tablet datasets, with simulated recordings and a temperature series as checks. [`validation/independentReferences`](validation/independentReferences/README.md) compares the generators and surrogates with packages written by others in Python and R; [a walk-through for MATLAB users](validation/independentReferences/walkthrough.md) explains each call and its settings, and corrections from those packages' users and authors are welcome.

## Citation

To cite the software, use the Zenodo DOI [10.5281/zenodo.24447648](https://doi.org/10.5281/zenodo.24447648) (all versions) or [10.5281/zenodo.25582523](https://doi.org/10.5281/zenodo.25582523) (v2.1.1). [CITATION.cff](CITATION.cff) holds the details; GitHub's "Cite this repository" button reads it. [CHANGELOG.md](CHANGELOG.md) lists the releases.

## Credits

The bundled example series is the Hadley Centre Central England Temperature (HadCET) dataset. Contains public sector information licensed under the Open Government Licence v3.0. Source: Met Office Hadley Centre, www.metoffice.gov.uk/hadobs. Cite Parker, Legg & Folland (1992), Int. J. Climatol. 12, 317-342.

- `noiseXu`: Xu, C. (2019). An easy algorithm to generate colored noise sequences. *The Astronomical Journal*, 157(3), 127.
- `estimateWhittleAlpha`: Robinson, P. M. (1995). Gaussian semiparametric estimation of long range dependence. *Annals of Statistics*, 23(5), 1630-1661; Hurvich, C. M., & Chen, W. W. (2000). An efficient taper for potentially overdifferenced long-memory time series. *Journal of Time Series Analysis*, 21(2), 155-180; Velasco, C. (1999). Gaussian semiparametric estimation of non-stationary time series. *Journal of Time Series Analysis*, 20(1), 87-127; Hurvich, C., Lang, G., & Soulier, P. (2005). Estimation of long memory in the presence of a smooth nonparametric trend. *Journal of the American Statistical Association*, 100(471), 853-871; DFA order limit from Kiyono, K. (2015), *Physical Review E*, 92, 042925.
- `estimateIRASA`: Wen, H., & Liu, Z. (2016). Separating fractal and oscillatory components in the power spectrum of neurophysiological signal. *Brain Topography*, 29(1), 13-26.
- `checkSpectralKnee`: the closest published method is PyRASA, developed separately: Schmidt, F., Weisz, N., & Hartmann, T. (2025). *Journal of Open Source Software*, 10(109), 7852. https://doi.org/10.21105/joss.07852. The knee model has the form of the generalised Gauss-Markov spectrum (Xu 2019, eq. 8, the noise `noiseXu` makes) at frequencies well below fs/2. Donoghue, T., et al. (2020, eq. 3; *Nature Neuroscience*, 23, 1655-1665, https://doi.org/10.1038/s41593-020-00744-x) use a related form, log10(k + f^a), which agrees with this one only at a slope of 2. That IRASA assumes no knee is a warning of Preston, M., Smith, S., & Voytek, B. (2026). Potential mechanisms and functional significance of aperiodic neural activity. *Nature Human Behaviour*, 10(8), 1431-1440. https://doi.org/10.1038/s41562-026-02503-7
- Why the comparison noise must keep the data's own structure: Brookshire, G. (2022). Putative rhythms in attentional switching can be explained by aperiodic temporal structure. *Nature Human Behaviour*, 6(9), 1280-1291. https://doi.org/10.1038/s41562-022-01364-0
- `external/fftnoise/fftnoise.m`: (c) Aslak Grinsted 2011, BSD 2-clause, bundled unmodified.

The functions were first written for a kinematics project ([velocity-curvature-power-law-simulation](https://github.com/dagmarfraser/velocity-curvature-power-law-simulation)); the v1.0.0 entry in [CHANGELOG.md](CHANGELOG.md) names the source files. The toolbox has no dependency on it.

## Getting help and contributing

Questions and bug reports are welcome at <https://github.com/dagmarfraser/fractal-noise/issues>. Please include your MATLAB release, the output of `ver` and a minimal seeded example. Pull requests are also welcome; see [CONTRIBUTING.md](CONTRIBUTING.md).

## License

MIT (see `license.txt`), except `external/fftnoise/`, which keeps its BSD 2-clause license.
