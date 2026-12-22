# Tablet smoothing: does the recorded noise carry a filter?

These scripts look for a smoothing filter in the noise of two published tablet datasets. They are validation scripts, not toolbox functions; they use `harmonicTemplate`, `harmonicContent` and `shapeNoiseWrapper` from the toolbox.

Two published datasets of traced ellipses were recorded at 133 Hz on a Wacom Cintiq 22HD. With the ellipse stripped (`harmonicTemplate`, K = 1: the tracing frequency only), the noise spectrum dips near 22 and 44 Hz. A moving average of 6 samples has its zeros at 22.2 and 44.3 Hz.

## Result

Best description of each recording (lowest BIC, both axes):

| Dataset | Recordings (people) | No filter | 6-sample average | Same average twice | Savitzky-Golay, order 2, 11 samples |
|---|---|---|---|---|---|
| Cook et al., controls | 94 (19) | 4 | **83** | 5 | 2 |
| Hickman et al., placebo | 129 (29) | 13 | **112** | 0 | 4 |

These are the first five recordings per person with at least 4 laps and 1000 samples in the central part. The figure below needs less and uses every ellipse recording loaded: the same 94, and 359.

The same comparison on simulated recordings with a known filter (200 per row):

| True filter | Broad bump at 8 Hz | No filter | 6-sample average | Same average twice | Savitzky-Golay |
|---|---|---|---|---|---|
| None | no | **100%** | 0 | 0 | 0 |
| 6-sample average | no | 0 | **76.5%** | 0 | 23.5% |
| Same average twice | no | 0 | 1.5% | **98.5%** | 0 |
| Savitzky-Golay | no | 0 | 10% | 0.5% | **89.5%** |
| None | yes | **100%** | 0 | 0 | 0 |
| 6-sample average | yes | 0 | **55.5%** | 3.5% | 41% |
| Same average twice | yes | 0 | 0.5% | **99.5%** | 0 |
| Savitzky-Golay | yes | 0 | 4.5% | 2% | **93.5%** |

So the comparison separates filtered from unfiltered recordings, but one recording is not enough to tell the 6-sample average from the Savitzky-Golay filter. The evidence is the share over a whole dataset: if the filter were Savitzky-Golay, the average would win in about 5 to 10% of recordings, not in 87 to 88%.

## A control with no tablet

Monthly Central England Temperature cannot carry a 6-sample average: each value is the mean of the days inside one month. `checkTemperatureControl_v001` runs the same comparison on it, for the whole series (1659-2025) and three separate centuries.

- As recorded, "no filter" was best in all 16 cases (4 periods, 4 ways of removing the annual cycle).
- With one of the three filters applied on purpose, the right one was named in all 48 cases.

One trap: in this series the 6-sample zeros fall on periods of 6 and 3 months, which are harmonics 2 and 4 of the annual cycle. Stripping those harmonics with `harmonicTemplate` leaves dips in the same two places with no smoothing at all. The fit was not fooled, but a reader of the plot would be. Subtracting the mean of each calendar month avoids it. The tablet recordings have no such overlap, because only the tracing frequency itself is stripped. Temperature noise is also much less steep than pen noise, so this is a check of the method, not a match for the recordings.

## Run it

1. Download and unzip `Paper Version_FINAL.zip` (1.4 GB) from https://osf.io/j4ncd and `Study 2.zip` (3.5 GB) from https://osf.io/vwu5t.
2. In MATLAB, from this folder:

```matlab
cookFolder = "path/to/Paper Version_FINAL";
hickmanFolder = "path/to/Study 2";
compareTabletFilters_v001(cookFolder, hickmanFolder);                     % the counts, about 4 minutes
plotTabletSpectra_v001(cookFolder, hickmanFolder, "tabletSpectra.png");   % the figure
listFilterDips_v001()                                                     % filter theory, no data
testFitSmoothedSpectrum_v001()                                            % simulated recordings, about 20 minutes
harmonicRatioTablets_v002(cookFolder, hickmanFolder);                     % harmonics
checkSurrogateDerivatives_v001(cookFolder, hickmanFolder);                % surrogates, some minutes
checkRealAcceptance_v001(cookFolder, hickmanFolder);                      % acceptance per axis
checkTemperatureControl_v001()                                            % temperature control, about 1 minute, data in the toolbox
```

Times are for 10 parallel workers. `compareTabletFilters_v001`, `harmonicRatioTablets_v002`, `checkSurrogateDerivatives_v001` and `checkRealAcceptance_v001` stop with an error if their results differ from the file of the same name in `expected/`. `loadTabletEllipses_v002` also reads the other group of each study (`Group="ASD"` or `"HALO"`); nothing here reports them. Needs base MATLAB only, except `checkSurrogateDerivatives_v001`, which needs Signal Processing Toolbox; the Parallel Computing Toolbox is optional.

## Two more checks on the same recordings

These use every ellipse recording loaded (94 and 359) and the whole recording, not the central part.

**How many harmonics are in the data?** `harmonicRatioTablets_v002` runs `harmonicContent` on each recording. The ratio is the amplitude of a harmonic over the noise around it, so a ratio near 1 means the harmonic is not there. Medians over the medians of each person:

| Dataset | Harmonic 1 | Harmonic 2 | Harmonic 3 |
|---|---|---|---|
| Cook et al., controls | 15.8 | 1.3 | 1.2 |
| Hickman et al., placebo | 16.0 | 1.4 | 1.1 |

Only the tracing frequency rises clearly above the noise, which is why the scripts here strip K = 1.

**Do the surrogates keep the velocity and acceleration noise?** `checkSurrogateDerivatives_v001` makes one `shapeNoiseWrapper` surrogate per recording with K = 1, 2 and 4, low-passes surrogate and residual at 10 Hz, and divides the standard deviation of their first and second differences. With K = 1 a surrogate was made on both axes for 93 of 94 and 333 of 359 recordings. The median ratio was 1.00 for velocity and acceleration in both datasets, and every recording was within 5% of 1. With K = 4, one Hickman recording in 342 had an acceleration ratio outside 5% (within 10%). The comparison is with the segment each surrogate was built from, not the whole recording.

**How often does `shapeNoise` make a surrogate?** `checkRealAcceptance_v001` turns each whole recording to its principal axes, strips K = 1 with `harmonicTemplate` and calls `shapeNoise` on each axis alone (AlphaBand [1 20]). Accepted: 187 of 188 axes for the controls and 690 of 718 (96.1%) for the placebo day, 96.4% of the 611 with a residual alpha above 5. Of the 29 failures, 28 found no draw within the alpha tolerance and one found no end-matched segment.

## Limits

- The evidence is indirect. Another filter with dips near 22 and 44 Hz is not excluded, and nothing here says whether the tablet or its driver does the smoothing.
- It concerns this tablet in these two setups, not Wacom tablets in general.
- The fit compares filters. Do not use its slopes as estimates.
- The surrogate in the figure has the spectrum of its source segment by construction. Their agreement shows what the method does; it is not evidence about the data.
- `shapeNoiseWrapper` draws at random, so the number of recordings in the figure depends a little on the seed: 93 or 94 of 94, and 333 to 339 of 359, over six seeds. The counts in the first table involve no random draws.
- The simulation is simpler than real recordings: it never gave "no filter" for a filtered recording, while 13 of the 129 placebo recordings were best described that way.

## Data

The recordings belong to their authors, and neither OSF page states a licence, so they are not included here. Please cite the papers:

- Cook et al. (2026), *Scientific Reports*, 16, 9175, https://doi.org/10.1038/s41598-026-37067-z, data at https://osf.io/j4ncd
- Hickman et al. (2024), *Behavioural Brain Research*, 474, 115213, data at https://osf.io/vwu5t

The idea of finding a smoothing filter from the regular zeros of an averaged spectrum follows Cannon (1976), *IEEE Transactions on Acoustics, Speech, and Signal Processing*, 24(1), 58-63, https://doi.org/10.1109/TASSP.1976.1162770.
