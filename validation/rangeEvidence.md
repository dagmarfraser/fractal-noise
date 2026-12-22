# Evidence for the measured range of shapeNoise, MinLength 120 (2026-11-21)

Every number for exact references in the RANGE section of `toolbox/shapeNoise.m`, in the `shapeNoise` part of [measuredLimits.md](measuredLimits.md), in `CHANGELOG.md` and in `README.md` comes from the tables written by
`validation/reportRangeEvidence.py`. An earlier set of the same runs, made with `MinLength = 32`, is `validation/rangeEvidence_v001.md` at tag v2.0.0;
the numbers from it that matter here are given in brackets. Toolbox: commit 8aa06fe plus the uncommitted MinLength change recorded in a provenance file
kept with the run outputs. Run outputs stay on the machine that made them, except the two `cells.csv` files of the grids; md5s are listed here.

**File names.** The scripts lost their `_v00N` suffix in v2.1.0. Each script md5 below is that of the file as it was run, which is the file at tag
v2.0.0 under the name in the last column. Later edits are in the git history.

## Runs

| Run | Script (md5 as run) | Configuration | Output (md5) | Script name at tag v2.0.0 |
|---|---|---|---|---|
| Low alpha | `checkShapeNoiseLowAlpha.m` (e4f9c8c9674059228839013cf8b4693c), runner `runCheckShapeNoiseMinLength.m` (dceea5627525ff4c3d48be745bf3879e) | The low-alpha grid, `ShapeArgs = {"MinLength", 120}`; master seed 1 | `out_lowAlpha_minL120/cells.csv` (19eec22dbb28a468bcbaea9540bb7029) | `checkShapeNoiseEndMatched_v005.m`, `runCheckShapeNoiseMinLength_v001.m` |
| High alpha | `checkShapeNoiseHighAlpha.m` (b2af6cbb1ed096f0de05281533a22503), same runner | The high-alpha grid, `ShapeArgs = {"MinLength", 120}`; master seed 3 | `out_highAlpha_minL120/cells.csv` (2f16fca3e3a2169612441bf3a0fa5f1e) | `checkShapeNoiseEndMatched_v006.m`, same runner |
| Layers | `checkShapeNoiseLayers.m` and helpers (unchanged), runner `runCheckShapeNoiseLayersMinL120.m` (6b97d0b1ac2ed19b26756e092805def2) | The layer grid under the MinLength 120 default; master seed 2 | `out_layers_minL120/layers_cells.csv` (25fa24571e7cb481e86e704b1efab5af) | `checkShapeNoiseLayers_v004.m`, `runCheckShapeNoiseLayersMinL120_v001.m` |
| Real residuals | `runCheckShapeNoiseRealResidualsMinL120_v001.m` (ddd7ecbd07b2a3f34c84ac17e8b63975, kept outside this repository: it loads the project's private datasets; held for v2.1.0) | Private datasets, under the MinLength 120 default | `out_realResiduals_minL120_v001/axes.csv` (524f3772bbf44979a28186c54f260a83; private, trial level) | not in this repository |
| Tables | `reportRangeEvidence.py` (7ad3faed541cc9b7a43d9c7299b96bf2) | Reads the four outputs above | `out_rangeEvidence/report_tables.txt` (b7c391250ace4185c54ba03dde93f53a) | `reportRangeEvidence_v002.py` |
| Comparison, grids | `compareMinLength120.py` (d6b647e4879982be9aa5fd28d8ba22ee) | MinLength 32 against 120, cell by cell | `out_compareMinLength120/report.txt` (1e432f6423cf690b51fbb8d4f598db3d) | `compareMinLength120_v001.py` |
| Comparison, real | `compareRealResidualsMinL120.py` (d3ccca211a5cf3bac018dc2f12e1929d) | MinLength 32 against 120, counts only | `out_compareRealResidualsMinL120/report.txt` (f79107ca911a25092eef46139b29adae) | `compareRealResidualsMinL120_v001.py` |

Checks before these runs (at tag v2.0.0): adding the `ShapeArgs` option changed nothing by itself, and both grids reproduced the smoke outputs saved on 18 Nov. The reruns under the new default start with a guard that `shapeNoise` refuses a 119-sample record.
The reference-estimator columns are identical between the MinLength 32 and 120 runs, as they should be, since they do not involve `shapeNoise`.

## Exact references: share of series that fail (error or no accepted draw)

Pooled over the eight fs x N configurations; MinLength 32 in brackets.

| Alpha | Failed | Worst configuration |
|---|---|---|
| -0.75 to 2.25 (14 values) | 0 to 0.19% (unchanged) | 1.0% |
| 2.50 | 1.31% (1.06%) | 3.5% |
| 2.75 | 8.06% (7.44%) | 21.0% |
| 2.95 to 4 | 25.25 to 50.50% (24.12 to 48.00%) | 63.5% |
| 4.25 to 4.5 | 69.44 to 81.19% (68.06 to 79.81%) | 89.0% |
| 4.75 | 92.25% (91.69%) | 97.5% |
| 4.95 to 6.75 | 95.81 to 99.69% (95.75 to 99.69%) | 100% |

Failure follows the generator's exponent, not the in-band slope: alpha 3.05 has an in-band slope below 2.61 and fails as often as alpha 2.95.
No exact series exists at odd-integer alpha (H would be 0 or 1), so those values have no known-truth check.

The largest change is +2.6 percentage points (alpha 4.0, N 1000). What changes is the kind of failure: on the high grid, segmentAlpha failures caused by a
segment too short for `estimateWhittleAlpha` fall from 2674 to 0, and noSegment rises from 18389 to 21503 (default call).
Those 2674 had fewer samples than the DFA needs. Another 355 had fewer than 10 frequencies in the band, and 155 of them remain (8 at 240 Hz, 147 at 300 Hz). Surrogate scores on the series
that succeed are unchanged at low alpha (largest change 0.026 in surrogate bias); at high alpha, where few series succeed, one cell's median bias moved by 0.20.

## Other references

| Reference | Result (MinLength 32 in brackets) | Source |
|---|---|---|
| noiseXu Phi 0.99, accepted by in-band slope | 100% at 2-3.5, 99.9% at 3.5-4, 98.1% (98.2%) at 4-4.5, 92.3% (93.0%) at 4.5-5, 81.2% (82.5%) at 5-5.5, 69.9% (70.2%) at 5.5-6, 43.4% (43.8%) at 6-7 | Layers run |
| Real residuals, stripping K = 1 harmonic | Removed in v2.1.0: this row pooled datasets that are not public. Per-dataset counts on public data: `validation/tabletSmoothing/checkRealAcceptance` (Cook et al. controls 188 of 188 axes, Hickman et al. placebo 692 of 718; medians of 300 repeats) | |
| Real residuals, what changed | No axis moved between accepted and failed. 10 failures changed kind over K = 1 and 4: 6 now noSegment, 4 records of 101 samples now `shapeNoise:short` | Comparison, real |
| estimateWhittleAlpha on exact references | Unchanged (it does not involve `shapeNoise`): worst absolute bias 0.079 for alpha -1.5 to 9.5 | Layers run |

## The batch warning on real data

`summariseShapeNoiseBatch` warns only when acceptance is significantly below a 95% margin (exact one-sided binomial, level 0.01, at least 90 channels). The 95% is a conventional margin chosen after the real-data acceptance results were seen; it is not an independent derivation. The minimum of 90 channels is the smallest batch from which the test keeps at least 80% power to detect a true acceptance of 85% (exact binomial, checked for batches up to 419 channels). The 99% design standard comes from exact references and is reported for information only.

With MinLength 120 every real dataset has the same accepted count as with MinLength 32, so the outcome of the warning is the same.
Per-dataset acceptance on the real datasets is held for the BRM paper and v2.1.0 (2026-11-21) and kept outside this repository.
