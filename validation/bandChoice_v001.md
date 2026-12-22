# Choosing the exponent band at 120 to 133 Hz: 1-20 Hz against 1-10 Hz

Question: at sampling rates of 120 to 133 Hz, 20 Hz is 30 to 33% of the Nyquist frequency. Is the `"kinematic"` band [1 20] Hz still safe for `shapeNoise` and `estimateWhittleAlpha`, or should users take 1-10 Hz?

Answer: keep 1-20 Hz. On exact references it has about the same small bias as 1-10 Hz and much less scatter, and `shapeNoise` fails less often with it.

## How

`runCheckShapeNoiseBand1to10_v001.m` reruns the two known-truth `shapeNoise` grids (`checkShapeNoiseEndMatched_v005.m`, low alpha -0.75 to 3.05; `checkShapeNoiseEndMatched_v006.m`, high alpha 2.95 to 6.75) with `Band = [1 10]` instead of [1 20]. Everything else is as in the 1-20 Hz runs of `rangeEvidence_v002.md`: the same seeds, `MinLength` 120, fs 120, 133, 240 and 300 Hz, N 1000 and 3000, 200 series per cell. So every cell is a paired comparison. Before the new grids the runner reruns one configuration with [1 20] and stops unless it reproduces the saved rows. Synthetic data only.

`compareBand1to10_v001.py` reads the four `cells.csv` files and prints the comparison (run `python3 compareBand1to10_v001.py` in this folder). Bias and SD are those of `estimateWhittleAlpha` on the exact references against their band-effective alpha.

| Output | md5 |
|---|---|
| `out_lowAlpha_minL120_v001/cells.csv` (1-20 Hz) | 19eec22dbb28a468bcbaea9540bb7029 |
| `out_highAlpha_minL120_v001/cells.csv` (1-20 Hz) | 2f16fca3e3a2169612441bf3a0fa5f1e |
| `out_lowAlpha_band1to10_v001/cells.csv` | f3ffb4464d4f8c98eae57e17bcb8e34e |
| `out_highAlpha_band1to10_v001/cells.csv` | 7d7539a0f285c115c395a87a2e1fe033 |

## Result

Largest absolute bias over all alphas and both lengths, and the mean SD of the estimate:

| fs | Band | Largest bias, low grid | Largest bias, high grid | SD, N 1000 | SD, N 3000 |
|---|---|---|---|---|---|
| 120 | 1-20 | 0.038 | 0.024 | 0.16 | 0.09 |
| 120 | 1-10 | 0.058 | 0.039 | 0.27 | 0.15 to 0.16 |
| 133 | 1-20 | 0.029 | 0.026 | 0.16 | 0.09 to 0.10 |
| 133 | 1-10 | 0.044 | 0.045 | 0.29 | 0.16 to 0.17 |
| 240 | 1-20 | 0.038 | 0.035 | 0.22 | 0.13 |
| 240 | 1-10 | 0.066 | 0.060 | 0.40 | 0.22 to 0.23 |
| 300 | 1-20 | 0.056 | 0.064 | 0.25 | 0.14 |
| 300 | 1-10 | 0.091 | 0.080 | 0.43 to 0.44 | 0.24 |

At fs 120 to 133, `shapeNoise` failed more often with 1-10 Hz than with 1-20 Hz in 28 of the 36 alpha rows (for example 50.6% against 54.4% at alpha 4). Six rows were equal: four below alpha 2, where nothing failed, and two above alpha 6, where almost everything did. Two rows above alpha 6 failed less often, by at most 0.3 points. At fs 240 to 300 the gap was larger (50.4% against 71.1% at alpha 4).

These are exact power laws. A real spectrum with a floor, a bump or a device filter inside the band (see `tabletSmoothing/`) biases any single exponent, whichever band is chosen.
