# Comparison with the research code

The toolbox functions were first written as research code for a study of movement. These eight checks confirm that the functions still give the results of that code. They are kept apart from `tests/` because they need files that are not in this repository.

| Toolbox function | Research code | Agreement required |
|---|---|---|
| `noiseXu` | `XuNoise_v002`, `generateCustomNoise_v004` | identical, same seed |
| `estimateIRASA`, `Resampling="legacy"` | `iraAlphaSigma_v003` | identical |
| `estimateWhittleAlpha` | `alphaPWLW_v001` | within 1e-10 |
| `checkSpectralKnee`, `Resampling="legacy"` | the per-trial steps of `checkLorentzianKnee_v001`, written out in the check | within 1e-6 |
| `shapeNoise`, `Method="legacy"` | the steps of `shapeXu_local`, written out in the check | identical, same seed |
| `shapeNoise` | `endToEndSegment_v006`, `endMatchedNoise_v001` | same segment; surrogate within 1e-12 |

`shapeNoise` is compared twice: once for its surrogate, and once for its three segment rules.

The checks say that nothing changed when the code became a toolbox. They do not say that the results are correct; `tests/` and the other `validation/` scripts address that. `estimateIRASA` shows the difference: the research version did not remove peaks, so only the `"legacy"` option is expected to match it.

## Run it

Download or clone https://github.com/dagmarfraser/velocity-curvature-power-law-simulation, then, from this folder:

```matlab
runResearchCodeChecks("path/to/velocity-curvature-power-law-simulation/src")
```

Needs Signal Processing Toolbox and Statistics and Machine Learning Toolbox.
