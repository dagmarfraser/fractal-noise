# Long memory in the Central England Temperature series

The main README removes the mean of each calendar month from monthly Central England Temperature (CET, 1659 onwards) and fits the band from 0.02 to 1 cycles per year, that is, periods of 1 to 50 years. The result is alpha = 0.39, or H = 0.70. This page compares that value with published ones and states what the conversion assumes. The script is `compareCETPublished_v001.m`.

## Comparison with published analyses

| Source | Series | Method | H |
|---|---|---|---|
| This toolbox | Monthly, 1659-2025 | Local Whittle, periods of 1 to 50 years | 0.70 |
| This toolbox | Monthly, 1659-2011 | DFA-3 pre-estimate (`info.alphaDFA`) | 0.65 |
| Rypdal, Østvand & Rypdal (2013) | Monthly, 1659-2011 | Wavelet, DFA and fluctuation analysis, after removing a linear trend | 0.63-0.66; best estimate 0.65 +/- 0.07 |
| This toolbox | Annual, 1659-2017 | Local Whittle | 0.69 |
| This toolbox | Annual, 1659-2017 | DFA-3 | 0.76 |
| González-Hidalgo, Peña-Angulo & Beguería (2020) | Annual, 1659-2017 | Rescaled range, corrected rescaled range and spectral regression | 0.72-0.80 |

Rypdal et al. removed the seasonal cycle in the same way. Neither of our monthly estimates is moved by a linear trend. Their H depends on the detrending, so removing a higher-order polynomial would change it.

## What the conversion assumes

`convertScalingExponent` converts between five ways of stating one property: the spectral exponent alpha, the Hurst exponent H, the long-memory parameter d, the DFA exponent a and the fractal (Hausdorff) dimension D.

- For a stationary series, alpha = 2H - 1 = 2d = 2a - 1, and D = 2 - H is the dimension of the series' cumulative sum.
- For a series like a random walk, alpha = 2H + 1, and D = 2 - H is the dimension of the series itself.

These identities hold for self-affine Gaussian series with one scaling regime. In general, D measures roughness at small scales and H measures memory at large scales, and the two can differ. Gneiting and Schlather (2004) advise against estimating either from the other through D = 2 - H. A value of D from `convertScalingExponent` is therefore nominal, and valid only under self-similarity.

Temperature illustrates the point. D = 2 - H would require one scaling regime down to the smallest scale, and monthly means cannot show what happens below a month. From this series only H is measured; D is not.

## References

- Gneiting, T., & Schlather, M. (2004). Stochastic models that separate fractal dimension and the Hurst effect. *SIAM Review*, 46(2), 269-282. https://doi.org/10.1137/S0036144501394387
- González-Hidalgo, J. C., Peña-Angulo, D., & Beguería, S. (2020). Temporal variations of trends in the Central England Temperature series. *Cuadernos de Investigación Geográfica*, 46(2), 345-369. https://doi.org/10.18172/cig.4377
- Rypdal, K., Østvand, L., & Rypdal, M. (2013). Long-range memory in Earth's surface temperature on time scales from months to centuries. *Journal of Geophysical Research: Atmospheres*, 118(13), 7046-7062. https://doi.org/10.1002/jgrd.50399

The series is the Hadley Centre Central England Temperature dataset. Contains public sector information licensed under the Open Government Licence v3.0. Source: Met Office Hadley Centre, www.metoffice.gov.uk/hadobs. Cite Parker, Legg & Folland (1992), *International Journal of Climatology*, 12, 317-342.
