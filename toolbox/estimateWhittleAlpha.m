function [alphaEst, kUsed, info] = estimateWhittleAlpha(x, fs, fLow, fHigh, options)
%ESTIMATEWHITTLEALPHA Spectral exponent in a band, by a prewhitened local Whittle estimate.
%
%   alphaEst = estimateWhittleAlpha(x, fs, fLow, fHigh)
%   [alphaEst, kUsed, info] = estimateWhittleAlpha(___, K=2)
%   [___] = estimateWhittleAlpha(___, PeakCheck=false)
%
%   alphaEst is the slope of the spectrum, S(f) ~ f^(-alphaEst), over [fLow, fHigh]. Use it for
%   steep noise (alpha above about 3), where a spectrum of the undifferenced record leaks
%   low-frequency power into the band and slope fits, IRASA included, are biased.
%
% METHOD:
%   1. Rough exponent from detrended fluctuation analysis (DFA) of order DFAOrder, valid for
%      alpha < 2*DFAOrder + 1 (Kiyono 2015).
%   2. Difference x k times ("prewhitening"), k = floor((alphaDFA + 1)/2) between 0 and MaxK, or
%      the K you pass. This removes the low-frequency power that would leak into the band.
%   3. Periodogram of the differenced series with a Hann taper, divided by
%      |1 - exp(-i*lambda)|^(2k) to undo the effect of differencing. The taper protects against a k
%      that is one too low, at the price of more scatter (Velasco 1999; Hurvich, Lang & Soulier
%      2005; measured in validation/compareHannTaper.m).
%   4. Local Whittle fit (Robinson 1995) of S(lambda) = G*lambda^(-alpha) to the band.
%
% INPUTS:
%   x      - Time series, real vector (finite, non-constant).
%   fs     - Sampling rate, Hz (or any unit, the same for fLow and fHigh).
%   fLow   - Lower edge of the fitting band.
%   fHigh  - Upper edge of the fitting band, below fs/2.
%   K              - Differencing order; [] (default) chooses it from the DFA exponent.
%   DFAOrder       - Order of the DFA (default 3).
%   MaxK           - Largest automatic k (default 3).
%   AlphaBounds    - Search interval for alpha (default [-2 10]).
%   PeakCheck      - Warn about a narrow peak in the band (default true).
%   PeakFalseAlarm - Chance of a false warning per call on peak-free data (default 1e-4).
%
% OUTPUTS:
%   alphaEst - Spectral exponent over [fLow, fHigh].
%   kUsed    - Differencing order used.
%   info     - Struct: alphaDFA (the rough exponent), nBins (frequencies in the band), objective
%              (its minimum), and peakRatio, peakThreshold and peakHz of the most significant
%              bin in the peak check, which warns when peakRatio > peakThreshold.
%
% ACCURACY (validation/measuredLimits.md): within 0.08 of the slope in the band for alpha -1.5 to
%   9.5, on noise of known exponent. The standard deviation is about 2/sqrt(nBins).
%
% PEAKS: a rhythm inside the band can bias the estimate by several units, and the estimate alone
%   does not show it. Each call therefore looks for a bin far above its neighbours and warns
%   (estimateWhittleAlpha:peakInBand); the estimate is still returned. Then use estimateIRASA
%   with Prewhiten=k, or raise the K of harmonicTemplate if the peak is a harmonic of the
%   movement. Small peaks on shallow noise and broad bumps are not caught: plot the spectrum.
%   The check needs at least 13 frequencies in the band. With 11 or 12 it tests only the outer ones
%   and with 10 none, and it says so (estimateWhittleAlpha:peakCheckIncomplete).
%
% NOISE FLOOR: a flat device noise floor, or rounding of the data, that reaches into the band makes
%   the exponent read too shallow. Nothing warns about it: plot the spectrum and keep fHigh
%   below it.
%
% ERRORS: estimateWhittleAlpha:nonFinite, constant, band (invalid, or fewer than 10 frequencies
%   in it), short (fewer than 120 samples), bound (the fit stopped on AlphaBounds).
%
% EXAMPLE:
%   x = noiseXu(3000, 4.5, 1, 240, Phi=1);
%   alphaEst = estimateWhittleAlpha(x, 240, 1, 20);          % close to 4.5
%
% REFERENCES:
%   Hurvich, C. M., & Chen, W. W. (2000). An efficient taper for potentially overdifferenced
%     long-memory time series. Journal of Time Series Analysis, 21(2), 155-180.
%   Hurvich, C., Lang, G., & Soulier, P. (2005). Estimation of long memory in the presence of a
%     smooth nonparametric trend. Journal of the American Statistical Association, 100(471),
%     853-871.
%   Kiyono, K. (2015). Establishing a direct connection between detrended fluctuation analysis
%     and Fourier analysis. Physical Review E, 92, 042925.
%   Robinson, P. M. (1995). Gaussian semiparametric estimation of long range dependence. Annals
%     of Statistics, 23(5), 1630-1661.
%   Velasco, C. (1999). Gaussian semiparametric estimation of non-stationary time series.
%     Journal of Time Series Analysis, 20(1), 87-127.
%
% See also: estimateIRASA, shapeNoise, noiseXu, harmonicTemplate
%
% Toolbox: fractalnoise

arguments
    x {mustBeNumeric, mustBeReal, mustBeVector}
    fs (1, 1) double {mustBePositive}
    fLow (1, 1) double {mustBePositive}
    fHigh (1, 1) double {mustBePositive}
    options.K double {mustBeScalarOrEmpty, mustBeNonnegative, mustBeInteger} = []
    options.DFAOrder (1, 1) double {mustBeInteger, mustBePositive} = 3
    options.MaxK (1, 1) double {mustBeInteger, mustBeNonnegative} = 3
    options.AlphaBounds (1, 2) double = [-2 10]
    options.PeakCheck (1, 1) logical = true
    options.PeakFalseAlarm (1, 1) double ...
        {mustBePositive, mustBeLessThan(options.PeakFalseAlarm, 1)} = 1e-4
end

%% Check the inputs
x = double(x(:));
if ~all(isfinite(x))
    error("estimateWhittleAlpha:nonFinite", "x contains NaN or Inf.");
end
if std(x) == 0                                       % exactly zero: every sample is equal
    error("estimateWhittleAlpha:constant", ...
        "x is constant (e.g. an empty residual); no exponent exists.");
end
if fHigh <= fLow || fHigh >= fs/2
    error("estimateWhittleAlpha:band", ...
        "Need fLow < fHigh < fs/2 (got [%g %g] Hz, fs %g).", fLow, fHigh, fs);
end

%% 1. Rough exponent, which sets the differencing order
x = x - mean(x);
info.alphaDFA = dfaExponent(x, options.DFAOrder);
if isempty(options.K)
    orderFromDFA = floor((info.alphaDFA + 1) / 2);
    kUsed = min(max(orderFromDFA, 0), options.MaxK);
else
    kUsed = options.K;
end

%% 2. Difference
differenced = x;
for j = 1:kUsed
    differenced = diff(differenced);
end

%% 3. Tapered periodogram in the band, with the effect of differencing undone
[powerDensity, frequency] = hannPeriodogram(differenced, fs);
inBand = frequency >= fLow & frequency <= fHigh & frequency < fs/2;
info.nBins = nnz(inBand);
if info.nBins < 10
    error("estimateWhittleAlpha:band", ...
        "Only %d periodogram bins in [%g %g] Hz (N = %d, fs = %g).", ...
        info.nBins, fLow, fHigh, numel(differenced), fs);
end
lambda = 2 * pi * frequency(inBand) / fs;            % radians per sample
differencingGain = (2 - 2 * cos(lambda)).^kUsed;     % |1 - exp(-i*lambda)|^(2k)
bandPower = powerDensity(inBand) ./ differencingGain;

%% 4. Local Whittle fit (Robinson 1995, written for alpha = 2H - 1)
objective = @(alpha) log(mean(lambda.^alpha .* bandPower)) - alpha * mean(log(lambda));
lowest = options.AlphaBounds(1);
highest = options.AlphaBounds(2);
[alphaEst, info.objective, exitFlag] = fminbnd(objective, lowest, highest, ...
    optimset("TolX", 1e-6));

%% Peak check: a warning only, the estimate is unchanged
flattened = lambda.^alphaEst .* bandPower;
[info.peakRatio, info.peakThreshold, info.peakHz, nTested] = findNarrowPeak(flattened, ...
    frequency(inBand), options.PeakFalseAlarm);
if options.PeakCheck && nTested < info.nBins
    warning("estimateWhittleAlpha:peakCheckIncomplete", ...
        "Only %d of the %d frequencies in [%g %g] Hz have enough neighbours to be checked for " + ...
        "a narrow peak. Use a longer record or a wider band.", nTested, info.nBins, fLow, fHigh);
end
if options.PeakCheck && info.peakRatio > info.peakThreshold
    warning("estimateWhittleAlpha:peakInBand", ...
        "Narrow peak in the band at %.3g Hz: %.1f times its neighbours (threshold %.1f, " + ...
        "false-alarm rate %g per call). A peak biases this exponent. Use estimateIRASA with " + ...
        "Prewhiten=k, or raise K if it is a harmonic of the movement left in the residual " + ...
        "(see harmonicContent).", ...
        info.peakHz, info.peakRatio, info.peakThreshold, options.PeakFalseAlarm);
end

%% A minimum on a bound is not an estimate
onBound = alphaEst - lowest < 1e-3 || highest - alphaEst < 1e-3;
if exitFlag ~= 1 || onBound
    error("estimateWhittleAlpha:bound", ...
        "Optimiser on its bound or not converged (alpha = %.4f, bounds [%g %g], flag %d).", ...
        alphaEst, lowest, highest, exitFlag);
end
end

function [powerDensity, frequency] = hannPeriodogram(x, fs)
%HANNPERIODOGRAM Periodogram of x with a Hann taper, at all N Fourier frequencies.
N = numel(x);
sample = (0:N - 1)';
hann = 0.5 * (1 - cos(2 * pi * sample / N));
tapered = (x - mean(x)) .* hann;
powerDensity = abs(fft(tapered)).^2 / sum(hann.^2);
frequency = sample * fs / N;
end

function [ratio, threshold, peakHz, nTested] = findNarrowPeak(powerDensity, frequency, falseAlarm)
%FINDNARROWPEAK The bin that stands out most from its neighbours, in a flattened spectrum.
%   Each bin is divided by the mean of up to 12 bins either side, leaving out its 2 nearest on
%   each side because a Hann taper spreads a sine over 3 bins. Without a peak the bins are
%   exponential, so the ratio follows F(2, 2n), with P(ratio > r) = (1 + r/n)^(-n). Here n is the
%   number of neighbours times 18/35, because the taper correlates them (Velasco 1999, p. 101).
%   The threshold sets the chance of any false alarm in the band to falseAlarm. A bin needs at
%   least 8 neighbours to be tested; nTested counts those bins. The other outputs are NaN when it
%   is 0.
reach = 12;
gap = 2;
fewestNeighbours = 8;

nBins = numel(powerDensity);
ratios = NaN(nBins, 1);
nNeighbours = zeros(nBins, 1);
for j = 1:nBins
    below = max(1, j - reach):j - gap - 1;
    above = j + gap + 1:min(nBins, j + reach);
    neighbours = [below, above];
    if numel(neighbours) >= fewestNeighbours
        ratios(j) = powerDensity(j) / mean(powerDensity(neighbours));
        nNeighbours(j) = numel(neighbours);
    end
end

isTested = ~isnan(ratios);
nTested = nnz(isTested);
if nTested == 0
    ratio = NaN;
    threshold = NaN;
    peakHz = NaN;
    return
end
nEffective = nNeighbours * 18 / 35;
falseAlarmPerBin = falseAlarm / nTested;
thresholds = nEffective .* (falseAlarmPerBin .^ (-1 ./ nEffective) - 1);
[~, peak] = max(ratios ./ thresholds);
ratio = ratios(peak);
threshold = thresholds(peak);
peakHz = frequency(peak);
end

function alpha = dfaExponent(x, order)
%DFAEXPONENT Rough spectral exponent from detrended fluctuation analysis of the given order.
%   15 log-spaced box sizes from 10 to N/10 samples, non-overlapping boxes. The slope of
%   log fluctuation on log box size is H, and alpha = 2H - 1.
profile = cumsum(x - mean(x));
N = numel(profile);
if N < 120                                           % fewer give a slope through 1 or 2 points
    error("estimateWhittleAlpha:short", ...
        "Series too short for the DFA pre-estimate (N = %d, need >= 120).", N);
end
boxSizes = unique(round(exp(linspace(log(10), log(floor(N / 10)), 15))));
fluctuation = zeros(size(boxSizes));
for i = 1:numel(boxSizes)
    boxSize = boxSizes(i);
    nBoxes = floor(N / boxSize);
    boxes = reshape(profile(1:nBoxes * boxSize), boxSize, nBoxes);

    % Remove a polynomial from every box at once, through an orthonormal basis
    position = (1:boxSize)' / boxSize;
    [basis, ~] = qr(position .^ (0:order), 0);
    detrended = boxes - basis * (basis' * boxes);
    fluctuation(i) = sqrt(mean(detrended(:).^2));
end
fitted = polyfit(log(boxSizes), log(fluctuation), 1);
alpha = 2 * fitted(1) - 1;
end
