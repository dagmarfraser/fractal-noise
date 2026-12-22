function result = checkSpectralKnee(resid, fs, options)
%CHECKSPECTRALKNEE Does the spectrum of one record bend (a knee) instead of following a power law?
%
%   result = checkSpectralKnee(resid, fs)
%   result = checkSpectralKnee(resid, fs, FitBandLow=1, WideBandLow=0.15, FitBandHigh=40)
%
%   Some spectra are flat below a knee frequency and fall as 1/f^alpha above it, for example
%   neural field potentials. If the knee lies inside the band in which you fit an exponent, that
%   exponent is biased. IRASA assumes there is none (Preston, Smith & Voytek 2026 warn of this).
%   This function compares the two shapes and reports whether a knee lies in your band. The
%   closest published method is PyRASA (Schmidt, Weisz & Hartmann 2025), developed separately.
%
% BEFORE YOU USE THE VERDICT (validation/checkTemplateKnee.m):
%   - Do not use it on a residual of harmonicTemplate. Stripping removes power at and below the
%     tracing frequency, which makes this very bend: 1600 of 1600 series without a knee were
%     called "strong" after it.
%   - On series without a knee that were not stripped, up to 12% were called "strong".
%   - It uses IRASA without differencing, so it is unreliable above a slope of about 3.
%
% METHOD: take the IRASA spectrum (estimateIRASA) from WideBandLow upwards, fit both models to its
%   logarithm, and compare them by AIC = N ln(RSS/N) + 2 (number of parameters):
%     power law:  log10(P) = b - alpha log10(f)                  [2 parameters]
%     knee:       log10(P) = b - (alpha/2) log10(k^2 + f^2)      [3 parameters, k = knee in Hz]
%   The verdict follows deltaAIC = AIC(knee) - AIC(power law): below -10 "strong" support for the
%   knee, below -2 "marginal", otherwise "none". These cut-offs are our convention. We first
%   used them on the median over the trials of a dataset; here they are applied to one record.
%   The knee model has the form of the generalised Gauss-Markov spectrum (Xu 2019, eq. 8, the
%   noise noiseXu makes) at frequencies well below fs/2. Donoghue et al. (2020, eq. 3) use a
%   related form, log10(k + f^alpha), which agrees with this one only at a slope of 2.
%
% INPUTS:
%   resid - Residual time series, real vector, at least 80 samples. Its mean is removed.
%   fs    - Sampling rate, Hz.
%   FitBandLow  - Lower edge of the band in which you fit exponents, Hz (default 1).
%   WideBandLow - Lower edge of the band searched for a knee, Hz (default 0.15).
%   FitBandHigh - Upper edge of both bands, Hz. Default 0 means 0.95 fs/(2 max(Hset)), as high as
%                 IRASA can go (fs/2.2 with Resampling="legacy").
%   Hset        - IRASA resampling factors (default 1.1:0.05:1.9).
%   Resampling  - "irasa" (default) or "legacy", which only reproduces results from before v2.0.0
%                 and warns.
%   ExtraKneeStarts - More starting values for the knee fit, Hz (default none), e.g. the known
%                 knee of simulated noise.
%
% OUTPUT:
%   result - Struct:
%       verdict      "strong", "marginal" or "none"
%       deltaAIC     AIC(knee) - AIC(power law); more negative is more support for the knee
%       kneeHz       fitted knee frequency, Hz
%       kneeInBand   true when kneeHz is in [FitBandLow, fHigh]
%       alphaStd     exponent of the power law over [FitBandLow, fHigh]
%       alphaWide    exponent of the power law over [WideBandLow, fHigh]
%       fHigh, fBandLow, fWideLow   the band edges used, Hz
%       fRes         frequency resolution fs/nSamples, Hz
%       nSamples     samples in resid
%
% LIMITS:
%   - It tests one bend: flat below, falling above. A spectrum that steepens, or a noise floor at
%     high frequencies, is something else.
%
% ERRORS: checkSpectralKnee:TooShort, StdBandInsufficient, WideBandInsufficient (too few
%   frequencies in a band).
%
% EXAMPLE:
%   x = noiseXu(6000, 2, 1, 100, Phi=0.9);           % break at 1.6 Hz
%   result = checkSpectralKnee(x, 100);
%
% REFERENCES:
%   Donoghue, T., et al. (2020). Parameterizing neural power spectra into periodic and aperiodic
%     components. Nature Neuroscience, 23, 1655-1665. https://doi.org/10.1038/s41593-020-00744-x
%   Preston, M., Smith, S., & Voytek, B. (2026). Potential mechanisms and functional significance
%     of aperiodic neural activity. Nature Human Behaviour, 10(8), 1431-1440.
%   Schmidt, F., Weisz, N., & Hartmann, T. (2025). PyRASA. Journal of Open Source Software,
%     10(109), 7852.
%   Xu, C. (2019). An easy algorithm to generate colored noise sequences. The Astronomical
%     Journal, 157(3), 127.
%
% See also: estimateIRASA
%
% Toolbox: fractalnoise

arguments
    resid (:, 1) double
    fs (1, 1) double {mustBePositive}
    options.FitBandLow (1, 1) double {mustBePositive} = 1.0
    options.WideBandLow (1, 1) double {mustBePositive} = 0.15
    options.FitBandHigh (1, 1) double {mustBeNonnegative} = 0
    options.Hset (1, :) double = 1.1:0.05:1.9
    options.ExtraKneeStarts (1, :) double = []
    options.Resampling (1, 1) string {mustBeMember(options.Resampling, ["irasa", "legacy"])} = "irasa"
end

%% Check the input and set the bands
nSamples = numel(resid);
if nSamples < 80
    error("checkSpectralKnee:TooShort", ...
        "Residual has %d samples; at least 80 are required for a " + ...
        "meaningful spectral knee fit.", nSamples);
end
fBandLow = options.FitBandLow;
fWideLow = options.WideBandLow;
if options.FitBandHigh > 0
    fHigh = options.FitBandHigh;
elseif options.Resampling == "legacy"
    fHigh = fs / 2.2;
else
    fHigh = 0.95 * fs / (2 * max(options.Hset));
end

%% IRASA spectrum
[~, ~, powerDensity, frequency] = estimateIRASA(resid - mean(resid), fs, fWideLow, fHigh, ...
    Hset=options.Hset, Resampling=options.Resampling);
hasPower = ~isnan(powerDensity) & powerDensity > 0;

%% Power law in the standard band, for reference
inStandardBand = hasPower & frequency >= fBandLow & frequency <= fHigh;
if sum(inStandardBand) < 3
    error("checkSpectralKnee:StdBandInsufficient", "%s", ...
        "Fewer than 3 valid PSD bins in the standard fitting band " + ...
        "[" + fBandLow + ", " + fHigh + "] Hz -- cannot fit alphaStd.");
end
standard = fitPowerLaw(frequency(inStandardBand), log10(powerDensity(inStandardBand)));

%% Power law against knee, in the wide band
inWideBand = hasPower & frequency >= fWideLow & frequency <= fHigh;
if sum(inWideBand) < 5
    error("checkSpectralKnee:WideBandInsufficient", "%s", ...
        "Fewer than 5 valid PSD bins in the wide fitting band " + ...
        "[" + fWideLow + ", " + fHigh + "] Hz -- cannot fit the knee model.");
end
wideFrequency = frequency(inWideBand);
wideLogPower = log10(powerDensity(inWideBand));
wide = fitPowerLaw(wideFrequency, wideLogPower);
kneeStartsHz = unique([fWideLow, sqrt(fWideLow * fHigh), fBandLow, options.ExtraKneeStarts]);
knee = fitKnee(wideFrequency, wideLogPower, wide, kneeStartsHz);

nBins = numel(wideFrequency);
aicPowerLaw = nBins * log(wide.rss / nBins) + 2 * 2;
aicKnee = nBins * log(knee.rss / nBins) + 2 * 3;
deltaAIC = aicKnee - aicPowerLaw;
if deltaAIC < -10
    verdict = "strong";
elseif deltaAIC < -2
    verdict = "marginal";
else
    verdict = "none";
end

result = struct( ...
    "alphaStd", standard.alpha, ...
    "alphaWide", wide.alpha, ...
    "kneeHz", knee.hz, ...
    "deltaAIC", deltaAIC, ...
    "verdict", verdict, ...
    "kneeInBand", knee.hz >= fBandLow && knee.hz <= fHigh, ...
    "fHigh", fHigh, ...
    "fBandLow", fBandLow, ...
    "fWideLow", fWideLow, ...
    "fRes", fs / nSamples, ...
    "nSamples", nSamples);
end

function model = fitPowerLaw(frequency, logPower)
%FITPOWERLAW Straight line on log-log axes: exponent, offset and residual sum of squares.
logFrequency = log10(frequency);
line = polyfit(logFrequency, logPower, 1);
model.alpha = -line(1);
model.offset = line(2);
fitted = model.offset - model.alpha * logFrequency;
model.rss = sum((logPower - fitted) .^ 2);
end

function knee = fitKnee(frequency, logPower, powerLaw, kneeStartsHz)
%FITKNEE Least-squares fit of the knee model, the best of several starting knee frequencies.
%   The parameters are [offset, log10(knee in Hz), exponent]; the logarithm keeps the knee positive.
settings = optimset("Display", "off", "TolFun", 1e-10, "TolX", 1e-10, "MaxFunEvals", 10000);
squaredError = @(p) sum((logPower - kneeModel(p, frequency)) .^ 2);
best = [powerLaw.offset, log10(kneeStartsHz(1)), powerLaw.alpha];
knee.rss = Inf;
for startHz = kneeStartsHz
    start = [powerLaw.offset, log10(startHz), powerLaw.alpha];
    [parameters, rss] = fminsearch(squaredError, start, settings);
    if rss < knee.rss
        knee.rss = rss;
        best = parameters;
    end
end
knee.hz = 10 ^ best(2);
end

function logPower = kneeModel(parameters, frequency)
%KNEEMODEL log10 power of a spectrum that is flat below a knee and falls above it.
offset = parameters(1);
kneeSquared = 10 ^ (2 * parameters(2));
alpha = parameters(3);
logPower = offset - (alpha / 2) .* log10(kneeSquared + frequency .^ 2);
end
