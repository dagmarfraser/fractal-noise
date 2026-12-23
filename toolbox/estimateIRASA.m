function [alphaEst, sigmaEst, pFractal, fVec, ftInfo, pmInfo] = estimateIRASA( ...
    x, fs, fLow, fHigh, options)
%ESTIMATEIRASA Spectral exponent and noise magnitude with rhythmic peaks removed (IRASA).
%
%   [alphaEst, sigmaEst] = estimateIRASA(x, fs, fLow, fHigh)
%   [alphaEst, sigmaEst, pFractal, fVec] = estimateIRASA(x, fs, fLow, fHigh)
%   [___] = estimateIRASA(___, Prewhiten=k)                       % recommended for steep spectra
%   [___] = estimateIRASA(___, PSD="welch", Hset=1.1:0.05:1.9)
%   [___, ftInfo] = estimateIRASA(___, CompareFieldTrip=true)
%   [___, ftInfo, pmInfo] = estimateIRASA(___, ComparePMTM=true)
%   [___] = estimateIRASA(___, Resampling="legacy")               % pre-2.0 behaviour; warns
%
% METHOD (irregular-resampling auto-spectral analysis, Wen & Liu 2016): resample x by h and by
%   1/h for each h in Hset, and analyse every copy as if it were still sampled at fs. A peak at f0
%   then moves to f0*h and f0/h, while a power law keeps its shape. The median over h of the
%   geometric mean of each pair therefore keeps the power law and drops the peak. alphaEst is
%   minus the slope of that spectrum on log-log axes over [fLow, fHigh].
%
% INPUTS:
%   x     - Time series, real column vector. Its mean is removed first (not under "legacy").
%   fs    - Sampling rate, Hz.
%   fLow  - Lower edge of the fitting band, Hz.
%   fHigh - Upper edge of the fitting band, Hz; fHigh*max(Hset) must be below fs/2.
%   Hset       - Resampling factors (default 1.1:0.05:1.9).
%   PSD        - Spectrum estimator, for every copy: "pmtm" (default, multitaper) or "welch"
%                (Hann, 50% overlap, segments of min(1024, floor(N/2)) samples).
%   Prewhiten  - Integer k from 0 to 3 (default 0). Differences x k times first and corrects the
%                spectra for it, so alphaEst is still the exponent of x. This removes the leakage
%                that biases steep spectra. Take k = floor((alpha + 1)/2) from a rough alpha, or
%                kUsed from estimateWhittleAlpha.
%   Resampling - "irasa" (default) or "legacy", the behaviour up to v1.2.0, which is NOT IRASA:
%                each copy keeps its true rate, so peaks do not move and are not removed, and
%                alphaEst is in effect a slope fit to the spectrum. Kept only to reproduce
%                earlier results; warns on every call.
%   CompareFieldTrip - true: also run FieldTrip's IRASA on the same signal and band (ftInfo).
%                It changes only the taper (one Hann window over the record), so agreement does
%                not test the resampling step. Not available with Prewhiten.
%   ComparePMTM - true: also fit the slope of the spectrum without any resampling (pmInfo). The
%                spectrum is the same one IRASA uses, so this isolates the resampling step; it
%                is not an independent check, and agreement does not validate alphaEst.
%
% OUTPUTS:
%   alphaEst - Spectral exponent, S(f) ~ f^(-alphaEst). NaN with fewer than 3 usable bins.
%   sigmaEst - Noise magnitude: the SD of the power-law part, sqrt(integral of pFractal) over all
%              its valid bins, not only the fitting band. The bins stop below fs/(2*max(Hset)), so
%              it is close to the SD of steep noise and below that of shallow noise (0.73 of it
%              for white noise). Under "legacy" it is sqrt(2) times larger, as in v1.x.
%   pFractal - Power-law part of the spectrum, linear units, same length as fVec. NaN from
%              fs/(2*max(Hset)) upwards, where the resampled copies hold no signal.
%   fVec     - Frequency axis, Hz.
%   ftInfo   - Struct: available (FieldTrip was found), alphaFT, gapHBFT = |alphaEst - alphaFT|,
%              message (why alphaFT is NaN; empty on success).
%   pmInfo   - Struct: available, alphaPM, gapHBPM = |alphaEst - alphaPM|, message.
%
% RANGE (validation/measuredLimits.md): on noise with a low-frequency break the default is within
%   0.12 up to alpha 5.5. On break-free noise it is biased from alpha 3.5 upwards, by up to 2.
%   Prewhiten=k keeps the bias within 0.29 on both. You do not know which kind real data are, so
%   above alpha of about 3 use Prewhiten, or estimateWhittleAlpha.
%
% ERRORS: estimateIRASA:irasaBand (fHigh too high for Hset), prewhitenFieldTrip, short.
% WARNINGS: estimateIRASA:legacyResampling, NoFieldTrip, FieldTripIncomplete (FieldTrip was asked
%   for but not found; ftInfo.available is then false), FieldTripFailed (it was found but its
%   analysis failed; ftInfo.alphaFT is then NaN).
%
% EXAMPLE:
%   x = noiseXu(3000, 2, 1, 240) + sin(2*pi*10*(1:3000)'/240);
%   alphaEst = estimateIRASA(x, 240, 1, 20);         % close to 2 despite the 10 Hz peak
%
% REFERENCE:
%   Wen, H., & Liu, Z. (2016). Separating Fractal and Oscillatory Components in the Power
%     Spectrum of Neurophysiological Signal. Brain Topography, 29(1), 13-26.
%     https://doi.org/10.1007/s10548-015-0448-0
%
% Requires Signal Processing Toolbox.
%
% See also: noiseXu, checkSpectralKnee, estimateWhittleAlpha
%
% Toolbox: fractalnoise

arguments
    x (:, 1) double
    fs (1, 1) double {mustBePositive}
    fLow (1, 1) double {mustBePositive}
    fHigh (1, 1) double {mustBePositive}
    options.Hset (1, :) double = 1.1:0.05:1.9
    options.CompareFieldTrip (1, 1) logical = false
    options.ComparePMTM (1, 1) logical = false
    options.PSD (1, 1) string {mustBeMember(options.PSD, ["pmtm", "welch"])} = "pmtm"
    options.Prewhiten (1, 1) double ...
        {mustBeInteger, mustBeNonnegative, mustBeLessThanOrEqual(options.Prewhiten, 3)} = 0
    options.Resampling (1, 1) string ...
        {mustBeMember(options.Resampling, ["irasa", "legacy"])} = "irasa"
end

%% Check the inputs
if options.Resampling == "legacy"
    warning("estimateIRASA:legacyResampling", "%s", ...
        "Resampling=""legacy"" is the pre-2.0.0 behaviour and is not IRASA: it does not " + ...
        "remove oscillatory peaks (alphaEst is a PSD slope fit). Use it only to reproduce earlier results.");
end

highestNeeded = fHigh * max(options.Hset);
if options.Resampling == "irasa" && highestNeeded >= fs / 2
    error("estimateIRASA:irasaBand", ...
        "Resampling=""irasa"" needs fHigh*max(Hset) < fs/2 (got %g*%g = %g Hz, " + ...
        "fs/2 = %g Hz). Lower fHigh or max(Hset).", ...
        fHigh, max(options.Hset), highestNeeded, fs / 2);
end

if options.CompareFieldTrip && options.Prewhiten > 0
    error("estimateIRASA:prewhitenFieldTrip", "%s", ...
        "CompareFieldTrip runs FieldTrip on the raw series, so it cannot be " + ...
        "compared with a prewhitened estimate. Use Prewhiten=0 with CompareFieldTrip.");
end
if numel(x) - options.Prewhiten < 8
    error("estimateIRASA:short", "Series too short (N = %d) for Prewhiten = %d.", ...
        numel(x), options.Prewhiten);
end

%% Power-law part of the spectrum, and its slope and size
if options.Resampling == "irasa"
    x = x - mean(x);                                 % resampling a constant offset leaves edge steps
end
spectrum = irasaSpectrum(x, fs, options);
fVec = spectrum.frequency;
pFractal = spectrum.fractalPower;
alphaEst = fitExponent(fVec, pFractal, fLow, fHigh);
if isnan(alphaEst)
    sigmaEst = NaN;
else
    sigmaEst = noiseMagnitude(fVec, pFractal, options.Resampling);
end

%% Optional comparisons
if options.CompareFieldTrip
    ftInfo = compareFieldTrip(x, fs, fLow, fHigh, options.Hset, alphaEst);
else
    ftInfo = struct("available", false, "alphaFT", NaN, "gapHBFT", NaN, ...
        "message", "CompareFieldTrip not requested");
end
if options.ComparePMTM
    pmInfo = comparePlainSlope(spectrum, fLow, fHigh, alphaEst);
else
    pmInfo = struct("available", false, "alphaPM", NaN, "gapHBPM", NaN, ...
        "message", "ComparePMTM not requested");
end
end

function spectrum = irasaSpectrum(x, fs, options)
%IRASASPECTRUM Spectrum of x and its power-law part, by IRASA.
%   Returns a struct: frequency, rawPower (no resampling) and fractalPower. With Prewhiten = k,
%   x is differenced k times and both spectra are corrected for that.
%
%   In "irasa" mode the copies are analysed at the nominal rate fs, so the copy resampled up shows
%   the spectrum of x at f*h and the copy resampled down shows it at f/h. In "legacy" mode they
%   are analysed at their true rates and both show it at f.
isIrasa = options.Resampling == "irasa";
hSet = options.Hset;
k = options.Prewhiten;
for j = 1:k
    x = diff(x);
end
nSamples = numel(x);
welchLength = min(1024, floor(nSamples / 2));
[rawPower, frequency] = powerSpectrum(x, fs, options.PSD, welchLength);

% Effect of differencing k times on the power at frequency f
differencingGain = @(f) (2 - 2 * cos(2 * pi * f / fs)) .^ k;

pairMeans = nan(numel(frequency), numel(hSet));
for i = 1:numel(hSet)
    h = hSet(i);
    up = resample(x, round(h * 1000), 1000);
    down = resample(x, 1000, round(h * 1000));
    if isIrasa
        [upPower, upFrequency] = powerSpectrum(up, fs, options.PSD, welchLength);
        [downPower, downFrequency] = powerSpectrum(down, fs, options.PSD, welchLength);
    else
        % True rates, and Welch segments of the same duration rather than the same length
        upLength = round(welchLength * numel(up) / nSamples);
        downLength = round(welchLength * numel(down) / nSamples);
        [upPower, upFrequency] = powerSpectrum(up, fs * h, options.PSD, upLength);
        [downPower, downFrequency] = powerSpectrum(down, fs / h, options.PSD, downLength);
    end
    upPower = interp1(upFrequency, upPower, frequency, "linear", NaN);
    downPower = interp1(downFrequency, downPower, frequency, "linear", NaN);
    pairMeans(:, i) = sqrt(upPower .* downPower);

    if isIrasa && k > 0
        % The gain is not a power law, so correct each pair at its own frequencies, before the median
        pairGain = sqrt(differencingGain(frequency / h) .* differencingGain(frequency * h));
        pairMeans(:, i) = divideByGain(pairMeans(:, i), pairGain);
    end
end

fractalPower = median(pairMeans, 2, "omitnan");
if isIrasa
    fractalPower(frequency * max(hSet) >= fs / 2) = NaN;     % no signal in the copies up here
end
if k > 0
    gain = differencingGain(frequency);
    rawPower = divideByGain(rawPower, gain);
    if ~isIrasa
        fractalPower = divideByGain(fractalPower, gain);
    end
end
spectrum = struct("frequency", frequency, "rawPower", rawPower, "fractalPower", fractalPower);
end

function powerDensity = divideByGain(powerDensity, gain)
%DIVIDEBYGAIN Undo the effect of differencing; NaN where the gain is zero (at 0 Hz).
gain(gain == 0) = NaN;                               % exactly zero, only at 0 Hz
powerDensity = powerDensity ./ gain;
end

function [powerDensity, frequency] = powerSpectrum(x, fs, method, welchLength)
%POWERSPECTRUM Multitaper or Welch spectrum. welchLength is the Welch segment, in samples.
x = x(:);
if method == "pmtm"
    [powerDensity, frequency] = pmtm(x, 4, [], fs);
else
    segmentLength = min(numel(x), welchLength);
    window = hann(segmentLength, "periodic");
    nFft = max(256, 2 ^ nextpow2(segmentLength));
    [powerDensity, frequency] = pwelch(x, window, floor(segmentLength / 2), nFft, fs);
end
end

function alpha = fitExponent(frequency, powerDensity, fLow, fHigh)
%FITEXPONENT Minus the log-log slope over [fLow, fHigh]; NaN with fewer than 3 usable bins.
usable = frequency >= fLow & frequency <= fHigh & ~isnan(powerDensity) & powerDensity > 0;
if sum(usable) < 3
    alpha = NaN;
    return
end
fitted = polyfit(log10(frequency(usable)), log10(powerDensity(usable)), 1);
alpha = -fitted(1);
end

function sigma = noiseMagnitude(frequency, powerDensity, resampling)
%NOISEMAGNITUDE Square root of the integral of the spectrum over every valid bin.
%   The spectrum is one-sided, so its integral is the variance. Versions before 2.1.0 doubled it;
%   "legacy" still does, to reproduce earlier results.
valid = ~isnan(powerDensity) & powerDensity > 0;
variance = trapz(frequency(valid), powerDensity(valid));
if resampling == "legacy"
    variance = 2 * variance;
end
sigma = sqrt(max(variance, 0));
end

function gap = absoluteGap(a, b)
%ABSOLUTEGAP |a - b|, or NaN when either is not finite.
if isfinite(a) && isfinite(b)
    gap = abs(a - b);
else
    gap = NaN;
end
end

function pmInfo = comparePlainSlope(spectrum, fLow, fHigh, alphaEst)
%COMPAREPLAINSLOPE Slope of the spectrum before any resampling (ComparePMTM).
alphaPM = fitExponent(spectrum.frequency, spectrum.rawPower, fLow, fHigh);
message = "";
if isnan(alphaPM)
    message = "PMTM fit failed: fewer than 3 valid bins in fitting band";
end
pmInfo = struct("available", true, "alphaPM", alphaPM, ...
    "gapHBPM", absoluteGap(alphaEst, alphaPM), "message", message);
end

function ftInfo = compareFieldTrip(x, fs, fLow, fHigh, hSet, alphaEst)
%COMPAREFIELDTRIP FieldTrip's own IRASA on the same signal and band (CompareFieldTrip).
%   Looks for ft_defaults, not ft_freqanalysis: MATLAB can find ft_freqanalysis before
%   ft_defaults has run, but FieldTrip's private functions then still fail.
ftInfo = struct("available", false, "alphaFT", NaN, "gapHBFT", NaN, "message", "");
if isempty(which("ft_defaults"))
    warning("estimateIRASA:NoFieldTrip", "%s", ...
        "CompareFieldTrip=true requested but FieldTrip not found on path " + ...
        "(checked for ft_defaults). Returning ftInfo.available=false. " + ...
        "Install from https://www.fieldtriptoolbox.org and addpath the " + ...
        "FieldTrip root folder to enable this comparison.");
    ftInfo.message = "FieldTrip not found on path (ft_defaults absent)";
    return
end
ft_defaults();
if isempty(which("ft_freqanalysis"))
    warning("estimateIRASA:FieldTripIncomplete", "%s", ...
        "ft_defaults ran but ft_freqanalysis still not found -- check your " + ...
        "FieldTrip installation. Returning ftInfo.available=false.");
    ftInfo.message = "ft_defaults ran but ft_freqanalysis not found";
    return
end

% FieldTrip needs char vectors, not strings
nSamples = numel(x);
data.trial = {x(:)'};
data.time = {(0:nSamples - 1) / fs};
data.fsample = fs;
data.label = {'ch1'};
data.sampleinfo = [1, nSamples]; %#ok<STRNU> used in evalc below; given to avoid a FieldTrip warning
settings.method = 'irasa';
settings.output = 'fractal';
settings.foilim = [fLow fHigh];
settings.taper = 'hanning';
settings.pad = 'nextpow2';
settings.hset = hSet;
settings.keeptrials = 'no'; %#ok<STRNU> used in evalc below

ftInfo.available = true;
try
    [~, result] = evalc("ft_freqanalysis(settings, data)");      % evalc hides its printed log
    ftInfo.alphaFT = fitExponent(result.freq, squeeze(result.powspctrm), fLow, fHigh);
    if isnan(ftInfo.alphaFT)
        ftInfo.message = "FieldTrip fit failed: fewer than 3 valid bins in fitting band";
    end
catch failure
    ftInfo.message = "FieldTrip call failed: " + string(failure.message);
    warning("estimateIRASA:FieldTripFailed", "%s Returning ftInfo.alphaFT = NaN.", ftInfo.message);
end
ftInfo.gapHBFT = absoluteGap(alphaEst, ftInfo.alphaFT);
end
