function [resid, fit, info] = harmonicTemplate(x, fs, f0, K, options)
%HARMONICTEMPLATE Strip a periodic component with a windowed harmonic regression; keep the residual.
%
%   [resid, fit, info] = harmonicTemplate(x, fs, f0, K)
%   [resid, fit, info] = harmonicTemplate(x, fs, [], K, F0Band=[fLow fHigh])   % estimate f0
%   [___] = harmonicTemplate(___, Window=4, EndAnchored=true, Trend=true, Crop=true)
%
% METHOD: in overlapping Hann-weighted windows (Window cycles of f0 long, stepped by half a
%   window) fit a constant, an optional linear trend and K harmonics (a cosine and a sine at f0,
%   2 f0, ..., K f0) by weighted least squares. Subtract the fit and average the overlapping
%   residuals. The residual can go straight into shapeNoise.
%
%   K AND WINDOW ARE YOUR CHOICE; this function does not select them. Removing a harmonic that is
%   no larger than the noise next to it carves a notch in the noise and flattens its exponent.
%   Leaving in a harmonic that is really there counts movement as noise. Report K and Window, and
%   repeat with several K if a result moves with K. harmonicContent shows how many harmonics stand
%   above the noise in your record.
%
%   FINDING F0: the highest spectral peak is the standard first estimate of a frequency (Rife &
%   Boorstyn 1974; Quinn & Thomson 1991). Adding the channels first is our own extension. There is
%   no finer search around the peak: on real drawing, moving f0 to the exact peak between the grid
%   points changed the exponent by a median of 0, and by no more than about 0.04 on 9 of 10 axes,
%   at the default settings (validation/tabletSmoothing/checkF0Rule.m).
%
% INPUTS:
%   x    - Real N-by-C matrix (one column per channel) or a vector; finite.
%   fs   - Sampling rate, in cycles per unit of time (f0 and F0Band use the same unit).
%   f0   - Fundamental frequency (> 0), one value for all channels, or [] to estimate it.
%   K    - Number of harmonics (positive integer; K f0 must be below fs/2).
%   F0Band      - [fLow fHigh], required when f0 is []: the power spectra of the channels are
%                 added and the highest peak in this band is taken (see FINDING F0). Keep the
%                 band narrow around the expected frequency: on steep noise the highest value
%                 can be the low edge of the band, which is not a peak. A warning says when the
%                 value used is exactly at an edge, but on such noise it can also lie just inside:
%                 look at the spectrum.
%   Window      - Window length in cycles of f0 (default 4, at least 2). A record shorter than
%                 this gets one window of its own length, with a warning.
%   EndAnchored - Add a final window that ends on the last sample (default true). With false, the
%                 samples after the last whole window have no residual and are not returned.
%   Trend       - Include a linear trend in each window (default true).
%   Crop        - Drop about a quarter of a window at each end, where the residual is least
%                 reliable (default true). It drops less from the end when fewer than about 100
%                 samples would be left. false returns every sample that has a residual: all but
%                 the first and last, where the Hann weight is zero.
%
% OUTPUTS:
%   resid - The residual, for samples info.index(1) to info.index(2) of x.
%   fit   - The fitted template over the same samples.
%   info  - Struct: f0, K, WindowSamples, Hop (samples between windows), nWindows, index
%           ([first last] sample of x returned), Covered (every returned sample was in a window;
%           always true since v2.1.0) and Crop.
%
% ERRORS: harmonicTemplate:nonFinite, f0Band (f0 is [] and F0Band is missing or invalid), f0,
%   nyquist, and tooShort (no window fits; the function does not return zeros).
% WARNINGS: harmonicTemplate:shortWindow (the record is shorter than Window cycles) and
%   f0AtBandEdge (the estimated f0 is at the edge of F0Band, so it may not be a peak).
%
% EXAMPLE:
%   t = (0:1/100:30)';
%   x = 3*sin(2*pi*0.5*t) + 0.05*cumsum(randn(size(t)));
%   resid = harmonicTemplate(x, 100, 0.5, 1);        % the 0.5 Hz fundamental removed
%
% REFERENCES FOR F0:
%   Rife, D. C., & Boorstyn, R. R. (1974). IEEE Transactions on Information Theory, 20(5),
%     591-598. https://doi.org/10.1109/TIT.1974.1055282
%   Quinn, B. G., & Thomson, P. J. (1991). Biometrika, 78(1), 65-74.
%     https://doi.org/10.1093/biomet/78.1.65
%
% RELATED METHODS:
%   Young, P. C., Pedregal, D. J., & Tych, W. (1999). Dynamic harmonic regression. Journal of
%     Forecasting, 18, 369-394.
%   Zivanovic et al. (2023). Mechanical Systems and Signal Processing, 189, 110043 (time-varying
%     harmonics in overlap-add frames).
%
% See also: harmonicContent, shapeNoiseWrapper, shapeNoise, estimateWhittleAlpha
%
% Toolbox: fractalnoise

arguments
    x double {mustBeReal, mustBeNonempty}
    fs (1, 1) double {mustBePositive}
    f0 double {mustBeScalarOrEmpty}
    K (1, 1) double {mustBeInteger, mustBePositive}
    options.F0Band (1, 2) double = [NaN NaN]
    options.Window (1, 1) double {mustBeGreaterThanOrEqual(options.Window, 2)} = 4
    options.EndAnchored (1, 1) logical = true
    options.Trend (1, 1) logical = true
    options.Crop (1, 1) logical = true
end

%% Check the inputs
if isvector(x)
    x = x(:);
end
[nSamples, nChannels] = size(x);
if any(~isfinite(x), "all")
    error("harmonicTemplate:nonFinite", "x contains NaN or Inf.");
end
if isempty(f0)
    f0 = findFundamental(x, fs, options.F0Band, "harmonicTemplate");
end
if ~(f0 > 0)
    error("harmonicTemplate:f0", "f0 must be positive.");
end
if K * f0 >= fs / 2
    error("harmonicTemplate:nyquist", "K*f0 = %g is not below fs/2 = %g.", K * f0, fs / 2);
end

%% Place the windows
shortestWindow = round(2 / f0 * fs);                 % two cycles of f0, in samples
requestedLength = round(options.Window / f0 * fs);
windowLength = min(requestedLength, nSamples);
windowLength = max(windowLength, shortestWindow);
hop = round(windowLength / 2);
nCoefficients = 2 * K + 2;                           % constant, trend, K cosines, K sines
if windowLength > nSamples || windowLength < 2 * nCoefficients
    error("harmonicTemplate:tooShort", ...
        "The record (%d samples) is shorter than one template window (%d samples = %g cycles " + ...
        "of f0 = %g, at least 2 cycles): no template can be fitted.", ...
        nSamples, windowLength, options.Window, f0);
end
if windowLength < requestedLength
    warning("harmonicTemplate:shortWindow", ...
        "The record holds only %.3g cycles of f0 = %g, so the template window is that long " + ...
        "instead of %g cycles.", windowLength * f0 / fs, f0, options.Window);
end
windowStarts = 1:hop:(nSamples - windowLength + 1);
lastCovered = windowStarts(end) + windowLength - 1;
if options.EndAnchored && lastCovered < nSamples
    windowStarts(end + 1) = nSamples - windowLength + 1;
end

%% Fit and subtract the template in each window
sampleInWindow = (0:windowLength - 1)';
hann = 0.5 * (1 - cos(2 * pi * sampleInWindow / (windowLength - 1)));
design = harmonicDesign(sampleInWindow / fs, f0, K, options.Trend);
weightedDesign = design .* hann;

residualSum = zeros(nSamples, nChannels);
weightSum = zeros(nSamples, 1);
for first = windowStarts
    samples = first:first + windowLength - 1;
    coefficients = weightedDesign \ (x(samples, :) .* hann);
    windowResidual = x(samples, :) - design * coefficients;
    residualSum(samples, :) = residualSum(samples, :) + windowResidual .* hann;
    weightSum(samples) = weightSum(samples) + hann;
end

% Weighted average where windows overlap
covered = weightSum > 0;
fullResidual = residualSum;
fullResidual(covered, :) = residualSum(covered, :) ./ weightSum(covered);

%% Crop the ends, where the weights are small
if options.Crop
    quarterWindow = max(round(windowLength / 4), 1);
    first = quarterWindow;
    last = min(max(nSamples - quarterWindow, first + 100), nSamples);
else
    first = 1;
    last = nSamples;
end
first = max(first, find(covered, 1, "first"));       % a sample without any weight has no residual
last = min(last, find(covered, 1, "last"));
resid = fullResidual(first:last, :);
fit = x(first:last, :) - resid;
info = struct("f0", f0, "K", K, "WindowSamples", windowLength, "Hop", hop, ...
    "nWindows", numel(windowStarts), "index", [first last], ...
    "Covered", all(covered(first:last)), "Crop", options.Crop);
end

function design = harmonicDesign(time, f0, K, includeTrend)
%HARMONICDESIGN Regression columns: constant, optional trend, then a cosine and sine per harmonic.
design = ones(numel(time), 1);
if includeTrend
    design = [design, time];
end
for h = 1:K
    phase = 2 * pi * h * f0 * time;
    design = [design, cos(phase), sin(phase)]; %#ok<AGROW> a handful of columns
end
end
