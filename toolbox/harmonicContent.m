function [K, info] = harmonicContent(x, fs, f0, options)
%HARMONICCONTENT How many harmonics of f0 stand above the noise between them?
%
%   [K, info] = harmonicContent(x, fs, f0)
%   [K, info] = harmonicContent(x, fs, [], F0Band=[fLow fHigh])      % estimate f0
%   [K, info] = harmonicContent(x, fs, f0, Cut=2, Kmax=20)
%
% METHOD: for each harmonic k = 1, 2, ... fit one cosine and sine at k f0, and at (k - 0.5) f0
%   and (k + 0.5) f0, which fall between harmonics (each fit includes a constant and a linear
%   trend). The harmonic's ratio is its amplitude over the geometric mean of the two
%   between-harmonic amplitudes. K is the last harmonic, counting up from 1, before the first
%   one whose ratio is below Cut; it is never less than 1.
%
%   NOISE CAN PASS TOO: one harmonic passes by chance quite often. In noise without harmonics,
%   harmonic 1 reached the default Cut of 2 in 17, 16, 12, 11 and 9% of series at alpha 0, 1, 2,
%   3 and 4 (N 3000, fs 100, f0 1; validation/checkHarmonicFalseRate.m). That noise levels off at
%   low frequencies (noiseXu, default Phi). Steep noise that does not level off passes far less
%   often: 5 and 0.4% at alpha 3 and 4. So K = 1 with a ratio just above Cut is
%   weak evidence. The value 2 is our own convention.
%
%   THIS IS A DIAGNOSTIC: it does not decide K for you. Look at info.ratio to see where the
%   harmonics stop standing out, choose K for harmonicTemplate or shapeNoiseWrapper (README,
%   "Choosing K for your data"), and repeat with several K if a result moves with K.
%
% INPUTS:
%   x    - Real N-by-C matrix (one column per channel) or a vector; finite. Amplitudes are
%          averaged over channels.
%   fs   - Sampling rate in cycles per unit time (any consistent unit).
%   f0   - Fundamental frequency (> 0), or [] to estimate it (F0Band required).
%   F0Band - [fLow fHigh] for the estimate: the highest peak in this band of the channels' power
%            spectra added together (see FINDING F0 in the harmonicTemplate help).
%   Cut    - Ratio threshold (default 2).
%   Kmax   - Highest harmonic examined (default 20; reduced so that (Kmax + 0.5) f0 < fs/2).
%
% OUTPUTS:
%   K    - Number of harmonics that stand out (integer, at least 1).
%   info - Struct: f0; ratio, amp and ampNull (harmonic and between-harmonic amplitude), each
%          1-by-Kmax; Cut; Kmax; firstBelow (first harmonic below Cut, or NaN); noHarmonic (true
%          if even harmonic 1 is below Cut: K is then 1 by the floor, not by evidence).
%
% ERRORS: harmonicContent:nonFinite, f0Band (f0 is [] and F0Band is missing or invalid), f0,
%   tooShort (fewer than 3 cycles of f0), nyquist (no harmonic fits below fs/2).
% WARNING: harmonicContent:f0AtBandEdge (the estimated f0 is at the edge of F0Band, so it may not
%   be a peak).
%
% EXAMPLE:
%   t = (0:1/100:30)';
%   x = 2*sin(2*pi*t) + 0.5*sin(2*pi*2*t + 0.7) + 0.01*cumsum(randn(size(t)));
%   [K, info] = harmonicContent(x, 100, 1);          % K is 2
%
% See also: harmonicTemplate, shapeNoiseWrapper, cetNoiseWrapper
%
% Toolbox: fractalnoise

arguments
    x double {mustBeReal, mustBeNonempty}
    fs (1, 1) double {mustBePositive}
    f0 double {mustBeScalarOrEmpty}
    options.F0Band (1, 2) double = [NaN NaN]
    options.Cut (1, 1) double {mustBePositive} = 2
    options.Kmax (1, 1) double {mustBeInteger, mustBePositive} = 20
end

%% Check the inputs
if isvector(x)
    x = x(:);
end
if any(~isfinite(x), "all")
    error("harmonicContent:nonFinite", "x contains NaN or Inf.");
end
if isempty(f0)
    f0 = findFundamental(x, fs, options.F0Band, "harmonicContent");
end
if ~(f0 > 0)
    error("harmonicContent:f0", "f0 must be positive.");
end
nCycles = size(x, 1) / fs * f0;
if nCycles < 3
    error("harmonicContent:tooShort", ...
        "The record spans %.2g cycles of f0; at least 3 are needed.", nCycles);
end
% The half-multiple above the last harmonic must stay below fs/2; 1e-9 absorbs rounding
highestPossible = floor(fs / (2 * f0) - 0.5 - 1e-9);
Kmax = min(options.Kmax, highestPossible);
if Kmax < 1
    error("harmonicContent:nyquist", ...
        "f0 = %g leaves no harmonic with (k + 0.5)*f0 below fs/2 = %g.", f0, fs / 2);
end

%% Amplitude at every half-multiple of f0: 0.5 f0, f0, 1.5 f0, ...
nHalfMultiples = 2 * Kmax + 1;
amplitude = zeros(1, nHalfMultiples);
for j = 1:nHalfMultiples
    amplitude(j) = sinusoidAmplitude(x, fs, 0.5 * j * f0);
end

%% Compare each harmonic with the amplitudes either side of it
harmonicAmplitude = NaN(1, Kmax);
betweenAmplitude = NaN(1, Kmax);
for k = 1:Kmax
    harmonicAmplitude(k) = amplitude(2 * k);
    betweenAmplitude(k) = sqrt(amplitude(2 * k - 1) * amplitude(2 * k + 1));
end
ratio = harmonicAmplitude ./ betweenAmplitude;
standsOut = ratio >= options.Cut;                    % false where the ratio is NaN

%% Count up to the first harmonic that does not stand out
firstBelow = find(~standsOut, 1);
if isempty(firstBelow)
    K = Kmax;
    firstBelow = NaN;
else
    K = max(1, firstBelow - 1);
end
info = struct("f0", f0, "ratio", ratio, "amp", harmonicAmplitude, "ampNull", betweenAmplitude, ...
    "Cut", options.Cut, "Kmax", Kmax, "firstBelow", firstBelow, "noHarmonic", ~standsOut(1));
end

function amplitude = sinusoidAmplitude(x, fs, frequency)
%SINUSOIDAMPLITUDE Least-squares amplitude of a sinusoid at one frequency, averaged over channels.
nSamples = size(x, 1);
time = (0:nSamples - 1)' / fs;
phase = 2 * pi * frequency * time;
design = [ones(nSamples, 1), time, cos(phase), sin(phase)];
coefficients = design \ x;
channelAmplitude = hypot(coefficients(3, :), coefficients(4, :));
amplitude = mean(channelAmplitude);
end
