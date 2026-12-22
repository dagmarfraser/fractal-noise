function summary = checkF0Rule(cookFolder, hickmanFolder)
%CHECKF0RULE Does it matter how the tracing frequency is found from two axes?
%   summary = checkF0Rule(cookFolder, hickmanFolder)
%
%   harmonicTemplate and harmonicContent add the power spectra of the channels and take the highest
%   peak in F0Band ("summed"). On every public recording (loadNumberedRecordings) this is compared
%   with three other rules, each searched from 0.1 to 5 Hz:
%     perChannel  the rule before v2.1.0: each channel's own peak; their mean if they agree within
%                 20%, otherwise the higher of the two peaks
%     finerPeak   the summed peak, moved to the exact maximum within one step of the FFT grid
%     bestFit     the summed peak, moved within one step to where harmonicTemplate leaves the
%                 smallest residual
%   Each f0 goes to harmonicTemplate (K = 1 and 4, other settings default), and the exponent of each
%   residual axis is estimated over 1 to 20 Hz.
%
%   summary  one row per dataset, K and rule: recordings, the number in which f0 differs from
%            "summed", the median and 5th and 95th percentile of the change of the exponent (both
%            axes together) and of the ratio of the residual variance, both against "summed"
%
%   The result is compared with expected/checkF0Rule.csv, and any difference is an error (counts
%   exactly, the rest within 0.001). No random numbers. Takes about half a minute with 10 workers.
arguments
    cookFolder (1, 1) string {mustBeFolder}
    hickmanFolder (1, 1) string {mustBeFolder}
end
here = fileparts(mfilename("fullpath"));
originalPath = addpath(here, fullfile(here, "..", "..", "toolbox"));
restorePath = onCleanup(@() path(originalPath));
rules = ["summed", "perChannel", "finerPeak", "bestFit"];
harmonics = [1 4];
recordings = loadNumberedRecordings(cookFolder, hickmanFolder);
nRecordings = numel(recordings);
f0 = NaN(nRecordings, numel(rules), numel(harmonics));
variance = f0;
alpha = NaN(nRecordings, numel(rules), numel(harmonics), 2);
parfor i = 1:nRecordings
    [f0(i, :, :), variance(i, :, :), alpha(i, :, :, :)] = oneRecording(recordings(i), harmonics);
end

datasets = [recordings.dataset]';
summary = table();
for dataset = unique(datasets, "stable")'
    isHere = datasets == dataset;
    for h = 1:numel(harmonics)
        for r = 2:numel(rules)
            nDiffers = nnz(abs(f0(isHere, r, h) - f0(isHere, 1, h)) > 1e-9);
            change = reshape(alpha(isHere, r, h, :) - alpha(isHere, 1, h, :), [], 1);
            ratio = variance(isHere, r, h) ./ variance(isHere, 1, h);
            row = table(dataset, harmonics(h), rules(r), nnz(isHere), nDiffers, nnz(isnan(change)), ...
                spread(change), spread(ratio), VariableNames=["dataset", "K", "rule", ...
                "recordings", "f0Differs", "noExponent", "alphaChange", "varianceRatio"]);
            summary = [summary; row]; %#ok<AGROW>
        end
    end
end
summary = splitvars(summary, ["alphaChange", "varianceRatio"], NewVariableNames={ ...
    ["alphaMedian", "alphaLow", "alphaHigh"], ["ratioMedian", "ratioLow", "ratioHigh"]});
disp(summary)
compareWithExpected(summary, fullfile(here, "expected", "checkF0Rule.csv"));
end

function [f0, variance, alpha] = oneRecording(recording, harmonics)
%ONERECORDING f0, residual variance and exponents of one recording under the four rules.
previousWarnings = warning("off", "harmonicTemplate:shortWindow");     % some recordings are short
restoreWarnings = onCleanup(@() warning(previousWarnings));
x = recording.xy;
fs = recording.fs;
band = [0.1 5];
[~, ~, info] = harmonicTemplate(x, fs, [], 1, F0Band=band);
summed = info.f0;
gridStep = fs / 2^nextpow2(4 * size(x, 1));
finerPeak = fminbnd(@(f) -summedPower(x, fs, f), summed - gridStep, summed + gridStep, ...
    optimset(TolX=gridStep * 1e-4));
perChannel = perChannelPeak(x, fs, band, gridStep);

f0 = NaN(4, numel(harmonics));
variance = f0;
alpha = NaN(4, numel(harmonics), 2);
for h = 1:numel(harmonics)
    K = harmonics(h);
    bestFit = fminbnd(@(f) residualVariance(x, fs, f, K), summed - gridStep, summed + gridStep, ...
        optimset(TolX=gridStep * 1e-3));
    f0(:, h) = [summed; perChannel; finerPeak; bestFit];
    for r = 1:4
        [variance(r, h), residual] = residualVariance(x, fs, f0(r, h), K);
        for axis = 1:2
            alpha(r, h, axis) = estimateWhittleAlpha(residual(:, axis), fs, 1, 20, PeakCheck=false);
        end
    end
end
end

function [total, residual] = residualVariance(x, fs, f0, K)
%RESIDUALVARIANCE What harmonicTemplate leaves, summed over the two axes.
residual = harmonicTemplate(x, fs, f0, K);
total = sum(var(residual));
end

function power = summedPower(x, fs, f)
%SUMMEDPOWER Power of the detrended channels at any frequency, added.
nSamples = size(x, 1);
time = (0:nSamples - 1)' / fs;
trend = [ones(nSamples, 1), time];
detrended = x - trend * (trend \ x);
power = sum(abs(exp(-2i * pi * f * time).' * detrended) .^ 2);
end

function f0 = perChannelPeak(x, fs, band, gridStep)
%PERCHANNELPEAK The rule before v2.1.0.
[~, ~, first] = harmonicTemplate(x(:, 1), fs, [], 1, F0Band=band);
[~, ~, second] = harmonicTemplate(x(:, 2), fs, [], 1, F0Band=band);
peaks = [first.f0, second.f0];
if abs(peaks(2) - peaks(1)) / peaks(1) < 0.2
    f0 = mean(peaks);
elseif summedPower(x(:, 1), fs, peaks(1)) >= summedPower(x(:, 2), fs, peaks(2))
    f0 = peaks(1);
else
    f0 = peaks(2);
end
assert(all(abs(peaks / gridStep - round(peaks / gridStep)) < 1e-6));   % both lie on the FFT grid
end

function values = spread(x)
%SPREAD Median, 5th and 95th percentile (nearest rank), without NaN.
x = sort(x(~isnan(x)));
n = numel(x);
values = [median(x), x(ceil(0.05 * n)), x(ceil(0.95 * n))];
end

function compareWithExpected(summary, file)
%COMPAREWITHEXPECTED Stop when the result is not the stored one.
if ~isfile(file)
    error("checkF0Rule:noExpected", "There is no %s to compare with.", file);
end
expected = readtable(file, TextType="string");
labels = ["dataset", "K", "rule", "recordings", "f0Differs", "noExponent"];
values = ["alphaMedian", "alphaLow", "alphaHigh", "ratioMedian", "ratioLow", "ratioHigh"];
if ~isequal(summary(:, labels), expected(:, labels)) || ...
        any(abs(summary{:, values} - expected{:, values}) > 0.001, "all")
    error("checkF0Rule:differs", "The result differs from expected/checkF0Rule.csv.");
end
fprintf("Result equal to expected/checkF0Rule.csv.\n");
end
