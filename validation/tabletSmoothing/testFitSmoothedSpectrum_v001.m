function summary = testFitSmoothedSpectrum_v001(nRepeats)
%TESTFITSMOOTHEDSPECTRUM_V001 Does the comparison name the right filter when the filter is known?
%   summary = testFitSmoothedSpectrum_v001(nRepeats)      nRepeats per cell, default 200
%
%   Makes a two-axis traced ellipse (5 laps, 2400 samples at 133 Hz) plus Gaussian noise with a
%   known spectrum, smooths it with each filter of smoothingFilters_v001 in turn, adds a flat
%   floor, and runs the steps of compareTabletFilters_v001. Levels are close to the Cook control
%   recordings: 1 mm^2/Hz at 1 Hz, alpha 4 (level below 0.5 Hz, so that the drift does not hide the
%   ellipse), floor 10^-6.45 mm^2/Hz; with and without a broad bump at 8 Hz of 10^-3.9 mm^2/Hz.
%
%   summary has one row per true filter and bump setting: the share of repeats in which each
%   filter was chosen.
arguments
    nRepeats (1,1) double {mustBeInteger, mustBePositive} = 200
end
here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here, '..', '..', 'toolbox'));
fs = 133;
n = 2400;
filters = smoothingFilters_v001();
names = [filters.name];
nFilters = numel(filters);

summary = table();
for bump = [false true]
    for true_ = 1:nFilters
        chosen = zeros(nRepeats, 1);
        parfor j = 1:nRepeats
            rng(1e5 * (10 * bump + true_) + j, 'twister');
            t = (0:n - 1)' / fs;
            f0 = 5 * fs / n;
            start = 2 * pi * rand;
            ellipse = [80 * cos(2 * pi * f0 * t + start), 40 * sin(2 * pi * f0 * t + start)];
            xy = ellipse + [makeNoise(n, fs, filters(true_).weights, bump), makeNoise(n, fs, filters(true_).weights, bump)];
            [~, content] = harmonicContent(xy, fs, [], F0Band=[0.05 4]);
            noise = harmonicTemplate(xy, fs, content.f0, 1);
            bic = zeros(1, nFilters);
            for k = 1:nFilters
                for axis = 1:2
                    fit = fitSmoothedSpectrum_v001(noise(:, axis), fs, [max(1, 1.5 * content.f0), 58], filters(k).weights);
                    bic(k) = bic(k) + fit.bic;
                end
            end
            [~, chosen(j)] = min(bic);
        end
        row = table(names(true_), bump, nRepeats, 'VariableNames', {'trueFilter', 'bump', 'repeats'});
        for k = 1:nFilters
            row.("chose_" + names(k)) = mean(chosen == k);
        end
        summary = [summary; row]; %#ok<AGROW>
    end
end
disp(summary)
end

function y = makeNoise(n, fs, weights, bump)
% Gaussian noise with a known spectrum: cut from a record 16 times longer, so its ends do not meet
M = 16 * n;
f = (0:M / 2)' * fs / M;
S = max(f, 0.5) .^ -4;
if bump
    S = S + 10 ^ -3.9 * exp(-(log(max(f, 1e-6)) - log(8)) .^ 2 / (2 * 0.25 ^ 2));
end
S = S .* filterResponse_v001(weights, f, fs) + 10 ^ -6.45;
Z = sqrt(S * fs * M / 4) .* (randn(size(f)) + 1i * randn(size(f)));
Z(1) = 0;
Z(end) = sqrt(2) * real(Z(end));
y = ifft([Z; conj(Z(end - 1:-1:2))], 'symmetric');
y = y(1:n);
end
