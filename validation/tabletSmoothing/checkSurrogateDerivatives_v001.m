function [summary, records] = checkSurrogateDerivatives_v001(cookFolder, hickmanFolder)
%CHECKSURROGATEDERIVATIVES_V001 Do shapeNoise surrogates keep the velocity and acceleration noise of real recordings?
%   [summary, records] = checkSurrogateDerivatives_v001(cookFolder, hickmanFolder)
%
%   Reads the public recordings (see loadTabletEllipses_v002 for the two folders; Cook et al.
%   controls and Hickman et al. placebo day). For each whole recording, in mm, and for K = 1, 2 and
%   4 harmonics: shapeNoiseWrapper removes the ellipse at the recording's own tracing frequency
%   (harmonicContent, 0.05 to 4 Hz) and makes one surrogate of the residual, with alpha measured
%   over 1 to 20 Hz. Both are low-passed at 10 Hz (zero lag), and the standard deviation of the
%   first and second differences of the surrogate is divided by that of the segment of the residual
%   it was built from. A ratio of 1 means the surrogate has the velocity (vel) and acceleration (acc)
%   noise of the recording. The datasets are reported separately and never pooled.
%
%   summary  one row per dataset and K: recordings, recordings with a surrogate on both axes,
%            people, median vel and acc ratios over recordings and over the medians of each person,
%            the share of recordings within 5% and 10% of 1, the median alpha of the residual over
%            the medians of each person, and the surrogate minus residual alpha (median, largest)
%   records  one row per recording and K
%
%   Each recording has its own seed, so the result does not depend on the number of workers. It is
%   compared with expected/checkSurrogateDerivatives_v001.csv, and any difference is an error
%   (counts exactly, ratios within 0.001, alphas within 0.01). Takes some minutes; uses parallel
%   workers if you have the Parallel Computing Toolbox. Needs Signal Processing Toolbox (butter).
arguments
    cookFolder (1,1) string {mustBeFolder}
    hickmanFolder (1,1) string {mustBeFolder}
end
here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here, '..', '..', 'toolbox'));
sets = {loadTabletEllipses_v002("cook", cookFolder), loadTabletEllipses_v002("hickman", hickmanFolder)};
names = ["Cook CTRL", "Hickman PLAC"];
harmonics = [1 2 4];

jobs = struct('dataset', {}, 'person', {}, 'xy', {}, 'fs', {}, 'K', {});
for g = 1:2
    for r = sets{g}
        for k = harmonics
            jobs(end + 1) = struct('dataset', names(g), 'person', r.person, 'xy', r.xy, 'fs', r.fs, 'K', k); %#ok<AGROW>
        end
    end
end
n = numel(jobs);
values = NaN(n, 7);
accepted = false(n, 1);
problem = strings(n, 1);
parfor j = 1:n
    [values(j, :), accepted(j), problem(j)] = checkOne(jobs(j), 20261214 + j);
end
records = [table([jobs.dataset]', [jobs.person]', [jobs.K]', accepted, problem, 'VariableNames', {'dataset', 'person', 'K', 'accepted', 'problem'}), ...
    array2table(values, 'VariableNames', {'vel', 'acc', 'alpha', 'dAlpha', 'Lfrac', 'f0', 'N'})];

summary = table();
for d = names
    for k = harmonics
        mine = records(records.dataset == d & records.K == k, :);
        ok = mine(mine.accepted, :);
        who = unique(ok.person);
        perPerson = @(v) median(arrayfun(@(w) median(ok.(v)(ok.person == w)), who));
        summary = [summary; table(d, k, height(mine), height(ok), numel(who), median(ok.vel), median(ok.acc), perPerson("vel"), perPerson("acc"), ...
            mean(abs(ok.vel - 1) < 0.05), mean(abs(ok.acc - 1) < 0.05), mean(abs(ok.vel - 1) < 0.1), mean(abs(ok.acc - 1) < 0.1), ...
            perPerson("alpha"), median(ok.dAlpha), max(abs(ok.dAlpha)), ...
            'VariableNames', {'dataset', 'K', 'records', 'accepted', 'people', 'vel', 'acc', 'velPerson', 'accPerson', 'vel5pc', 'acc5pc', 'vel10pc', 'acc10pc', 'alphaPerson', 'dAlpha', 'dAlphaMax'})]; %#ok<AGROW>
    end
end
disp(summary)

expected = readtable(fullfile(here, "expected", "checkSurrogateDerivatives_v001.csv"), 'TextType', 'string');
counts = ["K", "records", "accepted", "people"];
ratios = ["vel", "acc", "velPerson", "accPerson", "vel5pc", "acc5pc", "vel10pc", "acc10pc"];
alphas = ["alphaPerson", "dAlpha", "dAlphaMax"];
if ~isequal(summary.dataset, expected.dataset) || ~isequal(summary{:, counts}, expected{:, counts}) ...
        || any(abs(summary{:, ratios} - expected{:, ratios}) > 0.001, 'all') || any(abs(summary{:, alphas} - expected{:, alphas}) > 0.01, 'all')
    error('checkSurrogateDerivatives:differs', 'The result differs from expected/checkSurrogateDerivatives_v001.csv.');
end
fprintf('Result equal to expected/checkSurrogateDerivatives_v001.csv.\n');
end

function [values, accepted, problem] = checkOne(job, seed)
warning('off', 'all');                       % on this worker only; failures are recorded per recording
rng(seed, 'twister');
values = NaN(1, 7);  accepted = false;  problem = "";
fs = job.fs;
band = [1 20];
[b, a] = butter(2, 10 / (fs / 2));
try
    [~, content] = harmonicContent(job.xy, fs, [], F0Band=[0.05 4]);
    [surrogate, info] = shapeNoiseWrapper(job.xy, fs, F0=content.f0, K=job.K, AlphaBand=band);
    shape = info.shape;
    accepted = all(shape.accepted) && ~any(isnan(surrogate), 'all');
    if ~accepted
        problem = "noAcceptedDraw";
        return
    end
    perAxis = NaN(2, 4);
    for c = 1:2
        segment = info.residual(shape.i0(c):shape.i1(c), c);
        s = filtfilt(b, a, surrogate(:, c));
        r = filtfilt(b, a, segment);
        alpha = estimateWhittleAlpha(segment, fs, band(1), band(2));
        perAxis(c, :) = [std(diff(s)) / std(diff(r)), std(diff(s, 2)) / std(diff(r, 2)), alpha, estimateWhittleAlpha(surrogate(:, c), fs, band(1), band(2)) - alpha];
    end
    values = [mean(perAxis), mean(shape.Lfrac), content.f0, size(job.xy, 1)];
catch failure
    problem = string(failure.identifier);
end
end
