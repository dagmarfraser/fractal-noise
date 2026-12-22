function [summary, axes] = checkRealAcceptance_v001(cookFolder, hickmanFolder)
%CHECKREALACCEPTANCE_V001 How often does shapeNoise make a surrogate of real movement noise?
%   [summary, axes] = checkRealAcceptance_v001(cookFolder, hickmanFolder)
%
%   Reads the public recordings (see loadTabletEllipses_v002 for the two folders; Cook et al.
%   controls and Hickman et al. placebo day). Each whole recording, in mm, is turned to its principal
%   axes; harmonicContent finds the tracing frequency (0.05 to 4 Hz) and harmonicTemplate strips it
%   (K = 1, defaults). shapeNoise, with its defaults and AlphaBand [1 20], then makes a surrogate of
%   each axis alone. An axis is accepted when shapeNoise returns a surrogate without an error.
%   The datasets are reported separately and never pooled.
%
%   summary  one row per dataset: axes, accepted axes and their share, and the share accepted for a
%            residual alpha (info.alphaTarget) below 3, 3 to 4, 4 to 5 and above 5, with the number
%            of axes in each
%   axes     one row per axis: dataset, person, axis, accepted, problem (the error identifier),
%            alpha (NaN when shapeNoise stopped before measuring it)
%
%   Each axis has its own seed, so the result does not depend on the number of workers. It is
%   compared with expected/checkRealAcceptance_v001.csv, and any difference in the counts is an
%   error. Uses parallel workers if you have the Parallel Computing Toolbox; base MATLAB otherwise.
arguments
    cookFolder (1,1) string {mustBeFolder}
    hickmanFolder (1,1) string {mustBeFolder}
end
here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here, '..', '..', 'toolbox'));
sets = {loadTabletEllipses_v002("cook", cookFolder), loadTabletEllipses_v002("hickman", hickmanFolder)};
names = ["Cook CTRL", "Hickman PLAC"];

jobs = struct('dataset', {}, 'person', {}, 'xy', {}, 'fs', {});
for g = 1:2
    for r = sets{g}
        jobs(end + 1) = struct('dataset', names(g), 'person', r.person, 'xy', r.xy, 'fs', r.fs); %#ok<AGROW>
    end
end
n = numel(jobs);
accepted = false(n, 2);
problem = strings(n, 2);
alpha = NaN(n, 2);
parfor j = 1:n
    [accepted(j, :), problem(j, :), alpha(j, :)] = checkOne(jobs(j), 20261222 + 10 * j);
end
axes = table(repelem([jobs.dataset]', 2), repelem([jobs.person]', 2), repmat([1; 2], n, 1), reshape(accepted', [], 1), reshape(problem', [], 1), reshape(alpha', [], 1), ...
    'VariableNames', {'dataset', 'person', 'axis', 'accepted', 'problem', 'alpha'});

edges = [-Inf 3 4 5 Inf];
summary = table();
for d = names
    mine = axes(axes.dataset == d, :);
    row = table(d, height(mine), nnz(mine.accepted), round(100 * mean(mine.accepted), 1), 'VariableNames', {'dataset', 'axes', 'accepted', 'percent'});
    labels = ["below3", "from3to4", "from4to5", "above5"];
    for b = 1:4
        inBin = mine.alpha >= edges(b) & mine.alpha < edges(b + 1);
        row.("n_" + labels(b)) = nnz(inBin);
        row.("percent_" + labels(b)) = round(100 * mean(mine.accepted(inBin)), 1);
    end
    row.noAlpha = nnz(isnan(mine.alpha));
    summary = [summary; row]; %#ok<AGROW>
end
disp(summary)

expected = readtable(fullfile(here, "expected", "checkRealAcceptance_v001.csv"), 'TextType', 'string');
counts = ["axes", "accepted", "n_below3", "n_from3to4", "n_from4to5", "n_above5", "noAlpha"];
if ~isequal(summary.dataset, expected.dataset) || ~isequal(summary{:, counts}, expected{:, counts})
    error('checkRealAcceptance:differs', 'The counts differ from expected/checkRealAcceptance_v001.csv.');
end
fprintf('Counts equal to expected/checkRealAcceptance_v001.csv.\n');
end

function [accepted, problem, alpha] = checkOne(job, seed)
warning('off', 'all');                       % on this worker only; failures are recorded per axis
accepted = false(1, 2);  problem = strings(1, 2);  alpha = NaN(1, 2);
xy = job.xy - mean(job.xy);
[~, ~, V] = svd(xy, 'econ');
xy = xy * V;                                 % long axis first, short axis second
try
    [~, content] = harmonicContent(xy, job.fs, [], F0Band=[0.05 4]);
    resid = harmonicTemplate(xy, job.fs, content.f0, 1);
catch failure
    problem(:) = string(failure.identifier);
    return
end
for c = 1:2
    rng(seed + c, 'twister');
    try
        [~, info] = shapeNoise(resid(:, c), job.fs, [], AlphaBand=[1 20]);
        alpha(c) = info.alphaTarget;
        accepted(c) = info.accepted;
        if ~accepted(c)
            problem(c) = "shapeNoise:noAcceptedDraw";
        end
    catch failure
        problem(c) = string(failure.identifier);
    end
end
end
