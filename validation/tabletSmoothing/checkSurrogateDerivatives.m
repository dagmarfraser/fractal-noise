function [summary, drawTable] = checkSurrogateDerivatives(cookFolder, hickmanFolder, options)
%CHECKSURROGATEDERIVATIVES Do shapeNoise surrogates keep the velocity and acceleration noise of real recordings?
%   [summary, drawTable] = checkSurrogateDerivatives(cookFolder, hickmanFolder)
%   [___] = checkSurrogateDerivatives(___, Masters=seeds, Replicates=counts)
%
%   Reads the public recordings (see loadTabletEllipses for the two folders; Cook et al. controls and
%   Hickman et al. placebo day). For each whole recording, in mm, and for K = 1, 2 and 4 harmonics:
%   shapeNoiseWrapper removes the ellipse at the recording's own tracing frequency (harmonicContent,
%   0.05 to 4 Hz) and makes a surrogate of the residual, with alpha measured over 1 to 20 Hz. Both are
%   low-passed at 10 Hz (zero lag), and the standard deviation of the first and second differences of
%   the surrogate is divided by that of the segment of the residual it was built from. A ratio of 1
%   means that the surrogate has the velocity (vel) and acceleration (acc) noise of the recording. The
%   datasets are reported separately and never pooled.
%
%   The surrogates are random, so everything is repeated: Replicates(i) times with master seed
%   Masters(i). Every draw has its own random stream (setCellStream).
%
%   summary    one row per dataset, K and master. The number of recordings with a surrogate on both
%              axes over the replicates (describeCounts). Then, each worked out within a replicate and
%              given as the median over replicates: the median vel and acc ratio over all axes (vel,
%              acc), the same over the medians of each person (velPerson, accPerson), the share of
%              axes within 5% and 10% of 1 (each axis counts on its own), the residual alpha over
%              the medians of each person, and the median surrogate minus residual alpha (dAlpha).
%              Then the extremes over every draw and axis: velMin, velMax, accMin, accMax and
%              dAlphaMax (largest size).
%   drawTable  the manifest: one row per recording, K, master and replicate, with its substream;
%              vel, acc, alpha and dAlpha have one column per axis
%
%   Both tables are written to out_checkSurrogateDerivatives beside this file; an existing folder is
%   an error. With the default masters and replicates the summary is compared with
%   expected/checkSurrogateDerivatives.csv, and a difference is an error (counts exactly, ratios
%   within 0.001, alphas within 0.01). Takes about 17 minutes with 10 parallel workers. Needs
%   Signal Processing Toolbox (butter).
arguments
    cookFolder (1,1) string {mustBeFolder}
    hickmanFolder (1,1) string {mustBeFolder}
    options.Masters (1,:) double {mustBeInteger, mustBeNonnegative} = [20261222 20261223 20261224]
    options.Replicates (1,:) double {mustBeInteger, mustBePositive} = [200 50 50]
end
masters = options.Masters;
replicates = options.Replicates;
if numel(masters) ~= numel(replicates)
    error('checkSurrogateDerivatives:sizes', 'Give one number of replicates for each master seed.');
end
here = fileparts(mfilename('fullpath'));
outFolder = fullfile(here, "out_checkSurrogateDerivatives");
if isfolder(outFolder)
    error('checkSurrogateDerivatives:exists', 'Output folder exists; move or delete it first: %s', outFolder);
end
originalPath = addpath(here, fullfile(here, '..', '..', 'toolbox'));
restorePath = onCleanup(@() path(originalPath));

recordings = loadNumberedRecordings(cookFolder, hickmanFolder);
perRecording = cell(numel(recordings), 1);
parfor j = 1:numel(recordings)
    perRecording{j} = checkRecording(recordings(j), masters, replicates);
end
drawTable = vertcat(perRecording{:});

summary = table();
for dataset = unique(drawTable.dataset, 'stable')'
    for K = [1 2 4]
        for master = masters
            mine = drawTable.dataset == dataset & drawTable.K == K & drawTable.master == master;
            summary = [summary; summarise(drawTable(mine, :))]; %#ok<AGROW>
        end
    end
end
disp(summary)
mkdir(outFolder);
writetable(summary, fullfile(outFolder, "summary.csv"));
writetable(drawTable, fullfile(outFolder, "draws.csv"));

if isequal(masters, [20261222 20261223 20261224]) && isequal(replicates, [200 50 50])
    compareWithExpected(summary, fullfile(here, "expected", "checkSurrogateDerivatives.csv"));
end
end

function rows = checkRecording(recording, masters, replicates)
% One row per K, master and replicate
state = warning('off', 'all');               % rejected draws are recorded, not announced
restoreWarnings = onCleanup(@() warning(state));
[~, content] = harmonicContent(recording.xy, recording.fs, [], F0Band=[0.05 4]);
nRows = 3 * sum(replicates);
rows = cell(nRows, 1);
i = 0;
for K = [1 2 4]
    for m = 1:numel(masters)
        for r = 1:replicates(m)
            [substream, restoreStream] = setCellStream(masters(m), recording.dataset, ...
                recording.person, recording.recording, 10 + K, r); %#ok<ASGLU> lasts for this draw
            [ratios, isAccepted, problem] = drawOnce(recording, content.f0, K);
            clear restoreStream
            i = i + 1;
            rows{i} = [table(recording.dataset, recording.person, recording.recording, K, masters(m), ...
                r, substream, isAccepted, problem, 'VariableNames', {'dataset', 'person', 'recording', ...
                'K', 'master', 'replicate', 'substream', 'isAccepted', 'problem'}), ratios];
        end
    end
end
rows = vertcat(rows{:});
end

function [ratios, isAccepted, problem] = drawOnce(recording, f0, K)
% One surrogate of both axes, each compared with the segment it was built from; one column per axis
fs = recording.fs;
isAccepted = false;
problem = "";
perAxis = NaN(2, 4);
try
    [surrogate, info] = shapeNoiseWrapper(recording.xy, fs, F0=f0, K=K, AlphaBand=[1 20]);
    isAccepted = all(info.shape.accepted);
    if isAccepted
        for c = 1:2
            segment = info.residual(info.shape.i0(c):info.shape.i1(c), c);
            perAxis(c, :) = compareDerivatives(surrogate(:, c), segment, fs);
        end
    else
        problem = "shapeNoise:noAcceptedDraw";
    end
catch failure
    isAccepted = false;
    problem = refusalId(failure);            % anything but a documented refusal stops the run
end
ratios = table(perAxis(:, 1)', perAxis(:, 2)', perAxis(:, 3)', perAxis(:, 4)', ...
    'VariableNames', {'vel', 'acc', 'alpha', 'dAlpha'});
end

function values = compareDerivatives(surrogate, segment, fs)
% [velocity ratio, acceleration ratio, alpha of the segment, surrogate alpha minus that]
[b, a] = butter(2, 10 / (fs / 2));
smoothSurrogate = filtfilt(b, a, surrogate);
smoothSegment = filtfilt(b, a, segment);
velocityRatio = std(diff(smoothSurrogate)) / std(diff(smoothSegment));
accelerationRatio = std(diff(smoothSurrogate, 2)) / std(diff(smoothSegment, 2));
alpha = estimateWhittleAlpha(segment, fs, 1, 20);
values = [velocityRatio, accelerationRatio, alpha, estimateWhittleAlpha(surrogate, fs, 1, 20) - alpha];
end

function row = summarise(draws)
% One dataset, K and master
nReplicates = max(draws.replicate);
counts = NaN(nReplicates, 1);
perReplicate = table();
for r = 1:nReplicates
    accepted = draws(draws.replicate == r & draws.isAccepted, :);
    counts(r) = height(accepted);
    perReplicate = [perReplicate; describeReplicate(accepted)]; %#ok<AGROW>
end
isFirst = draws.replicate == 1;
row = [draws(1, ["dataset", "K", "master"]), ...
    table(nnz(isFirst), nReplicates, 'VariableNames', {'records', 'replicates'}), ...
    describeCounts(counts), varfun(@median, perReplicate)];
row.Properties.VariableNames = erase(row.Properties.VariableNames, "median_");
accepted = draws(draws.isAccepted, :);
row.velMin = min(accepted.vel, [], 'all');
row.velMax = max(accepted.vel, [], 'all');
row.accMin = min(accepted.acc, [], 'all');
row.accMax = max(accepted.acc, [], 'all');
row.dAlphaMax = max(abs(accepted.dAlpha), [], 'all');
end

function row = describeReplicate(accepted)
people = unique(accepted.person);
overPeople = @(v) median(arrayfun(@(p) median(accepted.(v)(accepted.person == p, :), 'all'), people));
isWithin = @(v, limit) mean(abs(accepted.(v) - 1) < limit, 'all');
row = table(numel(people), median(accepted.vel, 'all'), median(accepted.acc, 'all'), overPeople("vel"), overPeople("acc"), ...
    isWithin("vel", 0.05), isWithin("acc", 0.05), isWithin("vel", 0.1), isWithin("acc", 0.1), ...
    overPeople("alpha"), median(accepted.dAlpha, 'all'), 'VariableNames', {'people', 'vel', 'acc', ...
    'velPerson', 'accPerson', 'vel5pc', 'acc5pc', 'vel10pc', 'acc10pc', 'alphaPerson', 'dAlpha'});
end

function compareWithExpected(summary, file)
expected = readtable(file, 'TextType', 'string');
counts = ["K", "master", "records", "replicates", "accepted", "accepted5", "accepted95", ...
    "acceptedMin", "acceptedMax", "people"];
ratios = ["vel", "acc", "velPerson", "accPerson", "vel5pc", "acc5pc", "vel10pc", "acc10pc", ...
    "velMin", "velMax", "accMin", "accMax"];
alphas = ["alphaPerson", "dAlpha", "dAlphaMax"];
isSame = isequal(summary.dataset, expected.dataset) ...
    && isequal(summary{:, counts}, expected{:, counts}) ...
    && all(abs(summary{:, ratios} - expected{:, ratios}) <= 0.001, 'all') ...
    && all(abs(summary{:, alphas} - expected{:, alphas}) <= 0.01, 'all');
if ~isSame
    error('checkSurrogateDerivatives:differs', 'The result differs from %s.', file);
end
fprintf('Result equal to %s.\n', file);
end
