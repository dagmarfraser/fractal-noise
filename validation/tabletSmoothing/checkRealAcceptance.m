function [summary, axisTable] = checkRealAcceptance(cookFolder, hickmanFolder, options)
%CHECKREALACCEPTANCE How often does shapeNoise make a surrogate of real movement noise?
%   [summary, axisTable] = checkRealAcceptance(cookFolder, hickmanFolder)
%   [___] = checkRealAcceptance(___, Masters=seeds, Replicates=counts)
%
%   Reads the public recordings (see loadTabletEllipses for the two folders; Cook et al. controls and
%   Hickman et al. placebo day). Each whole recording, in mm, is turned to its principal axes and its
%   tracing frequency is stripped (stripPrincipalAxes). shapeNoise, with its defaults and AlphaBand
%   [1 20], then makes a surrogate of each axis alone. An axis is accepted when shapeNoise returns a
%   surrogate without an error. The datasets are reported separately and never pooled.
%
%   shapeNoise draws at random, so everything is repeated: Replicates(i) times with master seed
%   Masters(i). Every draw has its own random stream (setCellStream).
%
%   summary    one row per dataset and master: the number of axes accepted over the replicates
%              (describeCounts), its median as a percentage, the same percentage by residual alpha
%              (info.alphaTarget: below 3, 3 to 4, 4 to 5, above 5) with the number of axes in each,
%              and the number of axes accepted in every replicate, in none, and with no alpha
%   axisTable  the manifest: one row per axis and master, with the substream of replicate 1 (replicate
%              r has the next r - 1), how many replicates were accepted, and the most frequent error
%
%   Both tables are written to out_checkRealAcceptance beside this file; an existing folder is an
%   error. With the default masters and replicates, any count that differs from
%   expected/checkRealAcceptance.csv is an error. Takes about 4 minutes with 10 parallel workers.
arguments
    cookFolder (1,1) string {mustBeFolder}
    hickmanFolder (1,1) string {mustBeFolder}
    options.Masters (1,:) double {mustBeInteger, mustBeNonnegative} = [20261222 20261223 20261224]
    options.Replicates (1,:) double {mustBeInteger, mustBePositive} = [200 50 50]
end
masters = options.Masters;
replicates = options.Replicates;
if numel(masters) ~= numel(replicates)
    error('checkRealAcceptance:sizes', 'Give one number of replicates for each master seed.');
end
here = fileparts(mfilename('fullpath'));
outFolder = fullfile(here, "out_checkRealAcceptance");
if isfolder(outFolder)
    error('checkRealAcceptance:exists', 'Output folder exists; move or delete it first: %s', outFolder);
end
originalPath = addpath(here, fullfile(here, '..', '..', 'toolbox'));
restorePath = onCleanup(@() path(originalPath));

recordings = loadNumberedRecordings(cookFolder, hickmanFolder);
perRecording = cell(numel(recordings), 1);
parfor j = 1:numel(recordings)
    perRecording{j} = checkRecording(recordings(j), masters, replicates);
end
draws = vertcat(perRecording{:});            % one row per axis and master

summary = table();
for dataset = unique(draws.dataset, 'stable')'
    for master = masters
        mine = draws(draws.dataset == dataset & draws.master == master, :);
        summary = [summary; summarise(mine)]; %#ok<AGROW>
    end
end
axisTable = removevars(draws, 'isAccepted');
disp(summary)
mkdir(outFolder);
writetable(summary, fullfile(outFolder, "summary.csv"));
writetable(axisTable, fullfile(outFolder, "axes.csv"));

if isequal(masters, [20261222 20261223 20261224]) && isequal(replicates, [200 50 50])
    compareWithExpected(summary, fullfile(here, "expected", "checkRealAcceptance.csv"));
end
end

function rows = checkRecording(recording, masters, replicates)
% One row per axis and master; isAccepted holds one logical per replicate
state = warning('off', 'all');               % rejected draws are recorded, not announced
restoreWarnings = onCleanup(@() warning(state));
resid = stripPrincipalAxes(recording.xy, recording.fs);
rows = table();
for axisNumber = 1:2
    axisRows = table();
    for m = 1:numel(masters)
        row = drawSurrogates(resid(:, axisNumber), recording, axisNumber, masters(m), replicates(m));
        axisRows = [axisRows; row]; %#ok<AGROW>
    end
    axisRows.alpha(:) = max(axisRows.alpha); % the same for every draw that got as far as measuring it
    rows = [rows; axisRows]; %#ok<AGROW>
end
end

function row = drawSurrogates(resid, recording, axisNumber, master, nReplicates)
% One axis, one master seed, every replicate
isAccepted = false(1, nReplicates);
problems = strings(1, nReplicates);
alphas = NaN(1, nReplicates);
substreams = NaN(1, nReplicates);
for r = 1:nReplicates
    [substreams(r), restoreStream] = setCellStream(master, recording.dataset, recording.person, ...
        recording.recording, axisNumber, r); %#ok<ASGLU> the stream lasts as long as this variable
    try
        [~, info] = shapeNoise(resid, recording.fs, [], AlphaBand=[1 20]);
        isAccepted(r) = info.accepted;
        alphas(r) = info.alphaTarget;
        if ~info.accepted
            problems(r) = "shapeNoise:noAcceptedDraw";
        end
    catch failure
        problems(r) = refusalId(failure);    % anything but a documented refusal stops the run
    end
    clear restoreStream
end
row = table(recording.dataset, recording.person, recording.recording, axisNumber, max(alphas), ...
    master, substreams(1), nReplicates, nnz(isAccepted), mostFrequent(problems), {isAccepted}, ...
    'VariableNames', {'dataset', 'person', 'recording', 'axis', 'alpha', 'master', ...
    'firstSubstream', 'replicates', 'accepted', 'problem', 'isAccepted'});
end

function problem = mostFrequent(problems)
problems = problems(problems ~= "");
if isempty(problems)
    problem = "";
    return
end
[kinds, ~, kindOf] = unique(problems);
problem = kinds(mode(kindOf));
end

function row = summarise(draws)
% One dataset and master: axes in rows, replicates in columns
isAccepted = vertcat(draws.isAccepted{:});
nAxes = height(draws);
counts = sum(isAccepted, 1);
row = [draws(1, ["dataset", "master"]), table(nAxes, size(isAccepted, 2), ...
    'VariableNames', {'axes', 'replicates'}), describeCounts(counts)];
row.percent = round(100 * row.accepted / nAxes, 1);

binEdges = [-Inf 3 4 5 Inf];
binNames = ["below3", "from3to4", "from4to5", "above5"];
for b = 1:4
    inBin = draws.alpha >= binEdges(b) & draws.alpha < binEdges(b + 1);
    row.("n_" + binNames(b)) = nnz(inBin);
    row.("percent_" + binNames(b)) = round(100 * median(mean(isAccepted(inBin, :), 1)), 1);
end
row.always = nnz(all(isAccepted, 2));
row.never = nnz(~any(isAccepted, 2));
row.noAlpha = nnz(isnan(draws.alpha));
end

function compareWithExpected(summary, file)
expected = readtable(file, 'TextType', 'string');
isCount = ismember(summary.Properties.VariableNames, ["master", "axes", "replicates", "accepted", ...
    "accepted5", "accepted95", "acceptedMin", "acceptedMax", "n_below3", "n_from3to4", ...
    "n_from4to5", "n_above5", "always", "never", "noAlpha"]);
if ~isequal(summary.dataset, expected.dataset) || ~isequal(summary{:, isCount}, expected{:, isCount})
    error('checkRealAcceptance:differs', 'The counts differ from %s.', file);
end
fprintf('Counts equal to %s.\n', file);
end
