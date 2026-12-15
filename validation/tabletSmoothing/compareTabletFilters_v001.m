function [summary, records] = compareTabletFilters_v001(cookFolder, hickmanFolder)
%COMPARETABLETFILTERS_V001 Which smoothing filter best describes the noise in two tablet datasets?
%   [summary, records] = compareTabletFilters_v001(cookFolder, hickmanFolder)
%
%   Reads the public recordings (see loadTabletEllipses_v001 for the two folders), strips the
%   traced ellipse with harmonicTemplate (K = 1), and fits the noise spectrum once for each filter
%   in smoothingFilters_v001. The filter with the lowest BIC, summed over the two axes, is the one
%   that describes the recording best. The datasets are reported separately and never pooled.
%
%   Recordings used: the central part, 17 s or 5 laps, whichever is longer; at least 4 laps and
%   1000 samples; the first 5 such recordings per person. Band: from 1 Hz or 1.5 times the tracing
%   frequency, whichever is higher, to 58 Hz.
%
%   summary  one row per dataset: the number of recordings each filter described best, and the
%            median BIC of the twice-applied average minus that of the single one
%   records  one row per recording
%
%   The result is compared with expected/compareTabletFilters_v001.csv, and any difference in the
%   counts is an error. Takes some minutes; uses parallel workers if you have the Parallel
%   Computing Toolbox.
arguments
    cookFolder (1,1) string {mustBeFolder}
    hickmanFolder (1,1) string {mustBeFolder}
end
here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here, '..', '..', 'toolbox'));

cook = centralParts(loadTabletEllipses_v001("cook", cookFolder));
hickman = centralParts(loadTabletEllipses_v001("hickman", hickmanFolder));
dataset = [repmat("Cook CTRL", numel(cook), 1); repmat("Hickman PLAC", numel(hickman), 1)];
recordings = [cook, hickman];
filters = smoothingFilters_v001();
names = [filters.name];

bic = NaN(numel(recordings), numel(filters));
parfor j = 1:numel(recordings)
    bic(j, :) = compareFilters(recordings(j), filters);
end
[~, best] = min(bic, [], 2);
records = [table(dataset, [recordings.person]', names(best)', 'VariableNames', {'dataset', 'person', 'best'}), array2table(bic, 'VariableNames', "bic_" + names)];

summary = table();
for d = unique(dataset, 'stable')'
    mine = records(records.dataset == d, :);
    row = table(d, height(mine), numel(unique(mine.person)), 'VariableNames', {'dataset', 'recordings', 'people'});
    for name = names
        row.(name) = nnz(mine.best == name);
    end
    row.medianBicTwiceMinusOnce = round(median(mine.bic_flat6twice - mine.bic_flat6), 1);
    summary = [summary; row]; %#ok<AGROW>
end
disp(summary)

expected = readtable(fullfile(here, "expected", "compareTabletFilters_v001.csv"), 'TextType', 'string');
counts = ["recordings", "people", names];
if ~isequal(summary.dataset, expected.dataset) || ~isequal(summary{:, counts}, expected{:, counts})
    error('compareTabletFilters:differs', 'The counts differ from expected/compareTabletFilters_v001.csv.');
end
fprintf('Counts equal to expected/compareTabletFilters_v001.csv.\n');
end

function kept = centralParts(records)
maxPerPerson = 5;
kept = struct('person', {}, 'xy', {}, 'fs', {});
used = dictionary(string.empty, double.empty);
for r = records
    xy = r.xy - mean(r.xy);
    [~, ~, V] = svd(xy, 'econ');            % long axis first, short axis second
    xy = xy * V;
    phase = unwrap(atan2(xy(:, 2) / std(xy(:, 2)), xy(:, 1) / std(xy(:, 1))));
    n = size(xy, 1);
    laps = abs(phase(end) - phase(1)) / (2 * pi);
    half = ceil(max(17 * r.fs, 5 * n / max(laps, eps)) / 2);
    part = max(1, round(n / 2) - half + 1):min(n, round(n / 2) + half);
    lapsInPart = abs(phase(part(end)) - phase(part(1))) / (2 * pi);
    if lapsInPart >= 4 && numel(part) >= 1000 && lookup(used, r.person, FallbackValue=0) < maxPerPerson
        used(r.person) = lookup(used, r.person, FallbackValue=0) + 1;
        kept(end + 1) = struct('person', r.person, 'xy', xy(part, :), 'fs', r.fs); %#ok<AGROW>
    end
end
end

function bic = compareFilters(record, filters)
[~, content] = harmonicContent(record.xy, record.fs, [], F0Band=[0.05 4]);
band = [max(1, 1.5 * content.f0), 58];
noise = harmonicTemplate(record.xy, record.fs, content.f0, 1);
bic = zeros(1, numel(filters));
for k = 1:numel(filters)
    for axis = 1:2
        fit = fitSmoothedSpectrum_v001(noise(:, axis), record.fs, band, filters(k).weights);
        bic(k) = bic(k) + fit.bic;
    end
end
end
