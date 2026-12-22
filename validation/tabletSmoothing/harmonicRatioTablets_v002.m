function summary = harmonicRatioTablets_v002(cookFolder, hickmanFolder)
%HARMONICRATIOTABLETS_V002 How far does each harmonic of a traced ellipse rise above the noise?
%   summary = harmonicRatioTablets_v002(cookFolder, hickmanFolder)
%
%   Reads the public recordings (see loadTabletEllipses_v002 for the two folders; Cook et al.
%   controls and Hickman et al. placebo day) and runs harmonicContent on each whole recording, in mm,
%   with the tracing frequency found between 0.05 and 4 Hz. info.ratio is the amplitude of each
%   harmonic over the noise around it, so a ratio near 1 means that harmonic is not in the data.
%   The datasets are reported separately and never pooled.
%
%   summary  one row per dataset: recordings, recordings where harmonicContent failed, people,
%            median tracing frequency f0 (Hz), the median ratio of harmonics 1 to 4 over recordings
%            (rec1 to rec4) and over the medians of each person (person1 to person4), and the share
%            of recordings for which harmonicContent returns K = 1 on both axes (shareK1)
%
%   The result is compared with expected/harmonicRatioTablets_v002.csv, and any difference is an
%   error (counts exactly, ratios within 0.01). Needs base MATLAB only.
arguments
    cookFolder (1,1) string {mustBeFolder}
    hickmanFolder (1,1) string {mustBeFolder}
end
here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here, '..', '..', 'toolbox'));
state = warning('off', 'all');               % short or irregular recordings warn; failures are counted below
restore = onCleanup(@() warning(state));

sets = {loadTabletEllipses_v002("cook", cookFolder), loadTabletEllipses_v002("hickman", hickmanFolder)};
names = ["Cook CTRL", "Hickman PLAC"];
summary = table();
for g = 1:2
    ratios = NaN(0, 4);  K = [];  f0 = [];  people = strings(0);  failed = 0;
    for r = sets{g}
        try
            [k, info] = harmonicContent(r.xy, r.fs, [], F0Band=[0.05 4]);
            ratio = info.ratio;
            if ~isvector(ratio)                % one column per axis: the median of the two
                ratio = median(ratio, 1 + (size(ratio, 1) > size(ratio, 2)));
            end
            ratios(end + 1, :) = ratio(1:4); %#ok<AGROW>
            K(end + 1) = max(k); %#ok<AGROW>
            f0(end + 1) = info.f0; %#ok<AGROW>
            people(end + 1) = r.person; %#ok<AGROW>
        catch
            failed = failed + 1;
        end
    end
    who = unique(people);
    perPerson = cell2mat(arrayfun(@(p) median(ratios(people == p, :), 1, 'omitnan'), who', 'UniformOutput', false));
    a = median(ratios, 1, 'omitnan');
    b = median(perPerson, 1, 'omitnan');
    summary = [summary; table(names(g), numel(K), failed, numel(who), median(f0), a(1), a(2), a(3), a(4), b(1), b(2), b(3), b(4), mean(K == 1), ...
        'VariableNames', {'dataset', 'records', 'failed', 'people', 'f0', 'rec1', 'rec2', 'rec3', 'rec4', 'person1', 'person2', 'person3', 'person4', 'shareK1'})]; %#ok<AGROW>
end
disp(summary)

expected = readtable(fullfile(here, "expected", "harmonicRatioTablets_v002.csv"), 'TextType', 'string');
counts = ["records", "failed", "people"];
values = ["rec1", "rec2", "rec3", "rec4", "person1", "person2", "person3", "person4"];
if ~isequal(summary.dataset, expected.dataset) || ~isequal(summary{:, counts}, expected{:, counts}) ...
        || any(abs(summary{:, values} - expected{:, values}) > 0.01, 'all') || any(abs(summary.shareK1 - expected.shareK1) > 1e-9)
    error('harmonicRatioTablets:differs', 'The result differs from expected/harmonicRatioTablets_v002.csv.');
end
fprintf('Result equal to expected/harmonicRatioTablets_v002.csv.\n');
end
