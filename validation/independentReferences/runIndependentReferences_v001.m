function [generators, surrogates] = runIndependentReferences_v001(pythonExe, rscriptExe, options)
%RUNINDEPENDENTREFERENCES_V001 Compare the toolbox with generators and surrogates written by others, in Python and R.
%   [generators, surrogates] = runIndependentReferences_v001(pythonExe, rscriptExe)
%   [___] = runIndependentReferences_v001(___, CookFolder=c, HickmanFolder=h, Smoke=true)
%
%   pythonExe   a Python with colorednoise, neurodsp and nolitsa (see README.md for versions)
%   rscriptExe  Rscript with longmemo, fracdiff, arfima and nonlinearTseries
%
%   GENERATORS. For alpha 2, 2.5, 3.5, 4.5, 5.5 and 6.5 (odd integers have no exact reference), fs 133 and 240 Hz,
%   N 1000 and 3000, 200 series per cell: noiseXu (default Phi 0.99, and Phi 1), the exact references
%   (exactReference/exactRefSeries_v001: Davies-Harte fGn, integrated), colorednoise, NeuroDSP sim_powerlaw and,
%   at alpha 2 and 2.5, sim_frac_brownian_motion (Python), and longmemo, fracdiff and arfima, integrated (R).
%   Each series is scored by estimateWhittleAlpha over 1-20 Hz. generators: one row per generator and cell, with
%   the median estimate minus the nominal alpha, the SD, and the number of series the estimator refused.
%
%   SURROGATES. Sources: 50 exact references per alpha at fs 133, N 3000; with CookFolder and HickmanFolder, also
%   each axis of each public tablet recording (Cook et al. controls, Hickman et al. placebo day), turned to its
%   principal axes with the tracing frequency stripped (harmonicTemplate, K = 1), as in
%   tabletSmoothing/checkRealAcceptance_v001. Methods: fftnoise (bundled), nolitsa ft and iaaft of the whole series
%   and ft of the segment nolitsa's mismatch() picks (Python), nonlinearTseries FFTsurrogate (R), and shapeNoise
%   (AlphaBand [1 20]). Each surrogate is compared with what it was made from (the whole series, or the segment):
%   estimateWhittleAlpha over 1-20 Hz, and the SD of the first and second differences after a zero-lag 10 Hz
%   low-pass (velocity and acceleration noise), as in tabletSmoothing/checkSurrogateDerivatives_v001.
%   surrogates: one row per source set, alpha and method.
%
%   Writes out_independentReferences_v001 (or _smoke) beside this file: generators.csv, surrogates.csv,
%   surrogateRows.csv, versions.txt. Series go to a temporary folder that is deleted at the end. Stops rather than
%   overwrites. The full run (about 4 minutes with 10 workers) is compared with the two files in expected/: counts
%   equal, other values within 0.02. With Smoke=true: 4 series per cell, 3 sources per alpha, first 6 tablet
%   recordings, and no comparison.
arguments
    pythonExe (1,1) string {mustBeFile}
    rscriptExe (1,1) string {mustBeFile}
    options.CookFolder (1,1) string = ""
    options.HickmanFolder (1,1) string = ""
    options.Smoke (1,1) logical = false
end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', 'toolbox'), fullfile(here, '..', '..', 'toolbox', 'external', 'fftnoise'), ...
    fullfile(here, '..', 'exactReference'), fullfile(here, '..', 'tabletSmoothing'));
outDir = fullfile(here, "out_independentReferences_v001" + string(repmat('_smoke', 1, options.Smoke)));
if isfolder(outDir), error('runIndependentReferences:exists', 'Output folder exists; use a new version: %s', outDir); end
work = string(tempname);  mkdir(work);  cleanWork = onCleanup(@() rmdir(work, 's'));
mkdir(outDir);
reps = 200;  nSrc = 50;  if options.Smoke, reps = 4;  nSrc = 3; end
alphas = [2 2.5 3.5 4.5 5.5 6.5];  band = [1 20];

%% versions
versions = [string(version); runOut(pythonExe + " -c ""import colorednoise, neurodsp, nolitsa, numpy, scipy, importlib.metadata as m; " + ...
    "print('python', __import__('sys').version.split()[0]); [print(p, m.version(p)) for p in ['colorednoise','neurodsp','nolitsa','numpy','scipy']]"""); ...
    runOut(rscriptExe + " -e ""cat(R.version.string, '\n'); for (p in c('longmemo','fracdiff','arfima','nonlinearTseries')) cat(p, as.character(packageVersion(p)), '\n')""")];
writelines(versions, fullfile(outDir, "versions.txt"));  disp(versions)

%% generators
[A, F, N] = ndgrid(alphas, [133 240], [1000 3000]);
cells = table(A(:), F(:), N(:), repmat(reps, numel(A), 1), (1:numel(A))' * 101, 'VariableNames', {'alpha', 'fs', 'N', 'reps', 'seed'});
cells.cell = compose("a%g_fs%g_N%g", cells.alpha, cells.fs, cells.N);
writetable(cells, fullfile(work, "manifest.csv"));
genDir = fullfile(work, "gen");  mkdir(genDir);
runChecked(pythonExe + " " + q(fullfile(here, "independentRefs_v001.py")) + " generate " + q(fullfile(work, "manifest.csv")) + " " + q(genDir));
runChecked(rscriptExe + " " + q(fullfile(here, "independentRefs_v001.R")) + " generate " + q(fullfile(work, "manifest.csv")) + " " + q(genDir));
generators = table();
for c = 1:height(cells)
    r = cells(c, :);
    stream = RandStream('twister', 'Seed', r.seed);
    sets = struct();
    sets.noiseXu = cell2mat(arrayfun(@(~) noiseXuSeeded(stream, r.N, r.alpha, r.fs, 0.99), 1:r.reps, 'UniformOutput', false));
    sets.noiseXu_Phi1 = cell2mat(arrayfun(@(~) noiseXuSeeded(stream, r.N, r.alpha, r.fs, 1), 1:r.reps, 'UniformOutput', false));
    sets.exactReference = exactRefSeries_v001(r.N, r.alpha, r.reps, Stream=stream);
    for f = dir(fullfile(genDir, "*__" + r.cell + ".csv"))'
        sets.(extractBefore(string(f.name), "__")) = readmatrix(fullfile(f.folder, f.name));
    end
    for name = string(fieldnames(sets))'
        X = sets.(name);
        est = NaN(1, size(X, 2));
        for j = 1:size(X, 2)
            try, est(j) = estimateWhittleAlpha(X(:, j), r.fs, band(1), band(2)); catch, end
        end
        generators = [generators; table(name, r.alpha, r.fs, r.N, size(X, 2), nnz(isnan(est)), median(est, 'omitnan') - r.alpha, std(est, 'omitnan'), ...
            'VariableNames', {'generator', 'alpha', 'fs', 'N', 'series', 'refused', 'medianBias', 'sd'})]; %#ok<AGROW>
    end
end
writetable(generators, fullfile(outDir, "generators.csv"));
disp(generators)

%% surrogate sources
srcDir = fullfile(work, "src");  mkdir(srcDir);
src = struct('id', {}, 'set', {}, 'alpha', {}, 'x', {}, 'fs', {});
stream = RandStream('twister', 'Seed', 20261222);
for a = alphas
    X = exactRefSeries_v001(3000, a, nSrc, Stream=stream);
    for j = 1:nSrc
        src(end + 1) = struct('id', sprintf("ref_a%g_%03d", a, j), 'set', "exact reference", 'alpha', a, 'x', X(:, j), 'fs', 133); %#ok<AGROW>
    end
end
if options.CookFolder ~= "" && options.HickmanFolder ~= ""
    sets = {loadTabletEllipses_v002("cook", options.CookFolder), loadTabletEllipses_v002("hickman", options.HickmanFolder)};
    names = ["Cook CTRL", "Hickman PLAC"];  tags = ["cook", "hickman"];
    for g = 1:2
        recs = sets{g};  if options.Smoke, recs = recs(1:min(6, end)); end
        for k = 1:numel(recs)
            xy = recs(k).xy - mean(recs(k).xy);  [~, ~, V] = svd(xy, 'econ');  xy = xy * V;
            try
                [~, content] = harmonicContent(xy, recs(k).fs, [], F0Band=[0.05 4]);
                resid = harmonicTemplate(xy, recs(k).fs, content.f0, 1);
            catch
                continue
            end
            for c = 1:2
                src(end + 1) = struct('id', sprintf("tab_%s_%03d_%d", tags(g), k, c), 'set', names(g), 'alpha', NaN, 'x', resid(:, c), 'fs', recs(k).fs); %#ok<AGROW>
            end
        end
    end
end
for s = src, writematrix(s.x, fullfile(srcDir, s.id + ".csv")); end
surDir = fullfile(work, "sur");  mkdir(surDir);
runChecked(pythonExe + " " + q(fullfile(here, "independentRefs_v001.py")) + " surrogate " + q(srcDir) + " " + q(surDir));
runChecked(rscriptExe + " " + q(fullfile(here, "independentRefs_v001.R")) + " surrogate " + q(srcDir) + " " + q(surDir));
ends = readtable(fullfile(surDir, "mismatch_ends.csv"), 'TextType', 'string');

%% surrogate scoring
methods = ["fftnoise", "nolitsa_ft", "nolitsa_iaaft", "nolitsa_mismatch_ft", "nonlinearTseries_fft", "shapeNoise"];
n = numel(src);  vals = NaN(n, numel(methods), 4);  made = false(n, numel(methods));
mismatch = NaN(n, 2);
for i = 1:n
    m = ends.source == src(i).id + ".csv";  mismatch(i, :) = [ends.i0(m), ends.i1(m)];
end
surFiles = surDir;
parfor i = 1:n
    warning('off', 'all');
    s = src(i);  fs = s.fs;  [b, a] = butter(2, 10 / (fs / 2));
    row = NaN(numel(methods), 4);  ok = false(1, numel(methods));
    for k = 1:numel(methods)
        ref = s.x;  sur = [];
        try
            switch methods(k)
                case "fftnoise"
                    rng(1e6 + i, 'twister');  sur = fftnoise(fft(ref), 1);
                case "nolitsa_mismatch_ft"
                    ref = s.x(mismatch(i, 1):mismatch(i, 2));  sur = readmatrix(fullfile(surFiles, methods(k), s.id + ".csv"));
                case "shapeNoise"
                    rng(2e6 + i, 'twister');  [sur, info] = shapeNoise(s.x, fs, [], AlphaBand=[1 20]);
                    if ~info.accepted, sur = []; end
                    ref = s.x(info.i0:info.i1);
                otherwise
                    sur = readmatrix(fullfile(surFiles, methods(k), s.id + ".csv"));
            end
        catch
            sur = [];
        end
        if isempty(sur) || any(isnan(sur)), continue, end
        try
            aRef = estimateWhittleAlpha(ref, fs, 1, 20);  aSur = estimateWhittleAlpha(sur(:), fs, 1, 20);
        catch
            continue
        end
        r = filtfilt(b, a, ref);  y = filtfilt(b, a, sur(:));
        row(k, :) = [aRef, aSur - aRef, std(diff(y)) / std(diff(r)), std(diff(y, 2)) / std(diff(r, 2))];
        ok(k) = true;
    end
    vals(i, :, :) = row;  made(i, :) = ok;
end
rows = table();
for k = 1:numel(methods)
    rows = [rows; table(repmat(methods(k), n, 1), string({src.id})', string([src.set])', [src.alpha]', made(:, k), vals(:, k, 1), vals(:, k, 2), vals(:, k, 3), vals(:, k, 4), ...
        'VariableNames', {'method', 'source', 'set', 'alpha', 'made', 'alphaSource', 'dAlpha', 'vel', 'acc'})]; %#ok<AGROW>
end
writetable(rows, fullfile(outDir, "surrogateRows.csv"));
surrogates = table();
key = rows.set + "|" + compose("%g", rows.alpha) + "|" + rows.method;   % compose gives "NaN", so tablet rows group too
[~, first] = unique(key, 'stable');
groups = rows(first, ["set", "alpha", "method"]);
for g = 1:height(groups)
    m = rows(key == key(first(g)), :);
    ok = m(m.made, :);
    surrogates = [surrogates; table(groups.set(g), groups.alpha(g), groups.method(g), height(m), height(ok), median(ok.dAlpha), mean(abs(ok.dAlpha) <= 0.3), ...
        median(ok.vel), median(ok.acc), mean(abs(ok.vel - 1) < 0.05), mean(abs(ok.acc - 1) < 0.05), ...
        'VariableNames', {'set', 'alpha', 'method', 'sources', 'made', 'medianDAlpha', 'within03', 'vel', 'acc', 'vel5pc', 'acc5pc'})]; %#ok<AGROW>
end
writetable(surrogates, fullfile(outDir, "surrogates.csv"));
disp(surrogates)
if ~options.Smoke
    checkExpected(generators, fullfile(here, "expected", "runIndependentReferences_v001_generators.csv"), ["series", "refused"], ["medianBias", "sd"], 0.02);
    checkExpected(surrogates, fullfile(here, "expected", "runIndependentReferences_v001_surrogates.csv"), ["sources", "made"], ...
        ["medianDAlpha", "within03", "vel5pc", "acc5pc"], 0.02);
end
end

function checkExpected(result, file, counts, values, tol)
% Counts must be equal; values within tol (or both NaN). A run with other package versions may differ: see versions.txt.
expected = readtable(file, 'TextType', 'string');
same = height(result) == height(expected) && isequal(result{:, counts}, expected{:, counts});
if same
    d = abs(result{:, values} - expected{:, values});
    same = all(d(:) <= tol | (isnan(result{:, values}(:)) & isnan(expected{:, values}(:))));
end
if ~same
    error('runIndependentReferences:differs', 'The result differs from %s.', file);
end
fprintf('Result equal to %s.\n', file);
end

function x = noiseXuSeeded(stream, N, alpha, fs, phi)
old = RandStream.setGlobalStream(stream);  restore = onCleanup(@() RandStream.setGlobalStream(old));
x = noiseXu(N, alpha, 1, fs, Phi=phi);
end

function s = q(p)
s = """" + string(p) + """";
end

function runChecked(cmd)
[status, out] = system(cmd);
fprintf('%s\n', strtrim(out));
if status ~= 0, error('runIndependentReferences:external', 'Command failed (%d): %s', status, cmd); end
end

function out = runOut(cmd)
[status, out] = system(cmd);
if status ~= 0, error('runIndependentReferences:external', 'Command failed (%d): %s\n%s', status, cmd, out); end
out = splitlines(strtrim(string(out)));
out = out(~startsWith(out, "Registered") & ~contains(out, "method") & ~contains(out, "as.zoo"));
end
