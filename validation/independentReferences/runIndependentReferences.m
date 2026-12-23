function [generators, surrogates] = runIndependentReferences(pythonExe, rscriptExe, options)
%RUNINDEPENDENTREFERENCES Compare the toolbox with generators and surrogates written by others, in Python and R.
%   [generators, surrogates] = runIndependentReferences(pythonExe, rscriptExe)
%   [___] = runIndependentReferences(___, CookFolder=c, HickmanFolder=h, Masters=seeds, Smoke=true)
%
%   pythonExe   a Python with colorednoise, neurodsp and nolitsa (see README.md for versions)
%   rscriptExe  Rscript with longmemo, fracdiff, arfima and nonlinearTseries
%
%   GENERATORS. For alpha 2, 2.5, 3.5, 4.5, 5.5 and 6.5 (odd integers have no exact reference), fs 133
%   and 240 Hz, N 1000 and 3000, 200 series per cell: noiseXu (default Phi 0.99, and Phi 1), the exact
%   references (exactReference/exactRefSeries: Davies-Harte fGn, integrated), colorednoise, NeuroDSP
%   sim_powerlaw and, at alpha 2 and 2.5, sim_frac_brownian_motion (Python), and longmemo, fracdiff
%   and arfima, integrated (R). Each series is scored by estimateWhittleAlpha over 1-20 Hz.
%   generators: one row per master seed, generator and cell, with the median estimate minus the
%   nominal alpha, the SD, and the number of series the estimator refused.
%
%   SURROGATES. Sources: 50 exact references per alpha at fs 133, N 3000; with CookFolder and
%   HickmanFolder, also each axis of each public tablet recording (Cook et al. controls, Hickman et
%   al. placebo day), turned to its principal axes with the tracing frequency stripped
%   (stripPrincipalAxes), as in tabletSmoothing/checkRealAcceptance. Methods: fftnoise (bundled),
%   nolitsa ft and iaaft of the whole series and ft of the segment nolitsa's mismatch() picks
%   (Python), nonlinearTseries FFTsurrogate (R), and shapeNoise (AlphaBand [1 20]).
%   THE COMPARISON IS NOT LIKE FOR LIKE: the other five get one draw each, whatever it looks like.
%   shapeNoise draws up to 20 times and is scored only when it accepts a draw whose exponent is
%   within 0.3 of the segment's, so part of its accuracy is selection; read it with the column made.
%   The nearest like-for-like comparison is nolitsa_mismatch_ft, which also matches the ends.
%   Each surrogate is compared with what it was made from (the whole series, or the segment):
%   estimateWhittleAlpha over 1-20 Hz, and the SD of the first and second differences after a
%   zero-lag 10 Hz low-pass (velocity and acceleration noise), as in
%   tabletSmoothing/checkSurrogateDerivatives.
%   surrogates: one row per master seed, source set, alpha and method.
%
%   SEEDS. Everything is run once per master seed. Each generator and cell, each reference series and
%   each surrogate has its own random stream (tabletSmoothing/setCellStream); the Python and R
%   functions get a seed drawn from that stream. All of them are in the two manifests. The shapeNoise
%   surrogates of the tablet recordings are replicate 1 of checkRealAcceptance, so the number made is
%   the number accepted there.
%
%   Writes out_independentReferences (or _smoke) beside this file: generators.csv, surrogates.csv,
%   surrogateRows.csv, generatorManifest.csv, surrogateManifest.csv and versions.txt. Series go to a
%   temporary folder that is deleted at the end. Stops rather than overwrites. The full run (about 13
%   minutes with 10 workers) is compared with the two files in expected/: counts equal, other values
%   within 0.02. With Smoke=true: the first master seed, 4 series per cell, 3 sources per alpha, the
%   first 6 tablet recordings, and no comparison.
arguments
    pythonExe (1,1) string {mustBeFile}
    rscriptExe (1,1) string {mustBeFile}
    options.CookFolder (1,1) string = ""
    options.HickmanFolder (1,1) string = ""
    options.Masters (1,:) double {mustBeInteger, mustBeNonnegative} = [20261222 20261223 20261224]
    options.Smoke (1,1) logical = false
end
here = fileparts(mfilename('fullpath'));
toolbox = fullfile(here, '..', '..', 'toolbox');
originalPath = addpath(toolbox, fullfile(toolbox, 'external', 'fftnoise'), ...
    fullfile(here, '..', 'exactReference'), fullfile(here, '..', 'tabletSmoothing'));
restorePath = onCleanup(@() path(originalPath));

masters = options.Masters;
nSeries = 200;                               % per generator and cell
nReferences = 50;                            % surrogate sources per alpha
outFolder = fullfile(here, "out_independentReferences");
if options.Smoke
    masters = masters(1);
    nSeries = 4;
    nReferences = 3;
    outFolder = outFolder + "_smoke";
end
if isfolder(outFolder)
    error('runIndependentReferences:exists', 'Output folder exists; move or delete it first: %s', outFolder);
end
checkFolders(options.CookFolder, options.HickmanFolder);
workFolder = string(tempname);
mkdir(workFolder);
removeWork = onCleanup(@() rmdir(workFolder, 's'));
writeVersions(pythonExe, rscriptExe, fullfile(workFolder, "versions.txt"));

% Both external scripts take the same three arguments: mode, input, output folder
runExternal = @(mode, input, output) runBoth(pythonExe, rscriptExe, here, mode, input, output);

recordings = tabletSources(options.CookFolder, options.HickmanFolder, options.Smoke);
generators = table();
generatorManifest = table();
rows = table();
surrogateManifest = table();
for master = masters
    folder = fullfile(workFolder, string(master));
    mkdir(folder);
    [scores, manifest] = compareGenerators(master, nSeries, folder, runExternal);
    generators = [generators; scores]; %#ok<AGROW>
    generatorManifest = [generatorManifest; manifest]; %#ok<AGROW>

    sources = [referenceSources(master, nReferences), recordings];
    [scores, manifest] = compareSurrogates(master, sources, folder, runExternal);
    rows = [rows; scores]; %#ok<AGROW>
    surrogateManifest = [surrogateManifest; manifest]; %#ok<AGROW>
end
surrogates = summariseSurrogates(rows);
disp(generators)
disp(surrogates)

% Made only now, so a run that failed on the way leaves nothing that blocks the next one
mkdir(outFolder);
copyfile(fullfile(workFolder, "versions.txt"), outFolder);
writetable(generators, fullfile(outFolder, "generators.csv"));
writetable(generatorManifest, fullfile(outFolder, "generatorManifest.csv"));
writetable(surrogates, fullfile(outFolder, "surrogates.csv"));
writetable(rows, fullfile(outFolder, "surrogateRows.csv"));
writetable(surrogateManifest, fullfile(outFolder, "surrogateManifest.csv"));

if ~options.Smoke
    hasTablets = options.CookFolder ~= "";
    checkExpected(generators, fullfile(here, "expected", "runIndependentReferences_generators.csv"), ...
        ["master", "generator", "alpha", "fs", "N", "series", "refused"], ["medianBias", "sd"], 0.02, hasTablets);
    checkExpected(surrogates, fullfile(here, "expected", "runIndependentReferences_surrogates.csv"), ...
        ["master", "set", "alpha", "method", "sources", "made"], ...
        ["medianDAlpha", "within03", "vel", "acc", "vel5pc", "acc5pc"], 0.02, hasTablets);
end
end

function checkFolders(cookFolder, hickmanFolder)
% Both data folders or neither
if (cookFolder == "") ~= (hickmanFolder == "")
    error('runIndependentReferences:oneFolder', 'Give both CookFolder and HickmanFolder, or neither.');
end
end

function [scores, manifest] = compareGenerators(master, nSeries, folder, runExternal)
% One row per generator and cell in both outputs
manifest = generatorCells(master, nSeries);
manifestFile = fullfile(folder, "generators.csv");
writetable(manifest, manifestFile);
seriesFolder = fullfile(folder, "generated");
mkdir(seriesFolder);
runExternal("generate", manifestFile, seriesFolder);

scores = table();
for i = 1:height(manifest)
    job = manifest(i, :);
    if job.language == "MATLAB"
        X = generateHere(job);
    else
        X = readmatrix(fullfile(seriesFolder, job.file));
    end
    alphas = NaN(1, job.series);
    problems = strings(1, job.series);
    for j = 1:job.series
        [alphas(j), problems(j)] = whittleOrNaN(X(:, j), job.fs);
    end
    scores = [scores; job(1, ["master", "generator", "alpha", "fs", "N", "series"]), ...
        table(nnz(isnan(alphas)), median(alphas, 'omitnan') - job.alpha, std(alphas, 'omitnan'), ...
        strjoin(unique(problems(problems ~= "")), "; "), ...
        'VariableNames', {'refused', 'medianBias', 'sd', 'problem'})]; %#ok<AGROW>
end
end

function manifest = generatorCells(master, nSeries)
% Every generator at every alpha, sampling rate and length, with its substream and its seed.
% The number of a generator is part of its substream: add new ones at the end.
names = ["noiseXu", "noiseXu_Phi1", "exactReference", "colorednoise", "neurodsp_powerlaw", ...
    "neurodsp_fbm", "longmemo_fgn", "fracdiff", "arfima"];
languages = ["MATLAB", "MATLAB", "MATLAB", "Python", "Python", "Python", "R", "R", "R"];
manifest = table();
for N = [1000 3000]
    for fs = [133 240]
        for alpha = [2 2.5 3.5 4.5 5.5 6.5]
            for g = 1:numel(names)
                if names(g) == "neurodsp_fbm" && alpha >= 3
                    continue                 % outside the range of this generator
                end
                item = g + 50 * (N == 3000);
                [substream, seed] = drawSeed(master, "generator", 10 * alpha, fs, item);
                file = sprintf("%s_a%g_fs%g_N%g.csv", names(g), alpha, fs, N);
                manifest = [manifest; table(master, names(g), languages(g), alpha, fs, N, nSeries, item, ...
                    substream, seed, file, 'VariableNames', {'master', 'generator', 'language', 'alpha', ...
                    'fs', 'N', 'series', 'item', 'substream', 'seed', 'file'})]; %#ok<AGROW>
            end
        end
    end
end
end

function X = generateHere(job)
% The MATLAB generators draw straight from the stream of the cell; the seed in the manifest is not used
[~, restoreStream] = setCellStream(job.master, "generator", 10 * job.alpha, job.fs, job.item, 0); %#ok<ASGLU>
X = NaN(job.N, job.series);
switch job.generator
    case "noiseXu"
        for j = 1:job.series
            X(:, j) = noiseXu(job.N, job.alpha, 1, job.fs);
        end
    case "noiseXu_Phi1"
        for j = 1:job.series
            X(:, j) = noiseXu(job.N, job.alpha, 1, job.fs, Phi=1);
        end
    case "exactReference"
        X = exactRefSeries(job.N, job.alpha, job.series);
    otherwise
        error('runIndependentReferences:generator', 'Unknown MATLAB generator: %s', job.generator);
end
end

function sources = referenceSources(master, nReferences)
% Exact references to make surrogates of
sources = emptySources();
for alpha = [2 2.5 3.5 4.5 5.5 6.5]
    for j = 1:nReferences
        [~, restoreStream] = setCellStream(master, "exact reference", 10 * alpha, j, 0, 0); %#ok<ASGLU>
        x = exactRefSeries(3000, alpha, 1);
        clear restoreStream
        sources(end + 1) = struct('set', "exact reference", 'person', string(sprintf("S%03d", 10 * alpha)), ...
            'recording', j, 'axis', 1, 'alpha', alpha, 'x', x, 'fs', 133); %#ok<AGROW>
    end
end
end

function sources = tabletSources(cookFolder, hickmanFolder, isSmoke)
% Both axes of every public recording, or none without the two folders
sources = emptySources();
if cookFolder == ""
    return
end
recordings = loadNumberedRecordings(cookFolder, hickmanFolder);
if isSmoke
    recordings = recordings(1:6);
end
for recording = recordings
    resid = stripPrincipalAxes(recording.xy, recording.fs);
    for axisNumber = 1:2
        sources(end + 1) = struct('set', recording.dataset, 'person', string(recording.person), ...
            'recording', recording.recording, 'axis', axisNumber, 'alpha', NaN, ...
            'x', resid(:, axisNumber), 'fs', recording.fs); %#ok<AGROW>
    end
end
end

function sources = emptySources()
sources = struct('set', {}, 'person', {}, 'recording', {}, 'axis', {}, 'alpha', {}, 'x', {}, 'fs', {});
end

function [rows, manifest] = compareSurrogates(master, sources, folder, runExternal)
% rows: one per method and source; manifest: one per source
manifest = surrogateSeeds(master, sources);
sourceFolder = fullfile(folder, "sources");
mkdir(sourceFolder);
for i = 1:numel(sources)
    writematrix(sources(i).x, fullfile(sourceFolder, manifest.file(i)));
end
writetable(manifest, fullfile(sourceFolder, "manifest.csv"));
surrogateFolder = fullfile(folder, "surrogates");
mkdir(surrogateFolder);
runExternal("surrogate", fullfile(sourceFolder, "manifest.csv"), surrogateFolder);
segments = readtable(fullfile(surrogateFolder, "mismatch_ends.csv"), 'TextType', 'string');
if ~isequal(segments.source, manifest.file)
    error('runIndependentReferences:order', 'mismatch_ends.csv does not list the sources in order.');
end

rows = cell(numel(sources), 1);
parfor i = 1:numel(sources)
    segment = [segments.i0(i), segments.i1(i)];
    rows{i} = scoreSource(master, sources(i), segment, surrogateFolder, manifest.file(i));
end
rows = vertcat(rows{:});
end

function manifest = surrogateSeeds(master, sources)
manifest = table();
for i = 1:numel(sources)
    s = sources(i);
    [pythonSubstream, pythonSeed] = drawSeed(master, s.set, s.person, s.recording, 30 + s.axis);
    [rSubstream, rSeed] = drawSeed(master, s.set, s.person, s.recording, 40 + s.axis);
    file = string(sprintf("%04d.csv", i));
    manifest = [manifest; table(master, file, s.set, s.person, s.recording, s.axis, s.alpha, ...
        pythonSubstream, pythonSeed, rSubstream, rSeed, 'VariableNames', {'master', 'file', 'set', ...
        'person', 'recording', 'axis', 'alpha', 'pythonSubstream', 'pythonSeed', 'rSubstream', ...
        'rSeed'})]; %#ok<AGROW>
end
end

function [substream, seed] = drawSeed(master, set, person, recording, item)
% A seed for a language that cannot use MATLAB's stream, drawn from the stream of the cell
[substream, restoreStream] = setCellStream(master, set, person, recording, item, 0); %#ok<ASGLU>
seed = randi(2 ^ 31 - 1);
end

function rows = scoreSource(master, source, segment, surrogateFolder, file)
% Every method on one source: one row per method
state = warning('off', 'all');
restoreWarnings = onCleanup(@() warning(state));
methods = ["fftnoise", "nolitsa_ft", "nolitsa_iaaft", "nolitsa_mismatch_ft", ...
    "nonlinearTseries_fft", "shapeNoise"];
rows = table();
for method = methods
    original = source.x;                     % what the surrogate was made from
    problem = "";
    switch method
        case "fftnoise"
            [~, restoreStream] = setCellStream(master, source.set, source.person, source.recording, ...
                20 + source.axis, 0); %#ok<ASGLU>
            surrogate = fftnoise(fft(source.x), 1);
            clear restoreStream
        case "shapeNoise"
            [surrogate, original, problem] = shapeNoiseOrEmpty(master, source);
        case "nolitsa_mismatch_ft"
            original = source.x(segment(1):segment(2));
            surrogate = readmatrix(fullfile(surrogateFolder, method, file));
        otherwise
            surrogate = readmatrix(fullfile(surrogateFolder, method, file));
    end
    scores = compareWithOriginal(surrogate(:), original, source.fs, problem);
    rows = [rows; table(master, method, source.set, source.person, source.recording, source.axis, ...
        source.alpha, 'VariableNames', {'master', 'method', 'set', 'person', 'recording', 'axis', ...
        'alpha'}), scores]; %#ok<AGROW>
end
end

function [surrogate, original, problem] = shapeNoiseOrEmpty(master, source)
% Replicate 1, the same draw as in checkRealAcceptance. Empty when shapeNoise makes no surrogate.
[~, restoreStream] = setCellStream(master, source.set, source.person, source.recording, source.axis, 1); %#ok<ASGLU>
surrogate = [];
original = [];
problem = "shapeNoise:noAcceptedDraw";
try
    [candidate, info] = shapeNoise(source.x, source.fs, [], AlphaBand=[1 20]);
catch failure
    problem = refusalId(failure);            % anything but a documented refusal stops the run
    return
end
if info.accepted
    problem = "";
    surrogate = candidate;
    original = source.x(info.i0:info.i1);
end
end

function scores = compareWithOriginal(surrogate, original, fs, problem)
% made is false when there is no surrogate, or when the estimator refuses it or its original; problem
% then holds the error id
scores = table(false, NaN, NaN, NaN, NaN, problem, ...
    'VariableNames', {'made', 'alphaSource', 'dAlpha', 'vel', 'acc', 'problem'});
if isempty(surrogate)
    return
end
[alphaOriginal, problemOriginal] = whittleOrNaN(original, fs);
[alphaSurrogate, problemSurrogate] = whittleOrNaN(surrogate, fs);
if isnan(alphaOriginal) || isnan(alphaSurrogate)
    problems = [problemOriginal, problemSurrogate];
    scores.problem = strjoin(unique(problems(problems ~= "")), "; ");
    return
end
[b, a] = butter(2, 10 / (fs / 2));
smoothOriginal = filtfilt(b, a, original);
smoothSurrogate = filtfilt(b, a, surrogate);
scores.made = true;
scores.alphaSource = alphaOriginal;
scores.dAlpha = alphaSurrogate - alphaOriginal;
scores.vel = std(diff(smoothSurrogate)) / std(diff(smoothOriginal));
scores.acc = std(diff(smoothSurrogate, 2)) / std(diff(smoothOriginal, 2));
end

function [alpha, problem] = whittleOrNaN(x, fs)
problem = "";
try
    alpha = estimateWhittleAlpha(x, fs, 1, 20);
catch failure
    alpha = NaN;
    problem = refusalId(failure);            % anything but a documented refusal stops the run
end
end

function surrogates = summariseSurrogates(rows)
% One row per master, source set, alpha and method
key = compose("%d", rows.master) + "|" + rows.set + "|" + compose("%g", rows.alpha) + "|" + rows.method;
surrogates = table();
for k = unique(key, 'stable')'
    group = rows(key == k, :);
    made = group(group.made, :);
    surrogates = [surrogates; group(1, ["master", "set", "alpha", "method"]), ...
        table(height(group), height(made), median(made.dAlpha), mean(abs(made.dAlpha) <= 0.3), ...
        median(made.vel), median(made.acc), mean(abs(made.vel - 1) < 0.05), mean(abs(made.acc - 1) < 0.05), ...
        'VariableNames', {'sources', 'made', 'medianDAlpha', 'within03', 'vel', 'acc', 'vel5pc', ...
        'acc5pc'})]; %#ok<AGROW>
end
end

function checkExpected(result, file, labels, values, tolerance, hasTablets)
% Labels and counts must be equal; values within the tolerance, or both NaN. Other package versions
% may differ. Without the tablet recordings only the synthetic rows are compared.
expected = readtable(file, 'TextType', 'string');
if ~hasTablets && ismember("set", labels)
    expected = expected(expected.set == "exact reference", :);
    fprintf('No tablet recordings given: only the synthetic rows are compared.\n');
end
isSame = height(result) == height(expected) && all(arrayfun(@(name) ...
    isequaln(result.(name), expected.(name)), labels));
if isSame
    found = result{:, values};
    wanted = expected{:, values};
    isSame = all(abs(found - wanted) <= tolerance | (isnan(found) & isnan(wanted)), 'all');
end
if ~isSame
    error('runIndependentReferences:differs', 'The result differs from %s.', file);
end
fprintf('Result equal to %s.\n', file);
end

function writeVersions(pythonExe, rscriptExe, file)
pythonCode = "import sys, importlib.metadata as m; print('python', sys.version.split()[0]); " + ...
    "[print(p, m.version(p)) for p in ['colorednoise', 'neurodsp', 'nolitsa', 'numpy', 'scipy']]";
rCode = "cat(R.version.string, '\n'); for (p in c('longmemo', 'fracdiff', 'arfima', 'nonlinearTseries')) " + ...
    "cat(p, as.character(packageVersion(p)), '\n')";
versions = [string(version); runOut(pythonExe + " -c " + q(pythonCode)); runOut(rscriptExe + " -e " + q(rCode))];
writelines(versions, file);
disp(versions)
end

function runBoth(pythonExe, rscriptExe, here, mode, input, output)
settings = " " + mode + " " + q(input) + " " + q(output);
runChecked(pythonExe + " " + q(fullfile(here, "independentRefs.py")) + settings);
runChecked(rscriptExe + " " + q(fullfile(here, "independentRefs.R")) + settings);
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
