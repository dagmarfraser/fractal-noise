function summary = checkShortSeries(outputFolder, options)
%CHECKSHORTSERIES How far can estimateWhittleAlpha be trusted on series of 100 to 500 samples?
%   summary = checkShortSeries()                       % results go to out_checkShortSeries/
%   summary = checkShortSeries(outputFolder, Replicates=[1000 250 250])
%
%   estimateWhittleAlpha chooses its differencing order k from a DFA, which has few box sizes on a
%   short series. This measures, on exact references of known exponent (exactRefSeries), the error
%   of the DFA exponent, how often k is the right one, floor((alpha + 1)/2), and the error of the
%   final estimate, once with k from the DFA and once with the right k given.
%
%   Series lengths 100 to 500, alpha -0.5 to 5.5, fs 120 Hz, band 1-20 Hz. The estimator refuses
%   fewer than 120 samples, so a temporary copy with that limit lowered to 100 is used. Each series
%   has its own random stream (threefry4x64_20), set by the length, the alpha and the repeat; three
%   master seeds.
%
%   Writes summary.csv (one row per length, alpha and master seed) and manifest.csv. Takes a few
%   minutes with 10 workers.
arguments
    outputFolder (1, 1) string = fullfile(fileparts(mfilename("fullpath")), "out_checkShortSeries")
    options.Replicates (1, 3) double {mustBeInteger, mustBePositive} = [1000 250 250]
end
if isfolder(outputFolder)
    error("checkShortSeries:exists", "%s exists; move or delete it first.", outputFolder);
end
here = fileparts(mfilename("fullpath"));
originalPath = addpath(fullfile(here, "exactReference"));
restorePath = onCleanup(@() path(originalPath));

masters = [20261222 20261223 20261224];
lengths = [100 105 109 110 115 119 120 125 130 140 150 175 200 250 300 400 500];
alphas = [-0.5 0 0.5 1.5 2 2.5 3.5 4.5 5.5];
fs = 120;
band = [1 20];
copyFolder = makeUnlimitedCopy(here);
removeCopy = onCleanup(@() rmdir(copyFolder, "s"));
addpath(copyFolder);
if ~isempty(gcp("nocreate"))
    parfevalOnAll(@addpath, 0, copyFolder);
end

[a, n, m] = ndgrid(1:numel(alphas), 1:numel(lengths), 1:numel(masters));
nCells = numel(a);
rows = cell(nCells, 1);
parfor c = 1:nCells
    rows{c} = oneCell(lengths(n(c)), alphas(a(c)), masters(m(c)), n(c) * 100 + a(c), ...
        options.Replicates(m(c)), fs, band);
end
summary = vertcat(rows{:});
mkdir(outputFolder);
writetable(summary, fullfile(outputFolder, "summary.csv"));
manifest = summary(:, ["master", "N", "alpha", "cell", "nSeries"]);
manifest.firstSubstream = manifest.cell * 1e5 + 1;
writetable(manifest, fullfile(outputFolder, "manifest.csv"));
end

function row = oneCell(N, alpha, master, cell, nSeries, fs, band)
%ONECELL All series of one length, alpha and master seed.
addpath(fullfile(fileparts(mfilename("fullpath")), "exactReference"));
previousWarnings = warning("off", "MATLAB:polyfit:PolyNotUnique");
restoreWarnings = onCleanup(@() warning(previousWarnings));
rightK = floor((alpha + 1) / 2);
dfa = NaN(nSeries, 1);
chosenK = NaN(nSeries, 1);
estimate = NaN(nSeries, 1);
estimateRightK = NaN(nSeries, 1);
for r = 1:nSeries
    stream = RandStream("threefry4x64_20", "Seed", master);
    stream.Substream = cell * 1e5 + r;
    x = exactRefSeries(N, alpha, 1, Stream=stream);
    [estimate(r), chosenK(r), dfa(r)] = tryEstimate(x, fs, band, []);
    estimateRightK(r) = tryEstimate(x, fs, band, rightK);
end
rootMeanSquare = @(v) sqrt(mean(v .^ 2, "omitnan"));
row = table(master, N, alpha, cell, nSeries, rightK, median(dfa) - alpha, std(dfa), ...
    100 * mean(chosenK == rightK), 100 * mean(chosenK < rightK), nnz(isnan(estimate)), ...
    median(estimate, "omitnan") - alpha, std(estimate, "omitnan"), rootMeanSquare(estimate - alpha), ...
    rootMeanSquare(estimateRightK - alpha), VariableNames=["master", "N", "alpha", "cell", ...
    "nSeries", "rightK", "biasDFA", "sdDFA", "rightKPercent", "tooLowKPercent", "nFailed", "bias", ...
    "sd", "rmse", "rmseRightK"]);
end

function [alphaEst, chosenK, alphaDFA] = tryEstimate(x, fs, band, k)
%TRYESTIMATE One estimate; NaN when the estimator stops with an error.
alphaEst = NaN;
chosenK = NaN;
alphaDFA = NaN;
try
    [alphaEst, chosenK, info] = estimateWhittleUnlimited(x, fs, band(1), band(2), K=k, PeakCheck=false);
    alphaDFA = info.alphaDFA;
catch cause
    if cause.identifier ~= "estimateWhittleAlpha:bound"
        rethrow(cause);
    end
end
end

function folder = makeUnlimitedCopy(here)
%MAKEUNLIMITEDCOPY The estimator under another name, accepting 100 samples instead of 120.
source = string(fileread(fullfile(here, "..", "toolbox", "estimateWhittleAlpha.m")));
if count(source, "if N < 120") ~= 1
    error("checkShortSeries:source", "The length limit in estimateWhittleAlpha.m has changed.");
end
source = replace(source, "if N < 120", "if N < 100");
source = replace(source, "= estimateWhittleAlpha(x, fs, fLow, fHigh, options)", ...
    "= estimateWhittleUnlimited(x, fs, fLow, fHigh, options)");
folder = string(tempname);
mkdir(folder);
writelines(source, fullfile(folder, "estimateWhittleUnlimited.m"));
end
