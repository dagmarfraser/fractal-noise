function summary = checkTemplateAlpha()
%CHECKTEMPLATEALPHA How much does stripping a movement change the exponent of the noise under it?
%   summary = checkTemplateAlpha()
%
%   The record of the worked story in the README: a movement of 1.2 Hz with a second harmonic, on
%   break-free noise (noiseXu, alpha 3.5, SD 0.05, Phi = 1), 12.5 s at 240 Hz. The exponent over 1
%   to 20 Hz is estimated from the noise alone, and from what harmonicTemplate (K = 2, defaults)
%   leaves of the whole record. 200 series for each of three master seeds; every series has its own
%   random stream (tabletSmoothing/setCellStream).
%
%   summary  one row per master seed: the median and SD of the exponent of the noise alone and of
%            the residual, and the median of the difference within a series
%
%   Compared with expected/checkTemplateAlpha.csv; a difference above 0.001 is an error. Takes a few
%   seconds.
here = fileparts(mfilename("fullpath"));
originalPath = addpath(fullfile(here, "..", "toolbox"), fullfile(here, "tabletSmoothing"));
restorePath = onCleanup(@() path(originalPath));
fs = 240;
nSeries = 200;
time = (0:1/fs:12.5)';
movement = 2 * sin(2*pi*1.2*time) + 0.5 * sin(2*pi*2.4*time + 0.7);

summary = table();
for master = [20261222 20261223 20261224]
    alphaNoise = NaN(nSeries, 1);
    alphaResidual = NaN(nSeries, 1);
    for r = 1:nSeries
        [~, restoreStream] = setCellStream(master, "template alpha", 35, 1, 0, r); %#ok<ASGLU>
        noise = noiseXu(numel(time), 3.5, 0.05, fs, Phi=1);
        clear restoreStream
        residual = harmonicTemplate(movement + noise, fs, 1.2, 2);
        alphaNoise(r) = estimateWhittleAlpha(noise, fs, 1, 20, PeakCheck=false);
        alphaResidual(r) = estimateWhittleAlpha(residual, fs, 1, 20, PeakCheck=false);
    end
    summary = [summary; table(master, median(alphaNoise), std(alphaNoise), median(alphaResidual), ...
        std(alphaResidual), median(alphaResidual - alphaNoise), VariableNames=["master", ...
        "noiseMedian", "noiseSD", "residualMedian", "residualSD", "medianChange"])]; %#ok<AGROW>
end
disp(summary)

file = fullfile(here, "expected", "checkTemplateAlpha.csv");
expected = readtable(file);
if ~isequal(size(summary), size(expected)) || any(abs(summary{:, :} - expected{:, :}) > 0.001, "all")
    error("checkTemplateAlpha:differs", "The result differs from expected/checkTemplateAlpha.csv.");
end
fprintf("Result equal to expected/checkTemplateAlpha.csv.\n");
end
