function summary = checkTemplateKnee()
%CHECKTEMPLATEKNEE Does harmonicTemplate make checkSpectralKnee find a knee in noise that has none?
%   summary = checkTemplateKnee()
%
%   Break-free power-law noise (noiseXu, Phi = 1) has no knee. Each series is passed to
%   checkSpectralKnee as it is, and again after harmonicTemplate has stripped a tracing frequency of
%   1 Hz (K = 1, defaults), as it would be for a recorded movement. The template removes power
%   around 1 Hz and below, which flattens the low end of the spectrum: the bend that
%   checkSpectralKnee tests for. Synthetic data only; fs 133 Hz, N 1000 and 3000, alpha 2 to 5,
%   200 series per cell for each of three master seeds; every series has its own random stream
%   (tabletSmoothing/setCellStream).
%
%   summary  one row per master seed, N and alpha: the share of series called "strong" and "marginal", without
%            and with the template
%
%   Compared with expected/checkTemplateKnee.csv; any difference in a share is an error. Uses
%   parallel workers if you have the Parallel Computing Toolbox.
here = fileparts(mfilename('fullpath'));
originalPath = addpath(fullfile(here, '..', 'toolbox'), fullfile(here, 'tabletSmoothing'));
restorePath = onCleanup(@() path(originalPath));
fs = 133;
f0 = 1;
repeats = 200;
[N, alpha, master] = ndgrid([1000 3000], [2 3 4 5], [20261222 20261223 20261224]);
cells = [N(:), alpha(:), master(:)];
verdicts = strings(size(cells, 1), repeats, 2);
for c = 1:size(cells, 1)
    v = strings(repeats, 2);
    parfor r = 1:repeats
        v(r, :) = oneSeries(cells(c, 1), cells(c, 2), fs, f0, cells(c, 3), r);
    end
    verdicts(c, :, :) = v;
end
share = @(c, k, word) mean(squeeze(verdicts(c, :, k)) == word);
summary = table();
for c = 1:size(cells, 1)
    summary = [summary; table(cells(c, 3), cells(c, 1), cells(c, 2), share(c, 1, "strong"), share(c, 1, "marginal"), share(c, 2, "strong"), share(c, 2, "marginal"), ...
        'VariableNames', {'master', 'N', 'alpha', 'strongRaw', 'marginalRaw', 'strongTemplate', 'marginalTemplate'})]; %#ok<AGROW>
end
disp(summary)
expected = readtable(fullfile(here, "expected", "checkTemplateKnee.csv"));
if ~isequal(summary{:, :}, expected{:, :})
    error('checkTemplateKnee:differs', 'The result differs from expected/checkTemplateKnee.csv.');
end
fprintf('Result equal to expected/checkTemplateKnee.csv.\n');
end

function v = oneSeries(N, alpha, fs, f0, master, replicate)
state = warning('off', 'all');
restoreWarnings = onCleanup(@() warning(state));
[~, restoreStream] = setCellStream(master, "template knee", 10 * alpha, N / 1000, 0, replicate); %#ok<ASGLU>
x = noiseXu(N, alpha, 1, fs, Phi=1);
v = [string(checkSpectralKnee(x, fs).verdict), ...
    string(checkSpectralKnee(harmonicTemplate(x, fs, f0, 1), fs).verdict)];
end
