function summary = checkTemplateKnee_v001()
%CHECKTEMPLATEKNEE_V001 Does harmonicTemplate make checkSpectralKnee find a knee in noise that has none?
%   summary = checkTemplateKnee_v001()
%
%   Break-free power-law noise (noiseXu, Phi = 1) has no knee. Each series is passed to
%   checkSpectralKnee as it is, and again after harmonicTemplate has stripped a tracing frequency of
%   1 Hz (K = 1, defaults), as it would be for a recorded movement. The template removes power
%   around 1 Hz and below, which flattens the low end of the spectrum: the bend that
%   checkSpectralKnee tests for. Synthetic data only; fs 133 Hz, N 1000 and 3000, alpha 2 to 5,
%   200 series per cell, one seed per series.
%
%   summary  one row per N and alpha: the share of series called "strong" and "marginal", without
%            and with the template
%
%   Compared with expected/checkTemplateKnee_v001.csv; any difference in a share is an error. Uses
%   parallel workers if you have the Parallel Computing Toolbox.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'toolbox'));
fs = 133;  f0 = 1;  repeats = 200;
[N, alpha] = ndgrid([1000 3000], [2 3 4 5]);
cells = [N(:), alpha(:)];
verdicts = strings(size(cells, 1), repeats, 2);
for c = 1:size(cells, 1)
    v = strings(repeats, 2);
    parfor r = 1:repeats
        v(r, :) = oneSeries(cells(c, 1), cells(c, 2), fs, f0, 1e6 * c + r);
    end
    verdicts(c, :, :) = v;
end
share = @(c, k, word) mean(squeeze(verdicts(c, :, k)) == word);
summary = table();
for c = 1:size(cells, 1)
    summary = [summary; table(cells(c, 1), cells(c, 2), share(c, 1, "strong"), share(c, 1, "marginal"), share(c, 2, "strong"), share(c, 2, "marginal"), ...
        'VariableNames', {'N', 'alpha', 'strongRaw', 'marginalRaw', 'strongTemplate', 'marginalTemplate'})]; %#ok<AGROW>
end
disp(summary)
expected = readtable(fullfile(here, "expected", "checkTemplateKnee_v001.csv"));
if ~isequal(summary{:, :}, expected{:, :})
    error('checkTemplateKnee:differs', 'The result differs from expected/checkTemplateKnee_v001.csv.');
end
fprintf('Result equal to expected/checkTemplateKnee_v001.csv.\n');
end

function v = oneSeries(N, alpha, fs, f0, seed)
warning('off', 'all');                       % on this worker only
rng(seed, 'twister');
x = noiseXu(N, alpha, 1, fs, Phi=1);
v = ["", ""];
try
    r = checkSpectralKnee(x, fs);  v(1) = string(r.verdict);
catch failure
    v(1) = "error:" + failure.identifier;
end
try
    r = checkSpectralKnee(harmonicTemplate(x, fs, f0, 1), fs);  v(2) = string(r.verdict);
catch failure
    v(2) = "error:" + failure.identifier;
end
end
