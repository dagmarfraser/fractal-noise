function [spectra, summary] = plotTabletSpectra(cookFolder, hickmanFolder, pngFile, master)
%PLOTTABLETSPECTRA Noise spectra of two tablet datasets, recorded and surrogate.
%   [spectra, summary] = plotTabletSpectra(cookFolder, hickmanFolder, pngFile)
%   [___] = plotTabletSpectra(___, master)
%
%   Whole recordings, K = 1. For every recording that shapeNoiseWrapper accepts on both axes, takes
%   the periodogram of the noise segment the surrogate was built from and of the surrogate itself,
%   averages each in narrow bins (4% either side) and over both axes (mean of log10), then takes
%   the median within each person. Lines: median over people; band: the middle half of people.
%   Dashed lines: fs/6 and fs/3, the zeros of a 6-sample moving average.
%
%   The surrogate has the spectrum of its source segment by construction, so the agreement shows
%   what the method does and is not evidence about the data. summary.maxLog10Gap is the largest
%   difference in any single bin above 1 Hz.
%
%   One surrogate per recording: replicate 1 of checkSurrogateDerivatives with K = 1 and the same
%   master seed (default 20261222), so the number of recordings in the figure is that replicate's.
%   checkSurrogateDerivatives gives the spread of that number over replicates and seeds.
arguments
    cookFolder (1,1) string {mustBeFolder}
    hickmanFolder (1,1) string {mustBeFolder}
    pngFile (1,1) string
    master (1,1) double {mustBeInteger, mustBeNonnegative} = 20261222
end
here = fileparts(mfilename('fullpath'));
originalPath = addpath(here, fullfile(here, '..', '..', 'toolbox'));
restorePath = onCleanup(@() path(originalPath));

recordings = loadNumberedRecordings(cookFolder, hickmanFolder);
dataset = [recordings.dataset]';
centres = logspace(log10(1.1), log10(62), 80);

n = numel(recordings);
recorded = NaN(n, 80);
surrogate = NaN(n, 80);
gap = NaN(n, 1);
problem = strings(n, 1);
parfor j = 1:n
    warning('off', 'all');                  % workers only: the wrapper warns for each rejected axis
    [~, restoreStream] = setCellStream(master, recordings(j).dataset, recordings(j).person, ...
        recordings(j).recording, 11, 1); %#ok<ASGLU> the stream lasts as long as this variable
    try
        [recorded(j, :), surrogate(j, :), gap(j)] = spectraOf(recordings(j), centres);
    catch err
        problem(j) = string(err.identifier);
    end
    restoreStream = [];
end
accepted = ~isnan(gap);

person = [recordings.person]';
spectra = table(centres', 'VariableNames', "f");
summary = table();
for d = unique(dataset, 'stable')'
    mine = dataset == d & accepted;
    R = byPerson(recorded(mine, :), person(mine));
    U = byPerson(surrogate(mine, :), person(mine));
    v = replace(d, " ", "");
    spectra.(v + "_recorded") = median(R, 1, 'omitnan')';
    spectra.(v + "_q25") = quantile(R, 0.25, 1)';
    spectra.(v + "_q75") = quantile(R, 0.75, 1)';
    spectra.(v + "_surrogate") = median(U, 1, 'omitnan')';
    summary = [summary; table(d, nnz(dataset == d), nnz(mine), numel(unique(person(mine))), max(gap(mine)), ...
        'VariableNames', {'dataset', 'recordings', 'accepted', 'people', 'maxLog10Gap'})]; %#ok<AGROW>
end
disp(summary)
if any(problem ~= "")
    fprintf('Recordings stopped by an error, counted as not accepted:\n');
    disp(groupcounts(table(dataset(problem ~= ""), problem(problem ~= ""), 'VariableNames', {'dataset', 'error'}), {'dataset', 'error'}))
end
draw(spectra, summary, pngFile);
end

function [recorded, surrogate, gap] = spectraOf(record, centres)
recorded = NaN(1, numel(centres));
surrogate = recorded;
gap = NaN;
[~, content] = harmonicContent(record.xy, record.fs, [], F0Band=[0.05 4]);
[s, info] = shapeNoiseWrapper(record.xy, record.fs, F0=content.f0, K=1, AlphaBand=[1 20]);
if ~all(info.shape.accepted) || any(isnan(s), 'all')
    return
end
R = NaN(2, numel(centres));
U = R;
gaps = NaN(2, 1);
for axis = 1:2
    source = info.residual(info.shape.i0(axis):info.shape.i1(axis), axis);
    [R(axis, :), I1, use] = binned(source, record.fs, centres);
    [U(axis, :), I2] = binned(s(1:numel(source), axis), record.fs, centres);
    gaps(axis) = max(abs(log10(I1(use) ./ I2(use))));
end
recorded = mean(R);
surrogate = mean(U);
gap = max(gaps);
end

function [y, I, use] = binned(r, fs, centres)
n = numel(r);
X = fft(r - mean(r));
f = (1:floor((n - 1) / 2))' * fs / n;
I = 2 * abs(X(2:numel(f) + 1)) .^ 2 / (fs * n);
use = f >= 1;
y = NaN(1, numel(centres));
for b = 1:numel(centres)
    in = f >= centres(b) / 1.04 & f < centres(b) * 1.04;
    if any(in)
        y(b) = log10(mean(I(in)));
    end
end
end

function M = byPerson(V, person)
people = unique(person);
M = NaN(numel(people), size(V, 2));
for i = 1:numel(people)
    M(i, :) = median(V(person == people(i), :), 1, 'omitnan');
end
end

function draw(spectra, summary, pngFile)
ink = [25 25 25] / 255;
grey = [102 102 102] / 255;
blue = [37 125 224] / 255;
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [1 1 900 420]);
closeFigure = onCleanup(@() close(fig));
layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for i = 1:height(summary)
    ax = nexttile(layout);
    hold(ax, 'on');
    v = replace(summary.dataset(i), " ", "");
    f = spectra.f;
    low = spectra.(v + "_q25");
    high = spectra.(v + "_q75");
    ok = ~isnan(low);
    for zero = 133 ./ [6 3]
        plot(ax, [zero zero], [1e-9 1e3], '--', 'Color', grey, 'LineWidth', 1.2, 'HandleVisibility', 'off');
        text(ax, zero / 1.04, 1.5e2, sprintf('%.1f Hz', zero), 'Color', grey, 'HorizontalAlignment', 'right', 'FontSize', 10);
    end
    fill(ax, [f(ok); flipud(f(ok))], 10 .^ [low(ok); flipud(high(ok))], ink, 'FaceAlpha', 0.12, 'EdgeColor', 'none', 'DisplayName', 'Recorded, middle half of people');
    plot(ax, f, 10 .^ spectra.(v + "_recorded"), '-', 'Color', ink, 'LineWidth', 2, 'DisplayName', 'Recorded noise, median');
    k = 1:4:numel(f);
    plot(ax, f(k), 10 .^ spectra.(v + "_surrogate")(k), 'o', 'Color', 'w', 'MarkerFaceColor', blue, 'MarkerSize', 7, 'DisplayName', 'Surrogate from shapeNoiseWrapper, median');
    set(ax, 'XScale', 'log', 'YScale', 'log', 'XTick', [1 2 5 10 20 50], 'YTick', 10 .^ (-8:2:2), 'XMinorTick', 'off', 'YMinorTick', 'off', ...
        'FontSize', 11, 'XColor', grey, 'YColor', grey, 'Box', 'off', 'GridAlpha', 0.12);
    grid(ax, 'on');
    ax.XMinorGrid = 'off';
    ax.YMinorGrid = 'off';
    xlim(ax, [1 66]);
    ylim(ax, [1e-8 5e2]);
    title(ax, sprintf('%s (%d people, %d records)', summary.dataset(i), summary.people(i), summary.accepted(i)), 'FontWeight', 'normal', 'Color', ink);
    if i == 1
        ylabel(ax, 'Noise power (mm^2/Hz)', 'Color', ink);
    end
end
xlabel(layout, 'Frequency (Hz)', 'Color', ink, 'FontSize', 11);
key = legend(ax, 'Orientation', 'horizontal', 'Box', 'off', 'TextColor', ink, 'FontSize', 10);
key.Layout.Tile = 'south';
exportgraphics(fig, pngFile, 'Resolution', 200);
end
