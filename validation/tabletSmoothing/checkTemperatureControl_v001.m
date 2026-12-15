function results = checkTemperatureControl_v001(pngFile)
%CHECKTEMPERATURECONTROL_V001 A control with no pen and no tablet: monthly Central England Temperature.
%   results = checkTemperatureControl_v001()
%   results = checkTemperatureControl_v001(pngFile)      also draws the spectrum
%
%   Runs the filter comparison of compareTabletFilters_v001 on the HadCET series bundled with the
%   toolbox. A monthly mean averages the days inside one month and never mixes months, so there is
%   no 6-sample average to find. As a positive control the same series is then smoothed with each
%   filter on purpose.
%
%   The fit works in samples, so the series is given the tablets' nominal rate of 133 Hz: 22.2 and
%   44.3 Hz then stand for periods of 6 and 3 months. These are also harmonics 2 and 4 of the
%   annual cycle, so the way that cycle is removed matters:
%     anomalies   the mean of each calendar month is subtracted. It touches single frequencies only.
%     template K  harmonicTemplate with K harmonics of the annual cycle and the default window of
%                 4 years. It clears a band around every harmonic it strips, so K = 2 or more makes
%                 a dip at 22.2 Hz, and K = 4 or more one at 44.3 Hz, with no smoothing at all.
%   The tablet recordings have no such overlap: only harmonic 1 is stripped there, below 4 Hz.
%
%   results  one row per period, removal and filter applied: the filter with the lowest BIC, the
%            BIC of each filter minus the lowest, and the depth of the two dips (log10 of the mean
%            power within 1.5 Hz of the dip over that 3 to 7 Hz away; negative is a dip)
arguments
    pngFile (1,1) string = ""
end
here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here, '..', '..', 'toolbox'));
fs = 133;
band = [1 58];
filters = smoothingFilters_v001();
names = [filters.name];
periods = [1659 2025; 1726 1825; 1826 1925; 1926 2025];
removals = ["anomalies", "template K = 1", "template K = 2", "template K = 4"];

[p, m, a] = ndgrid(1:size(periods, 1), 1:numel(removals), 1:numel(filters));
bic = NaN(numel(p), numel(filters));
dips = NaN(numel(p), 2);
parfor j = 1:numel(p)
    noise = temperatureNoise(periods(p(j), :), removals(m(j)), filters(a(j)).weights);
    fits = arrayfun(@(one) fitSmoothedSpectrum_v001(noise, fs, band, one.weights), filters);
    bic(j, :) = [fits.bic];
    dips(j, :) = [dipDepth(noise, fs, fs / 6), dipDepth(noise, fs, fs / 3)];
end
[lowest, best] = min(bic, [], 2);
results = [table(periods(p(:), 1), periods(p(:), 2), removals(m(:))', names(a(:))', names(best)', ...
    'VariableNames', {'firstYear', 'lastYear', 'removal', 'applied', 'chosen'}), ...
    array2table(round(bic - lowest, 1), 'VariableNames', "dBic_" + names), ...
    array2table(round(dips, 2), 'VariableNames', {'dip22', 'dip44'})];
disp(results)

if pngFile ~= ""
    draw(fs, pngFile);
end
end

function noise = temperatureNoise(years, removal, weights)
cet = cetNoiseWrapper(LoadOnly=true, FirstYear=years(1), LastYear=years(2));
value = conv(cet.value - mean(cet.value), weights, 'valid');
if removal == "anomalies"
    month = mod((0:numel(value) - 1)', 12) + 1;
    climatology = accumarray(month, value, [12 1], @mean);
    noise = value - climatology(month);
else
    K = str2double(extractAfter(removal, "= "));
    noise = harmonicTemplate(value, cet.fs, 1, K);
end
end

function depth = dipDepth(noise, fs, centre)
[f, I] = periodogramOf(noise, fs);
away = abs(f - centre);
depth = log10(mean(I(away < 1.5)) / mean(I(away > 3 & away < 7)));
end

function [f, I] = periodogramOf(noise, fs)
N = numel(noise);
t = (0:N - 1)' / N;
taper = 0.5 * (1 - cos(2 * pi * t));
X = fft((noise - mean(noise)) .* taper);
f = (1:floor((N - 1) / 2))' * fs / N;
I = 2 * abs(X(2:numel(f) + 1)) .^ 2 / (fs * sum(taper .^ 2));
end

function draw(fs, pngFile)
ink = [25 25 25] / 255;
grey = [102 102 102] / 255;
blue = [37 125 224] / 255;
centres = logspace(log10(1.1), log10(62), 60);
curves = NaN(2, numel(centres));
weights = {1, ones(1, 6) / 6};
for c = 1:2
    [f, I] = periodogramOf(temperatureNoise([1659 2025], "anomalies", weights{c}), fs);
    for b = 1:numel(centres)
        in = f >= centres(b) / 1.04 & f < centres(b) * 1.04;
        if any(in)
            curves(c, b) = mean(I(in));
        end
    end
end
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [1 1 620 420]);
closeFigure = onCleanup(@() close(fig));
ax = axes(fig);
hold(ax, 'on');
for zero = fs ./ [6 3]
    xline(ax, zero, '--', 'Color', grey, 'LineWidth', 1.2, 'HandleVisibility', 'off');
end
plot(ax, centres, curves(1, :), '-', 'Color', ink, 'LineWidth', 2, 'DisplayName', 'As recorded');
plot(ax, centres, curves(2, :), '-', 'Color', blue, 'LineWidth', 2, 'DisplayName', 'After a 6-month moving average');
set(ax, 'XScale', 'log', 'YScale', 'log', 'XTick', [1 2 5 10 20 50], 'FontSize', 11, 'XColor', grey, 'YColor', grey, 'GridAlpha', 0.12);
grid(ax, 'on');
ax.XMinorGrid = 'off';
ax.YMinorGrid = 'off';
xlim(ax, [1 66]);
xlabel(ax, 'Frequency as if sampled at 133 Hz (dashed: periods of 6 and 3 months)', 'Color', ink);
ylabel(ax, 'Power (°C^2/Hz)', 'Color', ink);
title(ax, 'Central England Temperature 1659-2025, annual cycle removed', 'FontWeight', 'normal', 'Color', ink);
legend(ax, 'Location', 'southwest', 'Box', 'off', 'TextColor', ink);
exportgraphics(fig, pngFile, 'Resolution', 200);
end
