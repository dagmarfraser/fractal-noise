function fit = fitSmoothedSpectrum_v001(r, fs, band, weights)
%FITSMOOTHEDSPECTRUM_V001 Fit a power law, seen through a known smoothing filter, to one noise series.
%   fit = fitSmoothedSpectrum_v001(r, fs, band, weights)
%
%   r        noise series, one column (here: what harmonicTemplate leaves, one axis)
%   fs       sampling rate in Hz
%   band     [low high] in Hz
%   weights  impulse response of the smoothing filter, default 1 (no filter)
%
%   Model of the spectrum, with G(f) the power response of the filter:
%
%       S(f) = (A f^-alpha + B exp(-(ln f - ln fb)^2 / (2 w^2))) G(f) + C
%
%   The bump B and the flat floor C are optional, which gives four nested models: "P" (power law),
%   "PF" (with floor), "PB" (with bump) and "PFB" (both). The floor is added after the filter,
%   because rounding happens after smoothing. The bump is broad by design (centre 3 to 20 Hz,
%   width w 0.1 to 0.6 in ln f), so a narrow line does not count as one.
%
%   Fitting: Whittle likelihood on the periodogram of the detrended, Hann-tapered series, all bins
%   in the band. The taper correlates neighbouring bins, so the likelihood and the bin count are
%   divided by 1 + 2 (4/9) + 2 (1/36) = 1.944. The model with the smallest BIC is kept. The
%   likelihood has local optima, so the searches start from the best points of a coarse grid and from
%   the simpler models' fits, and every search is restarted until it stops improving.
%
%   fit has fields
%     model  the chosen model
%     bic    its BIC. Compare across filters for the same series and band: lower is better. Every
%            filter has the same number of parameters, so the comparison is one of likelihoods
%            once the model is the same.
%     alpha  its slope
%     floor  C, or NaN without a floor
%     f, S   the frequencies used and the fitted spectrum
%
%   This is a validation script, not a toolbox function. On short records it can miss a bump and
%   read alpha up to about 0.4 too shallow; use it to compare filters, not to report slopes.
%
%   See also compareTabletFilters_v001, testFitSmoothedSpectrum_v001.
arguments
    r (:,1) double {mustBeFinite}
    fs (1,1) double {mustBePositive}
    band (1,2) double {mustBePositive}
    weights (1,:) double {mustBeFinite} = 1
end

% Periodogram of the detrended, Hann-tapered series
N = numel(r);
t = (0:N - 1)' / N;
trend = [ones(N, 1) t];
r = r - trend * (trend \ r);
taper = 0.5 * (1 - cos(2 * pi * t));
X = fft(r .* taper);
f = (0:N - 1)' * fs / N;
inBand = f >= band(1) & f <= band(2);
if nnz(inBand) < 30
    error('fitSmoothedSpectrum:bins', 'Only %d frequency bins in the band; at least 30 are needed.', nnz(inBand));
end
f = f(inBand);
I = 2 * abs(X(inBand)) .^ 2 / (fs * sum(taper .^ 2));
x = log(f);
G = max(filterResponse_v001(weights, f, fs), 1e-6);
inflation = 1 + 2 * 4 / 9 + 2 / 36;
nEffective = numel(f) / inflation;

models = struct('name', {"P", "PF", "PB", "PFB"}, 'hasFloor', {false, true, false, true}, 'hasBump', {false, false, true, true});
nParameters = [2 3 5 6];
options = optimset('Display', 'off', 'MaxFunEvals', 6000, 'MaxIter', 6000, 'TolX', 1e-5, 'TolFun', 1e-6);
cost = inf(1, 4);
best = cell(1, 4);
for m = 1:4
    starts = [screen(x, I, G, models(m)); fromSimpler(m, best, log(min(I)))];
    for s = 1:size(starts, 1)
        objective = @(q) whittle(q, x, I, G, models(m));
        [q, value] = fminsearch(objective, starts(s, :), options);
        for restart = 1:20                                  % restart until it stops improving
            previous = value;
            [q, value] = fminsearch(objective, q, options);
            if previous - value < 1e-3
                break
            end
        end
        if value < cost(m)
            cost(m) = value;
            best{m} = q;
        end
    end
end
if any(cost >= 1e12)
    error('fitSmoothedSpectrum:noFit', 'A model could not be fitted.');
end

bic = 2 * cost / inflation + nParameters * log(nEffective);
[~, chosen] = min(bic);
q = best{chosen};
fit = struct('model', models(chosen).name, 'bic', bic(chosen), 'alpha', q(2), 'floor', NaN, 'f', f, 'S', spectrum(q, x, G, models(chosen)));
if models(chosen).hasFloor
    fit.floor = exp(q(3));
end
end

function starts = screen(x, I, G, model)
% Starting points from a grid of slopes (and bump centres and widths): for every grid point the heights
% A, B and C are fitted with 100 multiplicative steps, which keep them positive and lower the Whittle
% cost. Returns the best grid point, or with a bump the best one for each bump centre.
% Parameters: ln A, alpha, [ln C], [ln B, position of fb, position of w], the last two on a logistic scale
slopes = 1:0.5:9;
if model.hasBump
    [slope, place, spread] = ndgrid(slopes, 0.05:0.15:0.95, [0.05 0.2 0.5 0.9]);
else
    [slope, place, spread] = ndgrid(slopes, 0.5, 0.5);
end
slope = slope(:)';
place = place(:)';
spread = spread(:)';
centre = log(3) + log(20 / 3) * place;
width = 0.1 + 0.5 * spread;
law = G .* exp(-slope .* x);
bump = G .* exp(-(x - centre) .^ 2 ./ (2 * width .^ 2)) * model.hasBump;
flat = ones(size(law)) * model.hasFloor;
A = mean(I ./ law) / 3;
B = exp(mean(log(I))) * ones(size(A));
C = mean(I(end - round(numel(I) / 4):end)) * ones(size(A));
for step = 1:100
    S = A .* law + B .* bump + C .* flat;
    up = I ./ S .^ 2;
    A = A .* sum(law .* up) ./ sum(law ./ S);
    if model.hasBump
        B = B .* sum(bump .* up) ./ sum(bump ./ S);
    end
    if model.hasFloor
        C = C .* sum(up) ./ sum(1 ./ S);
    end
end
S = A .* law + B .* bump + C .* flat;
value = sum(log(S) + I ./ S);
starts = [];
for c = unique(place)
    candidates = find(place == c);
    [~, k] = min(value(candidates));
    k = candidates(k);
    start = [log(A(k)), slope(k)];
    if model.hasFloor
        start = [start, log(max(C(k), realmin))]; %#ok<AGROW>
    end
    if model.hasBump
        start = [start, log(max(B(k), realmin)), log(place(k) / (1 - place(k))), log(spread(k) / (1 - spread(k)))]; %#ok<AGROW>
    end
    starts = [starts; start]; %#ok<AGROW>
end
end

function starts = fromSimpler(m, best, logLow)
% The best fits of the simpler models, with the missing piece added at a negligible height, so that a
% larger model can never fit worse than a smaller one
switch m
    case 2
        starts = [best{1}, logLow - 5];
    case 3
        starts = [best{1}, logLow - 5, 0, 0];
    case 4
        starts = [best{3}(1:2), logLow - 5, best{3}(3:5); best{2}(1:3), logLow - 5, 0, 0];
    otherwise
        starts = [];
end
end

function value = whittle(q, x, I, G, model)
S = spectrum(q, x, G, model);
value = sum(log(S) + I ./ S);
if ~isfinite(value) || q(2) < -1 || q(2) > 10
    value = 1e12;
end
end

function S = spectrum(q, x, G, model)
S = exp(q(1) - q(2) * x);
C = 0;
next = 3;
if model.hasFloor
    C = exp(q(3));
    next = 4;
end
if model.hasBump
    centre = log(3) + log(20 / 3) / (1 + exp(-q(next + 1)));
    width = 0.1 + 0.5 / (1 + exp(-q(next + 2)));
    S = S + exp(q(next)) * exp(-(x - centre) .^ 2 / (2 * width ^ 2));
end
S = S .* G + C;
end
