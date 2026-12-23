function summary = checkHarmonicFalseRate(options)
%CHECKHARMONICFALSERATE How often does harmonicContent see a harmonic in noise that has none?
%   summary = checkHarmonicFalseRate()
%   summary = checkHarmonicFalseRate(Replicates=[2000 500 500])
%
%   Power-law noise (noiseXu) has no harmonics. Two kinds are made from the same random numbers: with
%   the default low-frequency break (Phi 0.99) and without a break (Phi 1). Each series is passed to
%   harmonicContent with the default Cut of 2, and counts as a false find when harmonic 1 passes.
%   N 3000, fs 100 Hz, f0 1 Hz, alpha 0 to 4. Every series has its own random stream
%   (threefry4x64_20), set by the alpha and the repeat, under each of three master seeds.
%
%   summary  one row per Phi, alpha and master seed: the number of series and the percentage of false
%            finds. Also prints the percentage over all series.
%
%   Quoted in the harmonicContent help and in measuredLimits.md. Takes under a minute.
arguments
    options.Replicates (1, 3) double {mustBeInteger, mustBePositive} = [2000 500 500]
end
masters = [20261222 20261223 20261224];
alphas = 0:4;
phis = [0.99 1];
nSamples = 3000;
fs = 100;
f0 = 1;
previousStream = RandStream.getGlobalStream();
restoreStream = onCleanup(@() RandStream.setGlobalStream(previousStream));

summary = table();
[a, m, p] = ndgrid(1:numel(alphas), 1:numel(masters), 1:numel(phis));
for c = 1:numel(a)
    nSeries = options.Replicates(m(c));
    isFound = false(nSeries, 1);
    for r = 1:nSeries
        stream = RandStream("threefry4x64_20", "Seed", masters(m(c)));
        stream.Substream = a(c) * 1e5 + r;
        RandStream.setGlobalStream(stream);
        x = noiseXu(nSamples, alphas(a(c)), 1, fs, Phi=phis(p(c)));
        [~, info] = harmonicContent(x, fs, f0, Kmax=1);     % only harmonic 1 matters here
        isFound(r) = ~info.noHarmonic;
    end
    row = table(phis(p(c)), alphas(a(c)), masters(m(c)), nSeries, nnz(isFound), 100 * mean(isFound), ...
        VariableNames=["Phi", "alpha", "master", "nSeries", "nFound", "percent"]);
    summary = [summary; row]; %#ok<AGROW>
end
disp(summary)
pooled = groupsummary(summary, ["Phi", "alpha"], "sum", ["nSeries", "nFound"]);
pooled.percent = 100 * pooled.sum_nFound ./ pooled.sum_nSeries;
disp(pooled(:, ["Phi", "alpha", "sum_nSeries", "percent"]))
end
