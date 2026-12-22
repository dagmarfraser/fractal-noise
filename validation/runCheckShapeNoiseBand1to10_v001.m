% runCheckShapeNoiseBand1to10_v001.m  The two known-truth shapeNoise grids (low alpha v005, high alpha v006) with the exponent band 1-10 Hz instead of 1-20 Hz (2026-12-14).
% WHY: at fs 120-133 Hz the 1-20 Hz band reaches 33-30% of Nyquist; a real-data check suggested 1-10 Hz might be safer there, but the truth grid existed only for 1-20 Hz.
% Same grids, seeds (master 1 and 3), MinLength 120 and configurations (fs 120, 133, 240, 300 x N 1000, 3000; 200 series per cell) as out_lowAlpha_minL120_v001 and
% out_highAlpha_minL120_v001, so every cell is a PAIRED comparison with the 1-20 Hz run. Only Band changes (the references' band-effective alpha is recomputed for 1-10 Hz).
% Before the grids it re-runs the first configuration (fs 120, N 1000, all alphas) with Band = [1 20] and checks it reproduces the saved 1-20 Hz rows. Stops rather than overwrites.
% Run:  matlab -batch "run('<this file>')"   Output folders beside this file: out_lowAlpha_band1to10_v001, out_highAlpha_band1to10_v001 (cells.csv, errors.csv, results.mat, log.txt).
here = fileparts(mfilename('fullpath'));
outLow = fullfile(here, "out_lowAlpha_band1to10_v001");  outHigh = fullfile(here, "out_highAlpha_band1to10_v001");
if isfolder(outLow) || isfolder(outHigh), error('runBand:exists', 'Output folder exists; use a new version: %s', outLow); end
mkdir(outLow);  mkdir(outHigh);
diary(fullfile(outLow, 'log.txt'));  cleanupDiary = onCleanup(@() diary('off'));
fprintf('runCheckShapeNoiseBand1to10_v001 %s  MATLAB %s\n', string(datetime('now')), version);
paths = {fullfile(here, '..', 'toolbox'), here, fullfile(here, 'exactReference'), fullfile(here, 'stage1')};
addpath(paths{:});
fprintf('shapeNoise: %s\n', which('shapeNoise'));
pool = gcp('nocreate');  if isempty(pool), pool = parpool('Processes', 6); end
wait(parfevalOnAll(pool, @addpath, 0, paths{:}));
fprintf('workers: %d\n', pool.NumWorkers);
args20 = {'ShapeArgs', {"MinLength", 120}};
args10 = {'ShapeArgs', {"MinLength", 120}, 'Band', [1 10]};

% --- reproduction of the saved 1-20 Hz rows: the whole first configuration (fs 120, N 1000), because the seeds use each alpha's index in the full list ---
checkRow(checkShapeNoiseEndMatched_v005('Config', [120 1000], args20{:}), fullfile(here, 'out_lowAlpha_minL120_v001', 'cells.csv'), 'low');
checkRow(checkShapeNoiseEndMatched_v006('Config', [120 1000], args20{:}), fullfile(here, 'out_highAlpha_minL120_v001', 'cells.csv'), 'high');

% --- the 1-10 Hz grids ---
tStart = tic;
[TL, EL] = checkShapeNoiseEndMatched_v005(args10{:});
minLow = toc(tStart) / 60;
writetable(TL, fullfile(outLow, 'cells.csv'));  writetable(EL, fullfile(outLow, 'errors.csv'));  save(fullfile(outLow, 'results.mat'), 'TL', 'EL', 'minLow', '-v7.3');
fprintf('low alpha, band 1-10: cells %d; series %d; error rows %d; elapsed %.1f min\n', height(TL), sum(TL.nRep), height(EL), minLow);
tStart = tic;
[TH, EH] = checkShapeNoiseEndMatched_v006(args10{:});
minHigh = toc(tStart) / 60;
writetable(TH, fullfile(outHigh, 'cells.csv'));  writetable(EH, fullfile(outHigh, 'errors.csv'));  save(fullfile(outHigh, 'results.mat'), 'TH', 'EH', 'minHigh', '-v7.3');
fprintf('high alpha, band 1-10: cells %d; series %d; error rows %d; elapsed %.1f min\n', height(TH), sum(TH.nRep), height(EH), minHigh);
fprintf('DONE\n');

function checkRow(T, savedCsv, label)
S = readtable(savedCsv);
vars = intersect(T.Properties.VariableNames, S.Properties.VariableNames);
nCmp = 0;  bad = 0;
for r = 1:height(T)
    m = S.fs == T.fs(r) & S.N == T.N(r) & abs(S.alpha - T.alpha(r)) < 1e-9;
    if ismember('generator', vars), m = m & string(S.generator) == string(T.generator(r)); end
    if nnz(m) ~= 1, error('runBand:noRow', '%s: saved row not found uniquely (%d) in %s', label, nnz(m), savedCsv); end
    for v = vars
        a = T.(v{1})(r);  b = S.(v{1})(m);
        if isnumeric(a) && isnumeric(b)
            nCmp = nCmp + 1;
            if ~(isequaln(a, b) || abs(a - b) <= 1e-9 * max(1, abs(b))), bad = bad + 1;  fprintf('  row %d %s differs: %.12g vs saved %.12g\n', r, v{1}, a, b); end
        end
    end
end
if bad > 0, error('runBand:notReproduced', '%s: %d of %d numeric values differ from the saved 1-20 Hz rows.', label, bad, nCmp); end
fprintf('REPRODUCED the saved 1-20 Hz rows (%s: fs %g, N %g; %d rows, %d numeric values).\n', label, T.fs(1), T.N(1), height(T), nCmp);
end
