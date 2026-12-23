% runCheckShapeNoiseMinLength.m  Run the low-alpha and high-alpha shapeNoise grids with a given MinLength.
% Run from a shell:  matlab -batch "SMOKE=false; run('<this file>')"     SMOKE=true: 2 alphas, 2 configurations, 4 replicates, separate output folders.
% MINLENGTH (default 120, the toolbox default) sets the shapeNoise option; MINLENGTH=32 gives the runs that compareMinLength120.py compares with.
% Output folders beside this file: out_lowAlpha_minL<MINLENGTH> and out_highAlpha_minL<MINLENGTH> (or _smoke): cells.csv, errors.csv, results.mat, log.txt.
% Stops rather than overwrites existing output. The runs behind rangeEvidence.md used this file as it was at tag v2.0.0, which also checked that the
% option changed nothing by itself.
if ~exist('MINLENGTH', 'var'), MINLENGTH = 120; end
if ~exist('SMOKE', 'var'), SMOKE = false; end
here = fileparts(mfilename('fullpath'));
suffix = string(repmat('_smoke', 1, SMOKE));
outLow = fullfile(here, "out_lowAlpha_minL" + MINLENGTH + suffix);
outHigh = fullfile(here, "out_highAlpha_minL" + MINLENGTH + suffix);
if isfolder(outLow) || isfolder(outHigh), error('runCheck:exists', 'Output folder exists; move or delete it first: %s', outLow); end
mkdir(outLow);  mkdir(outHigh);
diary(fullfile(outLow, 'log.txt'));  cleanupDiary = onCleanup(@() diary('off'));
fprintf('runCheckShapeNoiseMinLength %s  MATLAB %s  SMOKE=%d\n', string(datetime('now')), version, SMOKE);
paths = {fullfile(here, '..', 'toolbox'), here, fullfile(here, 'exactReference'), fullfile(here, 'stage1')};
addpath(paths{:});
fprintf('shapeNoise: %s\n', which('shapeNoise'));
pool = gcp('nocreate');  if isempty(pool), pool = parpool('Processes', 6); end
wait(parfevalOnAll(pool, @addpath, 0, paths{:}));
fprintf('workers: %d\n', pool.NumWorkers);

% --- the grids ---
smokeLow = {'Alphas', [-0.5 1.05], 'Config', [120 1000; 300 3000], 'NRep', 4};
smokeHigh = {'Alphas', [3.25 6.75], 'Config', [120 1000; 300 3000], 'NRep', 4};
args = {'ShapeArgs', {"MinLength", MINLENGTH}};
tStart = tic;
if SMOKE
    [TL, EL] = checkShapeNoiseLowAlpha(smokeLow{:}, args{:});
else
    [TL, EL] = checkShapeNoiseLowAlpha(args{:});
end
minLow = toc(tStart) / 60;
writetable(TL, fullfile(outLow, 'cells.csv'));  writetable(EL, fullfile(outLow, 'errors.csv'));
save(fullfile(outLow, 'results.mat'), 'TL', 'EL', 'minLow', '-v7.3');
fprintf('low alpha, MinLength %d: cells %d; series %d; error rows %d; elapsed %.1f min\n', MINLENGTH, height(TL), sum(TL.nRep), height(EL), minLow);
tStart = tic;
if SMOKE
    [TH, EH] = checkShapeNoiseHighAlpha(smokeHigh{:}, args{:});
else
    [TH, EH] = checkShapeNoiseHighAlpha(args{:});
end
minHigh = toc(tStart) / 60;
writetable(TH, fullfile(outHigh, 'cells.csv'));  writetable(EH, fullfile(outHigh, 'errors.csv'));
save(fullfile(outHigh, 'results.mat'), 'TH', 'EH', 'minHigh', '-v7.3');
fprintf('high alpha, MinLength %d: cells %d; series %d; error rows %d; elapsed %.1f min\n', MINLENGTH, height(TH), sum(TH.nRep), height(EH), minHigh);
fprintf('DONE\n');
