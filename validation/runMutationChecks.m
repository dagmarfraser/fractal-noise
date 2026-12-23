function T = runMutationChecks(options)
%RUNMUTATIONCHECKS Do the tests catch deliberate bugs? Apply one small mutation at a time and check that the tests fail.
%
%   T = runMutationChecks()
%   T = runMutationChecks(Only="harmonicTemplate")
%
%   A passing suite shows the code agrees with the tests; it does not show the tests can fail. This script copies toolbox/ and
%   tests/ to a temporary folder, makes ONE textual change to one function (a mutant: drop the Hann weights, ignore an option,
%   loosen a bound, ...), runs the tests that cover that function and records whether any of them failed (the mutant is KILLED).
%   A mutant that survives means the tests cannot see that bug. The repository is never modified. First a baseline run with no
%   mutation must pass, so a kill cannot come from the temporary copy itself.
%
%   Each mutation's target text must occur exactly once in its file; otherwise the script errors rather than skipping it.
%
% OUTPUT:
%   T - table: id, file, change, killed (logical), nFailed, nTests.
%
% See also: runtests

arguments
    options.Only (1, 1) string = ""
end
here = fileparts(mfilename("fullpath"));  root = fileparts(here);
M = mutants();
if options.Only ~= "", M = M(contains([M.file], options.Only)); end
tests = ["testHarmonicTemplate" "testShapeNoiseGenericity" "testWrappers" "testHarmonicContent" "testShapeNoise" "testSummariseShapeNoiseBatch" ...
         "testNoiseXu" "testEstimateWhittleAlpha" "testEstimateIRASA" "testCheckSpectralKnee" "testConvertScalingExponent"];

oldPath = path;  cleanupPath = onCleanup(@() path(oldPath));  %#ok<NASGU>
oldWarn = warning("on", "all");  cleanupWarn = onCleanup(@() warning(oldWarn));  %#ok<NASGU>   % warnings must be ON: several tests verify them

[ok0, n0] = runIn(root, "", "", "", tests);   % baseline: no mutation
if ~ok0, error("runMutationChecks:baseline", "The unmutated copy does not pass its own tests (%d tests); fix that first.", n0); end

id = strings(0, 1);  file = id;  change = id;  killed = false(0, 1);  nFailed = zeros(0, 1);  nTests = zeros(0, 1);
for k = 1:numel(M)
    m = M(k);
    [~, nf, nt] = runIn(root, m.file, m.from, m.to, m.tests);
    id(end + 1, 1) = m.id;  file(end + 1, 1) = m.file;  change(end + 1, 1) = m.change;  killed(end + 1, 1) = nf > 0;  nFailed(end + 1, 1) = nf;  nTests(end + 1, 1) = nt; %#ok<AGROW>
    fprintf("%-4s %-24s %-8s %s\n", m.id, m.file, ternaryStr(nf > 0, "killed", "SURVIVED"), m.change);
end
T = table(id, file, change, killed, nFailed, nTests);
fprintf("\n%d of %d mutants killed.\n", nnz(killed), numel(killed));
end

function s = ternaryStr(c, a, b)
if c, s = a; else, s = b; end
end

function [allPass, nFailed, nTests] = runIn(root, file, from, to, testNames)
tmp = tempname;  mkdir(tmp);  cleanup = onCleanup(@() rmdir(tmp, "s"));  %#ok<NASGU>
copyfile(fullfile(root, "toolbox"), fullfile(tmp, "toolbox"));
copyfile(fullfile(root, "tests"), fullfile(tmp, "tests"));
if isfolder(fullfile(root, "validation", "exactReference"))   % the exact-reference tests need it
    copyfile(fullfile(root, "validation", "exactReference"), fullfile(tmp, "validation", "exactReference"));
end
if file ~= ""
    f = fullfile(tmp, "toolbox", file + ".m");  txt = string(fileread(f));
    nOcc = count(txt, from);
    if nOcc ~= 1, error("runMutationChecks:target", "Mutation target occurs %d times (needs exactly 1) in %s: %s", nOcc, file, from); end
    txt = replace(txt, from, to);
    fid = fopen(f, "w");  fwrite(fid, char(txt));  fclose(fid);
end
p0 = path;  addpath(fullfile(tmp, "toolbox"));  restore = onCleanup(@() path(p0));  %#ok<NASGU>
rehash;  clear functions;
nFailed = 0;  nTests = 0;
for tn = testNames
    f = fullfile(tmp, "tests", tn + ".m");
    if ~isfile(f), continue, end
    res = [];
    evalc("res = runtests(f, ""Verbosity"", 0);");
    nTests = nTests + numel(res);  nFailed = nFailed + nnz([res.Failed]);
end
allPass = (nFailed == 0);
end

function M = mutants()
mk = @(id, file, tests, change, from, to) struct("id", id, "file", file, "tests", tests, "change", change, "from", from, "to", to);
HT = ["testHarmonicTemplate" "testWrappers"];
SN = ["testShapeNoise" "testShapeNoiseGenericity" "testWrappers"];
HC = "testHarmonicContent";
SB = "testSummariseShapeNoiseBatch";
CS = "testConvertScalingExponent";  NX = "testNoiseXu";  WA = "testEstimateWhittleAlpha";  IR = "testEstimateIRASA";  CK = "testCheckSpectralKnee";
M = [
 mk("S9", "shapeNoise", SN, "the segment itself returned as the surrogate", "candidate = randomPhaseCopy(amplitude, std(source));", "candidate = source;")
 mk("S10", "shapeNoise", SN, "channels share their phases", "    draw = drawUntilAccepted(sources(:, ch), target(ch), fs, band, ...", "    if ch == 1, shared = rng; else, rng(shared); end" + newline + "    draw = drawUntilAccepted(sources(:, ch), target(ch), fs, band, ...")
 mk("S11", "shapeNoise", SN, "phases only 0 or pi", "exp(2i * pi * rand(nPositive, 1))", "sign(randn(nPositive, 1))")
 mk("S12", "shapeNoise", SN, "one amplitude 1% too large", "amplitude = abs(fft(source - mean(source)));", "amplitude = abs(fft(source - mean(source)));  amplitude(3) = 1.01 * amplitude(3);")
 mk("S13", "shapeNoise", SN, "highest frequency dropped (even L)", "spectrum(nyquist) = amplitude(nyquist) * sign(randn);", "spectrum(nyquist) = 0;")
 mk("S14", "shapeNoise", SN, "level q(n) replaced by 2 ln n", "level = 2 * erfcinv(1 / n)^2;", "level = 2 * log(n);")
 mk("S15", "shapeNoise", SN, "cSlipMax is the mean, not the larger", "segment.cSlipMax(ch) = max(curveAtStart, curveAtEnd) / meanCurve;", "segment.cSlipMax(ch) = (curveAtStart + curveAtEnd) / 2 / meanCurve;")
 mk("S16", "shapeNoise", SN, "every other length skipped in the search", "for L = nSamples:-1:options.MinLength", "for L = nSamples:-2:options.MinLength")
 mk("S17", "shapeNoise", SN, "search stricter than the rule", "if all(smallest <= 1)", "if all(smallest <= 0.8)")
 mk("S18", "shapeNoise", SN, "slope checked at the start only", "curvePart = max(curveAtStart, curveAtEnd) ./ meanCurve / largestExpected(L - 2);", "curvePart = curveAtStart ./ meanCurve / largestExpected(L - 2);")
 mk("S19", "shapeNoise", SN, "budget rule uses the tol step", "stepPart = stepRatio / (budget * (L - 1));", "stepPart = stepRatio / options.FairShareTol;")
 mk("S20", "shapeNoise", SN, "tol rule twice as loose for the step", "stepPart = stepRatio / options.FairShareTol;", "stepPart = stepRatio / (2 * options.FairShareTol);")
 mk("T1", "harmonicTemplate", HT, "drop the Hann weights", "hann = 0.5 * (1 - cos(2 * pi * sampleInWindow / (windowLength - 1)));", "hann = ones(windowLength, 1);")
 mk("T2", "harmonicTemplate", HT, "remove one harmonic from the design", "for h = 1:K" + newline, "for h = 1:max(K - 1, 0)" + newline)
 mk("T9", "harmonicTemplate", HT, "samples without a residual returned as 0", "last = min(last, find(covered, 1, ""last""));", "last = min(last, nSamples);")
 mk("T10", "harmonicTemplate", HT, "shrunken window not reported", "if windowLength < requestedLength", "if false")
 mk("T3", "harmonicTemplate", HT, "no end-anchored final window", "if options.EndAnchored && lastCovered < nSamples", "if false && lastCovered < nSamples")
 mk("T4", "harmonicTemplate", HT, "crop an eighth of a window, not a quarter", "quarterWindow = max(round(windowLength / 4), 1);", "quarterWindow = max(round(windowLength / 8), 1);")
 mk("T5", "harmonicTemplate", HT, "no tooShort error", "if windowLength > nSamples || windowLength < 2 * nCoefficients", "if false")
 mk("T6", "harmonicTemplate", HT, "no overlap-add normalisation", "fullResidual(covered, :) = residualSum(covered, :) ./ weightSum(covered);", "fullResidual(covered, :) = residualSum(covered, :);")
 mk("T7", "harmonicTemplate", HT, "ignore the Trend option", "if includeTrend" + newline, "if false" + newline)
 mk("T8", "harmonicTemplate", HT, "ignore the Nyquist check", "if K * f0 >= fs / 2" + newline, "if false" + newline)
 mk("S1", "shapeNoise", SN, "ignore CheckUncovered (always check)", "if options.CheckUncovered" + newline, "if true" + newline)
 mk("S2", "shapeNoise", SN, "default band no longer warns", "warning(""shapeNoise:defaultAlphaBand"",", "warning(""shapeNoise:mutated"",")
 mk("S3", "shapeNoise", SN, "allow fLow = 0 in AlphaBand", "requested(1) > 0 && requested(2) > requested(1)", "requested(2) > requested(1)")
 mk("S4", "shapeNoise", SN, "allow fHigh = fs/2", "if band(2) >= fs/2 || band(2) <= band(1)", "if band(2) > fs/2 || band(2) <= band(1)")
 mk("S5", "shapeNoise", SN, "zero-tail threshold 3 to 4", "longestAllowed = 2;", "longestAllowed = 3;")
 mk("S6", "shapeNoise", SN, "kinematic band upper edge 20 to 25", "kinematicBand = [1, min(20, fs/2 - 1)];", "kinematicBand = [1, min(25, fs/2 - 1)];")
 mk("S8", "shapeNoise", SN, "default MinLength back to 32", "mustBeGreaterThanOrEqual(options.MinLength, 5)} = 120", "mustBeGreaterThanOrEqual(options.MinLength, 5)} = 32")
 mk("C1", "harmonicContent", HC, "count stops one harmonic late", "K = max(1, firstBelow - 1);", "K = max(1, firstBelow);")
 mk("C2", "harmonicContent", HC, "no between-harmonic noise reference", "betweenAmplitude(k) = sqrt(amplitude(2 * k - 1) * amplitude(2 * k + 1));", "betweenAmplitude(k) = 1;")
 mk("C4", "harmonicContent", HC, "noHarmonic flag always false", """noHarmonic"", ~standsOut(1)", """noHarmonic"", false")
 mk("C5", "harmonicContent", HC, "channels not averaged (first only)", "amplitude = mean(channelAmplitude);", "amplitude = channelAmplitude(1);")
 mk("C6", "private/findFundamental", HC, "f0 from the first channel only", "summedPower = sum(abs(fft(detrended, nFft)) .^ 2, 2);", "summedPower = abs(fft(detrended(:, 1), nFft)) .^ 2;")
 mk("C7", "private/findFundamental", HC, "no warning at the low edge of F0Band", "if best == 1 || best == numel(inBand)", "if best == numel(inBand)")
 mk("C8", "private/findFundamental", HC, "no warning at the high edge of F0Band", "if best == 1 || best == numel(inBand)", "if best == 1")
 mk("W6", "shapeNoiseWrapper", "testWrappers", "K without a frequency ignored", "if ~useTemplate && ~(isempty(options.K) && isempty(options.Window))", "if false")
 mk("W8", "shapeNoiseWrapper", "testWrappers", "Window without a frequency ignored", "~(isempty(options.K) && isempty(options.Window))", "~isempty(options.K)")
 mk("W9", "shapeNoiseWrapper", "testWrappers", "default Window changed", "options.Window = 4;", "options.Window = 6;")
 mk("W7", "shapeNoiseWrapper", "testWrappers", "F0Band with one NaN ignored", "any(~isnan(options.F0Band))", "all(~isnan(options.F0Band))")
 mk("W1", "cetNoiseWrapper", "testWrappers", "no LastYear guard", "if lastYear > lastComplete" + newline, "if false" + newline)
 mk("W2", "cetNoiseWrapper", "testWrappers", "missing months not detected", "if ~all(isComplete(isChosen))" + newline, "if false" + newline)
 mk("W3", "shapeNoiseWrapper", "testWrappers", "template step never runs", "useTemplate = ~isempty(options.F0) || any(~isnan(options.F0Band));", "useTemplate = false;")
 mk("W4", "shapeNoiseWrapper", "testWrappers", "default K restored (1)", "options.K double {mustBeScalarOrEmpty, mustBeInteger, mustBePositive} = []", "options.K double {mustBeScalarOrEmpty, mustBeInteger, mustBePositive} = 1")
 mk("W5", "cetNoiseWrapper", "testWrappers", "default K restored (2)", "options.K double {mustBeScalarOrEmpty, mustBeInteger, mustBePositive} = []", "options.K double {mustBeScalarOrEmpty, mustBeInteger, mustBePositive} = 2")
 mk("S7", "shapeNoise", SB, "no-draw warning no longer names MaxDraw", "of the target in MaxDraw = %d tries", "of the target in %d tries")
 mk("B1", "summariseShapeNoiseBatch", SB, "flipped inequality in the test", "isLow = pValue < options.Level;", "isLow = pValue > options.Level;")
 mk("B2", "summariseShapeNoiseBatch", SB, "minimum number of channels exclusive", "isTested = nChannels >= options.MinChannels;", "isTested = nChannels > options.MinChannels;")
 mk("B3", "summariseShapeNoiseBatch", SB, "wrong default minimum (60)", "mustBePositive} = 90", "mustBePositive} = 60")
 mk("B4", "summariseShapeNoiseBatch", SB, "wrong default level (0.05)", "mustBeLessThan(options.Level, 1)} = 0.01", "mustBeLessThan(options.Level, 1)} = 0.05")
 mk("B5", "summariseShapeNoiseBatch", SB, "wrong default margin (0.99)", "mustBeLessThan(options.Margin, 1)} = 0.95", "mustBeLessThan(options.Margin, 1)} = 0.99")
 mk("B16", "summariseShapeNoiseBatch", SB, "wrong default standard (0.95)", "mustBeLessThan(options.Standard, 1)} = 0.99", "mustBeLessThan(options.Standard, 1)} = 0.95")
 mk("B17", "summariseShapeNoiseBatch", SB, "warning tests the standard, not the margin", "pValue = binomialLowerTail(nAccepted, nChannels, options.Margin);", "pValue = binomialLowerTail(nAccepted, nChannels, options.Standard);")
 mk("B18", "summariseShapeNoiseBatch", SB, "reported standard result uses the margin", "pValueStandard = binomialLowerTail(nAccepted, nChannels, options.Standard);", "pValueStandard = binomialLowerTail(nAccepted, nChannels, options.Margin);")
 mk("B19", "summariseShapeNoiseBatch", SB, "belowStandard flag inverted", """belowStandard"", pValueStandard < options.Level", """belowStandard"", pValueStandard >= options.Level")
 mk("B6", "summariseShapeNoiseBatch", SB, "lower tail stops one count short", "i = (0:x)';", "i = (0:max(x - 1, 0))';")
 mk("B7", "summariseShapeNoiseBatch", SB, "tries percentile is the median", "sortedTries(ceil(0.9 * nChannels))", "sortedTries(ceil(0.5 * nChannels))")
 mk("B8", "summariseShapeNoiseBatch", SB, "only the first channel of a call counts", "accepted = [accepted; infos{k}.accepted(:)];", "accepted = [accepted; infos{k}.accepted(1)];")
 mk("B9", "summariseShapeNoiseBatch", SB, "wrong warning identifier", "warning(""shapeNoise:lowAcceptance"",", "warning(""shapeNoise:mutated"",")
 mk("B10", "summariseShapeNoiseBatch", SB, "fractional tries accepted", "any(tries ~= round(tries))", "false")
 mk("B11", "summariseShapeNoiseBatch", SB, "channel-count mismatch not detected", "if nAccepted ~= nTries" + newline, "if false" + newline)
 mk("B12", "summariseShapeNoiseBatch", SB, "empty batch not detected", "if nInfos == 0" + newline, "if false" + newline)
 mk("B13", "summariseShapeNoiseBatch", SB, "untested batch reported as ok", "decision = ""tooFew"";", "decision = ""ok"";")
 mk("B14", "summariseShapeNoiseBatch", SB, "wrong binomial term", "(n - i) * log1p(-q)", "(n - i) * log(q)")
 mk("B15", "summariseShapeNoiseBatch", SB, "per-draw acceptance ignores the draws made", "nAccepted / sum(tries)", "nAccepted / nChannels")
 mk("X1", "noiseXu", NX, "exponent halved (d = alpha/4)", "d = alpha / 2;", "d = alpha / 4;")
 mk("X2", "noiseXu", NX, "Phi ignored in the recursion", "h = phi .* (k + d - 1) ./ k;", "h = (k + d - 1) ./ k;")
 mk("X3", "noiseXu", NX, "output not rescaled to the amplitude", "noise = noise * (amplitude / currentStd);", "noise = noise * amplitude;")
 mk("X5", "noiseXu", NX, "amplitude ignored", "noise = noise * (amplitude / currentStd);", "noise = noise / currentStd;")
 mk("X6", "noiseXu", NX, "overflow returned as NaN", "if any(~isfinite(noise))", "if false")
 mk("X4", "noiseXu", NX, "default Phi 1 instead of 0.99", "mustBeLessThanOrEqual(options.Phi, 1)} = 0.99", "mustBeLessThanOrEqual(options.Phi, 1)} = 1")
 mk("A1", "estimateWhittleAlpha", WA, "differencing order one too low", "orderFromDFA = floor((info.alphaDFA + 1) / 2);", "orderFromDFA = floor((info.alphaDFA - 1) / 2);")
 mk("A2", "estimateWhittleAlpha", WA, "Hann taper dropped", "hann = 0.5 * (1 - cos(2 * pi * sample / N));", "hann = ones(N, 1);")
 mk("A3", "estimateWhittleAlpha", WA, "periodogram not recoloured", "bandPower = powerDensity(inBand) ./ differencingGain;", "bandPower = powerDensity(inBand);")
 mk("A4", "estimateWhittleAlpha", WA, "estimate on a bound not an error", "if exitFlag ~= 1 || onBound", "if exitFlag ~= 1")
 mk("A5", "estimateWhittleAlpha", WA, "too few bins allowed (3, not 10)", "if info.nBins < 10", "if info.nBins < 3")
 mk("A6", "estimateWhittleAlpha", WA, "DFA exponent not converted (2H, not 2H - 1)", "alpha = 2 * fitted(1) - 1;", "alpha = 2 * fitted(1);")
 mk("P1", "estimateWhittleAlpha", WA, "peak check never warns", "if options.PeakCheck && info.peakRatio > info.peakThreshold", "if false && info.peakRatio > info.peakThreshold")
 mk("P7", "estimateWhittleAlpha", WA, "incomplete peak check not reported", "if options.PeakCheck && nTested < info.nBins", "if false && nTested < info.nBins")
 mk("A7", "estimateWhittleAlpha", WA, "shortest series 100 samples, not 120", "if N < 120", "if N < 100")
 mk("P2", "estimateWhittleAlpha", WA, "Hann correlation factor dropped (n not x 18/35)", "nEffective = nNeighbours * 18 / 35;", "nEffective = nNeighbours;")
 mk("P3", "estimateWhittleAlpha", WA, "the bin counts among its own neighbours (gap 0)", "gap = 2;", "gap = 0;")
 mk("P4", "estimateWhittleAlpha", WA, "threshold ignores the false-alarm rate", "falseAlarmPerBin = falseAlarm / nTested;", "falseAlarmPerBin = 1e-2;")
 mk("P5", "shapeNoise", SN, "peak check repeated in every draw", "PeakCheck=false) - target;", "PeakCheck=true) - target;")
 mk("P6", "shapeNoise", SN, "peak hit not recorded", "peakInBand(ch) = true;", "peakInBand(ch) = false;")
 mk("I1", "estimateIRASA", IR, "IRASA reverts to the pre-2.0 resampling bug", "isIrasa = options.Resampling == ""irasa"";", "isIrasa = false;")
 mk("I7", "estimateIRASA", IR, "FieldTrip failure not reported", "warning(""estimateIRASA:FieldTripFailed"",", "warning(""estimateIRASA:mutated"",")
 mk("I8", "estimateIRASA", IR, "mean not removed", "x = x - mean(x);", "x = x + 0;")
 mk("I2", "estimateIRASA", IR, "mean instead of median over Hset", "fractalPower = median(pairMeans, 2, ""omitnan"");", "fractalPower = mean(pairMeans, 2, ""omitnan"");")
 mk("I3", "estimateIRASA", IR, "band check fHigh*max(Hset) < fs/2 removed", "if options.Resampling == ""irasa"" && highestNeeded >= fs / 2", "if false")
 mk("I4", "estimateIRASA", IR, "prewhitened copies not recoloured", "pairMeans(:, i) = divideByGain(pairMeans(:, i), pairGain);", "pairMeans(:, i) = pairMeans(:, i);")
 mk("I5", "estimateIRASA", IR, "noise variance doubled (the fault before v2.1.0)", "variance = trapz(frequency(valid), powerDensity(valid));", "variance = 2 * trapz(frequency(valid), powerDensity(valid));")
 mk("I6", "estimateIRASA", IR, "legacy sigma not kept", "if resampling == ""legacy""", "if false")
 mk("K1", "checkSpectralKnee", CK, "strong threshold -2.5 instead of -10", "if deltaAIC < -10", "if deltaAIC < -2.5")
 mk("V1", "convertScalingExponent", CS, "fGn H as alpha = 2H (not 2H - 1)", "alpha = 2 * x - 1 + classShift;", "alpha = 2 * x + classShift;")
 mk("V2", "convertScalingExponent", CS, "H ignores the class on output", "y = (alpha + 1 - classShift) / 2;", "y = (alpha + 1) / 2;")
 mk("V3", "convertScalingExponent", CS, "D ignores the class on input", "alpha = 3 - 2 * x + classShift;", "alpha = 3 - 2 * x;")
 mk("V4", "convertScalingExponent", CS, "DFA not converted (alpha = 2a)", "alpha = 2 * x - 1;" + newline, "alpha = 2 * x + 0;" + newline)
 mk("V5", "convertScalingExponent", CS, "no class required for H or D", "if needsClass && options.Class == """"", "if false")
 mk("V6", "convertScalingExponent", CS, "class range not checked", "isOutside = alpha <= lowest | alpha >= highest;", "isOutside = false(size(alpha));")
 mk("V7", "convertScalingExponent", CS, "D ignores the class on output", "y = (3 - alpha + classShift) / 2;", "y = (3 - alpha) / 2;")
 mk("V8", "convertScalingExponent", CS, "d taken as alpha (not alpha/2)", "alpha = 2 * x;" + newline, "alpha = x;" + newline)
 mk("K2", "checkSpectralKnee", CK, "knee model penalised as 2 parameters", "aicKnee = nBins * log(knee.rss / nBins) + 2 * 3;", "aicKnee = nBins * log(knee.rss / nBins) + 2 * 2;")
 mk("K3", "checkSpectralKnee", CK, "kneeInBand ignores the lower band edge", "knee.hz >= fBandLow && knee.hz <= fHigh", "knee.hz <= fHigh")
 mk("K4", "checkSpectralKnee", CK, "too-short residual allowed (8, not 80)", "if nSamples < 80", "if nSamples < 8")
 mk("K5", "checkSpectralKnee", CK, "Lorentzian exponent doubled", "log10(kneeSquared + frequency .^ 2);", "log10(kneeSquared + frequency .^ 4);")
 ];
end
