classdef testShapeNoise < matlab.unittest.TestCase
%TESTSHAPENOISE Unit tests for shapeNoise.m.
%
% Toolbox: fractalnoise
% Covers, for the default end-matched surrogate (v2.0.0): derivative-noise fidelity
% and alpha selection on steep non-periodic noise, segment bookkeeping, two
% channels, reproducibility, and error paths (zero tail, PhaseSource,
% constant, alpha size, no segment). For Method="legacy" (the 1.x
% construction): all PhaseSource carriers, edge cases, error paths, and its warning.

    methods (TestClassSetup)
        function addToolboxPath(testCase)
            toolboxDir = fullfile(fileparts(mfilename("fullpath")), "..", "toolbox");
            addpath(toolboxDir);
            testCase.addTeardown(@() rmpath(toolboxDir));
        end
    end

    methods (Test)
        function testWarnsWhenPeakCheckDidNotRun(testCase)
            % With a given alpha, a segment too short to estimate must not look like one that passed the peak check.
            rng(1);
            x = randn(60, 1);
            shortSegment = @(peakCheck) shapeNoise(x, 100, 0, AlphaBand=[1 20], MinLength=40, MaxDraw=2, PeakCheck=peakCheck);
            [~, info] = testCase.verifyWarning(@() shortSegment(true), "shapeNoise:peakCheckNotRun");
            testCase.verifyFalse(info.peakInBand);
            printed = evalc("shortSegment(true);");
            testCase.verifySubstring(printed, "was not checked for peaks");
            printed = evalc("shortSegment(false);");
            testCase.verifyFalse(contains(printed, "was not checked for peaks"), "PeakCheck=false should silence this warning too.");
        end

        function testWhiteCarrierPreservesStd(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture("shapeNoise:legacyConstruction"));
            rng(21);
            resid = cumsum(randn(300, 1));
            n = shapeNoise(resid, 100, 2.0, PhaseSource="white", Method="legacy");
            testCase.verifyEqual(std(n), std(resid), "RelTol", 1e-9);
        end

        function testCustomFunctionHandleCarrier(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture("shapeNoise:legacyConstruction"));
            rng(31);
            resid = cumsum(randn(300, 1));
            customCarrier = @(M, fs, a) randn(M, 1) * 2;
            n = shapeNoise(resid, 100, 2.0, PhaseSource=customCarrier, Method="legacy");
            testCase.verifyEqual(numel(n), numel(resid));
            testCase.verifyEqual(std(n), std(resid), "RelTol", 1e-9);
        end

        function testZeroVarianceResidualReturnsZeros(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture("shapeNoise:legacyConstruction"));
            n = shapeNoise(zeros(50, 1), 100, 2.0, Method="legacy");
            testCase.verifyTrue(all(n == 0));
        end

        function testUnknownPhaseSourceErrors(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture("shapeNoise:legacyConstruction"));
            resid = randn(100, 1);
            testCase.verifyError(@() shapeNoise(resid, 100, 2.0, PhaseSource="bogus", Method="legacy"), ...
                "shapeNoise:UnknownPhaseSource");
        end

        function testInvalidCarrierLengthErrors(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture("shapeNoise:legacyConstruction"));
            resid = randn(100, 1);
            badCarrier = @(M, fs, a) randn(M + 1, 1);
            testCase.verifyError(@() shapeNoise(resid, 100, 2.0, PhaseSource=badCarrier, Method="legacy"), ...
                "shapeNoise:InvalidCarrier");
        end

        function testPinknoiseWarnsOnAlphaMismatchWhenAvailable(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture("shapeNoise:legacyConstruction"));
            testCase.assumeTrue(exist("pinknoise", "file") == 2 || exist("pinknoise", "builtin") ~= 0, ...
                "pinknoise not available on this MATLAB installation; skipping.");
            resid = randn(200, 1);
            testCase.verifyWarning(@() shapeNoise(resid, 100, 3.0, PhaseSource="pinknoise", Method="legacy"), ...
                "shapeNoise:PinknoiseAlphaMismatch");
        end

        function testDspInRangeAlphaRunsCleanly(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture("shapeNoise:legacyConstruction"));
            testCase.assumeTrue(exist("dsp.ColoredNoise", "class") == 8, ...
                "dsp.ColoredNoise (DSP System Toolbox) not installed; skipping.");
            rng(41);
            resid = cumsum(randn(400, 1));
            resid = resid - mean(resid);
            n = testCase.verifyWarningFree(@() shapeNoise(resid, 100, 1.5, PhaseSource="dsp", Method="legacy"));
            testCase.verifyEqual(numel(n), numel(resid));
            testCase.verifyEqual(std(n), std(resid), "RelTol", 1e-9);
        end

        function testDspOutOfRangeAlphaClampsWithWarning(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture("shapeNoise:legacyConstruction"));
            testCase.assumeTrue(exist("dsp.ColoredNoise", "class") == 8, ...
                "dsp.ColoredNoise (DSP System Toolbox) not installed; skipping.");
            rng(42);
            resid = cumsum(randn(400, 1));
            resid = resid - mean(resid);
            testCase.verifyWarning(@() shapeNoise(resid, 100, 4.0, PhaseSource="dsp", Method="legacy"), ...
                "shapeNoise:DspAlphaClamped");
            n = shapeNoise(resid, 100, 4.0, PhaseSource="dsp", Method="legacy");
            testCase.verifyEqual(numel(n), numel(resid));
            testCase.verifyEqual(std(n), std(resid), "RelTol", 1e-9);
        end

        function testDspUnavailableErrorsCleanly(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture("shapeNoise:legacyConstruction"));
            testCase.assumeFalse(exist("dsp.ColoredNoise", "class") == 8, ...
                "dsp.ColoredNoise is installed on this machine; unavailable-path test not applicable.");
            resid = randn(200, 1);
            testCase.verifyError(@() shapeNoise(resid, 100, 2.0, PhaseSource="dsp", Method="legacy"), ...
                "shapeNoise:DspUnavailable");
        end

        function testBudgetRuleNeedsBudget(testCase)
            rng(16);  x = noiseXu(800, 3.0, 1, 100);
            testCase.verifyError(@() shapeNoise(x, 100, [], SegmentRule="budget"), "shapeNoise:segmentBudget");
        end

        function testDerivativeNoiseAndAlphaHeldOnSteepNoise(testCase)
            % The v2.0.0 acceptance criterion: derivative noise of the segment AND alpha, on steep non-periodic input.
            fs = 133;  nRep = 20;  r1 = nan(nRep, 1);  r2 = nan(nRep, 1);  dA = nan(nRep, 1);
            for r = 1:nRep
                rng(900 + r);  x = noiseXu(3000, 4.0, 1, fs);
                [n, info] = shapeNoise(x, fs, []);
                seg = x(info.i0:info.i1);
                r1(r) = std(diff(n)) / std(diff(seg));  r2(r) = std(diff(n, 2)) / std(diff(seg, 2));
                dA(r) = estimateWhittleAlpha(n, fs, 1, 20) - estimateWhittleAlpha(seg, fs, 1, 20);
            end
            testCase.verifyLessThan(abs(median(r1) - 1), 0.05, sprintf("velocity ratio median %.3f", median(r1)));
            testCase.verifyLessThan(abs(median(r2) - 1), 0.05, sprintf("acceleration ratio median %.3f", median(r2)));
            testCase.verifyLessThanOrEqual(max(abs(dA)), 0.3 + 1e-9, "every accepted draw is within AlphaTol");
        end

        function testSegmentBookkeeping(testCase)
            rng(8);  x = noiseXu(2000, 3.0, 1, 100);
            [n, info] = shapeNoise(x, 100, []);
            testCase.verifySize(n, [info.L, 1]);
            testCase.verifyEqual(info.i1 - info.i0 + 1, info.L);
            testCase.verifyEqual(info.Lfrac, info.L / 2000, "AbsTol", 1e-15);
            testCase.verifyEqual(info.SegmentRule, "detect");
            testCase.verifyLessThanOrEqual(info.cJump, info.qJ * (1 + 1e-12));
            testCase.verifyLessThanOrEqual(info.cSlipMax, info.qS * (1 + 1e-12));
            testCase.verifyEqual(std(n), std(x(info.i0:info.i1)), "RelTol", 1e-9);
            testCase.verifyTrue(info.accepted);
        end

        function testTwoChannelsShareLength(testCase)
            rng(9);  X = [noiseXu(1800, 4.5, 1, 133), noiseXu(1800, 3.0, 2, 133)];
            [n, info] = shapeNoise(X, 133, []);
            testCase.verifySize(n, [info.L, 2]);
            testCase.verifyEqual(info.i1 - info.i0, [1 1] * (info.L - 1));
        end

        function testPhasesAreRandom(testCase)
            % The surrogate's phases must be unrelated to the segment's, to another draw's and to the other channel's.
            rng(41);
            x = [noiseXu(1500, 2, 1, 133), noiseXu(1500, 2, 1, 133)];
            rng(1);
            [first, info] = shapeNoise(x, 133, [], AlphaBand=[1 20], AlphaTol=100);    % takes the first draw
            rng(2);
            second = shapeNoise(x, 133, [], AlphaBand=[1 20], AlphaTol=100);
            nPositive = floor((info.L - 1) / 2);         % leaves out DC and, for even L, the highest frequency
            shift = NaN(nPositive, 2);
            otherShift = NaN(nPositive, 2);
            for ch = 1:2
                source = x(info.i0(ch):info.i1(ch), ch);
                shift(:, ch) = phaseShift(first(:, ch), source);
                otherShift(:, ch) = phaseShift(second(:, ch), source);
            end
            % Mean resultant length of the angle and of twice the angle. Random phases exceed 3/sqrt(n) once in 8000.
            notEven = @(angles) max(abs([mean(exp(1i * angles)), mean(exp(2i * angles))])) * sqrt(nPositive);
            for ch = 1:2
                testCase.verifyLessThan(notEven(shift(:, ch)), 3, "Against the segment, channel " + ch);
                testCase.verifyLessThan(notEven(shift(:, ch) - otherShift(:, ch)), 3, "Between two seeds, channel " + ch);
            end
            testCase.verifyLessThan(notEven(phaseShift(first(:, 1), first(:, 2))), 3, "Between the two channels");
        end

        function testAmplitudesAreTheSegments(testCase)
            isOdd = false(1, 0);
            for seed = 1:8
                rng(seed);
                x = noiseXu(600, 1, 1, 133);
                [n, info] = shapeNoise(x, 133, [], AlphaBand=[1 20], AlphaTol=100);  % the first draw is taken
                source = x(info.i0:info.i1);
                wanted = abs(fft(source - mean(source)));
                got = abs(fft(n));
                testCase.verifyEqual(got(2:end), wanted(2:end), "RelTol", 1e-9, "Seed " + seed);
                isOdd(end + 1) = mod(info.L, 2) == 1; %#ok<AGROW>
            end
            testCase.verifyTrue(any(isOdd) && any(~isOdd), "These seeds should give both odd and even lengths.");
        end

        function testDetectLevelsAndEndMeasures(testCase)
            % q(m) is the level that one of m squared Gaussian steps exceeds on average: a chance of 1/m each.
            rng(43);
            x = noiseXu(1000, 3, 1, 133);
            [~, info] = shapeNoise(x, 133, [], AlphaBand=[1 20]);
            chance = @(q) gammainc(q / 2, 0.5, "upper");      % of a squared standard normal above q
            testCase.verifyEqual(chance(info.qJ), 1 / (info.L - 1), "RelTol", 1e-9);
            testCase.verifyEqual(chance(info.qS), 1 / (info.L - 2), "RelTol", 1e-9);
            [step, curve] = endMeasures(x(info.i0:info.i1));
            testCase.verifyEqual(info.cJump, step, "RelTol", 1e-9);
            testCase.verifyEqual(info.cSlipMax, max(curve), "RelTol", 1e-9);
            testCase.verifyEqual(info.cSlip, mean(curve), "RelTol", 1e-9);
        end

        function testLongestSegmentIsChosenUnderEveryRule(testCase)
            % Works each rule out again, start by start. The segment returned must obey its rule, and at every longer length
            % at least one channel must have no segment that does.
            ruleArgs = {{"SegmentRule", "detect"}, ...
                {"SegmentRule", "budget", "SegmentBudget", 0.01}, ...
                {"SegmentRule", "tol", "FairShareTol", 1}};
            nNone = 0;
            for seed = 1:12
                rng(seed);
                x = noiseXu(220, 2 + (seed > 6), 1, 133);     % alpha 2, then 3
                if mod(seed, 2) == 0
                    x = [x, noiseXu(220, 1, 1, 133)]; %#ok<AGROW> two channels for even seeds
                end
                for args = ruleArgs
                    rule = args{1}{2};
                    level = 1;                            % FairShareTol; "detect" has no setting
                    if rule == "budget"
                        level = 0.01;
                    end
                    name = "Rule " + rule + ", seed " + seed;
                    longest = 119;                        % when there is none: nothing at 120 or more may obey
                    try
                        [~, info] = shapeNoise(x, 133, 1, args{1}{:}, AlphaBand=[1 20], AlphaTol=100, PeakCheck=false);
                        longest = info.L;
                    catch err
                        testCase.verifyEqual(string(err.identifier), "shapeNoise:noSegment", name);
                        nNone = nNone + 1;
                    end
                    for ch = 1:size(x, 2) * (longest >= 120)
                        testCase.verifyTrue(obeysRule(x(info.i0(ch):info.i1(ch), ch), rule, level), name);
                    end
                    for L = longest + 1:size(x, 1)
                        testCase.verifyFalse(everyChannelHasSegment(x, L, rule, level), name + ", length " + L);
                    end
                end
            end
            testCase.verifyLessThan(nNone, 18, "Most of the 36 cases should have a segment.");
        end

        function testReproducibleWithSeed(testCase)
            rng(10);  x = noiseXu(1200, 3.5, 1, 133);
            rng(3);  n1 = shapeNoise(x, 133, []);
            rng(3);  n2 = shapeNoise(x, 133, []);
            testCase.verifyEqual(n1, n2);
        end

        function testUncoveredZeroTailErrors(testCase)
            rng(11);  x = noiseXu(1000, 3.0, 1, 100);  x(end-19:end) = 0;
            testCase.verifyError(@() shapeNoise(x, 100, []), "shapeNoise:zeroTail");
        end

        function testPhaseSourceIsLegacyOnly(testCase)
            rng(12);  x = noiseXu(500, 2.0, 1, 100);
            testCase.verifyError(@() shapeNoise(x, 100, [], PhaseSource="white"), "shapeNoise:phaseSourceLegacyOnly");
        end

        function testConstantChannelErrors(testCase)
            testCase.verifyError(@() shapeNoise(ones(200, 1), 100, []), "shapeNoise:constant");
        end

        function testNoEndMatchedSegmentErrors(testCase)
            % A ramp: every segment's wrap step is (L-1) mean steps, far above any rule's level.
            rng(14);  x = (1:300)' + 0.01 * randn(300, 1);
            testCase.verifyError(@() shapeNoise(x, 100, []), "shapeNoise:noSegment");
        end

        function testSegmentTooShortForAlphaErrors(testCase)
            % 80 white samples with MinLength lowered to 32: a segment is found, but too short for estimateWhittleAlpha.
            rng(15);  x = randn(80, 1);
            testCase.verifyError(@() shapeNoise(x, 100, [], MinLength=32), "shapeNoise:segmentAlpha");
        end

        function testDefaultMinLengthIs120(testCase)
            % Known answer for the default: 119 samples is shorter than MinLength 120 (error, naming 120); 120 samples passes that check.
            rng(16);  x = noiseXu(400, 1.0, 1, 100);
            testCase.verifyError(@() shapeNoise(x(1:119), 100, [], AlphaBand=[1 20]), "shapeNoise:short");
            try
                shapeNoise(x(1:119), 100, [], AlphaBand=[1 20]);
            catch err
                testCase.verifySubstring(err.message, "MinLength 120");
            end
            try
                shapeNoise(x(1:120), 100, [], AlphaBand=[1 20]);
            catch err
                testCase.verifyNotEqual(string(err.identifier), "shapeNoise:short");
            end
            [~, info] = shapeNoise(x, 100, [], AlphaBand=[1 20]);
            testCase.verifyGreaterThanOrEqual(info.L, 120);
        end

        function testAlphaSizeErrors(testCase)
            rng(13);  X = noiseXu(600, 2.0, 1, 100);  X = [X, X(end:-1:1)];
            testCase.verifyError(@() shapeNoise(X, 100, [2 2 2]), "shapeNoise:alphaSize");
        end

        function testNoAcceptedDrawWarnsAndReturnsNaN(testCase)
            rng(14);  x = noiseXu(1500, 3.0, 1, 133);
            [n, info] = testCase.verifyWarning(@() shapeNoise(x, 133, 6.5, MaxDraw=3), "shapeNoise:noAcceptedDraw");
            testCase.verifyTrue(all(isnan(n)));
            testCase.verifyFalse(info.accepted);
            testCase.verifyEqual(info.nDraw, 3);
        end

        function testPeakInBandWarnsOncePerChannel(testCase)
            % The estimateWhittleAlpha peak check runs once per channel on its segment (the draws run without it), so a peak in
            % both channels gives exactly two warnings however many draws are made, and info records which channels and where.
            rng(21);  t = (0:2999)' / 240;
            X = [noiseXu(3000, 2.5, 1, 240, Phi=1), noiseXu(3000, 2.5, 1, 240, Phi=1)];
            X = X + 0.3 * std(X(:, 1)) * [sin(2 * pi * 10 * t), sin(2 * pi * 15 * t)];
            out = evalc("[n, info] = shapeNoise(X, 240, [], AlphaBand=[1 20], MaxDraw=20);");
            testCase.verifyEqual(numel(strfind(out, "Narrow peak in the band")), 2, out);
            testCase.verifyEqual(info.peakInBand, [true true]);
            testCase.verifyEqual(info.peakHz, [10 15], "AbsTol", 0.2);
            testCase.verifyEqual(size(n, 2), 2);
            rng(22);  clean = noiseXu(3000, 2.5, 1, 240, Phi=1);
            [~, info2] = testCase.verifyWarningFree(@() shapeNoise(clean, 240, [], AlphaBand=[1 20]));
            testCase.verifyFalse(info2.peakInBand);
            testCase.verifyTrue(isnan(info2.peakHz));
            [~, info3] = testCase.verifyWarningFree(@() shapeNoise(X(:, 1), 240, [], AlphaBand=[1 20], PeakCheck=false));
            testCase.verifyTrue(info3.peakInBand, "PeakCheck=false silences the warning but still records the hit.");
        end

        function testLegacyWarns(testCase)
            rng(15);  x = cumsum(randn(300, 1));
            testCase.verifyWarning(@() shapeNoise(x, 100, 2.0, Method="legacy"), "shapeNoise:legacyConstruction");
        end
    end
end

function shift = phaseShift(surrogate, source)
% Phase of the surrogate minus that of its source (its segment, or another surrogate), at the frequencies strictly between 0 and fs/2.
positive = 2:floor((numel(source) - 1) / 2) + 1;
ratio = fft(surrogate) ./ fft(source - mean(source));
shift = angle(ratio(positive));
end

function [step, curve] = endMeasures(x)
% Squared step across the join, and the two squared second differences there, over the segment's own means.
step = (x(1) - x(end))^2 / mean(diff(x).^2);
curve = [x(2) - 2 * x(1) + x(end), x(1) - 2 * x(end) + x(end - 1)].^2 / mean(diff(x, 2).^2);
end

function isMet = obeysRule(x, rule, level)
% The three rules as the help states them.
L = numel(x);
[step, curve] = endMeasures(x);
switch rule
    case "detect"
        q = @(m) 2 * gammaincinv(1 / m, 0.5, "upper");
        isMet = step <= q(L - 1) && all(curve <= q(L - 2));
    case "budget"
        isMet = step <= level * (L - 1) && sum(curve) <= level * (L - 2);    % share of the summed energy
    case "tol"
        isMet = step <= level && mean(curve) <= level;
end
end

function found = everyChannelHasSegment(x, L, rule, level)
found = true;
for ch = 1:size(x, 2)
    starts = 1:size(x, 1) - L + 1;
    found = found && any(arrayfun(@(i) obeysRule(x(i:i + L - 1, ch), rule, level), starts));
end
end
