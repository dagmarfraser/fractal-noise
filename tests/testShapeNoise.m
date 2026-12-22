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
