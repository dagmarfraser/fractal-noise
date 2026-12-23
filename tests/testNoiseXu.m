classdef testNoiseXu < matlab.unittest.TestCase
%TESTNOISEXU Unit tests for noiseXu.m.
%
% Toolbox: fractalnoise
% Covers: edge cases (zero amplitude, arguments-block validation), and a
% known-alpha recovery check (regression net per TODO Item 7).

    methods (TestClassSetup)
        function addToolboxPath(testCase)
            toolboxDir = fullfile(fileparts(mfilename("fullpath")), "..", "toolbox");
            addpath(toolboxDir);
            testCase.addTeardown(@() rmpath(toolboxDir));
        end
    end

    methods (Test)
        function testOverflowIsAnError(testCase)
            rng(1);
            testCase.verifyError(@() noiseXu(3000, 400, 1, 100, Phi=1), "noiseXu:nonFinite");
        end

        function testAmplitudeIsTheStandardDeviation(testCase)
            % An amplitude other than 1, because at 1 a generator that ignored it would pass too.
            rng(2);
            testCase.verifyEqual(std(noiseXu(500, 2, 2.5)), 2.5, "RelTol", 1e-9);
        end

        function testZeroAmplitudeReturnsExactZeros(testCase)
            z = noiseXu(50, 1.0, 0);
            testCase.verifyTrue(all(z == 0));
            testCase.verifyEqual(numel(z), 50);
        end

        function testPhiOverrideRuns(testCase)
            n = noiseXu(500, 1.0, 1.0, 100, Phi=0.995);
            testCase.verifyEqual(numel(n), 500);
            testCase.verifyEqual(std(n), 1.0, "AbsTol", 1e-9);
        end

        function testDefaultTwoArgCall(testCase)
            n = noiseXu(200, 0.5);
            testCase.verifyEqual(numel(n), 200);
            testCase.verifyEqual(std(n), 1.0, "AbsTol", 1e-9);
        end

        function testRejectsNonPositiveN(testCase)
            testCase.verifyError(@() noiseXu(-5, 1.0), "MATLAB:validators:mustBePositive");
        end

        function testRejectsPhiOutOfRange(testCase)
            testCase.verifyError(@() noiseXu(100, 1.0, 1.0, 100, Phi=1.01), ...
                "MATLAB:validators:mustBeLessThanOrEqual");
            testCase.verifyError(@() noiseXu(100, 1.0, 1.0, 100, Phi=0), ...
                "MATLAB:validators:mustBeGreaterThan");
        end

        function testPhiOneIsBreakFree(testCase)
            % Phi = 1 is allowed (v2) and has no GGM break: below the default
            % break (0.0016*fs = 0.38 Hz at fs 240) the Phi = 1 spectrum keeps
            % its slope, while Phi = 0.99 flattens. Prototype (rng 21, 10
            % series): Phi 1 median 3.19, Phi 0.99 median 1.40.
            rng(21);
            a1 = arrayfun(@(~) estimateWhittleAlpha(noiseXu(12000, 3, 1, 240, Phi=1), 240, 0.1, 1), 1:10);
            a9 = arrayfun(@(~) estimateWhittleAlpha(noiseXu(12000, 3, 1, 240), 240, 0.1, 1), 1:10);
            testCase.verifyLessThan(abs(median(a1) - 3), 0.4);
            testCase.verifyLessThan(median(a9), 2.2);
        end

        function testKnownAlphaRecoveryWithinTolerance(testCase)
            % Regression net: a direct pmtm log-log slope fit on a long
            % realisation should recover the requested alpha within a
            % generous tolerance. Not a precision estimator test (see
            % estimateIRASA for that); this only guards against a gross
            % regression in the generator itself.
            rng(1);
            N = 4000;
            fs = 100;
            targetAlpha = 2.0;
            n = noiseXu(N, targetAlpha, 5.0, fs);
            [pxx, f] = pmtm(n, 4, [], fs);
            fitMask = f >= 1 & f <= fs / 4 & pxx > 0;
            fit = polyfit(log10(f(fitMask)), log10(pxx(fitMask)), 1);
            recoveredAlpha = -fit(1);
            testCase.verifyEqual(recoveredAlpha, targetAlpha, "AbsTol", 0.6);
        end
    end
end
