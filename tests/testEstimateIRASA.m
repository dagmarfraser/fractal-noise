classdef testEstimateIRASA < matlab.unittest.TestCase
%TESTESTIMATEIRASA Unit tests for estimateIRASA.m.
%
% Toolbox: fractalnoise
% Covers: output arities, Hset override, the PSD and Prewhiten options (v2), the CompareFieldTrip
% degraded-mode path, and the ComparePMTM resampling-free comparison
% (including pRaw plumbing source-equivalence against a direct pmtm
% call). All of the above use the toolbox's own noiseXu as the test
% signal generator, so they run standalone on any machine with only the
% toolbox directory on path.

    methods (TestClassSetup)
        function addToolboxPath(testCase)
            toolboxDir = fullfile(fileparts(mfilename("fullpath")), "..", "toolbox");
            addpath(toolboxDir);
            testCase.addTeardown(@() rmpath(toolboxDir));
            addFieldTrip(testCase);      % FRACTALNOISE_FIELDTRIP
        end
    end

    methods (Test)
        function testOffsetDoesNotChangeTheEstimate(testCase)
            % A constant offset is not noise. Before v2.1.0 an offset of 100 raised alphaEst by up to 0.76.
            rng(4);
            x = noiseXu(3000, 2, 1, 240);
            [a, s] = estimateIRASA(x, 240, 1, 20);
            [aOffset, sOffset] = estimateIRASA(x + 100, 240, 1, 20);
            testCase.verifyEqual([aOffset, sOffset], [a, s], "AbsTol", 1e-9);
        end

        function testFieldTripFailureWarns(testCase)
            % A stand-in FieldTrip whose analysis always fails, in a temporary folder ahead of any real one.
            standIn = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            writelines("function ft_defaults(), end", fullfile(standIn, "ft_defaults.m"));
            writelines(["function result = ft_freqanalysis(varargin)", "error(""standIn:fail"", ""made to fail"");", "end"], ...
                fullfile(standIn, "ft_freqanalysis.m"));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(standIn));
            rng(1);
            x = noiseXu(2000, 1.5, 1, 120);
            [~, ~, ~, ~, ftInfo] = testCase.verifyWarning( ...
                @() estimateIRASA(x, 120, 1, 30, CompareFieldTrip=true), "estimateIRASA:FieldTripFailed");
            testCase.verifyTrue(isnan(ftInfo.alphaFT));
            testCase.verifySubstring(ftInfo.message, "made to fail");
        end

        function testTwoOutputArity(testCase)
            rng(1);
            x = noiseXu(2000, 2.0, 3.0, 100);
            [a, s] = estimateIRASA(x, 100, 1.0, 25.0);
            testCase.verifyTrue(isscalar(a));
            testCase.verifyTrue(isscalar(s));
            testCase.verifyTrue(isfinite(a));
            testCase.verifyTrue(isfinite(s));
        end

        function testCustomHsetRuns(testCase)
            rng(2);
            x = noiseXu(2000, 2.0, 3.0, 100);
            [a, s] = estimateIRASA(x, 100, 1.0, 25.0, Hset=1.2:0.1:1.8);
            testCase.verifyTrue(isfinite(a));
            testCase.verifyTrue(isfinite(s));
        end

        function testDefaultFtInfoWhenNotRequested(testCase)
            rng(4);
            x = noiseXu(1500, 2.0, 3.0, 100);
            [~, ~, ~, ~, ftInfo] = estimateIRASA(x, 100, 1.0, 25.0);
            testCase.verifyFalse(ftInfo.available);
            testCase.verifyEqual(ftInfo.message, "CompareFieldTrip not requested");
        end

        function testCompareFieldTripDegradesGracefullyWhenUnavailable(testCase)
            testCase.assumeTrue(isempty(which("ft_defaults")), ...
                "FieldTrip is on the path on this machine; unavailable-path test not applicable.");
            rng(6);
            x = noiseXu(1500, 2.0, 3.0, 100);
            testCase.verifyWarning(@() estimateIRASA(x, 100, 1.0, 25.0, CompareFieldTrip=true), ...
                "estimateIRASA:NoFieldTrip");
            [~, ~, ~, ~, ftInfo] = estimateIRASA(x, 100, 1.0, 25.0, CompareFieldTrip=true); %#ok<ASGLU>
        end

        function testCompareFieldTripSuccessPathWhenAvailable(testCase)
            testCase.assumeTrue(~isempty(which("ft_defaults")), ...
                "FieldTrip not on path on this machine; success-path test not applicable.");
            rng(9);
            x = noiseXu(3000, 2.5, 4.0, 120);
            [alphaHB, ~, ~, ~, ftInfo] = testCase.verifyWarningFree(...
                @() estimateIRASA(x, 120, 1.0, 30.0, CompareFieldTrip=true));
            testCase.verifyTrue(ftInfo.available);
            testCase.verifyTrue(isfinite(ftInfo.alphaFT));
            testCase.verifyTrue(isfinite(ftInfo.gapHBFT));
            testCase.verifyEqual(ftInfo.gapHBFT, abs(alphaHB - ftInfo.alphaFT), "AbsTol", 1e-9);
            testCase.verifyEqual(ftInfo.message, "");
            % Sanity, not precision: two independent-ish IRASA implementations
            % on the same signal should not be wildly discrepant.
            testCase.verifyLessThan(ftInfo.gapHBFT, 1.0);
        end

        function testComparePMTMSuccessPath(testCase)
            % No external dependency (unlike CompareFieldTrip): should
            % always succeed when requested, regardless of machine.
            rng(9);
            x = noiseXu(3000, 2.5, 4.0, 120);
            [alphaHB, ~, ~, ~, ~, pmInfo] = testCase.verifyWarningFree(...
                @() estimateIRASA(x, 120, 1.0, 30.0, ComparePMTM=true));
            testCase.verifyTrue(pmInfo.available);
            testCase.verifyTrue(isfinite(pmInfo.alphaPM));
            testCase.verifyTrue(isfinite(pmInfo.gapHBPM));
            testCase.verifyEqual(pmInfo.gapHBPM, abs(alphaHB - pmInfo.alphaPM), "AbsTol", 1e-9);
            testCase.verifyEqual(pmInfo.message, "");
            % Sanity, not precision: HB and PM share the same PSD estimator
            % and differ only in the resampling-median step, so at this
            % alpha (comfortably inside the [-2,6] verified range) they
            % should not be wildly discrepant -- see
            % README_IRASAThreeWayAgreement_v001.md Section 3, alpha=2-3 rows.
            testCase.verifyLessThan(pmInfo.gapHBPM, 1.0);
        end

        function testDefaultPmInfoWhenNotRequested(testCase)
            rng(4);
            x = noiseXu(1500, 2.0, 3.0, 100);
            [~, ~, ~, ~, ~, pmInfo] = estimateIRASA(x, 100, 1.0, 25.0);
            testCase.verifyFalse(pmInfo.available);
            testCase.verifyEqual(pmInfo.message, "ComparePMTM not requested");
        end

        function testPRawMatchesDirectPmtmCall(testCase)
            % Source-equivalence for the pRaw plumbing added alongside
            % ComparePMTM: the h=1 PSD returned internally must be bit-
            % identical to calling pmtm(x,4,[],fs) directly -- this is
            % what ComparePMTM's alphaPM is fit on, so if this drifts,
            % ComparePMTM silently stops being the resampling-free
            % estimator it claims to be.
            rng(11);
            x = randn(2048, 1);
            x = x - mean(x);                         % as estimateIRASA does
            fs = 100;
            [pDirect, fDirect] = pmtm(x, 4, [], fs);

            [~, ~, ~, fVec, ~, pmInfo] = estimateIRASA(x, fs, 1.0, 25.0, ComparePMTM=true); %#ok<ASGLU>
            testCase.verifyEqual(fVec, fDirect);

            fitMask = fDirect >= 1.0 & fDirect <= 25.0 & pDirect > 0;
            pFit = polyfit(log10(fDirect(fitMask)), log10(pDirect(fitMask)), 1);
            alphaDirect = -pFit(1);
            testCase.verifyEqual(pmInfo.alphaPM, alphaDirect, "AbsTol", 1e-12);
        end

        function testNewOptionDefaultsAreUnchanged(testCase)
            rng(12);  x = noiseXu(2000, 3.0, 1.0, 240);
            [a1, s1, p1, f1] = estimateIRASA(x, 240, 1, 20);
            [a2, s2, p2, f2] = estimateIRASA(x, 240, 1, 20, PSD="pmtm", Prewhiten=0);
            testCase.verifyEqual([a1 s1], [a2 s2]);
            testCase.verifyTrue(isequaln(p1, p2));
            testCase.verifyEqual(f1, f2);
        end

        function testPrewhitenFixesBreakFreeOvershoot(testCase)
            % checkIRASAOptions: break-free alpha 4.5 at fs 240, N 3000 reads
            % about +2.1 high by default and within 0.1 with Prewhiten=2.
            % Measured with the pre-2.0 resampling, so it is pinned to Resampling="legacy".
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture("estimateIRASA:legacyResampling"));
            rng(13);
            X = cell2mat(arrayfun(@(~) noiseXu(3000, 4.5, 1, 240, Phi=1), 1:10, 'UniformOutput', false));
            aDef = arrayfun(@(j) estimateIRASA(X(:, j), 240, 1, 20, Resampling="legacy"), 1:10);
            aPw  = arrayfun(@(j) estimateIRASA(X(:, j), 240, 1, 20, Prewhiten=2, Resampling="legacy"), 1:10);
            testCase.verifyGreaterThan(median(aDef), 5.5, "Default overshoot on break-free noise has changed; update RANGE in the help and validation/measuredLimits.md.");
            testCase.verifyLessThan(abs(median(aPw) - 4.5), 0.25);
        end

        function testWelchRunsAndReturnsWelchGrid(testCase)
            rng(14);  x = noiseXu(3000, 2.0, 1.0, 240);
            [a, s, p, f] = estimateIRASA(x, 240, 1, 20, PSD="welch");
            testCase.verifyTrue(isfinite(a) && isfinite(s));
            testCase.verifyEqual(numel(p), numel(f));
            testCase.verifyEqual(numel(f), 1024 / 2 + 1);   % nfft = 1024 for a 1024-sample segment
        end

        function testPrewhitenWithFieldTripErrors(testCase)
            testCase.verifyError(@() estimateIRASA(randn(500, 1), 100, 1, 20, Prewhiten=1, CompareFieldTrip=true), ...
                "estimateIRASA:prewhitenFieldTrip");
        end

        function testResamplingDefaultIsIrasa(testCase)
            rng(15);  x = noiseXu(2000, 3.0, 1.0, 240);
            [a1, s1, p1, f1] = testCase.verifyWarningFree(@() estimateIRASA(x, 240, 1, 20));
            [a2, s2, p2, f2] = estimateIRASA(x, 240, 1, 20, Resampling="irasa");
            testCase.verifyEqual([a1 s1], [a2 s2]);
            testCase.verifyTrue(isequaln(p1, p2));
            testCase.verifyEqual(f1, f2);
        end

        function testLegacyResamplingWarns(testCase)
            rng(17);  x = noiseXu(2000, 2.0, 1.0, 240);
            testCase.verifyWarning(@() estimateIRASA(x, 240, 1, 20, Resampling="legacy"), "estimateIRASA:legacyResampling");
        end

        function testIrasaResamplingRemovesPeak(testCase)
            % A 10 Hz sine on alpha-1.5 noise: the default removes the peak, "legacy" keeps it (documented).
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture("estimateIRASA:legacyResampling"));
            fs = 240;  N = 3000;  t = (0:N-1)' / fs;
            for psd = ["pmtm", "welch"]
                dI = zeros(1, 10);  dT = zeros(1, 10);
                for j = 1:10
                    rng(100 + j);  x = noiseXu(N, 1.5, 1, fs) + 0.5 * sin(2*pi*10*t + 2*pi*rand);
                    [~, ~, pI, f] = estimateIRASA(x, fs, 1, 20, PSD=psd);
                    [~, ~, pT] = estimateIRASA(x, fs, 1, 20, PSD=psd, Resampling="legacy");
                    dI(j) = testEstimateIRASA.peakDb(f, pI);  dT(j) = testEstimateIRASA.peakDb(f, pT);
                end
                testCase.verifyLessThan(median(dI), 4, "The default left the 10 Hz peak in pFractal (" + psd + ").");
                testCase.verifyGreaterThan(median(dT), 10, "Resampling=""legacy"" now removes peaks (" + psd + "); update the help text.");
            end
        end

        function testIrasaResamplingAgreesOnPeakFreeNoise(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture("estimateIRASA:legacyResampling"));
            fs = 240;  aI = zeros(1, 10);  aT = zeros(1, 10);
            for j = 1:10
                rng(200 + j);  x = noiseXu(3000, 2.0, 1, fs);
                aI(j) = estimateIRASA(x, fs, 1, 20);
                aT(j) = estimateIRASA(x, fs, 1, 20, Resampling="legacy");
            end
            testCase.verifyLessThan(abs(median(aI) - 2.0), 0.2);
            testCase.verifyLessThan(abs(median(aI) - median(aT)), 0.15);
        end

        function testIrasaResamplingWithPrewhitenOnSteepBreakFree(testCase)
            % Per-h recolouring: break-free alpha 4.5 must come back with Prewhiten=2 under "irasa", both PSDs.
            for psd = ["pmtm", "welch"]
                a = zeros(1, 10);
                for j = 1:10
                    rng(300 + j);  x = noiseXu(3000, 4.5, 1, 240, Phi=1);
                    a(j) = estimateIRASA(x, 240, 1, 20, PSD=psd, Prewhiten=2, Resampling="irasa");
                end
                testCase.verifyLessThan(abs(median(a) - 4.5), 0.3, "PSD = " + psd);
            end
        end

        function testIrasaResamplingMasksAboveValidRange(testCase)
            rng(16);  x = noiseXu(2000, 2.0, 1, 240);
            [~, s, p, f] = estimateIRASA(x, 240, 1, 20, Resampling="irasa");
            testCase.verifyTrue(all(isnan(p(f * 1.9 >= 120))));
            testCase.verifyTrue(all(isfinite(p(f >= 1 & f <= 20))));
            testCase.verifyTrue(isfinite(s));
        end

        function testIrasaResamplingBandTooHighErrors(testCase)
            testCase.verifyError(@() estimateIRASA(randn(2000, 1), 100, 1, 30, Resampling="irasa"), "estimateIRASA:irasaBand");
        end

        function testSigmaOfUnitWhiteNoise(testCase)
            % The valid band stops at 1/1.9 of fs/2, so it holds that share of the variance of white noise.
            rng(6);
            x = randn(20000, 1);
            [a, s] = estimateIRASA(x, 100, 1, 20);
            testCase.verifyEqual(s, sqrt(1 / 1.9), "AbsTol", 0.03);
            testCase.verifyEqual(a, 0, "AbsTol", 0.1);
        end

        function testSigmaIsTheStandardDeviationOfSteepNoise(testCase)
            % Steep noise has almost all its power inside the valid band, so sigmaEst must be close to std(x), whatever the
            % size of x. White noise cannot show an error of sqrt(2), because the part of its band that is missing hides it.
            for method = ["pmtm", "welch"]
                for alpha = [2, 3]
                    ratio = NaN(20, 1);
                    for r = 1:20
                        rng(100 * alpha + r);
                        x = noiseXu(3000, alpha, 2.5, 240);
                        [~, s] = estimateIRASA(x, 240, 1, 20, PSD=method);
                        ratio(r) = s / std(x);
                    end
                    testCase.verifyEqual(median(ratio), 1, "AbsTol", 0.15, method + ", alpha " + alpha);
                end
            end
        end

        function testLegacySigmaIsUnchanged(testCase)
            % "legacy" keeps the v1.x value, sqrt(2) times the square root of the integral.
            rng(8);
            x = noiseXu(3000, 2, 1, 240);
            [~, s, power, frequency] = estimateIRASA(x, 240, 1, 20, Resampling="legacy");
            valid = ~isnan(power) & power > 0;
            testCase.verifyEqual(s, sqrt(2 * trapz(frequency(valid), power(valid))), "RelTol", 1e-12);
        end

        function testPeakLeavesNoHumpInFractalSpectrum(testCase)
            % A strong 10 Hz sine on break-free alpha-1.5 noise: the median over Hset removes it, so pFractal stays close to a
            % straight line in log-log (worst deviation 0.12-0.14 in log10 here; a mean over Hset leaves 0.6 or more).
            for sd = 7:9
                rng(sd);  t = (0:1/100:60)';  x = noiseXu(numel(t), 1.5, 1, 100, Phi=1) + 1.5 * sin(2 * pi * 10 * t);
                [~, ~, pF, fV] = estimateIRASA(x, 100, 1, 20);
                m = fV >= 1 & fV <= 20 & ~isnan(pF);
                p = polyfit(log10(fV(m)), log10(pF(m)), 1);
                testCase.verifyLessThan(max(abs(log10(pF(m)) - polyval(p, log10(fV(m))))), 0.3, sprintf("Seed %d.", sd));
            end
        end
    end

    methods (Static)
        function d = peakDb(f, p)
            % Peak in 9.5-10.5 Hz over the median of 7-8.5 and 12-14 Hz, in dB.
            nb = (f >= 7 & f <= 8.5) | (f >= 12 & f <= 14);
            d = 10 * log10(max(p(f >= 9.5 & f <= 10.5)) / median(p(nb), 'omitnan'));
        end
    end
end
