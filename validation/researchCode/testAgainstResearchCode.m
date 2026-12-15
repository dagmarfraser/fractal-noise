classdef testAgainstResearchCode < matlab.unittest.TestCase
%TESTAGAINSTRESEARCHCODE Do the toolbox functions still give the results of the research code they were written from?
%   Not part of the test suite. Run it with runResearchCodeChecks, which puts the research code on the path; see README.md.

    methods (TestClassSetup)
        function needResearchCode(testCase)
            needed = ["XuNoise_v002", "generateCustomNoise_v004", "iraAlphaSigma_v003", "alphaPWLW_v001", "endToEndSegment_v006", "endMatchedNoise_v001", "chi2inv"];
            missing = needed(arrayfun(@(f) exist(f, "file") ~= 2, needed));
            testCase.fatalAssertEmpty(missing, "Not on the path: " + strjoin(missing, ", ") + ". Use runResearchCodeChecks (see README.md).");
        end
    end

    methods (Test)
        function testNoiseXuMatchesXuNoise(testCase)
            rng(42);
            n1 = noiseXu(2000, 2.0, 1.5, 60);
            rng(42);
            n2 = XuNoise_v002(2000, 2.0, 1.5, 60, 0.99);
            testCase.verifyEqual(n1, n2);
        end

        function testNoiseXuMatchesGenerateCustomNoise(testCase)
            rng(7);
            nOld = generateCustomNoise_v004(1000, 3.0, 1.0, 100);
            rng(7);
            nNew = noiseXu(1000, 3.0, 1.0, 100);
            testCase.verifyEqual(nOld, nNew);
        end

        function testLegacyIRASAMatchesIraAlphaSigma(testCase)
            rng(23);
            x = generateCustomNoise_v004(3000, 3.5, 5.0, 120);
            fLow = 1.0; fHigh = 30.0; fs = 120;

            [a1, s1, p1, f1] = iraAlphaSigma_v003(x, fs, fLow, fHigh);
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture("estimateIRASA:legacyResampling"));
            [a2, s2, p2, f2] = estimateIRASA(x, fs, fLow, fHigh, Resampling="legacy");   % the source is the legacy form

            testCase.verifyEqual(a1, a2);
            testCase.verifyEqual(s1, s2);
            testCase.verifyTrue(isequaln(p1, p2), ...
                "pFractal must match source including NaN positions (isequaln, not isequal).");
            testCase.verifyEqual(f1, f2);
        end

        function testKneeFitMatchesSourceScript(testCase)
            fs = 133;
            fitBandLow = 1.0;
            wideFitLow = 0.15;
            fHigh = fs / 2.2;
            hset = 1.1:0.05:1.9;
            phiXu = 0.99;
            fKneeXu = (1 - phiXu) * fs / (2 * pi);

            rng(5);
            x = generateCustomNoise_v004(900, 2.5, 3.0, fs);
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture("estimateIRASA:legacyResampling"));   % the source script is the legacy form
            sig = x - mean(x);

            lorentzLog10 = @(th, f) th(1) - (th(3) / 2) .* log10(10 ^ (2 * th(2)) + f .^ 2);
            fminOpts = optimset("Display", "off", "TolFun", 1e-10, "TolX", 1e-10, "MaxFunEvals", 10000);

            [~, ~, pFrac, fVec] = iraAlphaSigma_v003(sig, fs, wideFitLow, fHigh, hset);
            fVec = fVec(:); pFrac = pFrac(:);

            maskS = fVec >= fitBandLow & fVec <= fHigh & ~isnan(pFrac) & pFrac > 0;
            pCS = polyfit(log10(fVec(maskS)), log10(pFrac(maskS)), 1);
            alphaStdOld = -pCS(1);

            maskW = fVec >= wideFitLow & fVec <= fHigh & ~isnan(pFrac) & pFrac > 0;
            fW = fVec(maskW); logPW = log10(pFrac(maskW)); nW = numel(fW);
            pCW = polyfit(log10(fW), logPW, 1);
            bW = pCW(2); alphaW = -pCW(1);
            rssF = sum((logPW - (bW - alphaW * log10(fW))) .^ 2);
            aicF = nW * log(rssF / nW) + 2 * 2;

            sseFn = @(th) sum((logPW - lorentzLog10(th, fW)) .^ 2);
            starts = [bW, log10(fKneeXu), alphaW; bW, log10(wideFitLow), alphaW; bW, log10(fitBandLow), alphaW];
            bestRss = Inf; thBest = starts(1, :);
            for si = 1:size(starts, 1)
                [thTry, rssTry] = fminsearch(sseFn, starts(si, :), fminOpts);
                if rssTry < bestRss
                    bestRss = rssTry; thBest = thTry;
                end
            end
            kneeHzOld = 10 ^ thBest(2);
            daicOld = nW * log(bestRss / nW) + 2 * 3 - aicF;

            result = checkSpectralKnee(x, fs, FitBandLow=fitBandLow, WideBandLow=wideFitLow, ...
                Hset=hset, ExtraKneeStarts=fKneeXu, Resampling="legacy");

            testCase.verifyEqual(result.alphaStd, alphaStdOld, "AbsTol", 1e-9);
            testCase.verifyEqual(result.alphaWide, alphaW, "AbsTol", 1e-9);
            testCase.verifyEqual(result.kneeHz, kneeHzOld, "AbsTol", 1e-6);
            testCase.verifyEqual(result.deltaAIC, daicOld, "AbsTol", 1e-6);
        end

        function testWhittleMatchesAlphaPWLW(testCase)
            rng(11);  x = noiseXu(2400, 4.5, 1, 240);
            [a1, k1] = estimateWhittleAlpha(x, 240, 1, 20);
            [a2, k2] = alphaPWLW_v001(x, 240, [1 20]);
            testCase.verifyEqual(a1, a2, "AbsTol", 1e-10);
            testCase.verifyEqual(k1, k2);
        end

        function testLegacySurrogateMatchesShapeXu(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture("shapeNoise:legacyConstruction"));
            rng(11);
            resid = cumsum(randn(500, 1));
            resid = resid - mean(resid);
            fs = 100;
            alpha = 3.0;

            % Reconstruct source shapeXu_local inline (private local
            % function, not independently callable).
            rng(99);
            sigOld = std(resid, 0, 1);
            eEmpOld = abs(fft(resid));
            baseOld = generateCustomNoise_v004(numel(resid), alpha, sigOld, fs);
            fbOld = fft(baseOld);
            foutOld = eEmpOld .* exp(1i * angle(fbOld));
            nOld = real(ifft(foutOld));
            sNOld = std(nOld, 0, 1);
            if sNOld > 0
                nOld = nOld * (sigOld / sNOld);
            end

            rng(99);
            nNew = shapeNoise(resid, fs, alpha, Method="legacy");

            testCase.verifyEqual(nOld, nNew);
        end

        function testEndMatchedSurrogateMatchesSource(testCase)
            % Default ("detect"): same segment as endToEndSegment_v006 and same draws as endMatchedNoise_v001.
            rng(5);  R = [noiseXu(1500, 4.0, 1, 133), noiseXu(1500, 3.5, 1, 133)];
            [a0, a1] = endToEndSegment_v006(R, Rule="detect");
            sMaj = R(a0(1):a1(1), 1);  sMin = R(a0(2):a1(2), 2);
            aSeg = [alphaPWLW_v001(sMaj, 133, [1 20]), alphaPWLW_v001(sMin, 133, [1 20])];
            rng(77);  [oMaj, oMin] = endMatchedNoise_v001(sMaj, sMin, 133, aSeg(1), aSeg(2));
            rng(77);  [n, info] = shapeNoise(R, 133, aSeg, MinLength=5);
            testCase.verifyEqual([info.i0; info.i1], [a0; a1]);
            testCase.verifyEqual(n, [oMaj, oMin], "AbsTol", 1e-12);
        end

        function testSegmentRulesMatchSource(testCase)
            % All three rules give endToEndSegment_v006's segment; "detect" levels equal chi2inv's.
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture( ...
                ["shapeNoise:noAcceptedDraw", "shapeNoise:estimateFailed"]));   % only the segment is under test here
            rng(6);  R = [noiseXu(1200, 4.5, 1, 240), noiseXu(1200, 3.0, 1, 240)];
            args = {{"detect", {}, {}}, {"budget", {"SegmentBudget", 0.01}, {"Budget", 0.01}}, {"tol", {}, {"Tol", 1}}};
            for k = 1:numel(args)
                [rule, mine, theirs] = args{k}{:};
                [a0, a1, src] = endToEndSegment_v006(R, "Rule", rule, theirs{:});
                [~, info] = shapeNoise(R, 240, 3, "SegmentRule", rule, mine{:}, MinLength=5, MaxDraw=1);
                testCase.verifyEqual([info.i0; info.i1], [a0; a1], "rule " + rule);
                testCase.verifyEqual([info.cJump, info.cSlip, info.cSlipMax], [src.cJump, src.cSlip, src.cSlipMax], ...
                    "RelTol", 1e-12, "rule " + rule);
                if rule == "detect"
                    testCase.verifyEqual([info.qJ, info.qS], [src.qJ, src.qS], "RelTol", 1e-10);
                end
            end
        end
    end
end
