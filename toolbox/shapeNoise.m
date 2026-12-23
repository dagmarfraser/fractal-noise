function [n, info] = shapeNoise(resid, fs, alpha, options)
%SHAPENOISE Surrogate noise with the amplitude spectrum of a measured residual.
%
%   [n, info] = shapeNoise(resid, fs, [])      % target alpha = the segment's own (recommended)
%   [n, info] = shapeNoise(resid, fs, alpha)   % accept draws near this slope instead (see alpha)
%   [n, info] = shapeNoise(___, AlphaBand=[1 20], AlphaTol=0.3, MaxDraw=20, MinLength=120)
%   [n, info] = shapeNoise(___, CheckUncovered=false)       % allow exact zeros at the ends
%   [n, info] = shapeNoise(___, SegmentRule="budget", SegmentBudget=0.01)
%   [n, info] = shapeNoise(___, SegmentRule="tol", FairShareTol=1)
%   n = shapeNoise(resid, fs, alpha, Method="legacy")       % 1.x construction; warns
%   n = shapeNoise(resid, fs, alpha, Method="legacy", PhaseSource="white")
%
% METHOD (end-matched random phases, the default since v2.0.0):
%   1. Segment. Find the longest length L at which every channel of resid has a sub-segment whose
%      ends meet. A Fourier surrogate repeats end to end, so ends that do not meet put a jump in
%      it, and the jump spreads over all frequencies (Schreiber & Schmitz 2000). The ends meet
%      when the squared wrap-around step is at most q(L-1) times the segment's mean squared step,
%      and each of the two squared wrapped second differences at most q(L-2) times their mean
%      square. Our convention: the join may be as large as the step that about one in L of the
%      segment's own steps would exceed. q(n) = chi2inv(1 - 1/n, 1) is that level for independent
%      Gaussian steps (7.0, 10.8 and 12.9 for n = 120, 1000 and 3000), so it is approximate for
%      steep noise. It follows from the length, so there is no tolerance to tune (SegmentRule
%      "detect"). Each channel takes its own best segment of that common length.
%   2. Surrogate. Keep the FFT amplitudes of the segment and draw every phase at random. This keeps
%      the segment's standard deviation; the mean is zero.
%   3. Alpha selection. Accept a draw when its exponent (estimateWhittleAlpha) is within AlphaTol
%      of the target; make up to MaxDraw draws per channel. The estimate differs between draws
%      although their amplitudes are the same, because the estimator differences and tapers the
%      series, so it depends on the phases too.
%
%   The surrogate has length L, not numel(resid), and whatever you add the noise to must have
%   length L too. Under "detect" the wrap adds at most q(L-1)/(L-1) to the energy of the first
%   difference (3.0% at L 280, 1.1% at 1000, 0.4% at 3000).
%
%   On two public tablet datasets the velocity and acceleration noise of the surrogate is that of
%   the segment it was built from: median ratio 1.00 (validation/tabletSmoothing/
%   checkSurrogateDerivatives). Keeping the amplitudes makes this nearly certain, so it shows only
%   that joining the ends does no harm. The 1.x construction made 1-27% of its surrogates more
%   than 0.5 too shallow, on synthetic noise of alpha 3 to 6 (validation/
%   checkShapeNoiseLegacyVsEndMatched.m and checkShapeNoiseMechanism.m).
%
% INPUTS:
%   resid - Residual, real N-by-C matrix (one column per channel, e.g. the two axes of a
%           movement) or a vector. Pass only the part a template covered: a stretch left at
%           exactly zero would feed a step into the surrogate, and is an error.
%   fs    - Sampling rate in cycles per unit of time: Hz for movement, 12 per year for monthly
%           data. AlphaBand is in the same unit.
%   alpha - Target exponent: [] (each channel's segment alpha), a scalar, or 1-by-C. A target you
%           give cannot change the slope of the surrogate: the amplitudes come from the segment, so
%           the target only decides which draws are accepted. One far from the segment's own slope
%           rejects all MaxDraw draws, and that channel comes back NaN with a warning. Under
%           "legacy" alpha is the exponent of the carrier.
%   Method         - "endMatched" (default) or "legacy".
%   AlphaBand      - [fLow fHigh] for estimateWhittleAlpha, 0 < fLow < fHigh < fs/2, or
%                    "kinematic" = [1, min(20, fs/2 - 1)] Hz, chosen for hand movement
%                    (validation/bandChoice.md). If you give no band the kinematic one is used
%                    with a warning, because it assumes movement data in Hz. A broad bump, a
%                    noise floor or a device filter inside the band biases the exponent: plot
%                    the spectrum.
%   AlphaTol       - Accept a draw when |alpha(draw) - target| <= AlphaTol (0.3, about 2 standard
%                    deviations of the estimate; validation/reportToleranceTable.py).
%   MaxDraw        - Draws per channel before giving up (20). A channel with no accepted draw is
%                    returned as NaN, with a warning and info.accepted false.
%   MinLength      - Shortest segment searched (120 samples). Shorter segments are often too
%                    short for estimateWhittleAlpha; lower it only if you check the exponent
%                    yourself (validation/rangeEvidence.md).
%   SegmentRule    - How a segment's ends must meet:
%                    "detect" (default) wrap step <= q(L-1), and each wrapped second difference
%                             <= q(L-2), times the segment's mean squared difference;
%                    "budget" the wrap adds at most SegmentBudget of the segment's first- and
%                             second-difference energy;
%                    "tol"    wrap step and mean wrapped second difference <= FairShareTol times
%                             the mean terms (the v2.0.0 drafts; stricter at long L).
%                    "detect" is preferred because it treats a join like any other step at every
%                    length. "tol" at 1 refuses about a third of ordinary steps, so segments come
%                    out shorter than they need to be. "budget" changes with length: at 1% it allows
%                    a step of 1.1 RMS steps at 120 samples and 5.5 at 3000, against 2.6 and 3.6 for
%                    "detect" (independent Gaussian steps; validation/compareSegmentRules.m).
%   SegmentBudget  - Energy share for "budget", in (0, 1). Required there; no default.
%   FairShareTol   - Tolerance for "tol" (1).
%   CheckUncovered - true (default): 3 or more exact zeros at either end of a channel are an error.
%                    Zeros in the middle are not looked for. false: skip the check, for data with
%                    legitimate zeros (counts, rainfall).
%   PeakCheck      - true (default): warn when a narrow peak in the band would bias the exponent
%                    of a segment (a harmonic left after the template: raise K). Runs once per
%                    channel. false only silences the warning.
%   PhaseSource    - "legacy" only: "xu" (default), "white", "pinknoise", "dsp" or a function
%                    handle @(M, fs, alpha).
%
% OUTPUTS:
%   n    - L-by-C surrogate, or numel(resid)-by-1 under "legacy".
%   info - Struct (under "legacy" it holds Method only). Per channel unless stated:
%          i0, i1       first and last sample of the segment in resid. Compare a surrogate with
%                       resid(i0:i1), not with the whole record.
%          L, Lfrac     segment length, and L/N (scalars)
%          alphaTarget  target exponent
%          accepted     true when a draw was accepted
%          nDraw        draws made
%          dAlpha       exponent of the accepted draw minus the target
%          nEstFail     draws whose exponent could not be estimated (counted as rejected)
%          peakInBand, peakHz   result of the peak check
%          cJump        squared wrap step over the segment's mean squared step
%          cSlip, cSlipMax      mean and larger squared wrapped second difference over the
%                       segment's mean squared second difference
%          qJ, qS       the "detect" levels q(L-1) and q(L-2) (scalars)
%          Method, SegmentRule, AlphaBand   as used
%
% RANGE, measured on break-free noise of known exponent (validation/rangeEvidence.md):
%     alpha -0.75 to 2.5   validated: at most 1.3% of series fail
%     alpha 2.75           8% fail
%     alpha 2.95 to 4      25-51% fail
%     alpha 4.25 to 4.75   69-92% fail
%     alpha 4.95 to 6.75   96-100% fail
%   A failure is an error, or a channel returned as NaN with a warning; it never comes back as
%   noise. Steeper series work when they have a low-frequency break or leak, as movement
%   recordings do: two public tablet datasets, each axis alone with AlphaBand [1 20], gave a
%   surrogate for 188 of 188 axes and 694 of 718 (medians of 300 repeats; ranges 187-188 and
%   685-700; validation/tabletSmoothing/checkRealAcceptance).
%   These checks cover fs 120-300 Hz, N 1000 and 3000 and the band 1-20 Hz. For longer records,
%   other bands or other units, compare the surrogate with your data before relying on it.
%
% LIMITS:
%   - All draws have exactly the segment's amplitudes, so they vary less than independent
%     repeats of the noise would.
%   - The join is tested for position and slope only. A jump in acceleration can pass, which matters
%     if you use the noise for jerk.
%   - Only the amplitude spectrum is kept: non-Gaussian structure is not reproduced.
%   - Channels get independent phases, so coherence between channels is not kept.
%   - Only the two ends of each channel are checked for runs of exact zeros. A stretch in the middle
%     that the template did not cover is not detected.
%   - Failures are not random. On break-free noise steeper series fail more often (see RANGE), so
%     dropping failed recordings can leave a shallower sample. Report the failures per group when
%     you compare groups.
%   - The segment search costs up to O(N^2) when only short segments match (steep, long records).
%   - Across many calls, summariseShapeNoiseBatch shows departures from a clean power law.
%
% LEGACY: Method="legacy" is the 1.x construction, bit for bit: the residual's FFT amplitudes on
%   the phases of a carrier noise. At alpha 3-6 some surrogates come out too shallow. Kept only to
%   reproduce earlier results; warns on every call.
%
% ERRORS: shapeNoise:nonFinite, zeroTail, constant, short (record shorter than MinLength),
%   noSegment, segmentAlpha, alphaBand, alphaSize, alphaNotFinite, segmentBudget,
%   phaseSourceLegacyOnly. Only under Method="legacy": legacyVector, legacyAlpha, InvalidCarrier,
%   PinknoiseUnavailable, DspUnavailable, UnknownPhaseSource.
% WARNINGS: shapeNoise:defaultAlphaBand, noAcceptedDraw, estimateFailed, legacyConstruction, and
%   estimateWhittleAlpha:peakInBand and peakCheckIncomplete (a segment has too few frequencies in
%   the band for the whole peak check). Only under Method="legacy": PinknoiseAlphaMismatch and
%   DspAlphaClamped. peakCheckNotRun: you gave alpha, and the exponent of a segment could not be
%   estimated, so it was not checked for peaks either (info.peakInBand is false).
%
% EXAMPLE:
%   resid = noiseXu(3000, 2, 1, 100);
%   [n, info] = shapeNoise(resid, 100, [], AlphaBand=[1 20]);
%
% REFERENCES:
%   Schreiber, T., & Schmitz, A. (2000). Surrogate time series. Physica D, 142, 346-382
%     (segment measures adapted from Eqs. 16-17: these divide by the total variance and compare the
%     two end slopes once; here the divisor is the mean squared step, each side of the join is
%     tested, and there is a limit).
%   Nakamura, T., Small, M., & Hirata, Y. (2006). Testing for nonlinearity in irregular
%     fluctuations with long-term trends. Physical Review E, 74, 026205 (longest-first search).
%
% See also: estimateWhittleAlpha, noiseXu, estimateIRASA, summariseShapeNoiseBatch
%
% Toolbox: fractalnoise

arguments
    resid double {mustBeReal}
    fs (1, 1) double {mustBePositive}
    alpha double = []
    options.Method (1, 1) string ...
        {mustBeMember(options.Method, ["endMatched", "legacy"])} = "endMatched"
    options.AlphaTol (1, 1) double {mustBePositive} = 0.3
    options.MaxDraw (1, 1) double {mustBeInteger, mustBePositive} = 20
    options.SegmentRule (1, 1) string ...
        {mustBeMember(options.SegmentRule, ["detect", "budget", "tol"])} = "detect"
    options.SegmentBudget double = []
    options.FairShareTol (1, 1) double {mustBePositive} = 1
    options.MinLength (1, 1) double ...
        {mustBeInteger, mustBeGreaterThanOrEqual(options.MinLength, 5)} = 120
    options.AlphaBand = [NaN NaN]
    options.CheckUncovered (1, 1) logical = true
    options.PeakCheck (1, 1) logical = true
    options.PhaseSource = ""
end

if options.Method == "legacy"
    n = legacySurrogate(resid, fs, alpha, options.PhaseSource);
    info = struct("Method", "legacy");
    return
end

%% Check the inputs
phaseSourceIsText = isstring(options.PhaseSource) || ischar(options.PhaseSource);
if ~phaseSourceIsText || string(options.PhaseSource) ~= ""
    error("shapeNoise:phaseSourceLegacyOnly", ...
        "PhaseSource applies only to Method=""legacy""; the end-matched surrogate uses " + ...
        "uniformly random phases.");
end
if isvector(resid)
    resid = resid(:);
end
if any(~isfinite(resid), "all")
    error("shapeNoise:nonFinite", "resid contains NaN or Inf.");
end
band = resolveAlphaBand(options.AlphaBand, fs);
if options.CheckUncovered
    checkUncoveredEnds(resid);
end
if any(std(resid, 0, 1) == 0)                % exactly zero: every sample is equal
    error("shapeNoise:constant", "a channel of resid is constant.");
end
if options.SegmentRule == "budget"
    checkSegmentBudget(options.SegmentBudget);
end

%% 1. Segment
[firstSample, lastSample, segment] = findEndMatchedSegments(resid, options);
[nSamples, nChannels] = size(resid);
sources = NaN(segment.L, nChannels);
for ch = 1:nChannels
    sources(:, ch) = resid(firstSample(ch):lastSample(ch), ch);
end

%% 2. Target exponent and peak check, once per channel, on its segment
[segmentAlpha, peakInBand, peakHz] = measureSegments(sources, nSamples, fs, band, ...
    options.PeakCheck, alpha);
target = chooseTarget(alpha, segmentAlpha);

%% 3. Draw surrogates until one has the target exponent
n = NaN(segment.L, nChannels);
nDraw = zeros(1, nChannels);
accepted = false(1, nChannels);
dAlpha = NaN(1, nChannels);
nEstFail = zeros(1, nChannels);
lastFailure = "";
for ch = 1:nChannels
    draw = drawUntilAccepted(sources(:, ch), target(ch), fs, band, ...
        options.AlphaTol, options.MaxDraw);
    n(:, ch) = draw.surrogate;
    nDraw(ch) = draw.nDraw;
    accepted(ch) = draw.accepted;
    dAlpha(ch) = draw.dAlpha;
    nEstFail(ch) = draw.nEstFail;
    if draw.failure ~= ""
        lastFailure = draw.failure;
    end
end

%% Report
if ~all(accepted)
    warning("shapeNoise:noAcceptedDraw", ...
        "No draw within AlphaTol = %.2f of the target in MaxDraw = %d tries for " + ...
        "channel(s) %s; returned as NaN.", ...
        options.AlphaTol, options.MaxDraw, mat2str(find(~accepted)));
end
if any(nEstFail > 0)
    warning("shapeNoise:estimateFailed", ...
        "estimateWhittleAlpha failed on %d draw(s) (counted as rejected; info.nEstFail). " + ...
        "Last message: %s", sum(nEstFail), lastFailure);
end
info = struct( ...
    "Method", "endMatched", ...
    "SegmentRule", options.SegmentRule, ...
    "i0", firstSample, ...
    "i1", lastSample, ...
    "L", segment.L, ...
    "Lfrac", segment.L / nSamples, ...
    "cJump", segment.cJump, ...
    "cSlip", segment.cSlip, ...
    "cSlipMax", segment.cSlipMax, ...
    "qJ", segment.qJ, ...
    "qS", segment.qS, ...
    "alphaTarget", target, ...
    "nDraw", nDraw, ...
    "accepted", accepted, ...
    "dAlpha", dAlpha, ...
    "nEstFail", nEstFail, ...
    "AlphaBand", band, ...
    "peakInBand", peakInBand, ...
    "peakHz", peakHz);
end

%% ------------------------------------------------------------------ checks

function band = resolveAlphaBand(requested, fs)
%RESOLVEALPHABAND The [fLow fHigh] to use, from a pair, "kinematic" or nothing.
%   Nothing given means the kinematic band with a warning, because it assumes data in Hz.
kinematicBand = [1, min(20, fs/2 - 1)];
isPair = isnumeric(requested) && numel(requested) == 2;

if isstring(requested) || ischar(requested)
    if string(requested) ~= "kinematic"
        error("shapeNoise:alphaBand", ...
            "AlphaBand must be a [fLow fHigh] pair or ""kinematic"", got ""%s"".", ...
            string(requested));
    end
    band = kinematicBand;
elseif isPair && all(isnan(requested))
    band = kinematicBand;
    warning("shapeNoise:defaultAlphaBand", ...
        "AlphaBand not given: using the kinematic default [%g %g] (the band validated on " + ...
        "hand-movement residuals, fs in Hz). For other data pass AlphaBand=[fLow fHigh] in " + ...
        "the units of fs, or AlphaBand=""kinematic"" to silence this warning.", ...
        band(1), band(2));
elseif isPair && all(isfinite(requested)) && requested(1) > 0 && requested(2) > requested(1)
    band = double(requested(:)');
else
    error("shapeNoise:alphaBand", ...
        "AlphaBand must be [fLow fHigh] with 0 < fLow < fHigh, or ""kinematic"".");
end

if band(2) >= fs/2 || band(2) <= band(1)
    error("shapeNoise:alphaBand", ...
        "The alpha band [%g %g] is invalid for fs = %g (needs fLow < fHigh < fs/2). The " + ...
        "kinematic default assumes fs of several tens of Hz; pass AlphaBand for other data.", ...
        band(1), band(2), fs);
end
end

function checkUncoveredEnds(resid)
%CHECKUNCOVEREDENDS Error when a channel starts or ends with a run of exact zeros.
%   Such a run is a stretch the template did not cover, not noise.
longestAllowed = 2;
for ch = 1:size(resid, 2)
    nonZero = find(resid(:, ch) ~= 0);
    if isempty(nonZero)
        continue                             % an all-zero channel is caught as constant
    end
    nLeading = nonZero(1) - 1;
    nTrailing = size(resid, 1) - nonZero(end);
    if nLeading > longestAllowed || nTrailing > longestAllowed
        error("shapeNoise:zeroTail", ...
            "channel %d has %d leading and %d trailing samples of exactly zero (an " + ...
            "uncovered template stretch?). Pass only the covered residual.", ...
            ch, nLeading, nTrailing);
    end
end
end

function checkSegmentBudget(budget)
%CHECKSEGMENTBUDGET Error unless SegmentBudget is one number in (0, 1).
isValid = isscalar(budget) && budget > 0 && budget < 1;
if ~isValid
    error("shapeNoise:segmentBudget", ...
        "SegmentRule=""budget"" needs a SegmentBudget in (0, 1).");
end
end

%% ----------------------------------------------------------- 1. the segment

function [firstSample, lastSample, segment] = findEndMatchedSegments(resid, options)
%FINDENDMATCHEDSEGMENTS Longest common length at which every channel has a segment whose ends meet.
%   Tries every length from the whole record down to MinLength, and every start at each length,
%   and stops at the first length that works for all channels. The longest one wins even if a
%   shorter one joins better, because length gives finer frequency resolution.
[nSamples, nChannels] = size(resid);
if nSamples < options.MinLength
    error("shapeNoise:short", "resid has %d samples, fewer than MinLength %d.", ...
        nSamples, options.MinLength);
end

% Running sums, so the mean squared difference of any segment is one subtraction
stepEnergy = [zeros(1, nChannels); cumsum(diff(resid).^2)];
curveEnergy = [zeros(1, nChannels); cumsum(diff(resid, 2).^2)];

firstSample = NaN(1, nChannels);
lastSample = NaN(1, nChannels);
for L = nSamples:-1:options.MinLength
    first = (1:nSamples - L + 1)';           % every possible start at this length
    last = first + L - 1;
    meanStep = (stepEnergy(last, :) - stepEnergy(first, :)) / (L - 1);
    meanCurve = (curveEnergy(last - 1, :) - curveEnergy(first, :)) / (L - 2);

    % Squared differences across the wrap, where the last sample is followed by the first
    wrapStep = (resid(first, :) - resid(last, :)).^2;
    wrapCurveAtStart = (resid(first + 1, :) - 2 * resid(first, :) + resid(last, :)).^2;
    wrapCurveAtEnd = (resid(first, :) - 2 * resid(last, :) + resid(last - 1, :)).^2;

    mismatch = endMismatch(wrapStep ./ meanStep, wrapCurveAtStart, wrapCurveAtEnd, ...
        meanCurve, L, options);
    mismatch(~isfinite(mismatch)) = Inf;     % a flat segment has no differences to compare with
    [smallest, best] = min(mismatch, [], 1);
    if all(smallest <= 1)
        firstSample = first(best)';
        lastSample = last(best)';
        break
    end
end
if any(isnan(firstSample))
    error("shapeNoise:noSegment", ...
        "no length of %d or more samples has an end-matched segment in all %d channels " + ...
        "(SegmentRule ""%s"").", options.MinLength, nChannels, options.SegmentRule);
end
segment = describeSegments(resid, firstSample, lastSample, options.SegmentRule);
end

function mismatch = endMismatch(stepRatio, curveAtStart, curveAtEnd, meanCurve, L, options)
%ENDMISMATCH How badly the ends meet, scaled so that 1 is the most the chosen rule allows.
switch options.SegmentRule
    case "detect"
        stepPart = stepRatio / largestExpected(L - 1);
        curvePart = max(curveAtStart, curveAtEnd) ./ meanCurve / largestExpected(L - 2);
    case "budget"
        budget = options.SegmentBudget;
        stepPart = stepRatio / (budget * (L - 1));
        curvePart = (curveAtStart + curveAtEnd) / 2 ./ meanCurve / (budget * (L - 2) / 2);
    case "tol"
        stepPart = stepRatio / options.FairShareTol;
        curvePart = (curveAtStart + curveAtEnd) / 2 ./ meanCurve / options.FairShareTol;
    otherwise
        % Not reached: the arguments block allows only the three rules above
end
mismatch = max(stepPart, curvePart);
end

function level = largestExpected(n)
%LARGESTEXPECTED Level q(n) that, on average, one of n squared independent Gaussian steps exceeds.
%   In units of the mean squared step: chi2inv(1 - 1/n, 1), written with base MATLAB only.
level = 2 * erfcinv(1 / n)^2;
end

function segment = describeSegments(resid, firstSample, lastSample, rule)
%DESCRIBESEGMENTS End measures of the chosen segments, for info.
nChannels = numel(firstSample);
L = lastSample(1) - firstSample(1) + 1;
segment = struct("L", L, "qJ", NaN, "qS", NaN, ...
    "cJump", NaN(1, nChannels), "cSlip", NaN(1, nChannels), "cSlipMax", NaN(1, nChannels));
if rule == "detect"
    segment.qJ = largestExpected(L - 1);
    segment.qS = largestExpected(L - 2);
end
for ch = 1:nChannels
    x = resid(firstSample(ch):lastSample(ch), ch);
    meanStep = mean(diff(x).^2);
    meanCurve = mean(diff(x, 2).^2);
    curveAtStart = (x(2) - 2 * x(1) + x(end))^2;
    curveAtEnd = (x(1) - 2 * x(end) + x(end - 1))^2;
    segment.cJump(ch) = (x(1) - x(end))^2 / meanStep;
    segment.cSlip(ch) = (curveAtStart + curveAtEnd) / 2 / meanCurve;
    segment.cSlipMax(ch) = max(curveAtStart, curveAtEnd) / meanCurve;
end
end

%% ------------------------------------------------------------ 2. the target

function [segmentAlpha, peakInBand, peakHz] = measureSegments(sources, nSamples, fs, band, ...
    peakCheck, alpha)
%MEASURESEGMENTS Exponent of each segment (one per column of sources), and the peak check.
%   With alpha = [] the segment's exponent becomes the target, so a segment that cannot be
%   estimated is an error. With a given alpha only the peak check is needed, and a segment that
%   cannot be estimated gives a warning, because the check did not run.
[L, nChannels] = size(sources);
segmentAlpha = NaN(1, nChannels);
peakInBand = false(1, nChannels);
peakHz = NaN(1, nChannels);
for ch = 1:nChannels
    try
        [segmentAlpha(ch), ~, whittle] = estimateWhittleAlpha(sources(:, ch), fs, ...
            band(1), band(2), PeakCheck=peakCheck);
        if whittle.peakRatio > whittle.peakThreshold
            peakInBand(ch) = true;
            peakHz(ch) = whittle.peakHz;
        end
    catch cause
        if isempty(alpha)
            failure = MException("shapeNoise:segmentAlpha", ...
                "channel %d: the exponent of the end-matched segment (L = %d of %d samples) " + ...
                "could not be estimated: %s", ch, L, nSamples, cause.message);
            throw(addCause(failure, cause));
        elseif peakCheck
            warning("shapeNoise:peakCheckNotRun", ...
                "channel %d: the end-matched segment was not checked for peaks, because its " + ...
                "exponent could not be estimated: %s", ch, cause.message);
        end
    end
end
end

function target = chooseTarget(alpha, segmentAlpha)
%CHOOSETARGET One target exponent per channel: the given alpha, or that of the segment.
nChannels = numel(segmentAlpha);
if isempty(alpha)
    target = segmentAlpha;
elseif isscalar(alpha)
    target = repmat(alpha, 1, nChannels);
elseif numel(alpha) == nChannels
    target = alpha(:)';
else
    error("shapeNoise:alphaSize", ...
        "alpha must be [], a scalar, or one value per channel (%d).", nChannels);
end
if any(~isfinite(target))
    error("shapeNoise:alphaNotFinite", "target alpha is not finite.");
end
end

%% ------------------------------------------------------------- 3. the draws

function draw = drawUntilAccepted(source, target, fs, band, alphaTol, maxDraw)
%DRAWUNTILACCEPTED Random-phase copies of one segment until one has the target exponent.
draw = struct("surrogate", NaN(numel(source), 1), "nDraw", maxDraw, "accepted", false, ...
    "dAlpha", NaN, "nEstFail", 0, "failure", "");
amplitude = abs(fft(source - mean(source)));
for k = 1:maxDraw
    candidate = randomPhaseCopy(amplitude, std(source));
    try
        % No peak check here: it ran once, on the segment
        gap = estimateWhittleAlpha(candidate, fs, band(1), band(2), PeakCheck=false) - target;
    catch err
        draw.nEstFail = draw.nEstFail + 1;   % a rejected draw; the caller reports it
        draw.failure = string(err.message);
        continue
    end
    if abs(gap) <= alphaTol
        draw.surrogate = candidate;
        draw.nDraw = k;
        draw.accepted = true;
        draw.dAlpha = gap;
        return
    end
end
end

function x = randomPhaseCopy(amplitude, sigma)
%RANDOMPHASECOPY Real series with the given FFT amplitudes, uniformly random phases and SD sigma.
L = numel(amplitude);
nPositive = floor((L - 1) / 2);              % frequencies strictly between 0 and Nyquist
positive = 2:nPositive + 1;
mirrored = L:-1:L - nPositive + 1;           % the matching negative frequencies

spectrum = zeros(L, 1);
spectrum(positive) = amplitude(positive) .* exp(2i * pi * rand(nPositive, 1));
spectrum(mirrored) = conj(spectrum(positive));    % makes the series real
if mod(L, 2) == 0
    nyquist = L/2 + 1;
    spectrum(nyquist) = amplitude(nyquist) * sign(randn);   % real, so only its sign is free
end

% The amplitudes already fix the mean (0) and the SD, so the next two lines only correct rounding
x = real(ifft(spectrum));
x = x - mean(x);
x = x / std(x) * sigma;
end

%% ------------------------------------------------------------------ legacy

function n = legacySurrogate(resid, fs, alpha, phaseSource)
%LEGACYSURROGATE The 1.x construction, unchanged: the residual's amplitudes on a carrier's phases.
%   F = |FFT(resid)| .* exp(1i*angle(FFT(carrier))), then real(ifft(F)) rescaled to std(resid).
warning("shapeNoise:legacyConstruction", ...
    "Method=""legacy"" is the 1.x construction: at alpha 3-6 a tail of surrogates comes out " + ...
    "more than 0.5 too shallow. It is kept only to reproduce earlier results.");
if ~isvector(resid) || isempty(resid)
    error("shapeNoise:legacyVector", "Method=""legacy"" takes a non-empty vector residual.");
end
if ~isscalar(alpha)
    error("shapeNoise:legacyAlpha", "Method=""legacy"" needs a scalar carrier alpha.");
end
if (isstring(phaseSource) || ischar(phaseSource)) && string(phaseSource) == ""
    phaseSource = "xu";
end

resid = resid(:);
nSamples = numel(resid);
sigma = std(resid, 0, 1);
if sigma == 0                                % exactly zero: every sample is equal
    n = zeros(nSamples, 1);
    return
end

carrier = legacyCarrier(phaseSource, nSamples, fs, alpha, sigma);
if ~isreal(carrier) || ~iscolumn(carrier) || numel(carrier) ~= nSamples
    error("shapeNoise:InvalidCarrier", ...
        "Phase carrier must return a real column vector of length %d.", nSamples);
end

amplitude = abs(fft(resid));
carrierPhase = angle(fft(carrier));
n = real(ifft(amplitude .* exp(1i * carrierPhase)));
currentSigma = std(n, 0, 1);
if currentSigma > 0
    n = n * (sigma / currentSigma);
end
end

function carrier = legacyCarrier(phaseSource, nSamples, fs, alpha, sigma)
%LEGACYCARRIER Noise whose phases the 1.x construction borrows.
%   sigma is passed to noiseXu only to reproduce 1.x exactly; it has no effect on the result,
%   because only the carrier's phases are used.
if isa(phaseSource, "function_handle")
    carrier = phaseSource(nSamples, fs, alpha);
    return
end

phaseSource = lower(string(phaseSource));
switch phaseSource
    case "xu"
        carrier = noiseXu(nSamples, alpha, sigma, fs);

    case "white"
        carrier = randn(nSamples, 1);

    case "pinknoise"
        if exist("pinknoise", "file") ~= 2 && exist("pinknoise", "builtin") == 0
            error("shapeNoise:PinknoiseUnavailable", ...
                "PhaseSource=""pinknoise"" requires the pinknoise function " + ...
                "(Audio Toolbox), which is not on the path.");
        end
        if isfinite(alpha) && abs(alpha - 1) > 0.3
            warning("shapeNoise:PinknoiseAlphaMismatch", ...
                "PhaseSource=""pinknoise"" is a fixed alpha~1 carrier; requested " + ...
                "alpha=%.2f is not used to shape it.", alpha);
        end
        carrier = pinknoise(nSamples);

    case "dsp"
        if exist("dsp.ColoredNoise", "class") ~= 8
            error("shapeNoise:DspUnavailable", ...
                "PhaseSource=""dsp"" requires dsp.ColoredNoise (DSP System " + ...
                "Toolbox), which is not installed.");
        end
        clampedAlpha = min(max(alpha, -2), 2);
        if clampedAlpha ~= alpha
            warning("shapeNoise:DspAlphaClamped", ...
                "PhaseSource=""dsp"" (dsp.ColoredNoise) supports " + ...
                "InverseFrequencyPower in [-2, 2]; requested alpha=%.2f " + ...
                "clamped to %.2f.", alpha, clampedAlpha);
        end
        generator = dsp.ColoredNoise(InverseFrequencyPower=clampedAlpha, ...
            SamplesPerFrame=nSamples, NumChannels=1);
        carrier = generator();

    otherwise
        error("shapeNoise:UnknownPhaseSource", ...
            "Unrecognised PhaseSource ""%s"". Use ""xu"", ""white"", " + ...
            """pinknoise"", ""dsp"", or a function handle.", phaseSource);
end
end
