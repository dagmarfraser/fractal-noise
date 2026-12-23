function S = summariseShapeNoiseBatch(infos, options)
%SUMMARISESHAPENOISEBATCH Share of shapeNoise calls that worked, with a warning when it is low.
%
%   S = summariseShapeNoiseBatch(infos)
%   S = summariseShapeNoiseBatch(infos, Margin=0.95, Standard=0.99, Level=0.01, MinChannels=90)
%
%   One shapeNoise call has one or two channels, so a percentage means something only across many
%   calls. This function takes their info outputs and reports the share of channels with an
%   accepted draw and the number of tries. Low acceptance is a warning, never an error.
%
%   Two reference levels are used differently:
%     Margin (95%) decides the warning, shapeNoise:lowAcceptance. It is given when the number
%       accepted is significantly below Margin by an exact one-sided binomial test at Level, with
%       at least MinChannels channels. The 95% is a convention, chosen after the results on real
%       data were seen.
%     Standard (99%) is what shapeNoise reaches on noise of known exponent once a segment is
%       found (alpha 0.5 to 4.5). The test against it is reported and never warns.
%
% INPUTS:
%   infos       - Info outputs of shapeNoise (Method "endMatched"): a cell array of structs, or a
%                 struct array. A call that ended in an error returns no info: count those
%                 yourself.
%   Margin      - Share the warning tests against (0.95).
%   Standard    - Share reported for information (0.99).
%   Level       - One-sided significance level of both tests (0.01).
%   MinChannels - Fewest channels for which the warning is tested (90). With the default Margin and
%                 Level, a true share of 85% is detected with a power of at least 80% at every size
%                 from 90 to 140 (validation/computeBatchPower.m). Sizes 82 to 85 reach it too, but
%                 86 to 89 do not.
%
% OUTPUT:
%   S - Struct:
%       nInfos, nChannels, nAccepted
%       acceptance          share of channels accepted
%       perDrawAcceptance   accepted channels over all draws made
%       triesMedian, triesP90   tries per channel (a channel with no accepted draw counts MaxDraw)
%       pValue              chance of nAccepted or fewer if the true share were Margin; NaN when
%                           not tested
%       pValueStandard      the same for Standard, always computed
%       belowStandard       true when pValueStandard < Level
%       decision            "ok", "low" (warned) or "tooFew" (not tested)
%       Margin, Standard, Level, MinChannels   as used
%
% LIMIT: channels are treated as independent. The two axes of one movement are related, which
%   makes the test somewhat too ready to warn.
%
% ERRORS: summariseShapeNoiseBatch:empty, badInfo.
%
% EXAMPLE:
%   infos = cell(1, 100);
%   for k = 1:100
%       [~, infos{k}] = shapeNoise(noiseXu(1000, 2, 1, 100), 100, [], AlphaBand=[1 20]);
%   end
%   S = summariseShapeNoiseBatch(infos);
%
% See also: shapeNoise, estimateWhittleAlpha
%
% Toolbox: fractalnoise

arguments
    infos
    options.Margin (1, 1) double ...
        {mustBeGreaterThan(options.Margin, 0), mustBeLessThan(options.Margin, 1)} = 0.95
    options.Standard (1, 1) double ...
        {mustBeGreaterThan(options.Standard, 0), mustBeLessThan(options.Standard, 1)} = 0.99
    options.Level (1, 1) double ...
        {mustBeGreaterThan(options.Level, 0), mustBeLessThan(options.Level, 1)} = 0.01
    options.MinChannels (1, 1) double {mustBeInteger, mustBePositive} = 90
end

[accepted, tries, nInfos] = collectChannels(infos);
nChannels = numel(accepted);
nAccepted = nnz(accepted);
acceptance = nAccepted / nChannels;

% For information only
pValueStandard = binomialLowerTail(nAccepted, nChannels, options.Standard);

% The test that can warn
isTested = nChannels >= options.MinChannels;
if isTested
    pValue = binomialLowerTail(nAccepted, nChannels, options.Margin);
    isLow = pValue < options.Level;
    if isLow
        decision = "low";
        warnLowAcceptance(nAccepted, nChannels, options.Margin, pValue);
    else
        decision = "ok";
    end
else
    pValue = NaN;
    decision = "tooFew";
end

sortedTries = sort(tries);
S = struct( ...
    "nInfos", nInfos, ...
    "nChannels", nChannels, ...
    "nAccepted", nAccepted, ...
    "acceptance", acceptance, ...
    "perDrawAcceptance", nAccepted / sum(tries), ...
    "triesMedian", median(tries), ...
    "triesP90", sortedTries(ceil(0.9 * nChannels)), ...
    "pValue", pValue, ...
    "pValueStandard", pValueStandard, ...
    "belowStandard", pValueStandard < options.Level, ...
    "Margin", options.Margin, ...
    "Standard", options.Standard, ...
    "Level", options.Level, ...
    "MinChannels", options.MinChannels, ...
    "decision", decision);
end

function warnLowAcceptance(nAccepted, nChannels, margin, pValue)
%WARNLOWACCEPTANCE The warning, and what to look at.
warning("shapeNoise:lowAcceptance", ...
    "%d of %d channels (%.1f%%) had an accepted draw, significantly below the %.1f%% margin " + ...
    "(one-sided binomial p = %.2g). On real data this usually means the residual is not a " + ...
    "clean power law, or that AlphaTol is tight for this record length. Inspect the " + ...
    "residual's spectrum (info.dAlpha, info.Lfrac, a spectrum plot), then consider a larger " + ...
    "MaxDraw or a looser AlphaTol, and report the acceptance share.", ...
    nAccepted, nChannels, 100 * nAccepted / nChannels, 100 * margin, pValue);
end

function [accepted, tries, nInfos] = collectChannels(infos)
%COLLECTCHANNELS One entry per channel, from every info struct.
if isstruct(infos)
    infos = num2cell(infos);
end
if ~iscell(infos)
    error("summariseShapeNoiseBatch:badInfo", ...
        "infos must be a cell array of shapeNoise info structs, or a struct array.");
end
nInfos = numel(infos);
if nInfos == 0
    error("summariseShapeNoiseBatch:empty", ...
        "infos is empty: there is no batch to summarise.");
end

accepted = false(0, 1);
tries = zeros(0, 1);
for k = 1:nInfos
    checkInfo(infos{k}, k);
    accepted = [accepted; infos{k}.accepted(:)]; %#ok<AGROW> one or two channels each
    tries = [tries; double(infos{k}.nDraw(:))]; %#ok<AGROW>
end
end

function checkInfo(info, k)
%CHECKINFO Error unless infos{k} is the info of an end-matched shapeNoise call.
if ~isstruct(info) || ~isscalar(info) || ~isfield(info, "accepted") || ~isfield(info, "nDraw")
    error("summariseShapeNoiseBatch:badInfo", ...
        "infos{%d} is not an end-matched shapeNoise info struct (fields accepted and nDraw " + ...
        "are needed).", k);
end
if ~islogical(info.accepted) || isempty(info.accepted)
    error("summariseShapeNoiseBatch:badInfo", ...
        "infos{%d}.accepted must be a non-empty logical array.", k);
end
nAccepted = numel(info.accepted);
nTries = numel(info.nDraw);
if nAccepted ~= nTries
    error("summariseShapeNoiseBatch:badInfo", ...
        "infos{%d}: accepted has %d channels but nDraw has %d.", k, nAccepted, nTries);
end
tries = info.nDraw;
if ~isnumeric(tries) || any(~isfinite(tries)) || any(tries < 1) || any(tries ~= round(tries))
    error("summariseShapeNoiseBatch:badInfo", ...
        "infos{%d}.nDraw must hold positive whole numbers.", k);
end
end

function p = binomialLowerTail(x, n, q)
%BINOMIALLOWERTAIL P(X <= x) for X ~ Binomial(n, q), summed on the log scale (base MATLAB only).
i = (0:x)';
logChoose = gammaln(n + 1) - gammaln(i + 1) - gammaln(n - i + 1);
logTerm = logChoose + i * log(q) + (n - i) * log1p(-q);
p = min(1, sum(exp(logTerm)));
end
