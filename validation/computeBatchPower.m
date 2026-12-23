function result = computeBatchPower()
%COMPUTEBATCHPOWER Power of the warning of summariseShapeNoiseBatch against the number of channels.
%   result = computeBatchPower()
%
%   The function warns when the number of accepted channels is significantly below 95% (exact
%   one-sided binomial test, level 0.01). For batches of 60 to 140 channels this finds the largest
%   count that warns, by calling the function itself, and then the chance of that count or fewer
%   when the true share is 85%. Exact: no random numbers.
%
%   result  table: nChannels, largestLowCount, power. Prints the sizes with a power of at least 80%.
%
%   Quoted in the summariseShapeNoiseBatch help. Needs base MATLAB only. Takes a few seconds.
here = fileparts(mfilename("fullpath"));
originalPath = addpath(fullfile(here, "..", "toolbox"));
restorePath = onCleanup(@() path(originalPath));
previousWarnings = warning("off", "shapeNoise:lowAcceptance");
restoreWarnings = onCleanup(@() warning(previousWarnings));

trueShare = 0.85;
sizes = (60:140)';
largestLowCount = NaN(size(sizes));
power = NaN(size(sizes));
for i = 1:numel(sizes)
    n = sizes(i);
    count = n;
    while ~warnsFor(count, n)
        count = count - 1;
    end
    largestLowCount(i) = count;
    k = 0:count;
    logChoose = gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1);
    power(i) = sum(exp(logChoose + k * log(trueShare) + (n - k) * log(1 - trueShare)));
end
result = table(sizes, largestLowCount, power, VariableNames=["nChannels", "largestLowCount", "power"]);
fprintf("Power at least 80%% at: %s\n", join(string(sizes(power >= 0.8)), " "));
fprintf("Smallest size from which it stays there, up to %d: %d\n", ...
    sizes(end), sizes(find(power < 0.8, 1, "last") + 1));
end

function isLow = warnsFor(nAccepted, nChannels)
%WARNSFOR Does the function call this batch low?
info = struct("Method", "endMatched", "accepted", true, "nDraw", 1);
infos = repmat({info}, 1, nChannels);
for i = nAccepted + 1:nChannels
    infos{i}.accepted = false;
end
S = summariseShapeNoiseBatch(infos, MinChannels=1);
isLow = S.decision == "low";
end
