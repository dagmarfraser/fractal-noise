function row = describeCounts(counts)
%DESCRIBECOUNTS One table row describing a count over replicates.
%   accepted is the median; accepted5 and accepted95 are nearest-rank percentiles, so a count stays
%   a count; acceptedSE is the standard error of the mean over replicates.
sorted = sort(counts(:));
n = numel(sorted);
nearestRank = @(percent) sorted(max(1, ceil(percent / 100 * n)));
row = table(median(sorted), nearestRank(5), nearestRank(95), sorted(1), sorted(end), ...
    mean(sorted), std(sorted) / sqrt(n), 'VariableNames', ...
    {'accepted', 'accepted5', 'accepted95', 'acceptedMin', 'acceptedMax', 'acceptedMean', 'acceptedSE'});
end
