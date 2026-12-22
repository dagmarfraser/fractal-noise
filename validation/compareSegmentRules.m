function allowed = compareSegmentRules()
%COMPARESEGMENTRULES Largest step across the join that each shapeNoise SegmentRule allows.
%   allowed = compareSegmentRules()
%
%   For segments of 120, 1000 and 3000 samples, the largest wrap-around step in units of the RMS step
%   of the segment, under "detect", "budget" (SegmentBudget 0.01) and "tol" (FairShareTol 1). share is
%   the percentage of ordinary steps that are no larger, so that a join of that size passes, for
%   independent Gaussian steps. Theory only, no data and no random numbers. Prints and returns a table.
%
%   Quoted in the shapeNoise help and in measuredLimits.md.
L = [120; 1000; 3000];
nSteps = L - 1;
detect = sqrt(2) * erfcinv(1 ./ nSteps);     % one step in nSteps is larger, on average
budget = sqrt(0.01 * nSteps);                % 1% of the summed squared steps
tol = ones(size(L));                         % the mean squared step itself
share = @(steps) 100 * erf(steps / sqrt(2));
allowed = table(L, detect, budget, tol, share(detect), share(budget), share(tol), 'VariableNames', ...
    {'L', 'detect', 'budget', 'tol', 'shareDetect', 'shareBudget', 'shareTol'});
disp(allowed)
end
