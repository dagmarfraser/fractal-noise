function results = runResearchCodeChecks(srcFolder)
%RUNRESEARCHCODECHECKS Compare the toolbox with the research code it was written from.
%   results = runResearchCodeChecks(srcFolder)
%
%   srcFolder is the src folder of https://github.com/dagmarfraser/velocity-curvature-power-law-simulation
%   Any difference, or a missing file, is an error. The path is restored afterwards.
arguments
    srcFolder (1, 1) string {mustBeFolder}
end
here = fileparts(mfilename("fullpath"));
oldPath = path;
restorePath = onCleanup(@() path(oldPath));
addpath(srcFolder, fullfile(srcFolder, "functions"));
addpath(fullfile(here, "..", "..", "toolbox"));          % last, so that the toolbox comes first on the path
results = runtests(fullfile(here, "testAgainstResearchCode.m"));
fprintf("%d of %d comparisons agree.\n", nnz([results.Passed]), numel(results));
assertSuccess(results);
end
