function [n, info] = cetNoiseWrapper(options)
%CETNOISEWRAPPER Surrogate noise for the Central England Temperature series: a worked example.
%
%   [n, info] = cetNoiseWrapper(K=2)
%   [n, info] = cetNoiseWrapper(K=2, FirstYear=1900, LastYear=2020, AlphaBand=[0.5 5])
%   cet = cetNoiseWrapper(LoadOnly=true)      % just the monthly series
%
%   Loads the monthly HadCET series bundled in examples/data, removes the annual cycle with
%   harmonicTemplate (f0 = 1 per year) and makes the surrogate with shapeNoise. It shows the
%   toolbox on data that are not movement: fs is 12 samples per year, so every frequency is in
%   cycles per year.
%
%   This is an EXAMPLE, outside the range checked in the shapeNoise help. The whole series is
%   about 4400 months; use FirstYear to keep the segment search short.
%
% INPUTS (all name-value):
%   FirstYear - First calendar year (default 1659, the start of the series).
%   LastYear  - Last year (default [], the last complete year in the file).
%   K         - Number of harmonics of the annual cycle to strip. Required unless LoadOnly is
%               true; there is no default. Choose it with harmonicContent (see the example).
%   Window    - Template window in years (default 4).
%   AlphaBand - [fLow fHigh] in cycles per year, below 6 (default [0.5 5]).
%   File      - A HadCET monthly file in the Met Office format (default, the bundled one).
%   LoadOnly  - true: return the loaded series and do nothing else.
%   ShapeArgs - Cell array of further shapeNoise name-value pairs.
%
% OUTPUTS:
%   n    - Surrogate (info.shape.L months). With LoadOnly, the struct cet.
%   info - Struct: cet (year, month, value in degrees Celsius, fs = 12, unit), and template,
%          residual and shape as in shapeNoiseWrapper.
%
% ERRORS: cetNoiseWrapper:KRequired, noData, parse, lastYear, years, missing.
%
% EXAMPLE:
%   cet = cetNoiseWrapper(LoadOnly=true, FirstYear=1900, LastYear=2025);
%   K = harmonicContent(cet.value, 12, 1);                          % 2
%   [n, info] = cetNoiseWrapper(FirstYear=1900, LastYear=2025, K=K);
%
% DATA: Hadley Centre Central England Temperature (HadCET), monthly mean, degrees Celsius,
%   downloaded 2026-11-17 from www.metoffice.gov.uk/hadobs/hadcet/data/meantemp_monthly_totals.txt
%   (md5 837fb3a2ec05dc52c744cd5c11374630). A newer file may differ, because the series is revised
%   each year. Contains public sector information licensed under the Open Government Licence v3.0.
%   Source: Met Office Hadley Centre, www.metoffice.gov.uk/hadobs. If you publish work that uses
%   it, cite:
%   Parker, D. E., Legg, T. P., & Folland, C. K. (1992). A new daily Central England Temperature
%     series, 1772-1991. International Journal of Climatology, 12, 317-342.
%   Manley, G. (1974). Quarterly Journal of the Royal Meteorological Society, 100, 389-405 (the
%     monthly series before 1772).
%
% See also: harmonicContent, shapeNoiseWrapper, harmonicTemplate, shapeNoise
%
% Toolbox: fractalnoise

arguments
    options.FirstYear (1, 1) double {mustBeInteger} = 1659
    options.LastYear double {mustBeScalarOrEmpty} = []
    options.K double {mustBeScalarOrEmpty, mustBeInteger, mustBePositive} = []
    options.Window (1, 1) double = 4
    options.AlphaBand (1, 2) double = [0.5 5]
    options.File (1, 1) string = ""
    options.LoadOnly (1, 1) logical = false
    options.ShapeArgs (1, :) cell = {}
end

cet = loadHadCET(options.File, options.FirstYear, options.LastYear);
if options.LoadOnly
    n = cet;
    info = [];
    return
end
if isempty(options.K)
    error("cetNoiseWrapper:KRequired", ...
        "K, the number of harmonics of the annual cycle to strip, is required; there is no " + ...
        "default. Choose it with harmonicContent(cet.value, 12, 1) on " + ...
        "cet = cetNoiseWrapper(LoadOnly=true, ...) and pass K=..., e.g. cetNoiseWrapper(K=2).");
end

[n, parts] = shapeNoiseWrapper(cet.value, cet.fs, F0=1, K=options.K, Window=options.Window, ...
    AlphaBand=options.AlphaBand, ShapeArgs=options.ShapeArgs);
info = struct("cet", cet, "template", parts.template, "residual", parts.residual, ...
    "shape", parts.shape);
end

function cet = loadHadCET(file, firstYear, lastYear)
%LOADHADCET Monthly values of the chosen years, as one series.
if file == ""
    toolboxFolder = fileparts(mfilename("fullpath"));
    file = fullfile(toolboxFolder, "examples", "data", "HadCET_monthly_downloaded_20261117.txt");
end
if ~isfile(file)
    error("cetNoiseWrapper:noData", "The HadCET file is missing: %s", file);
end
[years, months] = readHadCET(file);

isPresent = months > -99;                            % the file marks a missing month as -99.9
isComplete = all(isPresent, 2);
lastComplete = years(find(isComplete, 1, "last"));
if isempty(lastYear)
    lastYear = lastComplete;
end
if lastYear > lastComplete
    error("cetNoiseWrapper:lastYear", ...
        "LastYear %d is after the last complete year in the file (%d).", lastYear, lastComplete);
end
isChosen = years >= firstYear & years <= lastYear;
if ~any(isChosen)
    error("cetNoiseWrapper:years", "No years in [%d, %d].", firstYear, lastYear);
end
if ~all(isComplete(isChosen))
    error("cetNoiseWrapper:missing", "Missing months inside the chosen years.");
end

chosenYears = years(isChosen);
valuesByYear = months(isChosen, :)';                 % 12-by-years, so that (:) runs through time
cet = struct( ...
    "year", repelem(chosenYears, 12), ...
    "month", repmat((1:12)', numel(chosenYears), 1), ...
    "value", valuesByYear(:), ...
    "fs", 12, ...
    "unit", "degC, cycles per year");
end

function [years, months] = readHadCET(file)
%READHADCET The data rows of a Met Office file: a year, twelve monthly values and an annual mean.
textLines = splitlines(string(fileread(file)));
rows = zeros(0, 13);
for k = 1:numel(textLines)
    numbers = sscanf(char(textLines(k)), "%f")';
    isDataRow = numel(numbers) == 14 && numbers(1) >= 1659 && numbers(1) == round(numbers(1));
    if isDataRow
        rows(end + 1, :) = numbers(1:13); %#ok<AGROW> a few hundred short rows
    end
end
if isempty(rows)
    error("cetNoiseWrapper:parse", "No data rows found in %s.", file);
end
years = rows(:, 1);
months = rows(:, 2:13);
end
