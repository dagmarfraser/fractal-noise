function [n, info] = shapeNoiseWrapper(x, fs, options)
%SHAPENOISEWRAPPER From a record to a surrogate of its noise: harmonicTemplate, then shapeNoise.
%
%   [n, info] = shapeNoiseWrapper(x, fs, F0=f0, K=2, AlphaBand=[fLow fHigh])
%   [n, info] = shapeNoiseWrapper(x, fs, F0Band=[fLow fHigh], K=1)   % estimate f0 from the record
%   [n, info] = shapeNoiseWrapper(x, fs)                             % no periodic part to remove
%
%   Calls two functions in order and adds no method of its own:
%     1. harmonicTemplate removes a periodic component, if F0 or F0Band is given;
%     2. shapeNoise makes the surrogate of what is left.
%   For an option that is not here, call the two functions yourself.
%
% INPUTS:
%   x    - Real N-by-C matrix (one column per channel) or a vector; finite.
%   fs   - Sampling rate in cycles per unit time (F0, F0Band and AlphaBand use the same unit).
%   F0        - Fundamental frequency (default [], none).
%   F0Band    - [fLow fHigh] in which to look for f0. With neither F0 nor F0Band, x is shaped as
%               it is.
%   K         - Number of harmonics to strip. Required with F0 or F0Band; there is no default.
%               Choose it with harmonicContent (README, "Choosing K for your data").
%   Window    - Template window in cycles of f0 (default 4).
%   Alpha     - Target exponent per channel (default [], that of the residual).
%   AlphaBand - [fLow fHigh] for the exponent, or "kinematic" (default).
%   ShapeArgs - Cell array of further shapeNoise name-value pairs, e.g. {"MinLength", 64}.
%
% OUTPUTS:
%   n    - The surrogate, info.shape.L samples per channel.
%   info - Struct: template (info of harmonicTemplate, or []), residual (what shapeNoise was
%          given) and shape (info of shapeNoise).
%
% RANGE: see the shapeNoise help.
%
% ERRORS: shapeNoiseWrapper:KRequired and f0Required (K or Window without F0 or F0Band),
%   and those of harmonicTemplate (harmonicTemplate:f0Band when F0Band has a NaN) and shapeNoise.
%
% EXAMPLE:
%   t = (0:1/100:40)';
%   x = 3*sin(2*pi*t) + 0.05*noiseXu(numel(t), 2);
%   [n, info] = shapeNoiseWrapper(x, 100, F0=1, K=1);
%
% See also: harmonicContent, harmonicTemplate, shapeNoise, cetNoiseWrapper
%
% Toolbox: fractalnoise

arguments
    x double {mustBeReal, mustBeNonempty}
    fs (1, 1) double {mustBePositive}
    options.F0 double {mustBeScalarOrEmpty} = []
    options.F0Band (1, 2) double = [NaN NaN]
    options.K double {mustBeScalarOrEmpty, mustBeInteger, mustBePositive} = []
    options.Window double {mustBeScalarOrEmpty} = []
    options.Alpha double = []
    options.AlphaBand = "kinematic"
    options.ShapeArgs (1, :) cell = {}
end

useTemplate = ~isempty(options.F0) || any(~isnan(options.F0Band));
if ~useTemplate && ~(isempty(options.K) && isempty(options.Window))
    error("shapeNoiseWrapper:f0Required", ...
        "K or Window is given without F0 or F0Band, so there is no frequency to strip. Pass " + ...
        "F0=f0 or F0Band=[fLow fHigh], or leave out K and Window to shape x as it is.");
end
if isempty(options.Window)
    options.Window = 4;
end
if useTemplate && isempty(options.K)
    error("shapeNoiseWrapper:KRequired", ...
        "K, the number of harmonics to strip, is required when F0 or F0Band is given; there " + ...
        "is no default. Choose it for this record with harmonicContent(x, fs, f0) and pass " + ...
        "K=..., e.g. shapeNoiseWrapper(x, fs, F0=f0, K=2).");
end

if useTemplate
    [resid, ~, templateInfo] = harmonicTemplate(x, fs, options.F0, options.K, ...
        F0Band=options.F0Band, Window=options.Window);
else
    resid = x;
    templateInfo = [];
end
[n, shapeInfo] = shapeNoise(resid, fs, options.Alpha, "AlphaBand", options.AlphaBand, ...
    options.ShapeArgs{:});
info = struct("template", templateInfo, "residual", resid, "shape", shapeInfo);
end
