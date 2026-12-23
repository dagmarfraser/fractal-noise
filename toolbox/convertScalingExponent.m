function y = convertScalingExponent(x, from, to, options)
%CONVERTSCALINGEXPONENT Convert between alpha, Hurst H, long-memory d, DFA exponent and dimension D.
%
%   y = convertScalingExponent(x, from, to)
%   y = convertScalingExponent(x, from, to, Class="fGn")   % needed whenever "H" or "D" is involved
%
%   For a Gaussian, self-affine series with one scaling regime these are one quantity in
%   different units:
%
%     "alpha"  spectral exponent, S(f) ~ f^(-alpha) at low frequency
%     "d"      long-memory (fractional differencing) parameter: alpha = 2d
%     "DFA"    detrended fluctuation exponent a, F(s) ~ s^a: alpha = 2a - 1
%     "H"      Hurst exponent, in (0, 1). Its meaning depends on the class of the series:
%                "fGn" (stationary noise, -1 < alpha < 1):          alpha = 2H - 1
%                "fBm" (random-walk-like, 1 < alpha < 3):           alpha = 2H + 1
%     "D"      fractal (Hausdorff) dimension of a graph, in (1, 2), D = 2 - H:
%                "fGn": D of the running sum of the series,         alpha = 3 - 2D
%                "fBm": D of the series itself,                     alpha = 5 - 2D
%
%   H and D need Class, because the same H means one alpha for a noise and another for its
%   running sum. Odd-integer alpha (-1, 1, 3) lies on the boundary of both classes and has no H
%   or D.
%
% LIMITS:
%   - The conversions are exact only for self-affine Gaussian processes. In data, D is usually
%     measured at small scales and the others at large ones, and they need not agree (Gneiting &
%     Schlather 2004). A D computed here is nominal, not a measured roughness.
%   - Converting a published value assumes that the authors' estimator measured the same thing
%     over comparable scales.
%   - The conversion carries no uncertainty: convert the ends of an interval too.
%
% INPUTS:
%   x     - Numeric array of exponents (finite, real).
%   from  - "alpha", "d", "DFA", "H" or "D".
%   to    - "alpha", "d", "DFA", "H" or "D".
%   Class - "fGn" or "fBm"; required when from or to is "H" or "D".
%
% OUTPUT:
%   y - Converted exponents, same size as x.
%
% ERRORS: convertScalingExponent:classRequired, outOfRange (a value outside the range of its
%   class; it is not clipped).
%
% EXAMPLE:
%   convertScalingExponent(0.39, "alpha", "H", Class="fGn")    % 0.695
%   convertScalingExponent(0.72, "H", "alpha", Class="fGn")    % 0.44
%   convertScalingExponent(0.9, "DFA", "alpha")                % 0.8
%   convertScalingExponent(1.3, "D", "H", Class="fGn")         % 0.7
%
% REFERENCES:
%   Mandelbrot, B. B., & Van Ness, J. W. (1968). Fractional Brownian motions, fractional noises
%     and applications. SIAM Review, 10(4), 422-437.
%   Gneiting, T., & Schlather, M. (2004). Stochastic models that separate fractal dimension and
%     the Hurst effect. SIAM Review, 46(2), 269-282.
%   Kiyono, K. (2015). Establishing a direct connection between detrended fluctuation analysis
%     and Fourier analysis. Physical Review E, 92, 042925.
%
% See also: estimateWhittleAlpha, estimateIRASA, noiseXu
%
% Toolbox: fractalnoise

arguments
    x {mustBeNumeric, mustBeReal, mustBeFinite}
    from (1, 1) string {mustBeMember(from, ["alpha", "d", "DFA", "H", "D"])}
    to (1, 1) string {mustBeMember(to, ["alpha", "d", "DFA", "H", "D"])}
    options.Class (1, 1) string {mustBeMember(options.Class, ["", "fGn", "fBm"])} = ""
end

x = double(x);
needsClass = any(ismember([from, to], ["H", "D"]));
if needsClass && options.Class == ""
    error("convertScalingExponent:classRequired", ...
        "Converting %s to %s needs Class=""fGn"" (stationary noise, -1 < alpha < 1) or " + ...
        "Class=""fBm"" (random-walk-like, 1 < alpha < 3): the same H means alpha = 2H - 1 " + ...
        "for a noise and 2H + 1 for its running sum.", from, to);
end

% A running sum adds 2 to alpha: the only difference between the two classes
if options.Class == "fBm"
    classShift = 2;
else
    classShift = 0;
end

alpha = toAlpha(x, from, classShift);
if needsClass
    checkClassRange(alpha, options.Class, classShift);
end
y = fromAlpha(alpha, to, classShift);
end

function alpha = toAlpha(x, from, classShift)
%TOALPHA Any exponent to the spectral exponent.
switch from
    case "alpha"
        alpha = x;
    case "d"
        alpha = 2 * x;
    case "DFA"
        alpha = 2 * x - 1;
    case "H"
        checkRange(x, 0, 1, "H");
        alpha = 2 * x - 1 + classShift;
    case "D"
        checkRange(x, 1, 2, "D");
        alpha = 3 - 2 * x + classShift;
    otherwise
        % Not reached: the arguments block allows only the names above
end
end

function y = fromAlpha(alpha, to, classShift)
%FROMALPHA The spectral exponent to any other.
switch to
    case "alpha"
        y = alpha;
    case "d"
        y = alpha / 2;
    case "DFA"
        y = (alpha + 1) / 2;
    case "H"
        y = (alpha + 1 - classShift) / 2;
    case "D"
        y = (3 - alpha + classShift) / 2;
    otherwise
        % Not reached: the arguments block allows only the names above
end
end

function checkClassRange(alpha, className, classShift)
%CHECKCLASSRANGE Error unless every alpha is strictly inside the range of its class.
lowest = -1 + classShift;
highest = lowest + 2;
isOutside = alpha <= lowest | alpha >= highest;
if any(isOutside, "all")
    error("convertScalingExponent:outOfRange", ...
        "alpha = %g is outside the %s range (%g, %g); H and D exist only strictly inside it. " + ...
        "Check the class (alpha above 1 is fBm-like) or the value.", ...
        alpha(find(isOutside, 1)), className, lowest, highest);
end
end

function checkRange(value, lowest, highest, name)
%CHECKRANGE Error unless every value is strictly between lowest and highest.
isOutside = value <= lowest | value >= highest;
if any(isOutside, "all")
    error("convertScalingExponent:outOfRange", ...
        "%s = %g is outside (%g, %g).", name, value(find(isOutside, 1)), lowest, highest);
end
end
