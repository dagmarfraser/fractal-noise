function gain = filterResponse_v001(weights, f, fs)
%FILTERRESPONSE_V001 Power response of a smoothing filter, scaled to 1 at 0 Hz.
%   gain = filterResponse_v001(weights, f, fs)
%
%   weights  impulse response
%   f        frequencies in Hz, any shape; gain has the same shape
%   fs       sampling rate in Hz
arguments
    weights (1,:) double {mustBeFinite}
    f double {mustBeFinite}
    fs (1,1) double {mustBePositive}
end
lags = 0:numel(weights) - 1;
H = exp(-2i * pi * f(:) / fs * lags) * weights(:) / sum(weights);
gain = reshape(abs(H) .^ 2, size(f));
end
