function f0 = findFundamental(x, fs, band, caller)
%FINDFUNDAMENTAL Frequency of the highest spectral peak in a band, one value for all channels.
%   f0 = findFundamental(x, fs, band, caller)
%
%   Shared by harmonicTemplate and harmonicContent. Each channel (column of x) is detrended and
%   its FFT is zero-padded to at least four times the record, which places the peak more finely.
%   The power of the channels is added, and f0 is the frequency where the sum is highest. It warns
%   when that is the first or last frequency in the band. caller is the public function's name,
%   used in the error and warning identifiers.
%
%   The highest peak is the standard first estimate of a frequency (Rife & Boorstyn 1974; Quinn &
%   Thomson 1991). Adding the channels is our own extension. A finer search around the peak is left
%   out: on real drawing, moving f0 to the exact peak between the grid points changed the exponent
%   by a median of 0, and by no more than about 0.04 on 9 of 10 axes, at the default settings
%   (validation/tabletSmoothing/checkF0Rule.m).
%
%   Rife, D. C., & Boorstyn, R. R. (1974). Single-tone parameter estimation from discrete-time
%     observations. IEEE Transactions on Information Theory, 20(5), 591-598.
%     https://doi.org/10.1109/TIT.1974.1055282
%   Quinn, B. G., & Thomson, P. J. (1991). Estimating the frequency of a periodic function.
%     Biometrika, 78(1), 65-74. https://doi.org/10.1093/biomet/78.1.65
bandIsValid = all(~isnan(band)) && band(1) > 0 && band(2) > band(1) && band(2) < fs/2;
if ~bandIsValid
    error(caller + ":f0Band", ...
        "f0 is [] so F0Band = [fLow fHigh] (0 < fLow < fHigh < fs/2) is required: " + ...
        "there is no default band.");
end

nSamples = size(x, 1);
nFft = 2^nextpow2(4 * nSamples);
frequency = (0:nFft - 1)' * fs / nFft;
inBand = find(frequency >= band(1) & frequency <= band(2));
if isempty(inBand)
    error(caller + ":f0Band", ...
        "F0Band [%g %g] contains no FFT bin of this record.", band(1), band(2));
end

time = (0:nSamples - 1)' / fs;
trend = [ones(nSamples, 1), time];
centred = x - mean(x, 1);
detrended = centred - trend * (trend \ centred);
summedPower = sum(abs(fft(detrended, nFft)) .^ 2, 2);       % added over channels
[~, best] = max(summedPower(inBand));
f0 = frequency(inBand(best));

% On steep noise the highest value is simply the low edge of the band, not a peak
if best == 1 || best == numel(inBand)
    warning(caller + ":f0AtBandEdge", ...
        "The highest value in F0Band [%g %g] is at the edge of the band, so f0 = %g may not be " + ...
        "a spectral peak. Plot the spectrum, and move or narrow the band.", band(1), band(2), f0);
end
end
