function f0 = findFundamental(x, fs, band, caller)
%FINDFUNDAMENTAL Frequency of the highest spectral peak in a band, one value for all channels.
%   f0 = findFundamental(x, fs, band, caller)
%
%   Shared by harmonicTemplate and harmonicContent. Each channel (column of x) is detrended and
%   its FFT is zero-padded to at least four times the record, which places the peak more finely.
%   If the channels agree within 20% their mean is used, otherwise the channel with the largest
%   peak decides. caller is the public function's name, used in the error identifier.
bandIsValid = all(~isnan(band)) && band(1) > 0 && band(2) > band(1) && band(2) < fs/2;
if ~bandIsValid
    error(caller + ":f0Band", ...
        "f0 is [] so F0Band = [fLow fHigh] (0 < fLow < fHigh < fs/2) is required: " + ...
        "there is no default band.");
end

[nSamples, nChannels] = size(x);
nFft = 2^nextpow2(4 * nSamples);
frequency = (0:nFft - 1)' * fs / nFft;
inBand = find(frequency >= band(1) & frequency <= band(2));
if isempty(inBand)
    error(caller + ":f0Band", ...
        "F0Band [%g %g] contains no FFT bin of this record.", band(1), band(2));
end

time = (0:nSamples - 1)' / fs;
trend = [ones(nSamples, 1), time];
peakHeight = zeros(1, nChannels);
peakFrequency = zeros(1, nChannels);
for ch = 1:nChannels
    centred = x(:, ch) - mean(x(:, ch));
    detrended = centred - trend * (trend \ centred);
    magnitude = abs(fft(detrended, nFft));
    [peakHeight(ch), k] = max(magnitude(inBand));
    peakFrequency(ch) = frequency(inBand(k));
end

differenceFromFirst = abs(peakFrequency - peakFrequency(1)) / max(peakFrequency(1), eps);
if nChannels == 1 || all(differenceFromFirst < 0.2)
    f0 = mean(peakFrequency);
else
    [~, strongest] = max(peakHeight);
    f0 = peakFrequency(strongest);
end
end
