function settled = computeNoiseXuSettling()
%COMPUTENOISEXUSETTLING How many samples noiseXu needs before its spread settles.
%   settled = computeNoiseXuSettling()
%
%   noiseXu filters white noise that starts at the first sample, so its expected SD grows from
%   there. The SD at sample n is sqrt(sum(w(1:n).^2)), where w are the filter weights:
%   w(1) = 1 and w(k + 1) = w(k)*Phi*(k - 1 + alpha/2)/k. This reports the first sample at 90% of
%   the final SD, for the default Phi of 0.99. Theory only, no random numbers.
%
%   Quoted in the noiseXu help and in measuredLimits.md.
phi = 0.99;
alpha = [2; 4; 5];
nWeights = 20000;                                    % the weights have died out long before this
k = (1:nWeights - 1)';
firstSettled = NaN(size(alpha));
for i = 1:numel(alpha)
    weights = [1; cumprod(phi * (k - 1 + alpha(i) / 2) ./ k)];
    expectedSD = sqrt(cumsum(weights .^ 2));
    firstSettled(i) = find(expectedSD >= 0.9 * expectedSD(end), 1);
end
settled = table(alpha, firstSettled);
disp(settled)
end
