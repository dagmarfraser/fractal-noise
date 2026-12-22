function dips = listFilterDips_v001(fs)
%LISTFILTERDIPS_V001 Where common smoothing filters have dips, and which match a 6-sample average.
%   dips = listFilterDips_v001(fs)      fs in Hz, default 133
%
%   Filter theory only, no data. Covers 121 filters: flat moving averages (2 to 20 samples), the
%   same applied twice, Hann windows, Savitzky-Golay smoothing (orders 2 and 4, up to 41 samples),
%   the kernel of Marquardt and Mai (1994), and exponential smoothing.
%
%   dipsHz lists the minima deeper than 30 dB below fs/2. match is true when there are exactly two,
%   within 1 Hz of fs/6 and fs/3, where a 6-sample moving average has its zeros.
arguments
    fs (1,1) double {mustBePositive} = 133
end

names = strings(0, 1);
weights = cell(0, 1);
    function add(name, w)
        names(end + 1, 1) = name;
        weights{end + 1, 1} = w;
    end

for M = 2:20
    flat = ones(1, M);
    add(sprintf("flat average, %d samples", M), flat);
    add(sprintf("flat average, %d samples, applied twice", M), conv(flat, flat));
    if M > 2
        add(sprintf("Hann, %d samples", M), 0.5 - 0.5 * cos(2 * pi * (1:M) / (M + 1)));
    end
end
for order = [2 4]
    for M = order + 3:2:41
        h = (M - 1) / 2;
        P = pinv(((-h:h)') .^ (0:order));
        add(sprintf("Savitzky-Golay, order %d, %d samples", order, M), P(1, :));
    end
end
for h = 2:20
    x = (-h:h) / (h + 1);
    add(sprintf("Marquardt and Mai kernel, %d samples", 2 * h + 1), 7 * x .^ 4 - 10 * x .^ 2 + 3);
end
for a = 0.1:0.1:0.9
    add(sprintf("exponential, weight %.1f", a), a * (1 - a) .^ (0:400));
end

f = (0:0.01:floor(fs / 2))';
target = fs ./ [6 3];
n = numel(names);
match = false(n, 1);
dipsHz = strings(n, 1);
for i = 1:n
    g = filterResponse_v001(weights{i}, f, fs);
    isDip = g(2:end - 1) < g(1:end - 2) & g(2:end - 1) <= g(3:end) & g(2:end - 1) < 1e-3;
    at = f(find(isDip) + 1)';
    match(i) = numel(at) == 2 && all(abs(at - target) < 1);
    dipsHz(i) = join(compose("%.1f", at), " ");
end
dips = table(names, match, dipsHz, 'VariableNames', {'filter', 'match', 'dipsHz'});
end
