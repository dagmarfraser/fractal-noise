function filters = smoothingFilters_v001()
%SMOOTHINGFILTERS_V001 The four descriptions of a recording that compareTabletFilters_v001 chooses between.
%   filters = smoothingFilters_v001()
%
%   filters is a struct array with fields name and weights (the impulse response):
%     none         no filter
%     flat6        one flat moving average of 6 samples
%     flat6twice   the same moving average applied twice
%     sg2_11       Savitzky-Golay smoothing, order 2, 11 samples: the one of that order whose
%                  first dip at 133 Hz falls nearest to 22 Hz
%
%   See also filterResponse_v001, listFilterDips_v001.

flat6 = ones(1, 6) / 6;
design = ((-5:5)') .^ (0:2);
savitzkyGolay = pinv(design);

filters = struct( ...
    'name', {"none", "flat6", "flat6twice", "sg2_11"}, ...
    'weights', {1, flat6, conv(flat6, flat6), savitzkyGolay(1, :)});
end
