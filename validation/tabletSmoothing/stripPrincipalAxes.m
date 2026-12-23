function resid = stripPrincipalAxes(xy, fs)
%STRIPPRINCIPALAXES Movement noise of one recording, on its long and short axis.
%   resid = stripPrincipalAxes(xy, fs)
%
%   Centres the recording, turns it to its principal axes (long axis first), finds the tracing
%   frequency with harmonicContent (0.05 to 4 Hz) and strips it with harmonicTemplate (K = 1).
xy = xy - mean(xy);
[~, ~, V] = svd(xy, 'econ');
xy = xy * V;
[~, content] = harmonicContent(xy, fs, [], F0Band=[0.05 4]);
resid = harmonicTemplate(xy, fs, content.f0, 1);
end
