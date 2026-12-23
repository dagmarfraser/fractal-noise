function [substream, restore] = setCellStream(master, set, person, recording, item, replicate)
%SETCELLSTREAM Give one cell of a validation run its own random stream.
%   [substream, restore] = setCellStream(master, set, person, recording, item, replicate)
%
%   A cell is one draw: one replicate of one item for one recording. Its stream depends on what the
%   cell is, not on its place in the run, so adding, removing or reordering cells changes no other
%   cell, and neither does the number of workers. Everything random that follows, inside called
%   functions too, draws from the stream. Clear restore to put the previous stream back.
%
%   master     seed of the threefry4x64_20 generator
%   set        "Cook CTRL" (1), "Hickman PLAC" (2), "exact reference" (3), "generator" (4),
%              "template knee" (5) or "template alpha" (6)
%   person     sets 1 and 2: the participant, as a number or as in "S012"; sets 3 to 6: 10 * alpha
%   recording  sets 1 and 2: number of the recording within the person; set 3: number of the series;
%              set 4: sampling rate, Hz; set 5: number of samples / 1000; set 6: 1
%   item       sets 1 to 3:
%                 0            the reference series itself (set 3)
%                 1, 2         shapeNoise on that principal axis of the recording
%                 11, 12, 14   shapeNoiseWrapper on the recording as stored, with K = 1, 2, 4
%                 21, 22       fftnoise on that axis
%                 31, 32       seed handed to Python for that axis
%                 41, 42       seed handed to R for that axis
%              set 4: number of the generator, plus 50 for the series of 3000 samples; sets 5, 6: 0
%   replicate  0 to 999
%
%   substream  set * 1e11 + person * 1e8 + recording * 1e5 + item * 1e3 + replicate, for the manifest
%
%   Never renumber a set or an item: that would change every published number drawn from it.
sets = ["Cook CTRL", "Hickman PLAC", "exact reference", "generator", ...
    "template knee", "template alpha"];
setNumber = find(sets == set);
if isstring(person) || ischar(person)
    person = double(extractAfter(string(person), 1));
end

key = [person, recording, item, replicate];
isWhole = isfinite(key) & key >= 0 & key == round(key);
if isempty(setNumber) || ~all(isWhole) || any(key >= [1000 1000 100 1000])
    error('setCellStream:key', ...
        'Unknown set, or a number out of range: %s, person %g, recording %g, item %g, replicate %g.', ...
        set, key);
end
substream = setNumber * 1e11 + person * 1e8 + recording * 1e5 + item * 1e3 + replicate;

stream = RandStream('threefry4x64_20', 'Seed', master);
stream.Substream = substream;
previous = RandStream.setGlobalStream(stream);
restore = onCleanup(@() RandStream.setGlobalStream(previous));
end
