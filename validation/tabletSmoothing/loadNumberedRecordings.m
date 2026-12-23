function recordings = loadNumberedRecordings(cookFolder, hickmanFolder)
%LOADNUMBEREDRECORDINGS Both public datasets in one list, each recording with its identity.
%   recordings = loadNumberedRecordings(cookFolder, hickmanFolder)
%
%   The defaults of loadTabletEllipses (Cook et al. controls, Hickman et al. placebo day). recordings
%   is a struct array with fields dataset, person, recording (its number within the person, in file
%   order), xy (N x 2, mm) and fs. The first three identify a recording to setCellStream.
recordings = [numberWithinPerson("Cook CTRL", loadTabletEllipses("cook", cookFolder)), ...
    numberWithinPerson("Hickman PLAC", loadTabletEllipses("hickman", hickmanFolder))];
end

function numbered = numberWithinPerson(dataset, records)
people = [records.person];
for i = numel(records):-1:1                  % backwards, so that the array is allocated once
    numbered(i) = struct('dataset', dataset, 'person', people(i), ...
        'recording', nnz(people(1:i) == people(i)), 'xy', records(i).xy, 'fs', records(i).fs);
end
end
