function records = loadTabletEllipses(dataset, folder, options)
%LOADTABLETELLIPSES Read the traced ellipses of two published tablet datasets from their OSF files.
%   records = loadTabletEllipses("cook", folder)      folder = unzipped "Paper Version_FINAL"
%   records = loadTabletEllipses("hickman", folder)   folder = unzipped "Study 2"
%   records = loadTabletEllipses(..., Group=g, MaxPerPerson=m)
%
%   "cook"     Cook et al. (2026), https://osf.io/j4ncd, file "Paper Version_FINAL.zip": ellipse task
%              (Task_ID 7). Group "CTRL" (default) or "ASD". At most MaxPerPerson trials per person
%              (default 5), complete trials first.
%   "hickman"  Hickman et al. (2024), https://osf.io/vwu5t, file "Study 2.zip": ellipse trials
%              (angular frequency 2). Group "PLAC" (default, the placebo day) or "HALO" (the
%              haloperidol day). At most MaxPerPerson trials per person (default Inf, all of them).
%
%   Both datasets were recorded on a Wacom Cintiq 22HD at 133 Hz. records is a struct array with
%   fields person, xy (N x 2, in mm) and fs. The files store pixels; one pixel is 0.248 mm.
%
%   Missing samples (NaN) and samples before the first and after the last movement are trimmed from
%   the ends of a "cook" recording. "hickman" recordings are returned as stored; some have a few still
%   samples at the ends. A NaN left in any returned recording is an error.
%
%   The data belong to their authors and are not part of this repository. Cite the papers above.
arguments
    dataset (1,1) string {mustBeMember(dataset, ["cook", "hickman"])}
    folder (1,1) string {mustBeFolder}
    options.Group (1,1) string = missing
    options.MaxPerPerson (1,1) double = NaN     % NaN: the dataset's default
end
if ~isnan(options.MaxPerPerson)
    mustBePositive(options.MaxPerPerson);
    if ~isinf(options.MaxPerPerson)
        mustBeInteger(options.MaxPerPerson);
    end
end
if dataset == "cook"
    group = defaultIfMissing(options.Group, "CTRL");
    mustBeMember(group, ["CTRL", "ASD"]);
    records = readCook(folder, group, defaultIfMissing(options.MaxPerPerson, 5));
else
    group = defaultIfMissing(options.Group, "PLAC");
    mustBeMember(group, ["PLAC", "HALO"]);
    records = keepFirst(readHickman(folder, double(group == "HALO")), defaultIfMissing(options.MaxPerPerson, Inf));
end
if isempty(records)
    error('loadTabletEllipses:none', 'No ellipse trials found in %s', folder);
end
for record = records
    if any(isnan(record.xy), 'all')
        error('loadTabletEllipses:gap', 'A recording of %s has missing samples (NaN) in it.', record.person);
    end
end
end

function value = defaultIfMissing(value, default)
if ismissing(value) || (isnumeric(value) && isnan(value))
    value = default;
end
end

function kept = keepFirst(records, maxPerPerson)
kept = records;
if isinf(maxPerPerson) || isempty(records)
    return
end
people = [records.person];
take = false(size(people));
for person = unique(people)
    mine = find(people == person);
    take(mine(1:min(maxPerPerson, end))) = true;
end
kept = records(take);
end

function records = readCook(folder, group, maxTrials)
ellipseTask = 7;
minSamples = 100;
info = load(fullfile(folder, "TABLE_OSF.mat"), "TABLE");
subjects = info.TABLE.Subject_Info;
trials = info.TABLE.Experiment;
inGroup = string(subjects.ASD_or_CTRL) == group;

% TABLE numbers people 1, 2, 3, ...; the recordings carry the older number, Subject_ID_old
members = double(subjects.Subject_ID_old(inGroup));
files = string(trials.Filename(ismember(trials.Subject_ID, subjects.Subject_ID(inGroup)) & trials.Task_ID == ellipseTask));

found = struct('person', {}, 'xy', {}, 'rank', {});
for file = files(:)'
    content = load(fullfile(folder, "All_DATA", file), "OUT");
    for k = 1:numel(content.OUT)
        trial = content.OUT{k};
        if isempty(trial) || ~all(isfield(trial, ["Experiment", "DATA", "idx"]))
            continue
        end
        % Trust the labels inside the recording, as the authors' Script2_dataWrangler does
        label = trial.Experiment;
        if double(label.Trial_ID) ~= ellipseTask || ~ismember(double(label.Subject_ID), members) || taskDiffers(label)
            continue
        end
        xy = double(trial.DATA(:, trial.idx.pos));
        xy = dropStillEnds(dropMissingEnds(xy));
        if size(xy, 1) >= minSamples
            found(end + 1) = struct('person', sprintf("S%d", label.Subject_ID), 'xy', xy, 'rank', qualityRank(label)); %#ok<AGROW>
        end
    end
end

records = struct('person', {}, 'xy', {}, 'fs', {});
people = string({found.person});
for person = unique(people)
    mine = found(people == person);
    [~, order] = sort([mine.rank]);          % stable: file order is kept within each quality
    for trial = mine(order(1:min(maxTrials, end)))
        records(end + 1) = struct('person', person, 'xy', trial.xy * 0.248, 'fs', 133); %#ok<AGROW>
    end
end
end

function differs = taskDiffers(label)
differs = false;
if ismember("Task_ID", fieldsOf(label))
    differs = double(label.Task_ID) ~= double(label.Trial_ID);
end
end

function rank = qualityRank(label)
% 1 complete ("Default"), 2 marked "Bad" (incomplete), 3 not marked
rank = 3;
if ismember("Quality", fieldsOf(label))
    quality = string(char(label.Quality));
    if strcmpi(quality, "Default")
        rank = 1;
    elseif strcmpi(quality, "Bad")
        rank = 2;
    end
end
end

function names = fieldsOf(label)
if istable(label)
    names = string(label.Properties.VariableNames);
else
    names = string(fieldnames(label))';
end
end

function xy = dropMissingEnds(xy)
% Drop samples before the first and after the last complete one
isComplete = ~any(isnan(xy), 2);
xy = xy(find(isComplete, 1, 'first'):find(isComplete, 1, 'last'), :);
end

function xy = dropStillEnds(xy)
% Drop samples before the first and after the last change of position
moved = any(diff(xy) ~= 0, 2);
first = find(moved, 1, 'first');
last = find(moved, 1, 'last') + 1;
xy = xy(first:last, :);
end

function records = readHickman(folder, drugCode)
minSamples = 100;
key = load(fullfile(folder, "pID_P_H_file.mat"), "pID_P_H");
people = key.pID_P_H;                        % name, drug on day 1, drug on day 2; 0 placebo, 1 haloperidol, -1 absent
records = struct('person', {}, 'xy', {}, 'fs', {});
for i = 1:size(people, 1)
    dayFolders = [fullfile(folder, "Raw Data", people{i, 1}), fullfile(folder, "Raw Data", people{i, 1}, "DAY2")];
    for day = 1:2
        if people{i, day + 1} ~= drugCode || ~isfolder(dayFolders(day))
            continue
        end
        for file = dir(fullfile(dayFolders(day), "*.mat"))'
            content = load(fullfile(file.folder, file.name));
            if ~isfield(content, "OUT")
                continue
            end
            for k = 1:numel(content.OUT)
                trial = content.OUT{k};
                if isempty(trial) || ~all(isfield(trial, ["Experiment", "DATA0"])) || ~isEllipse(trial.Experiment)
                    continue
                end
                if size(trial.DATA0, 1) >= 3 && size(trial.DATA0, 2) >= minSamples
                    xy = double(trial.DATA0(2:3, :)') * 0.248;
                    records(end + 1) = struct('person', "S" + people{i, 1}, 'xy', xy, 'fs', 133); %#ok<AGROW>
                end
            end
        end
    end
end
end

function yes = isEllipse(label)
yes = ismember("Frequency", fieldsOf(label)) && string(char(label.Frequency)) == "2";
end
