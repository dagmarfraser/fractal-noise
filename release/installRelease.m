function installRelease(toolboxFile, options)
%INSTALLRELEASE Install a toolbox file (.mltbx) in place of the earlier versions.
%   installRelease("Concordance.Toolbox.mltbx") shows this text, lists the earlier versions it
%   finds, and asks before it replaces each one. Answer y to go on. Any other answer stops it, and
%   nothing is changed. At the end it checks that MATLAB calls the new functions.
%
%   Why not just double-click the file? MATLAB recognises a toolbox by its package ID. If the ID
%   has changed between two versions, MATLAB keeps both, and may go on calling the old one.
%
%   installRelease(file, PlanOnly=true) lists what it finds and changes nothing.
%   installRelease(file, Ask=false) replaces earlier versions without asking. Use it where nobody
%   can answer, such as matlab -batch. It stops if it finds a toolbox that may be somebody else's.
%
%   What it asks about: toolboxes with this toolbox's ID, now or before, and toolboxes that have a
%   function of the same name. The second kind may be somebody else's, and the question says so.
%   A toolbox that has only its name in common with this one is left alone.
%
%   It stops with an error, before changing anything, if:
%     - the file is incomplete, or is not meant for this MATLAB release;
%     - a newer version is installed;
%     - one of the functions is also in a folder that is not an installed toolbox, such as a
%       folder you added to the path or the current folder.
%
%   It installs the new version before it uninstalls an old one with another ID. If MATLAB refuses
%   the file, the error says what is installed and what to do.
%
%   Restart any other MATLAB window that is open: it keeps the old path.
%
%   From R2026b MathWorks recommends mpmuninstall instead of the uninstallToolbox used here, and
%   uninstallToolbox leaves the old files on disk, off the path. Not tested in R2026b.
arguments
    toolboxFile (1,1) string {mustBeFile}
    options.PlanOnly (1,1) logical = false
    options.Ask (1,1) logical = true
    options.AskWith (1,1) function_handle = @askInCommandWindow   % the tests answer with their own function
end
help installRelease
unzipped = string(tempname);
removeUnzipped = onCleanup(@() removeFolder(unzipped));
new = readToolboxFile(toolboxFile, unzipped);
fprintf("To install: %s\n", describe(new));
stopIfWrongRelease(new);

copies = findCopiesWithOwners(new);
found = findToolboxesToReplace(new, copies);
stopIfNewerIsInstalled(found);
stopIfInOtherFolder(copies, found);
listSameNameOnly(new, found);
for old = found
    fprintf("Found: %s\n", old.Text);
end
if options.PlanOnly
    fprintf("Nothing has been changed.\n");
    return
end
if ~mayReplace(found, options)
    fprintf("Stopped. Nothing has been changed.\n");
    return
end

installNew(toolboxFile, new);
uninstallOthers(found, new);
rehash   % so that MATLAB does not use an old function from memory
checkNewIsCalled(new);
fprintf("Installed %s %s. Restart any other MATLAB window that is open.\n", new.Name, new.Version);
end

function new = readToolboxFile(toolboxFile, unzipped)
% A toolbox file is a zip file. Its metadata folder holds the name, version, ID and MATLAB releases,
% and its fsroot folder holds the toolbox. MathWorks does not document this, so check that
% everything is there. MATLAB does not: given a file without one of these parts, it can remove the
% version you have and then fail.
parts = ["[Content_Types].xml", fullfile("_rels", ".rels"), fullfile("metadata", ...
    ["configuration.xml" "filesystemManifest.xml" "mwcorePropertiesExtension.xml"])];
try
    unzip(toolboxFile, unzipped);
    core = string(fileread(fullfile(unzipped, "metadata", "coreProperties.xml")));
    addOn = string(fileread(fullfile(unzipped, "metadata", "addonProperties.xml")));
    system = string(fileread(fullfile(unzipped, "metadata", "systemRequirements.xml")));
catch cause
    error("installRelease:UnreadableFile", "Cannot read %s as a toolbox file: %s\nNothing has been changed.", ...
        toolboxFile, cause.message);
end
isMissing = ~isfile(fullfile(unzipped, parts));
if any(isMissing)
    error("installRelease:UnreadableFile", "%s is incomplete: it has no %s. Nothing has been changed.", ...
        toolboxFile, join(parts(isMissing), ", "));
end
new.Name = extractBetween(core, "<dc:title>", "</dc:title>");
new.Version = extractBetween(core, "<cp:version>", "</cp:version>");
new.ID = extractBetween(addOn, "<identifier type=""GUID"">", "</identifier>");
releases = extractBetween(system, "<releaseCompatibility ", "/>");
new.FirstRelease = extractBetween(releases, "start=""", """");
new.LastRelease = extractBetween(releases, "end=""", """");
files = dir(fullfile(unzipped, "fsroot", "*.m"));
files = files(~strcmpi({files.name}, "Contents.m"));
isComplete = isscalar(new.Name) && isscalar(new.Version) && isscalar(new.ID) && ...
    isscalar(new.FirstRelease) && isscalar(new.LastRelease) && ~isempty(files);
if ~isComplete
    error("installRelease:UnreadableFile", ...
        "%s has no name, version, ID, MATLAB releases or functions where they are expected. " + ...
        "Nothing has been changed.", toolboxFile);
end
new.Files = fullfile(string({files.folder}), string({files.name}));
[~, new.Functions] = fileparts(new.Files);
end

function text = describe(toolbox)
if isfield(toolbox, "Guid")
    toolbox.ID = toolbox.Guid;   % MATLAB's own list calls it Guid
end
text = string(sprintf("%s %s (ID %s)", toolbox.Name, toolbox.Version, toolbox.ID));
end

function stopIfWrongRelease(new)
% MATLAB itself only warns, and installs the toolbox anyway. Releases sort as text: R2025a < R2025b.
current = "R" + version("-release");
isRelease = @(text) ~isempty(regexp(text, "^R\d{4}[ab]$", "once"));
tooOld = isRelease(new.FirstRelease) && current < new.FirstRelease;
tooNew = isRelease(new.LastRelease) && current > new.LastRelease;
if tooOld || tooNew
    error("installRelease:WrongRelease", "%s %s is for MATLAB %s to %s, and this is %s. Nothing has been changed.", ...
        new.Name, new.Version, new.FirstRelease, new.LastRelease, current);
end
end

function found = findToolboxesToReplace(new, copies)
% Installed toolboxes with this toolbox's ID, now or before, or with one of its functions.
found = struct("Toolbox", {}, "IsOurs", {}, "IsNewer", {}, "Text", {});
for installed = reshape(matlab.addons.toolbox.installedToolboxes, 1, [])
    isOurs = any(strcmpi(installed.Guid, [new.ID knownFormerIDs(new.ID)]));
    itsCopies = copies(strcmpi(string({copies.OwnerID}), installed.Guid));
    if ~isOurs && isempty(itsCopies)
        continue
    end
    old.Toolbox = installed;
    old.IsOurs = isOurs;
    old.IsNewer = isOurs && isNewer(installed.Version, new.Version);
    folders = "a folder that is not on the path";
    if ~isempty(itsCopies)
        folders = join(unique([itsCopies.OwnerFolder]), ", ");
    end
    old.Text = describe(installed) + newline + "       in " + folders;
    if ~isOurs
        old.Text = old.Text + newline + ...
            "       CAREFUL: this ID is not one of ours. It may be somebody else's toolbox." + newline + ...
            "       It has a function of the same name: " + join(unique([itsCopies.FunctionName]), ", ");
    end
    found(end+1) = old; %#ok<AGROW> a few toolboxes at most
end
end

function listSameNameOnly(new, found)
for installed = reshape(matlab.addons.toolbox.installedToolboxes, 1, [])
    isFound = any(arrayfun(@(old) strcmpi(old.Toolbox.Guid, installed.Guid), found));
    if strcmpi(installed.Name, new.Name) && ~isFound
        fprintf("Left alone: %s. It has the same name, but none of these functions.\n", describe(installed));
    end
end
end

function stopIfNewerIsInstalled(found)
for old = found([found.IsNewer])
    error("installRelease:NewerInstalled", "A newer version is installed: %s\nNothing has been changed.", old.Text);
end
end

function answer = isNewer(version, reference)
a = double(split(string(version), "."));
b = double(split(string(reference), "."));
if any(isnan([a; b]))
    error("installRelease:UnreadableVersion", "Cannot compare version %s with %s. Nothing has been changed.", ...
        version, reference);
end
a(end+1:numel(b)) = 0;
b(end+1:numel(a)) = 0;
firstDifference = find(a ~= b, 1);
answer = ~isempty(firstDifference) && a(firstDifference) > b(firstDifference);
end

function stopIfInOtherFolder(copies, found)
% A copy that belongs to no toolbox in the list would stay, and compete with the new version.
toolboxes = [found.Toolbox];
ids = strings(1, 0);
if ~isempty(toolboxes)
    ids = lower(string({toolboxes.Guid}));
end
isElsewhere = ~ismember(lower(string({copies.OwnerID})), ids);
if any(isElsewhere)
    error("installRelease:FoundElsewhere", "%s", "These files would compete with the new version:" + newline + ...
        join("  " + [copies(isElsewhere).File], newline) + newline + ...
        "Take their folder off the path and try again. Nothing has been changed.");
end
end

function copies = findCopiesWithOwners(new)
% Every copy of the toolbox's functions that MATLAB finds, and the installed toolbox it belongs to.
copies = struct("FunctionName", {}, "File", {}, "OwnerID", {}, "OwnerFolder", {});
for functionName = new.Functions
    for file = findCopies(functionName)
        [ownerID, ownerFolder] = findOwner(file);
        copies(end+1) = struct("FunctionName", functionName, "File", file, ...
            "OwnerID", ownerID, "OwnerFolder", ownerFolder); %#ok<AGROW> a few files at most
    end
end
end

function copies = findCopies(functionName)
copies = reshape(string(which(functionName, "-all")), 1, []);
end

function [id, folder] = findOwner(file)
% MATLAB keeps the ID of an installed toolbox in its folder, in resources/addons_core.xml.
folder = string(fileparts(file));
parent = string(fileparts(folder));
while folder ~= parent
    record = fullfile(folder, "resources", "addons_core.xml");
    if isfile(record)
        id = join(extractBetween(string(fileread(record)), "<identifier>", "</identifier>"), "");
        return
    end
    folder = parent;
    parent = string(fileparts(folder));
end
id = "";
folder = "";
end

function answer = mayReplace(found, options)
answer = true;
if isempty(found)
    return
end
if ~options.Ask
    if ~all([found.IsOurs])
        error("installRelease:MayBeSomebodyElses", "%s", ...
            "This may be somebody else's toolbox, so it is not replaced without asking:" + newline + ...
            join([found(~[found.IsOurs]).Text], newline) + newline + "Nothing has been changed.");
    end
    return
end
for old = found
    question = "Replace " + describe(old.Toolbox) + "? y/N: ";
    if ~old.IsOurs
        question = "CAREFUL: this may be somebody else's toolbox. " + question;
    end
    answer = options.AskWith(question);
    if ~answer
        return
    end
end
end

function answer = askInCommandWindow(question)
if batchStartupOptionUsed
    error("installRelease:CannotAsk", "%s", question + newline + "Nobody can answer in matlab -batch. " + ...
        "Use Ask=false to replace earlier versions without asking. Nothing has been changed.");
end
reply = input(char(question), "s");
answer = any(strcmpi(strtrim(reply), ["y" "yes"]));
end

function installNew(toolboxFile, new)
try
    matlab.addons.toolbox.installToolbox(toolboxFile);
    problem = "";
catch cause
    problem = string(cause.message);
end
installed = reshape(matlab.addons.toolbox.installedToolboxes, 1, []);
isListed = false;
if ~isempty(installed)
    isListed = any(strcmpi(string({installed.Guid}), new.ID) & string({installed.Version}) == new.Version);
end
if problem ~= "" || ~isListed
    list = "  none";
    if ~isempty(installed)
        list = join("  " + arrayfun(@describe, installed), newline);
    end
    error("installRelease:InstallFailed", "%s", ...
        "MATLAB could not install " + describe(new) + ". " + problem + newline + ...
        "These toolboxes are installed now:" + newline + list + newline + ...
        "If your earlier version is not in the list, install its toolbox file again. " + ...
        "The Releases page on GitHub has the earlier files.");
end
end

function uninstallOthers(found, new)
% MATLAB has already replaced a version with the same ID. The ones with another ID are left.
for old = found
    if strcmpi(old.Toolbox.Guid, new.ID)
        continue
    end
    try
        matlab.addons.toolbox.uninstallToolbox(old.Toolbox);
    catch cause
        error("installRelease:UninstallFailed", ...
            "%s is installed, but this one could not be uninstalled: %s\n%s\n%s", ...
            describe(new), old.Text, cause.message, "Uninstall it in the Add-On Manager, and restart MATLAB.");
    end
    fprintf("Uninstalled %s\n", describe(old.Toolbox));
end
end

function checkNewIsCalled(new)
for k = 1:numel(new.Functions)
    copies = findCopies(new.Functions(k));
    if ~isscalar(copies)
        error("installRelease:WrongCopy", ...
            "%s is installed, but MATLAB finds %d copies of %s. Restart MATLAB and check:\n%s", ...
            describe(new), numel(copies), new.Functions(k), join(["  " + copies, ""], newline));
    end
    if ~isequal(fileread(copies), fileread(new.Files(k)))
        error("installRelease:WrongCopy", ...
            "%s is not the file that was in the toolbox file. Restart MATLAB and check.", copies);
    end
    fprintf("MATLAB calls %s\n", copies);
end
end

function removeFolder(folder)
if isfolder(folder)
    rmdir(folder, "s");
end
end

function ids = knownFormerIDs(id)
% The IDs our toolboxes had until December 2026, when they took the ones that File Exchange holds.
known = [
    % toolbox          ID now                                    ID before
    "concordance"      "295534e3-d3be-47e7-b327-3bcc9750d5b0"    "e638943e-982c-4acb-8c31-b3ee0ff5f824"
    "mantel"           "d73ba0cc-44fc-40fd-9f94-622f2be84cc9"    "a7eff1ab-1404-4275-83e0-2b1d86647c4a"
    "inversion"        "e73d9157-9b2c-46e9-a90f-767008190bf5"    "1bdab62a-3d5a-4798-9fc4-c1b688c05492"
    "monotonicity"     "762f753c-4b60-471e-8c6e-f295a6390732"    "6f530992-1604-4495-b0a8-fcb04cd7935a"
    "fractal-noise"    "ffe3d867-fed1-4548-ab5c-62c2b28fdeda"    "f070d0f9-6828-49e2-9178-1861e71f6fe2"
    ];
ids = known(strcmpi(known(:, 2), id), 3).';
end
