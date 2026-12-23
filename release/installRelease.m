function installRelease(toolboxFile, options)
%INSTALLRELEASE Install a toolbox file (.mltbx) in place of the earlier versions.
%   installRelease("Concordance Toolbox.mltbx") uninstalls every earlier version of that toolbox,
%   installs the file, and checks that MATLAB now calls the new functions.
%
%   Why not just double-click the file? MATLAB recognises a toolbox by its package ID. If the ID
%   has changed between two versions, MATLAB installs both, and may go on calling the old one.
%   Which one it calls can even change when MATLAB restarts. This function therefore looks for the
%   toolbox's name as well as its ID.
%
%   installRelease(file, PlanOnly=true) says what would be uninstalled and changes nothing.
%   installRelease(file, OtherNames="Old Name") also uninstalls a toolbox with that name. Use it
%   when the toolbox had another name before.
%
%   It stops with an error, before changing anything, if:
%     - the file is not a toolbox file it can read;
%     - a newer version is installed;
%     - one of the toolbox's functions is also found somewhere else, such as a folder you added
%       to the path, the current folder, or another toolbox.
%   It stops after uninstalling if an old function can still be found, and after installing if
%   MATLAB calls anything but the new file.
%
%   Other MATLAB windows that are open keep the old path until they are restarted.
%
%   It uses matlab.addons.toolbox.uninstallToolbox. From R2026b MathWorks recommends mpmuninstall
%   instead, and uninstallToolbox leaves the old files on disk, off the path. Not tested in R2026b.
arguments
    toolboxFile (1,1) string {mustBeFile}
    options.PlanOnly (1,1) logical = false
    options.OtherNames (1,:) string = strings(1, 0)
end
unzipped = string(tempname);
removeUnzipped = onCleanup(@() removeFolder(unzipped));
new = readToolboxFile(toolboxFile, unzipped);
fprintf("To install: %s %s (ID %s)\n", new.Name, new.Version, new.ID);

earlier = findEarlierVersions(new, options.OtherNames);
stopIfNewerIsInstalled(earlier, new);
stopIfFoundElsewhere(new, earlier);
if isempty(earlier)
    fprintf("No earlier version is installed.\n");
end
for old = earlier
    fprintf("To uninstall: %s %s (ID %s)\n", old.Name, old.Version, old.Guid);
end
if options.PlanOnly
    fprintf("Nothing has been changed.\n");
    return
end

uninstallAll(earlier, new);
installNew(toolboxFile, earlier);
checkNewIsCalled(new);
fprintf("Installed %s %s. Restart any other MATLAB window that is open.\n", new.Name, new.Version);
end

function new = readToolboxFile(toolboxFile, unzipped)
% A toolbox file is a zip file. Its metadata folder holds the name, version and ID, and its fsroot
% folder holds the toolbox. MathWorks does not document this, so check that everything is there.
try
    unzip(toolboxFile, unzipped);
    core = string(fileread(fullfile(unzipped, "metadata", "coreProperties.xml")));
    addon = string(fileread(fullfile(unzipped, "metadata", "addonProperties.xml")));
catch cause
    error("installRelease:UnreadableFile", "Cannot read %s as a toolbox file: %s", toolboxFile, cause.message);
end
new.Name = extractBetween(core, "<dc:title>", "</dc:title>");
new.Version = extractBetween(core, "<cp:version>", "</cp:version>");
new.ID = extractBetween(addon, "<identifier type=""GUID"">", "</identifier>");
files = dir(fullfile(unzipped, "fsroot", "*.m"));
files = files(~strcmpi({files.name}, "Contents.m"));
if ~isscalar(new.Name) || ~isscalar(new.Version) || ~isscalar(new.ID) || isempty(files)
    error("installRelease:UnreadableFile", "%s has no name, version, ID or functions where they are expected.", ...
        toolboxFile);
end
new.Files = fullfile(string({files.folder}), string({files.name}));
[~, new.Functions] = fileparts(new.Files);
end

function earlier = findEarlierVersions(new, otherNames)
installed = reshape(matlab.addons.toolbox.installedToolboxes, 1, []);
if isempty(installed)   % then MATLAB's answer has no fields, but the checks below need them
    earlier = struct("Name", {}, "Version", {}, "Guid", {});
    return
end
sameName = ismember(lower(string({installed.Name})), lower([new.Name otherNames]));
sameID = strcmpi(string({installed.Guid}), new.ID);
earlier = installed(sameName | sameID);
end

function stopIfNewerIsInstalled(earlier, new)
for old = earlier
    if isNewer(old.Version, new.Version)
        error("installRelease:NewerInstalled", ...
            "%s %s is installed, which is newer than %s. Nothing has been changed.", ...
            old.Name, old.Version, new.Version);
    end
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

function stopIfFoundElsewhere(new, earlier)
% Expected: copies in the add-on folders of the versions that are about to be uninstalled.
elsewhere = strings(1, 0);
for functionName = new.Functions
    for copy = findCopies(functionName)
        if ~isInAddOn(copy, string({earlier.Name}))
            elsewhere(end+1) = copy; %#ok<AGROW> a few files at most
        end
    end
end
if ~isempty(elsewhere)
    error("installRelease:FoundElsewhere", "%s", "These files would compete with the new version:" + newline + ...
        join("  " + elsewhere, newline) + newline + ...
        "Take their folder off the path, or uninstall that add-on, and try again. If they are an " + ...
        "earlier version under another name, use OtherNames. Nothing has been changed.");
end
end

function copies = findCopies(functionName)
copies = reshape(string(which(functionName, "-all")), 1, []);
end

function answer = isInAddOn(file, names)
% MATLAB installs a toolbox in <add-ons>/Toolboxes/<name>, or <name>(2) if that folder exists.
% The setting for <add-ons> is empty where nobody has set it. Then any folder called Toolboxes will do:
% uninstallAll still checks that no old copy is left.
matlabSettings = settings;
addOnsFolder = string(matlabSettings.matlab.addons.InstallationFolder.ActiveValue);
toolboxesFolder = addOnsFolder + filesep + "Toolboxes" + filesep;
answer = false;
if contains(file, toolboxesFolder)
    folder = extractBefore(extractAfter(file, toolboxesFolder), filesep);
    answer = any(strcmpi(regexprep(folder, "\(\d+\)$", ""), names));
end
end

function uninstallAll(earlier, new)
for old = earlier
    matlab.addons.toolbox.uninstallToolbox(old);
    fprintf("Uninstalled %s %s\n", old.Name, old.Version);
end
rehash
for functionName = new.Functions
    left = findCopies(functionName);
    if ~isempty(left)
        error("installRelease:OldStillFound", "MATLAB still finds %s after uninstalling. " + ...
            "The new version has not been installed.", left(1));
    end
end
end

function installNew(toolboxFile, earlier)
try
    matlab.addons.toolbox.installToolbox(toolboxFile);
catch cause
    removed = "none";
    if ~isempty(earlier)
        removed = join(string({earlier.Name}) + " " + string({earlier.Version}), ", ");
    end
    error("installRelease:InstallFailed", "The new version could not be installed: %s\nAlready uninstalled: %s.", ...
        cause.message, removed);
end
rehash
end

function checkNewIsCalled(new)
installed = matlab.addons.toolbox.installedToolboxes;
isNew = strcmpi(string({installed.Guid}), new.ID) & string({installed.Version}) == new.Version;
if nnz(isNew) ~= 1
    error("installRelease:NotListed", "MATLAB does not list %s %s after installing it.", new.Name, new.Version);
end
for k = 1:numel(new.Functions)
    copies = findCopies(new.Functions(k));
    if ~isscalar(copies)
        error("installRelease:WrongCopy", "Expected one copy of %s, but MATLAB finds %d: %s", ...
            new.Functions(k), numel(copies), join([copies ""], " "));
    end
    if ~isequal(fileread(copies), fileread(new.Files(k)))
        error("installRelease:WrongCopy", "%s is not the file that was in the toolbox file.", copies);
    end
    fprintf("MATLAB calls %s\n", copies);
end
end

function removeFolder(folder)
if isfolder(folder)
    rmdir(folder, "s");
end
end
