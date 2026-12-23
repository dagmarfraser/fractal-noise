classdef testInstallRelease < matlab.unittest.TestCase
%TESTINSTALLRELEASE Tests for installRelease.m, which installs and uninstalls toolboxes.
%   It must never touch the toolboxes of the person who runs it. So it is skipped unless MATLAB was
%   started with its own, empty preferences folder. In a Mac or Linux terminal:
%
%     W=$(cd "$(mktemp -d)" && pwd -P); mkdir $W/prefs $W/addons
%     MATLAB_PREFDIR=$W/prefs INSTALLRELEASE_TEST_FOLDER=$W matlab -batch "runtests('testInstallRelease')"
%
%   Run the second line from the folder that holds this file.
%
%   The tests make small toolboxes of their own, each with one function, exampleValue, that returns
%   the version it came with.

properties (Constant)
    OurOldID = "e638943e-982c-4acb-8c31-b3ee0ff5f824"   % concordance, before and after its ID changed
    OurNewID = "295534e3-d3be-47e7-b327-3bcc9750d5b0"
    NewID = "22222222-2222-4222-8222-222222222222"
    OtherID = "33333333-3333-4333-8333-333333333333"
end

properties
    Folder (1,1) string
end

properties (TestParameter)
    StrangersVersion = {"1.0.0" "7.0.0"}
    MissingPart = {"[Content_Types].xml" "_rels/.rels" "metadata/configuration.xml" ...
        "metadata/filesystemManifest.xml" "metadata/mwcorePropertiesExtension.xml" ...
        "metadata/addonProperties.xml" "metadata/coreProperties.xml" "metadata/systemRequirements.xml"}
end

methods (TestClassSetup)
    function useSeparateSetup(testCase)
        separate = string(getenv("INSTALLRELEASE_TEST_FOLDER"));
        testCase.assumeNotEmpty(char(separate), "Needs a separate MATLAB setup: see the help text.");
        testCase.fatalAssertTrue(startsWith(prefdir, separate), "The preferences folder is not the separate one.");
        matlabSettings = settings;
        matlabSettings.matlab.addons.InstallationFolder.TemporaryValue = char(fullfile(separate, "addons"));
        testCase.fatalAssertEmpty(matlab.addons.toolbox.installedToolboxes);
        here = fileparts(mfilename("fullpath"));
        testCase.applyFixture(matlab.unittest.fixtures.PathFixture(here));
    end
end

methods (TestMethodSetup)
    function startWithNothingInstalled(testCase)
        fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
        testCase.Folder = fixture.Folder;
        testCase.addTeardown(@uninstallEverything);
    end
end

methods (Test)
    function installsWhenThereIsNoEarlierVersion(testCase)
        installRelease(testCase.makeToolbox("Example", "2.0.1", testCase.NewID), AskWith=@failIfAsked);
        testCase.verifyInstalled("Example 2.0.1");
        testCase.verifyEqual(exampleValue, "2.0.1");
    end

    function yesReplacesAVersionWithTheSameID(testCase)
        testCase.install("Example", "1.9", testCase.NewID);
        testCase.verifyEqual(exampleValue, "1.9");   % and the old function is now in memory
        installRelease(testCase.makeToolbox("Example", "1.10", testCase.NewID), AskWith=@(~) true);
        testCase.verifyInstalled("Example 1.10");
        testCase.verifyEqual(exampleValue, "1.10");
    end

    function yesReplacesAVersionWithAFormerID(testCase)
        testCase.install("Example", "2.0.0", testCase.OurOldID);
        testCase.verifyEqual(exampleValue, "2.0.0");
        installRelease(testCase.makeToolbox("Example", "2.0.1", testCase.OurNewID), AskWith=@(~) true);
        testCase.verifyInstalled("Example 2.0.1");
        testCase.verifyEqual(exampleValue, "2.0.1");
    end

    function asksForARestartWhereTheOldFolderIsUsedAgain(testCase)
        % MATLAB remembers a function by its file name, and the third version goes where the first one was.
        % installRelease leaves the session alone and asks for a restart. Here, rehash stands in for that.
        testCase.install("Example", "1.0.0", testCase.OurOldID);
        testCase.verifyEqual(exampleValue, "1.0.0");
        installRelease(testCase.makeToolbox("Example", "2.0.0", testCase.OurNewID), AskWith=@(~) true);
        testCase.verifyEqual(exampleValue, "2.0.0");
        file = testCase.makeToolbox("Example", "3.0.0", testCase.OurNewID);
        printed = evalc("installRelease(file, AskWith=@(~) true)");
        testCase.verifySubstring(printed, "Now restart MATLAB");
        rehash
        testCase.verifyEqual(exampleValue, "3.0.0");
    end

    function noChangesNothing(testCase)
        testCase.install("Example", "2.0.0", testCase.OurOldID);
        installRelease(testCase.makeToolbox("Example", "2.0.1", testCase.OurNewID), AskWith=@(~) false);
        testCase.verifyInstalled("Example 2.0.0");
        testCase.verifyEqual(exampleValue, "2.0.0");
    end

    function noToTheSecondOfTwoChangesNothing(testCase)
        testCase.install("Example", "2.0.0", testCase.OurOldID);
        testCase.install("Example", "2.0.1", testCase.OurNewID);
        answers = [true false];
        asked = 0;
        function answer = answerInTurn(~)
            asked = asked + 1;
            answer = answers(asked);
        end
        installRelease(testCase.makeToolbox("Example", "2.0.2", testCase.OurNewID), AskWith=@answerInTurn);
        testCase.verifyEqual(asked, 2);
        testCase.verifyInstalled(["Example 2.0.0" "Example 2.0.1"]);
    end

    function stopsWhereNobodyCanAnswer(testCase)
        testCase.assumeTrue(batchStartupOptionUsed, "Needs matlab -batch.");
        testCase.install("Example", "2.0.0", testCase.OurOldID);
        file = testCase.makeToolbox("Example", "2.0.1", testCase.OurNewID);
        testCase.verifyError(@() installRelease(file), "installRelease:CannotAsk");
        testCase.verifyInstalled("Example 2.0.0");
    end

    function askFalseReplacesOurOwnVersions(testCase)
        testCase.install("Example", "2.0.0", testCase.OurOldID);
        testCase.install("Example", "2.0.1", testCase.OurNewID);
        file = testCase.makeToolbox("Example", "2.0.2", testCase.OurNewID);
        installRelease(file, Ask=false, AskWith=@failIfAsked);
        testCase.verifyInstalled("Example 2.0.2");
        testCase.verifyEqual(exampleValue, "2.0.2");
    end

    function askFalseNeverReplacesAnUnknownToolbox(testCase)
        testCase.install("Example", "1.0.0", testCase.OtherID);
        file = testCase.makeToolbox("Example", "2.0.0", testCase.NewID);
        testCase.verifyError(@() installRelease(file, Ask=false), "installRelease:MayBeSomebodyElses");
        testCase.verifyInstalled("Example 1.0.0");
        testCase.verifyEqual(exampleValue, "1.0.0");
    end

    function questionSaysWhichToolboxAndWhetherItMayBeSomebodyElses(testCase)
        testCase.install("Example", "1.0.0", testCase.OtherID);
        question = "";
        function answer = remember(text)
            question = text;
            answer = false;
        end
        file = testCase.makeToolbox("Example", "2.0.0", testCase.NewID);
        printed = evalc("installRelease(file, AskWith=@remember)");
        for part = ["Example 1.0.0" testCase.OtherID "may be somebody else's" "y/N"]
            testCase.verifySubstring(question, part);
        end
        testCase.verifySubstring(printed, fileparts(which("exampleValue")));
        testCase.verifyInstalled("Example 1.0.0");
    end

    function yesReplacesAnUnknownToolboxWithTheSameFunction(testCase)
        testCase.install("Former", "9.0.0", testCase.OtherID);
        installRelease(testCase.makeToolbox("Example", "2.0.0", testCase.NewID), AskWith=@(~) true);
        testCase.verifyInstalled("Example 2.0.0");
        testCase.verifyEqual(exampleValue, "2.0.0");
    end

    function leavesAToolboxThatOnlyHasTheSameNameAlone(testCase, StrangersVersion)
        testCase.install("Example", StrangersVersion, testCase.OtherID, "unrelatedValue");
        file = testCase.makeToolbox("Example", "2.0.0", testCase.NewID);
        printed = evalc("installRelease(file, AskWith=@failIfAsked)");
        testCase.verifySubstring(printed, "Left alone: Example " + StrangersVersion);
        testCase.verifyInstalled(["Example 2.0.0" "Example " + StrangersVersion]);
        testCase.verifyEqual(exampleValue, "2.0.0");
        testCase.verifyEqual(unrelatedValue, StrangersVersion);
    end

    function plainInstallLeavesTwoCopies(testCase)
        % The reason for this script. If this test fails, MATLAB has changed and the script may not be needed.
        testCase.install("Example", "2.0.0", testCase.OurOldID);
        testCase.install("Example", "2.0.1", testCase.OurNewID);
        testCase.verifyInstalled(["Example 2.0.0" "Example 2.0.1"]);
        testCase.verifyNumElements(which("exampleValue", "-all"), 2);
    end

    function planOnlyShowsTheHelpAndChangesNothing(testCase)
        testCase.install("Example", "2.0.0", testCase.NewID);
        file = testCase.makeToolbox("Example", "2.0.1", testCase.NewID);
        printed = evalc("installRelease(file, PlanOnly=true, AskWith=@failIfAsked)");
        testCase.verifySubstring(printed, "Why not just double-click the file?");
        testCase.verifySubstring(printed, "Found: Example 2.0.0");
        testCase.verifyInstalled("Example 2.0.0");
    end

    function refusesToReplaceANewerVersion(testCase)
        testCase.install("Example", "2.10.0", testCase.OurOldID);
        file = testCase.makeToolbox("Example", "2.9.0", testCase.OurNewID);
        testCase.verifyError(@() installRelease(file, AskWith=@(~) true), "installRelease:NewerInstalled");
        testCase.verifyInstalled("Example 2.10.0");
    end

    function refusesWhenAFolderOnThePathHasTheFunction(testCase)
        testCase.install("Example", "2.0.0", testCase.NewID);
        file = testCase.makeToolbox("Example", "2.0.1", testCase.NewID);
        testCase.applyFixture(matlab.unittest.fixtures.PathFixture(testCase.makeSource("copy", "1.0.0")));
        testCase.verifyError(@() installRelease(file, AskWith=@(~) true), "installRelease:FoundElsewhere");
        testCase.verifyInstalled("Example 2.0.0");
    end

    function refusesAFolderOnThePathWhenNothingIsInstalled(testCase)
        file = testCase.makeToolbox("Example", "2.0.1", testCase.NewID);
        testCase.applyFixture(matlab.unittest.fixtures.PathFixture(testCase.makeSource("copy", "1.0.0")));
        testCase.verifyError(@() installRelease(file), "installRelease:FoundElsewhere");
        testCase.verifyEmpty(matlab.addons.toolbox.installedToolboxes);
    end

    function refusesAFileForANewerMATLAB(testCase)
        testCase.verifyRefusesReleases('start="R2099a" end="latest"');
    end

    function refusesAFileForAnOlderMATLAB(testCase)
        testCase.verifyRefusesReleases('start="R2019a" end="R2020b"');
    end

    function refusesAFileThatIsNotAToolbox(testCase)
        testCase.install("Example", "2.0.0", testCase.NewID);
        file = fullfile(testCase.Folder, "notes.mltbx");
        writelines("not a toolbox", file);
        testCase.verifyError(@() installRelease(file, AskWith=@(~) true), "installRelease:UnreadableFile");
        testCase.verifyInstalled("Example 2.0.0");
    end

    function refusesAnIncompleteFile(testCase, MissingPart)
        testCase.install("Example", "2.0.0", testCase.NewID);
        file = testCase.makeToolbox("Example", "2.0.1", testCase.NewID);
        file = testCase.changeFile(file, @(unzipped) delete(fullfile(unzipped, MissingPart)));
        testCase.verifyError(@() installRelease(file, AskWith=@(~) true), "installRelease:UnreadableFile");
        testCase.verifyInstalled("Example 2.0.0");
        testCase.verifyEqual(exampleValue, "2.0.0");
    end

    function keepsTheOldVersionWhenMATLABRefusesTheFile(testCase)
        testCase.install("Example", "2.0.0", testCase.OurOldID);
        damaged = testCase.makeDamagedToolbox("Example", "2.0.1", testCase.OurNewID);
        testCase.verifyError(@() installRelease(damaged, AskWith=@(~) true), "installRelease:InstallFailed");
        testCase.verifyInstalled("Example 2.0.0");
        testCase.verifyEqual(exampleValue, "2.0.0");
    end

    function saysWhatIsInstalledWhenMATLABRefusesTheFile(testCase)
        testCase.install("Example", "2.0.0", testCase.NewID);
        damaged = testCase.makeDamagedToolbox("Example", "2.0.1", testCase.NewID);
        try
            installRelease(damaged, AskWith=@(~) true);
            message = "no error";
        catch problem
            message = string(problem.message);
        end
        testCase.verifySubstring(message, "These toolboxes are installed now:");
        testCase.verifySubstring(message, "install its toolbox file again");
        isStillThere = ~isempty(matlab.addons.toolbox.installedToolboxes);
        testCase.verifyEqual(contains(message, "Example 2.0.0"), isStillThere);
    end
end

methods
    function verifyRefusesReleases(testCase, releases)
        testCase.install("Example", "2.0.0", testCase.NewID);
        file = testCase.makeToolbox("Example", "2.0.1", testCase.NewID);
        file = testCase.changeFile(file, @(unzipped) rewrite( ...
            fullfile(unzipped, "metadata", "systemRequirements.xml"), "<releaseCompatibility [^>]*/>", ...
            "<releaseCompatibility " + releases + "/>"));
        testCase.verifyError(@() installRelease(file, AskWith=@(~) true), "installRelease:WrongRelease");
        testCase.verifyInstalled("Example 2.0.0");
    end

    function file = makeDamagedToolbox(testCase, varargin)
        % installRelease can read it, but MATLAB cannot install it.
        file = testCase.changeFile(testCase.makeToolbox(varargin{:}), @(unzipped) rewrite( ...
            fullfile(unzipped, "metadata", "filesystemManifest.xml"), "^.*$", "damaged"));
    end

    function changed = changeFile(testCase, toolboxFile, change)
        % A copy of the toolbox file, after change(folder) has worked on its unzipped contents.
        unzipped = fullfile(testCase.Folder, "unzipped");
        unzip(toolboxFile, unzipped);
        change(unzipped);
        parts = dir(unzipped);
        parts = setdiff({parts.name}, {'.' '..'});
        zip(fullfile(testCase.Folder, "changed.zip"), parts, unzipped);
        changed = fullfile(testCase.Folder, "changed.mltbx");
        movefile(fullfile(testCase.Folder, "changed.zip"), changed);
    end

    function install(testCase, varargin)
        matlab.addons.toolbox.installToolbox(testCase.makeToolbox(varargin{:}));
    end

    function file = makeToolbox(testCase, name, version, id, functionName)
        arguments
            testCase
            name (1,1) string
            version (1,1) string
            id (1,1) string
            functionName (1,1) string = "exampleValue"
        end
        source = testCase.makeSource(name + "_" + version, version, functionName);
        options = matlab.addons.toolbox.ToolboxOptions(source, id);
        options.ToolboxName = name;
        options.ToolboxVersion = version;
        options.OutputFile = fullfile(testCase.Folder, name + " " + version + ".mltbx");
        matlab.addons.toolbox.packageToolbox(options);
        file = options.OutputFile;
    end

    function source = makeSource(testCase, folderName, version, functionName)
        arguments
            testCase
            folderName (1,1) string
            version (1,1) string
            functionName (1,1) string = "exampleValue"
        end
        source = fullfile(testCase.Folder, folderName);
        mkdir(source);
        writelines(["function v = " + functionName; "v = """ + version + """;"; "end"], ...
            fullfile(source, functionName + ".m"));
    end

    function verifyInstalled(testCase, expected)
        installed = matlab.addons.toolbox.installedToolboxes;
        actual = sort(string({installed.Name}) + " " + string({installed.Version}));
        testCase.verifyEqual(actual, sort(expected));
    end
end
end

function uninstallEverything
for installed = reshape(matlab.addons.toolbox.installedToolboxes, 1, [])
    matlab.addons.toolbox.uninstallToolbox(installed);
end
clear exampleValue unrelatedValue
end

function rewrite(file, pattern, replacement)
writelines(regexprep(string(fileread(file)), pattern, replacement), file);
end

function answer = failIfAsked(~) %#ok<STOUT>
error("testInstallRelease:Asked", "It should not have asked.");
end
