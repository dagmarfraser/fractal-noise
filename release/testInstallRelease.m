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
    OldID = "11111111-1111-4111-8111-111111111111"
    NewID = "22222222-2222-4222-8222-222222222222"
    OtherID = "33333333-3333-4333-8333-333333333333"
end

properties
    Folder (1,1) string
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
        installRelease(testCase.makeToolbox("Example", "2.0.1", testCase.NewID));
        testCase.verifyInstalled("Example 2.0.1");
        testCase.verifyEqual(exampleValue, "2.0.1");
    end

    function replacesAnEarlierVersionWithAnotherID(testCase)
        testCase.install("Example", "2.0.0", testCase.OldID);
        installRelease(testCase.makeToolbox("Example", "2.0.1", testCase.NewID));
        testCase.verifyInstalled("Example 2.0.1");
        testCase.verifyEqual(exampleValue, "2.0.1");
    end

    function plainInstallLeavesTwoCopies(testCase)
        % The reason for this script. If this test fails, MATLAB has changed and the script may not be needed.
        testCase.install("Example", "2.0.0", testCase.OldID);
        testCase.install("Example", "2.0.1", testCase.NewID);
        testCase.verifyInstalled(["Example 2.0.0" "Example 2.0.1"]);
        testCase.verifyNumElements(which("exampleValue", "-all"), 2);
    end

    function refusesAFolderOnThePathWhenNothingIsInstalled(testCase)
        file = testCase.makeToolbox("Example", "2.0.1", testCase.NewID);
        testCase.applyFixture(matlab.unittest.fixtures.PathFixture(testCase.makeSource("copy", "1.0.0")));
        testCase.verifyError(@() installRelease(file), "installRelease:FoundElsewhere");
        testCase.verifyEmpty(matlab.addons.toolbox.installedToolboxes);
    end

    function replacesTwoCopiesLeftByAPlainInstall(testCase)
        testCase.install("Example", "2.0.0", testCase.OldID);
        testCase.install("Example", "2.0.1", testCase.NewID);
        installRelease(testCase.makeToolbox("Example", "2.0.2", testCase.NewID));
        testCase.verifyInstalled("Example 2.0.2");
        testCase.verifyEqual(exampleValue, "2.0.2");
    end

    function replacesAnEarlierVersionWithTheSameID(testCase)
        testCase.install("Example", "1.9", testCase.NewID);
        installRelease(testCase.makeToolbox("Example", "1.10", testCase.NewID));
        testCase.verifyInstalled("Example 1.10");
        testCase.verifyEqual(exampleValue, "1.10");
    end

    function replacesTheSameIDUnderAnotherName(testCase)
        testCase.install("Former", "1.0.0", testCase.NewID);
        installRelease(testCase.makeToolbox("Example", "2.0.0", testCase.NewID));
        testCase.verifyInstalled("Example 2.0.0");
    end

    function planOnlyChangesNothing(testCase)
        testCase.install("Example", "2.0.0", testCase.OldID);
        file = testCase.makeToolbox("Example", "2.0.1", testCase.NewID);
        printed = evalc("installRelease(file, PlanOnly=true)");
        testCase.verifySubstring(printed, "To uninstall: Example 2.0.0");
        testCase.verifyInstalled("Example 2.0.0");
    end

    function refusesToReplaceANewerVersion(testCase)
        testCase.install("Example", "2.10.0", testCase.OldID);
        file = testCase.makeToolbox("Example", "2.9.0", testCase.NewID);
        testCase.verifyError(@() installRelease(file), "installRelease:NewerInstalled");
        testCase.verifyInstalled("Example 2.10.0");
    end

    function refusesWhenAFolderOnThePathHasTheFunction(testCase)
        testCase.install("Example", "2.0.0", testCase.OldID);
        file = testCase.makeToolbox("Example", "2.0.1", testCase.NewID);
        testCase.applyFixture(matlab.unittest.fixtures.PathFixture(testCase.makeSource("copy", "1.0.0")));
        testCase.verifyError(@() installRelease(file), "installRelease:FoundElsewhere");
        testCase.verifyInstalled("Example 2.0.0");
    end

    function refusesAnotherToolboxWithTheFunctionUnlessNamed(testCase)
        testCase.install("Former", "1.0.0", testCase.OldID);
        file = testCase.makeToolbox("Example", "2.0.0", testCase.NewID);
        testCase.verifyError(@() installRelease(file), "installRelease:FoundElsewhere");
        testCase.verifyInstalled("Former 1.0.0");
        installRelease(file, OtherNames="Former");
        testCase.verifyInstalled("Example 2.0.0");
    end

    function leavesOtherToolboxesAlone(testCase)
        testCase.install("Example", "2.0.0", testCase.OldID);
        testCase.install("Example Two", "1.0.0", testCase.OtherID, "unrelatedValue");
        installRelease(testCase.makeToolbox("Example", "2.0.1", testCase.NewID));
        testCase.verifyInstalled(["Example 2.0.1" "Example Two 1.0.0"]);
        testCase.verifyEqual(unrelatedValue, "1.0.0");
    end

    function refusesAFileThatIsNotAToolbox(testCase)
        testCase.install("Example", "2.0.0", testCase.OldID);
        file = fullfile(testCase.Folder, "notes.mltbx");
        writelines("not a toolbox", file);
        testCase.verifyError(@() installRelease(file), "installRelease:UnreadableFile");
        testCase.verifyInstalled("Example 2.0.0");
    end
end

methods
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
end
