classdef testToolboxSelfContained < matlab.unittest.TestCase
%TESTTOOLBOXSELFCONTAINED Verifies the toolbox has no hidden path dependencies.
%
% Toolbox: fractalnoise
%
% This is deliberately separate from the per-function test files, which
% may add other folders, such as FieldTrip, to the path. Those
% convenience paths mask exactly the bug this file exists to catch: a
% toolbox function silently depending on something outside its own tree.
%
% This class caught a real bug during development: estimateIRASA.m
% originally called iraAlphaSigma_v003 (a PowerLawSimulationPreReg
% function never copied into the toolbox) rather than a bundled copy of
% the algorithm. Every per-function test still passed, because
% TestClassSetup in those files then added the legacy functions dir
% alongside the toolbox dir. Only a test that adds the toolbox path
% ALONE exposed it.

    properties (Constant)
        ToolboxDir = fullfile(fileparts(mfilename("fullpath")), "..", "toolbox")
    end

    methods (Test)
        function testEveryFunctionWorksWithOnlyToolboxOnPath(testCase)
            % restoredefaultpath would cut the link between a MATLAB window and Claude, so not there.
            isLinked = contains(path, "matlab-mcp-server-");
            testCase.assumeFalse(isLinked, "This MATLAB is linked to an assistant (MCP); " + ...
                "run this test in a MATLAB of its own, for example with matlab -batch.");
            originalPath = path();
            testCase.addTeardown(@() path(originalPath));
            restoredefaultpath();
            rehash();
            addpath(testCase.ToolboxDir);

            % One call of every public function. calls lists them, so a new function cannot be forgotten.
            fs = 100;
            time = (0:1500)' / fs;
            rng(1);
            noise = noiseXu(numel(time), 2, 0.05, fs);
            movement = 2 * sin(2 * pi * time) + noise;
            wrapped = {movement, fs, "K", 1, "F0", 1, "AlphaBand", [1 20]};
            calls = struct( ...
                "noiseXu", @() noiseXu(1500, 2, 1, fs), ...
                "estimateIRASA", @() estimateIRASA(noise, fs, 1, 20), ...
                "estimateWhittleAlpha", @() estimateWhittleAlpha(noise, fs, 1, 20), ...
                "checkSpectralKnee", @() checkSpectralKnee(noise, fs), ...
                "shapeNoise", @() shapeNoise(noise, fs, [], AlphaBand=[1 20]), ...
                "harmonicContent", @() harmonicContent(movement, fs, 1), ...
                "harmonicTemplate", @() harmonicTemplate(movement, fs, 1, 1), ...
                "shapeNoiseWrapper", @() shapeNoiseWrapper(wrapped{:}), ...
                "cetNoiseWrapper", @() cetNoiseWrapper(K=2, FirstYear=1990), ...
                "convertScalingExponent", @() convertScalingExponent(0.9, "DFA", "alpha"), ...
                "summariseShapeNoiseBatch", @() summariseShapeNoiseBatch({surrogateInfo(noise, fs)}));

            files = dir(fullfile(testCase.ToolboxDir, "*.m"));
            [~, public] = fileparts(string({files.name}));
            testCase.verifyEqual(sort(string(fieldnames(calls)))', sort(public), ...
                "Every public function needs a call here.");
            for name = string(fieldnames(calls))'
                testCase.verifyNotEmpty(calls.(name)(), name);
            end
        end
    end
end

function info = surrogateInfo(noise, fs)
[~, info] = shapeNoise(noise, fs, [], AlphaBand=[1 20]);
end
