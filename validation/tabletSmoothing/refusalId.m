function id = refusalId(failure)
%REFUSALID Error id of a toolbox function that refused a recording; any other error is thrown again.
%   id = refusalId(failure)   failure is what a catch block caught
%
%   The validation scripts count a refusal ("no surrogate", "no exponent") as a result. Only the
%   documented errors below, which depend on the data, are refusals. Everything else, such as a
%   programming fault or a wrong option, must stop the script.
refusals = ["shapeNoise:short", "shapeNoise:noSegment", "shapeNoise:segmentAlpha", ...
    "shapeNoise:zeroTail", "shapeNoise:constant", ...
    "estimateWhittleAlpha:short", "estimateWhittleAlpha:bound", "estimateWhittleAlpha:constant", ...
    "harmonicTemplate:tooShort", "harmonicTemplate:nyquist", ...
    "harmonicContent:tooShort", "harmonicContent:nyquist"];
id = string(failure.identifier);
if ~ismember(id, refusals)
    rethrow(failure);
end
end
