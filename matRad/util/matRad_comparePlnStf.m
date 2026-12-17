function [allMatch, msg] = matRad_comparePlnStf(pln, stf)
% matRad_comparePlnStf compares the matRad pln struct with the matRad
% stf struct for matching parameterization.
%
% call:
%   matching = matRad_comparePlnStf(pln,stf)
%
% input:
%   pln:                        matRad plan meta information struct
%   stf:                        matRad steering information struct
%   pln:                        matRad plan meta information struct
%
% output:
%
%   allMatch:                   flag is true if they all match
%   matching:                   message to display
%
%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Copyright 2019-2026 the matRad development team.
%
% This file is part of the matRad project. It is subject to the license
% terms in the LICENSE file found in the top-level directory of this
% distribution and at https://github.com/e0404/matRad/LICENSE.md. No part
% of the matRad project, including this file, may be copied, modified,
% propagated, or distributed except according to the terms contained in the
% LICENSE file.
%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

allMatch = true;
msg = [];

%% check if steering information is available in plan from the beginning
if ~isfield(pln, 'propStf')
    allMatch = false;
    msg = 'No steering information in plan';
    return
end

%% brachytherapy has no beams but needles through a template
if (isfield(pln, 'radiationMode') && strcmp(pln.radiationMode, 'brachy')) || ...
        (isfield(stf, 'radiationMode') && strcmp(stf(1).radiationMode, 'brachy'))
    [allMatch, msg] = matRad_comparePlnStfBrachy(pln, stf);
    return
end

%% compare gantry angles in  stf and pln
stfGantryAngles = [stf.gantryAngle];
if ~isfield(pln.propStf, 'gantryAngles') || numel(stfGantryAngles) ~= numel(pln.propStf.gantryAngles) || ... % different size
        ~isempty(find(stfGantryAngles - pln.propStf.gantryAngles, 1))  % values in stf and pln do not match  % values in stf and pln do not match
    allMatch = false;
    msg = 'Gantry angles do not match';
    return
end

%% compare couch angles in stf and pln
stfCouchAngles = [stf.couchAngle];
if ~isfield(pln.propStf, 'couchAngles') || numel(stfCouchAngles) ~= numel(pln.propStf.couchAngles) || ... % different size
        ~isempty(find(stfCouchAngles - pln.propStf.couchAngles, 1))  % values in stf and pln do not match
    allMatch = false;
    msg = 'Couch angles do not match';
    return
end

%% compare Bixel width in stf and pln
bixelMatch = false;
if isfield(pln.propStf, 'bixelWidth') && isfield(stf(1), 'bixelWidth')
    if isnumeric(stf(1).bixelWidth) && isequal(stf(1).bixelWidth, pln.propStf.bixelWidth)
        bixelMatch = true;
    elseif ischar(stf(1).bixelWidth) && strcmp(stf(1).bixelWidth, 'field')
        bixelMatch = true;
    end
end

if ~bixelMatch
    allMatch = false;
    msg = 'Bixel width does not match';
    return
end

%% compare radiation mode in stf and pln
if ~isfield(pln, 'radiationMode') || ~strcmp(stf(1).radiationMode, pln.radiationMode)
    allMatch = false;
    msg = 'Radiation mode does not match';
    return
end

%% compare isocenter in stf and pln for each gantry angle
for i = 1:numel(pln.propStf.gantryAngles)
    if size(pln.propStf.isoCenter, 1) == 1
        isoCenter = repmat(pln.propStf.isoCenter, numel(stf), 1);
    else
        isoCenter = pln.propStf.isoCenter;
    end
    if size(isoCenter, 1) ~= numel(stf) || any(stf(i).isoCenter - isoCenter(i, :) ~= 0)
        allMatch = false;
        msg = 'Isocenters do not match';
        return
    end
end

end

function [allMatch, msg] = matRad_comparePlnStfBrachy(pln, stf)
% compares pln and stf for brachytherapy (needles / seeds instead of beams)

allMatch = true;
msg = [];

if ~isfield(pln, 'radiationMode') || ~isfield(stf, 'radiationMode') || ~strcmp(stf(1).radiationMode, pln.radiationMode)
    allMatch = false;
    msg = 'Radiation mode does not match';
    return
end

% needle geometry
if isfield(pln.propStf, 'needle') && isfield(pln.propStf.needle, 'seedsNo')
    if ~isfield(stf, 'numOfSeedsPerNeedle') || stf(1).numOfSeedsPerNeedle ~= pln.propStf.needle.seedsNo
        allMatch = false;
        msg = 'Number of seeds per needle does not match';
        return
    end
end

if isfield(pln.propStf, 'needle') && isfield(pln.propStf.needle, 'seedDistance') && isfield(stf, 'seedPoints') && stf(1).numOfSeedsPerNeedle > 1
    % seedPoints are ordered seed-wise (all needles' first seed, then all second seeds, ...)
    numNeedles = stf(1).numOfNeedles;
    stfSeedDistance = abs(stf(1).seedPoints.z(numNeedles + 1) - stf(1).seedPoints.z(1));
    if abs(stfSeedDistance - pln.propStf.needle.seedDistance) > 1e-6
        allMatch = false;
        msg = 'Seed distance does not match';
        return
    end
end

% template grid distance
if isfield(pln.propStf, 'bixelWidth') && isfield(stf, 'bixelWidth')
    if ~isequal(stf(1).bixelWidth, pln.propStf.bixelWidth)
        allMatch = false;
        msg = 'Template grid distance does not match';
        return
    end
end

end
