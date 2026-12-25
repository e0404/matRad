function obj = matRad_importDicomSteeringPhotons(obj)
% matRad function to import a matRad stf struct from dicom RTPLAN data
%
% The object must contain the matRad pln struct and the field segments in the
% property photonSegments (see matRad_importFieldShapes). Segments with the
% same gantry and couch angle and isocenter form a beam with one ray, which
% holds the segments and their beam limiting devices (see matRad_FieldShape).
% The segments of an arc thus become one beam each, at the gantry angle in the
% middle of the segment. stf.arc.doseAngleBorders holds its start and stop angle.
%
% Output - matRad stf and pln structures.
%
% call:
%   obj = matRad_importDicomSteeringPhotons(obj)
%
%
% References
%   -
%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Copyright 2015-2026 the matRad development team.
%
% This file is part of the matRad project. It is subject to the license
% terms in the LICENSE file found in the top-level directory of this
% distribution and at https://github.com/e0404/matRad/LICENSE.md. No part
% of the matRad project, including this file, may be copied, modified,
% propagated, or distributed except according to the terms contained in the
% LICENSE file.
%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

matRad_cfg = MatRad_Config.instance();

obj.stf = struct;

% get segments possessing a weight greater than 0
segments = obj.photonSegments;
if ~isempty(segments)
    segments = segments([segments.weight] > 0);
end
if isempty(segments)
    matRad_cfg.dispWarning('The DICOM plan contains no field shapes with a weight.');
    return
end

% one isocenter for all or one per beam of the DICOM plan
isoCenters = obj.pln.propStf.isoCenter;
if size(isoCenters, 1) == 1
    isoCenters = repmat(isoCenters, numel(segments), 1);
elseif size(isoCenters, 1) >= max([segments.beamIndex])
    isoCenters = isoCenters([segments.beamIndex], :);
else
    matRad_cfg.dispError('Invalid number of isocenters - should either be one or as many as beams!');
end

borders = vertcat(segments.gantryAngleBorders);
isArc = any(borders(:, 1) ~= borders(:, 2));
[beams, firstIx, beamOfSegment] = unique([[segments.gantryAngle]', [segments.couchAngle]', isoCenters, borders], 'rows');

% return correct angles to pln, because some angle derivations might be
% only in the control point sequences
obj.pln.propStf.gantryAngles = beams(:, 1)';
obj.pln.propStf.couchAngles  = beams(:, 2)';
obj.pln.propStf.isoCenter    = beams(:, 3:5);

% loop over all beams
for i = 1:size(beams, 1)
    % set necessary steering information
    stf.gantryAngle   = beams(i, 1);
    stf.couchAngle    = beams(i, 2);
    stf.isoCenter     = beams(i, 3:5);
    stf.radiationMode = 'photons';
    stf.machine       = obj.pln.machine;
    stf.SAD           = segments(firstIx(i)).SAD;

    if isArc
        stf.arc = struct('doseAngleBorders', beams(i, 6:7));
    end

    % coordinate transformation with rotation matrix.
    % use transpose matrix because we are working with row vectors
    rotMat = transpose(matRad_getRotationMatrix(stf.gantryAngle, stf.couchAngle));
    stf.sourcePoint_bev = [0 -stf.SAD 0];
    stf.sourcePoint     = stf.sourcePoint_bev * rotMat;

    % one ray in center position with the segments of the beam
    stf = matRad_FieldShape.toFieldBeam(stf, segments(firstIx(i)).energy);
    ix = find(beamOfSegment == i);
    shapes = struct('weight', {}, 'collimatorAngle', {}, 'devices', {});
    for k = 1:numel(ix)
        segment = segments(ix(k));
        shapes(k) = struct('weight', segment.weight, 'collimatorAngle', segment.collimatorAngle, 'devices', {segment.devices});
    end
    stf.ray.shapes = shapes;

    allStf(i) = stf; %#ok<AGROW>
end
obj.stf = allStf;

end
