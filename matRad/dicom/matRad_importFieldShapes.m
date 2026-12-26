function segments = matRad_importFieldShapes(beamSequence, fractionSequence)
% function to import the field segments of a photon DICOM RT plan
%
% The fields of a segment are weight (meterset), beamIndex (number of the beam
% in beamSequence), energy, gantryAngle, couchAngle and collimatorAngle [deg],
% gantryAngleBorders (gantry angle at the start and the stop of the segment,
% which may exceed 360 degrees or be negative if it passes 0), SAD [mm] and
% devices (cell array of structs, see matRad_BeamLimitingDevice).
%
% call:
%   segments = matRad_importFieldShapes(beamSequence, fractionSequence)
%
% input:
%   beamSequence:     struct containing the beamSequence elements from the RT plan
%   fractionSequence: struct containing the fractionGroupSequence elements from the RT plan
%
% output:
%   segments:         struct array with one element per pair of successive
%                     control points. The devices hold their positions at the
%                     first and, if they move, the second control point. The
%                     angles are the ones in the middle between the two. Empty
%                     if the import failed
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

segments = struct('weight', {}, 'beamIndex', {}, 'energy', {}, 'gantryAngle', {}, 'gantryAngleBorders', {}, 'couchAngle', {}, ...
                  'collimatorAngle', {}, 'SAD', {}, 'devices', {});

% These attributes are required in the first control point and only repeated
% in later ones if they change (DICOM PS3.3 C.8.8.14.5)
attributes = {'NominalBeamEnergy', 'energy'; ...
              'GantryAngle', 'gantryAngle'; ...
              'PatientSupportAngle', 'couchAngle'; ...
              'BeamLimitingDeviceAngle', 'collimatorAngle'; ...
              'GantryRotationDirection', 'gantryDirection'; ...
              'PatientSupportRotationDirection', 'couchDirection'; ...
              'BeamLimitingDeviceRotationDirection', 'collimatorDirection'};

try
    beamNames = fieldnames(beamSequence);
    for i = 1:numel(beamNames)
        beam = beamSequence.(beamNames{i});
        beamMeterset = fractionSequence.ReferencedBeamSequence.(beamNames{i}).BeamMeterset;
        [types, devices] = matRad_importDevices(beam.BeamLimitingDeviceSequence);

        controlPointNames = fieldnames(beam.ControlPointSequence);
        firstControlPoint = beam.ControlPointSequence.(controlPointNames{1});
        cumulativeWeight = matRad_getFieldOrDefault(firstControlPoint, 'CumulativeMetersetWeight', 0);
        if cumulativeWeight > 0
            matRad_cfg.dispWarning('First control point in beam %d already has a CumulativeMetersetWeight bigger than 0.', i);
        end

        isStatic = strcmp(matRad_getFieldOrDefault(beam, 'BeamType', ''), 'STATIC');
        initial = struct('energy', [], 'gantryAngle', [], 'couchAngle', [], 'collimatorAngle', 0, 'gantryDirection', 'NONE', ...
                         'couchDirection', 'NONE', 'collimatorDirection', 'NONE', 'devices', {devices});
        initial = matRad_updateState(initial, firstControlPoint, attributes, types);
        for k = 1:size(attributes, 1)
            if isempty(initial.(attributes{k, 2}))
                matRad_cfg.dispError('%s is missing in beam %d', attributes{k, 1}, i);
            end
        end
        for j = 1:numel(controlPointNames) - 1
            nextControlPoint = beam.ControlPointSequence.(controlPointNames{j + 1});
            final = matRad_updateState(initial, nextControlPoint, attributes, types);

            segment = struct('weight', 0, 'beamIndex', i, 'energy', initial.energy, 'gantryAngle', initial.gantryAngle, ...
                             'gantryAngleBorders', initial.gantryAngle * [1 1], 'couchAngle', initial.couchAngle, ...
                             'collimatorAngle', initial.collimatorAngle, 'SAD', beam.SourceAxisDistance, 'devices', {initial.devices});
            if ~isStatic
                [segment.gantryAngle, segment.gantryAngleBorders] = ...
                    matRad_getRotation(initial.gantryAngle, final.gantryAngle, initial.gantryDirection);
                segment.couchAngle = matRad_getRotation(initial.couchAngle, final.couchAngle, initial.couchDirection);
                segment.collimatorAngle = matRad_getRotation(initial.collimatorAngle, final.collimatorAngle, initial.collimatorDirection);
                segment.devices = matRad_addFinalPositions(initial.devices, final.devices);
            end
            segment.weight = (nextControlPoint.CumulativeMetersetWeight - cumulativeWeight) / beam.FinalCumulativeMetersetWeight * beamMeterset;
            cumulativeWeight = nextControlPoint.CumulativeMetersetWeight;

            % raises an error for missing or invalid positions
            cellfun(@(device) matRad_BeamLimitingDevice.create(device), segment.devices, 'UniformOutput', false);
            segments(end + 1) = segment; %#ok<AGROW>
            initial = final;
        end
    end
catch ME
    matRad_cfg.dispWarning('No field shapes imported from the DICOM plan: %s', ME.message);
    segments = segments([]);
end

end

function [types, devices] = matRad_importDevices(deviceSequence)
% Converts the devices of a beam without their positions
matRad_cfg = MatRad_Config.instance();
names = fieldnames(deviceSequence);
types = cell(1, numel(names));
devices = cell(1, numel(names));
for j = 1:numel(names)
    item = deviceSequence.(names{j});
    types{j} = upper(strtrim(item.RTBeamLimitingDeviceType));
    if strncmp(types{j}, 'MLC', 3) && numel(types{j}) > 3 && any(types{j}(4) == 'XY')
        % the fourth character also covers the double layers MLCX1 and MLCX2
        device = struct('type', 'mlc', 'orientation', types{j}(4), ...
                        'leafBoundaries', double(item.LeafPositionBoundaries(:)'), 'leafPositions', []);
    elseif any(strcmp(types{j}, {'X', 'Y', 'ASYMX', 'ASYMY'}))
        device = struct('type', 'jaws', 'orientation', types{j}(end), 'positions', []);
    else
        matRad_cfg.dispError('Device type %s is not supported', types{j});
    end
    device.sourceDeviceDistance = double(matRad_getFieldOrDefault(item, 'SourceToBeamLimitingDeviceDistance', []));
    devices{j} = device;
end
end

function state = matRad_updateState(state, controlPoint, attributes, types)
% Overwrites the attributes and device positions that a control point contains
for k = 1:size(attributes, 1)
    value = matRad_getFieldOrDefault(controlPoint, attributes{k, 1}, state.(attributes{k, 2}));
    if ischar(value)
        value = upper(strtrim(value));
    else
        value = double(value);
    end
    if ~isempty(value)
        state.(attributes{k, 2}) = value;
    end
end
if isfield(controlPoint, 'BeamLimitingDevicePositionSequence')
    state.devices = matRad_importDevicePositions(state.devices, types, controlPoint.BeamLimitingDevicePositionSequence);
end
end

function [center, borders] = matRad_getRotation(initial, final, direction)
% Angle in the middle of a rotation and its start and stop angle [deg]. The
% stop angle is not wrapped, so that the rotation is their difference
switch direction
    case 'CW'
        change = mod(final - initial, 360);
    case 'CC'
        change = -mod(initial - final, 360);
    otherwise
        change = mod(final - initial + 180, 360) - 180;
end
center = initial;
if change ~= 0
    center = mod(initial + change / 2, 360);
end
borders = [initial, initial + change];
end

function devices = matRad_addFinalPositions(devices, finalDevices)
% Adds the positions at the end of a segment to the devices that move
names = {'leafPositions', 'positions'};
for d = 1:numel(devices)
    name = names{isfield(devices{d}, names)};
    if ~isequal(devices{d}.(name), finalDevices{d}.(name))
        devices{d}.([name 'Final']) = finalDevices{d}.(name);
    end
end
end

function devices = matRad_importDevicePositions(devices, types, positionSequence)
% Sets the positions of the devices that a control point contains
names = fieldnames(positionSequence);
for k = 1:numel(names)
    item = positionSequence.(names{k});
    ix = find(strcmp(types, upper(strtrim(item.RTBeamLimitingDeviceType))), 1);
    positions = double(item.LeafJawPositions(:));
    if strcmp(devices{ix}.type, 'mlc')
        % first all leaves of the one bank, then all of the other
        devices{ix}.leafPositions = reshape(positions, [], 2);
    else
        devices{ix}.positions = positions';
    end
end
end
