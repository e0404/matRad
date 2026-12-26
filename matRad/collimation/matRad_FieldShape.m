classdef matRad_FieldShape
    % matRad_FieldShape: Functions for the field shapes of photon beams
    %
    %   A beam with stf(i).bixelWidth = 'field' has no bixels but one ray
    %   through the isocenter that holds the shape of the field in the
    %   isocenter plane (beam's eye view x and z), in one of two forms:
    %
    %   Segments with their devices, ray.shapes(k):
    %
    %   - weight: weight of segment k
    %   - collimatorAngle: (optional) collimator angle [deg] after IEC 61217. Default: 0
    %   - devices: cell array of beam limiting devices (struct or object, see
    %     matRad_BeamLimitingDevice), whose transmissions are multiplied
    %
    %   Every beam is one static field or one control point interval of an
    %   arc, calculated at its gantry angle. stf(i).arc.doseAngleBorders holds
    %   the start and stop angle of the interval, and the devices the positions
    %   at its start and stop.
    %
    %   A net map, stored in the ray:
    %
    %   - shape: matrix, rows along z, columns along x, centered on the isocenter
    %   - shapeResolution: pixel size [mm]
    %   - shapeIsConvolved: (optional) true if the map already contains the penumbra
    %   - shapeIncludesPrimaryFluence: (optional) true if the map already
    %     contains the primary fluence
    %
    %   Only one of the two may be given. The dose engines combine all
    %   segments to a single net map when they initialize a beam
    %   (getNetShape), since the dose is linear in the fluence, and apply the
    %   penumbra and the primary fluence of the machine unless the map
    %   already contains them. A map does not tell which device forms an
    %   edge, so all its edges get the same penumbra.
    %
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %
    % Copyright 2026 the matRad development team.
    %
    % This file is part of the matRad project. It is subject to the license
    % terms in the LICENSE file found in the top-level directory of this
    % distribution and at https://github.com/e0404/matRad/LICENSE.md. No part
    % of the matRad project, including this file, may be copied, modified,
    % propagated, or distributed except according to the terms contained in the
    % LICENSE file.
    %
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    properties (Constant)
        numOfMotionSamples = 10 % number of positions that sample segments whose motion cannot be averaged analytically
    end

    methods (Static)

        function tf = isFieldBased(stf)
            % True if the beams have field shapes instead of bixels; beams
            % of both kinds cannot be mixed
            tf = false;
            if ~isfield(stf, 'bixelWidth')
                return
            end
            isField = arrayfun(@(s) ischar(s.bixelWidth) && strcmp(s.bixelWidth, 'field'), stf);
            tf = any(isField);
            if tf && ~all(isField)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('Beams with field shapes and beams with bixels cannot be combined.');
            end
        end

        function tf = hasDevices(ray)
            % True if the ray holds segments with devices, false if it holds
            % a net map; raises an error if it holds none or both
            tf = isfield(ray, 'shapes') && ~isempty(ray.shapes);
            hasMap = isfield(ray, 'shape') && ~isempty(ray.shape);
            if tf == hasMap
                matRad_cfg = MatRad_Config.instance();
                if tf
                    matRad_cfg.dispError('A ray must hold either a net map (shape) or segments with devices (shapes), not both.');
                end
                matRad_cfg.dispError('Field-based beams need a net map (shape) or segments with devices (shapes) on their ray.');
            end
        end

        function fieldWidth = validateStf(stf, machine)
            % Checks the field shapes of all beams before a dose calculation
            % and warns about steps that the maps make unnecessary
            %
            % call:
            %   fieldWidth = matRad_FieldShape.validateStf(stf, machine)
            %
            % output:
            %   fieldWidth: side length [mm] of the smallest square centered
            %               on the isocenter that holds the shapes
            matRad_cfg = MatRad_Config.instance();
            fieldWidth = 0;
            isConvolved = false;
            includesFluence = false;
            for i = 1:numel(stf)
                for j = 1:numel(stf(i).ray)
                    ray = stf(i).ray(j);
                    fieldWidth = max(fieldWidth, 2 * matRad_FieldShape.getHalfExtent(ray));
                    isConvolved = isConvolved || matRad_FieldShape.getFlag(ray, 'shapeIsConvolved');
                    includesFluence = includesFluence || matRad_FieldShape.getFlag(ray, 'shapeIncludesPrimaryFluence');
                end
            end
            if isConvolved
                matRad_cfg.dispWarning('Field shapes are marked as convolved: the penumbra of the machine is not applied to them.');
            end
            if includesFluence
                matRad_cfg.dispWarning('Field shapes are marked to include the primary fluence: the one of the machine is not applied to them.');
            end
            matRad_FieldShape.checkDeviceDistances(stf, machine);
        end

        function halfExtent = getHalfExtent(ray)
            % Half side length [mm] of the smallest square centered on the
            % isocenter that holds the shape of a ray
            %
            % With leakage, the area that the jaws leave open and the leaf
            % bank covers belongs to the shape. If the devices do not bound
            % it, the leakage is only considered within the opening.
            matRad_cfg = MatRad_Config.instance();
            if ~matRad_FieldShape.hasDevices(ray)
                if ~isfield(ray, 'shapeResolution') || ~(isscalar(ray.shapeResolution) && ray.shapeResolution > 0)
                    matRad_cfg.dispError('A net map (shape) needs its pixel size [mm] in shapeResolution.');
                end
                halfExtent = max(size(ray.shape)) * double(ray.shapeResolution) / 2;
                return
            end
            halfExtent = 0;
            for k = 1:numel(ray.shapes)
                devices = matRad_FieldShape.getDevices(ray.shapes(k));
                box = matRad_FieldShape.boundingBox(devices, true);
                if any(~isfinite(box(:)))
                    box = matRad_FieldShape.boundingBox(devices, false);
                end
                if any(~isfinite(box(:)))
                    matRad_cfg.dispError('The devices of segment %d do not bound the field in both directions.', k);
                end
                if any(box(:, 2) <= box(:, 1))
                    continue
                end
                angle = matRad_FieldShape.getAngle(ray.shapes(k));
                [x, y] = meshgrid(box(1, :), box(2, :));
                corners = [x(:) * cosd(angle) - y(:) * sind(angle), x(:) * sind(angle) + y(:) * cosd(angle)];
                halfExtent = max(halfExtent, max(abs(corners(:))));
            end
        end

        function coords = getPixelCenters(halfExtent, resolution)
            % Pixel centers [mm], symmetric around the isocenter, of an even
            % number of pixels that cover at least +/- halfExtent
            limit = max(1, ceil(halfExtent / resolution - 1e-9));
            coords = ((-limit:limit - 1) + 0.5) * resolution;
        end

        function [map, isConvolved, includesPrimaryFluence] = getNetShape(ray, coords, edgeFWHM, deviceFWHM)
            % Net map of the field shape of a ray, i.e. the weighted sum of
            % its segments
            %
            % call:
            %   map = matRad_FieldShape.getNetShape(ray, coords)
            %   [map, isConvolved, includesPrimaryFluence] = matRad_FieldShape.getNetShape(ray, coords, edgeFWHM, deviceFWHM)
            %
            % input:
            %   ray:            ray with shapes or shape, see the class
            %                   description
            %   coords:         pixel centers [mm] along x and z, see
            %                   getPixelCenters
            %   edgeFWHM:       (optional) FWHM [x z] [mm] of the penumbra
            %                   for a map that is not convolved yet. Default:
            %                   empty, the map is returned without penumbra
            %   deviceFWHM:     (optional) function handle that returns the
            %                   FWHM [x y] [mm] of the penumbra of a device
            %                   in the frame of the device, called with the
            %                   device object and the collimator angle.
            %                   Default: empty, the segments are combined
            %                   without penumbra
            %
            % output:
            %   map:                    matrix, rows along z, columns along x
            %   isConvolved:            true if the map contains a penumbra
            %   includesPrimaryFluence: true if the map contains the primary
            %                           fluence
            if nargin < 3
                edgeFWHM = [];
            end
            if nargin < 4
                deviceFWHM = [];
            end
            if matRad_FieldShape.hasDevices(ray)
                map = matRad_FieldShape.combineSegments(ray.shapes, coords, deviceFWHM);
                isConvolved = ~isempty(deviceFWHM);
                includesPrimaryFluence = false;
                return
            end
            isConvolved = matRad_FieldShape.getFlag(ray, 'shapeIsConvolved');
            includesPrimaryFluence = matRad_FieldShape.getFlag(ray, 'shapeIncludesPrimaryFluence');
            map = matRad_FieldShape.resampleMap(ray.shape, ray.shapeResolution, coords, isConvolved);
            if ~isConvolved && ~isempty(edgeFWHM)
                map = matRad_FieldShape.blurMap(map, coords(2) - coords(1), edgeFWHM);
                isConvolved = true;
            end
        end

        function ray = reduceToNetShape(ray, resolution)
            % Replaces the segments of a ray by their net map without
            % penumbra. The devices are lost, so that engines use the same
            % penumbra for all edges
            if ~matRad_FieldShape.hasDevices(ray)
                return
            end
            coords = matRad_FieldShape.getPixelCenters(matRad_FieldShape.getHalfExtent(ray), resolution);
            ray.shape = matRad_FieldShape.getNetShape(ray, coords);
            ray.shapeResolution = resolution;
            ray = rmfield(ray, 'shapes');
        end

        function stf = fromApertures(stf, sequence)
            % Replaces the bixels of a photon stf by the apertures of a
            % sequenced plan
            %
            % call:
            %   stf = matRad_FieldShape.fromApertures(stf, sequence)
            %
            % input:
            %   stf:        matRad steering information the plan was
            %               sequenced with
            %   sequence:   resultGUI.sequencing or apertureInfo struct
            %
            % output:
            %   stf:        steering information with one ray per beam that
            %               holds the apertures as segments. For VMAT, every
            %               beam is a control point interval with the start and
            %               stop angle in stf(i).arc.doseAngleBorders and the
            %               leaf positions at its start and stop
            matRad_cfg = MatRad_Config.instance();
            if isfield(sequence, 'apertureInfo')
                sequence = sequence.apertureInfo;
            end
            if ~isstruct(sequence) || ~isfield(sequence, 'beam') || ~isfield(sequence, 'bixelWidth')
                matRad_cfg.dispError('The sequencing result contains no apertureInfo.');
            end
            if numel(sequence.beam) ~= numel(stf)
                matRad_cfg.dispError('The apertures belong to %d beams, the stf has %d.', numel(sequence.beam), numel(stf));
            end
            if matRad_FieldShape.isFieldBased(stf)
                matRad_cfg.dispError('The stf already has field shapes. Use the stf that the plan was sequenced with.');
            end
            for i = 1:numel(stf)
                beam = sequence.beam(i);
                shapes = struct('weight', {}, 'collimatorAngle', {}, 'devices', {});
                initialFraction = 0.5;
                if isfield(sequence, 'arc') && isfield(sequence.arc, 'beam')
                    arcBeam = sequence.arc.beam(i);
                    initialFraction = arcBeam.doseAngleBorderCentreDiff(1) / arcBeam.doseAngleBordersDiff;
                end
                for k = 1:numel(beam.shape)
                    [positions, weights] = matRad_FieldShape.getLeafPath(beam.shape(k), initialFraction);
                    for m = 1:numel(weights)
                        shapes(end + 1) = matRad_FieldShape.mlcSegment(weights(m), min(beam.leafPairPos), sequence.bixelWidth, ... %#ok<AGROW>
                                                                       positions{m}, positions{m + 1});
                    end
                end
                stf(i) = matRad_FieldShape.toFieldBeam(stf(i), stf(i).ray(1).energy(1));
                stf(i).ray.shapes = shapes;
            end
        end

        function shapes = sampleMotion(shapes, numOfSamples)
            % Replaces segments with moving devices by numOfSamples static
            % segments of equal weight each
            sampled = shapes([]);
            for k = 1:numel(shapes)
                devices = matRad_FieldShape.getDevices(shapes(k));
                if ~any(cellfun(@(d) d.isMoving(), devices))
                    sampled(end + 1) = shapes(k); %#ok<AGROW>
                    continue
                end
                for m = 1:numOfSamples
                    shape = shapes(k);
                    shape.weight = shapes(k).weight / numOfSamples;
                    shape.devices = cellfun(@(d) d.getStaticDevice((m - 0.5) / numOfSamples), devices, 'UniformOutput', false);
                    sampled(end + 1) = shape; %#ok<AGROW>
                end
            end
            shapes = sampled;
        end

        function beam = toFieldBeam(beam, energy)
            % Replaces the rays of a beam by a single ray through the
            % isocenter without shape
            beam.bixelWidth = 'field';
            beam.numOfRays = 1;
            beam.numOfBixelsPerRay = 1;
            beam.totalNumOfBixels = 1;
            rotMat = transpose(matRad_getRotationMatrix(beam.gantryAngle, beam.couchAngle));
            ray = struct();
            ray.rayPos_bev = [0 0 0];
            ray.targetPoint_bev = [0 beam.SAD 0];
            ray.rayPos = ray.rayPos_bev * rotMat;
            ray.targetPoint = ray.targetPoint_bev * rotMat;
            ray.weight = 1;
            ray.energy = energy;
            beam.ray = ray;
        end

        function stf = upgradeStf(stf, collimation)
            % Converts field shapes in the format of matRad 3.2 and earlier,
            % which needs the deprecated struct pln.propStf.collimation
            %
            % call:
            %   stf = matRad_FieldShape.upgradeStf(stf, collimation)
            %
            % input:
            %   stf:            matRad steering information
            %   collimation:    pln.propStf.collimation, may be empty if the
            %                   rays hold it or the stf is up to date
            if ~matRad_FieldShape.isFieldBased(stf)
                return
            end
            matRad_cfg = MatRad_Config.instance();
            wasUpgraded = false;
            for i = 1:numel(stf)
                rays = [];
                for j = 1:numel(stf(i).ray)
                    [ray, isOld] = matRad_FieldShape.upgradeRay(stf(i).ray(j), collimation);
                    wasUpgraded = wasUpgraded || isOld;
                    rays = [rays ray]; %#ok<AGROW>
                end
                stf(i).ray = rays;
                stf(i).numOfBixelsPerRay = ones(1, numel(rays));
                stf(i).totalNumOfBixels = numel(rays);
            end
            if wasUpgraded
                matRad_cfg.dispDeprecationWarning(['Field shapes that need pln.propStf.collimation are deprecated. Store the pixel size in ' ...
                                                   'stf.ray.shapeResolution or the devices in stf.ray.shapes, see matRad_FieldShape.']);
            end
        end

        function map = blurMap(map, resolution, fwhm)
            % Convolves a map with a Gaussian of the FWHM [x z] [mm]
            fwhm = double(fwhm(:)') .* [1 1];
            kernels = {1, 1};
            for i = 1:2
                if fwhm(i) > 0
                    sigma = fwhm(i) / sqrt(8 * log(2));
                    limit = ceil(5 * sigma / resolution);
                    kernels{i} = exp(-((-limit:limit) * resolution).^2 / (2 * sigma^2));
                    kernels{i} = kernels{i} / sum(kernels{i});
                end
            end
            map = conv2(kernels{2}(:), kernels{1}(:), map, 'same');
        end

    end

    methods (Static, Access = protected)

        function flag = getFlag(ray, name)
            % Value of an optional logical field of a map
            flag = isfield(ray, 'shape') && ~isempty(ray.shape) && isfield(ray, name) && ~isempty(ray.(name)) && logical(ray.(name));
        end

        function angle = getAngle(shape)
            % Collimator angle [deg] of a segment
            angle = 0;
            if isfield(shape, 'collimatorAngle') && ~isempty(shape.collimatorAngle)
                angle = mod(double(shape.collimatorAngle), 360);
            end
        end

        function devices = getDevices(shape)
            % Device objects of a segment as cell array
            devices = {};
            if isfield(shape, 'devices')
                devices = shape.devices;
            end
            if isempty(devices)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('Every segment of a field shape needs at least one beam limiting device.');
            end
            if ~iscell(devices)
                devices = {devices};
            end
            devices = cellfun(@(d) matRad_BeamLimitingDevice.create(d), devices, 'UniformOutput', false);
        end

        function box = boundingBox(devices, withLeakage)
            % Common bounding box [xMin xMax; yMin yMax] [mm] of the devices.
            % withLeakage: a device with leakage bounds nothing
            box = [-Inf Inf; -Inf Inf];
            for d = 1:numel(devices)
                if ~withLeakage || devices{d}.leakage == 0
                    opening = devices{d}.getOpening();
                    box = [max(box(:, 1), opening(:, 1)) min(box(:, 2), opening(:, 2))];
                end
            end
        end

        function map = combineSegments(shapes, coords, deviceFWHM)
            % Weighted sum of the segments. Segments with a collimator angle
            % are combined in the frame of the devices and rotated together
            map = zeros(numel(coords));
            % the average of a product of transmissions is only the product of
            % their averages if a single device moves
            needsSampling = arrayfun(@(s) sum(cellfun(@(d) d.isMoving(), matRad_FieldShape.getDevices(s))) > 1, shapes);
            if any(needsSampling)
                shapes = [reshape(shapes(~needsSampling), 1, []), ...
                          matRad_FieldShape.sampleMotion(shapes(needsSampling), matRad_FieldShape.numOfMotionSamples)];
            end
            angles = arrayfun(@(s) matRad_FieldShape.getAngle(s), shapes);
            for angle = unique(angles(:)')
                deviceCoords = coords;
                if angle ~= 0
                    resolution = coords(2) - coords(1);
                    deviceCoords = matRad_FieldShape.getPixelCenters(sqrt(2) * max(abs(coords)) + resolution, resolution);
                end
                mapAtAngle = zeros(numel(deviceCoords));
                for k = find(angles(:)' == angle)
                    transmission = 1;
                    devices = matRad_FieldShape.getDevices(shapes(k));
                    for d = 1:numel(devices)
                        fwhm = [0 0];
                        if ~isempty(deviceFWHM)
                            fwhm = deviceFWHM(devices{d}, angle);
                        end
                        transmission = transmission .* devices{d}.getTransmission(deviceCoords, deviceCoords, fwhm);
                    end
                    mapAtAngle = mapAtAngle + double(shapes(k).weight) * transmission;
                end
                if angle ~= 0
                    [x, z] = meshgrid(coords, coords);
                    mapAtAngle = interp2(deviceCoords, deviceCoords, mapAtAngle, x * cosd(angle) + z * sind(angle), ...
                                         -x * sind(angle) + z * cosd(angle), 'linear', 0);
                end
                map = map + mapAtAngle;
            end
        end

        function map = resampleMap(map, resolution, coords, isSmooth)
            % Resamples a map that is centered on the isocenter: a smooth
            % map linearly, else by the area each pixel overlaps
            map = double(map);
            resolution = double(resolution);
            x = ((1:size(map, 2)) - (size(map, 2) + 1) / 2) * resolution;
            z = ((1:size(map, 1)) - (size(map, 1) + 1) / 2) * resolution;
            if isSmooth && all(size(map) > 1)
                [xGrid, zGrid] = meshgrid(coords, coords);
                map = interp2(x, z, map, xGrid, zGrid, 'linear', 0);
                return
            end
            weightsX = matRad_BeamLimitingDevice.intervalCoverage(coords, x - resolution / 2, x + resolution / 2, 0);
            weightsZ = matRad_BeamLimitingDevice.intervalCoverage(coords, z - resolution / 2, z + resolution / 2, 0);
            map = weightsZ * map * weightsX';
        end

        function shape = mlcSegment(weight, firstRow, leafWidth, positions, positionsFinal)
            % Segment of an MLC with leaves of the same width along x;
            % firstRow is the center [mm] of the lowest leaf pair
            isClosed = any(~isfinite(positions), 2);
            positions(isClosed, :) = 0;
            device = struct('type', 'mlc', 'orientation', 'X', ...
                            'leafBoundaries', firstRow + ((0:size(positions, 1)) - 0.5) * leafWidth, 'leafPositions', positions);
            if nargin > 4
                positionsFinal(isClosed | any(~isfinite(positionsFinal), 2), :) = 0;
                if ~isequal(positions, positionsFinal)
                    device.leafPositionsFinal = positionsFinal;
                end
            end
            shape = struct('weight', weight, 'collimatorAngle', 0, 'devices', {{device}});
        end

        function [positions, weights] = getLeafPath(shape, initialFraction)
            % Leaf positions at the start and stop of an aperture, with the
            % ones at its gantry angle in between if the leaves do not move
            % there at constant speed. weights holds the weight of each part;
            % initialFraction is the part of the arc before the gantry angle
            weights = shape.weight;
            central = [shape.leftLeafPos(:) shape.rightLeafPos(:)];
            motionFields = {'leftLeafPosInitial', 'rightLeafPosInitial', 'leftLeafPosFinal', 'rightLeafPosFinal'};
            if all(isfield(shape, motionFields)) && all(cellfun(@(f) ~isempty(shape.(f)), motionFields))
                initial = [shape.leftLeafPosInitial(:) shape.rightLeafPosInitial(:)];
                final = [shape.leftLeafPosFinal(:) shape.rightLeafPosFinal(:)];
                deviation = central - (1 - initialFraction) * initial - initialFraction * final;
                positions = {initial, final};
                if any(abs(deviation(:)) > 1e-3)
                    positions = {initial, central, final};
                    weights = shape.weight * [initialFraction, 1 - initialFraction];
                end
                return
            end
            positions = {central, central};
        end

        function [ray, isOld] = upgradeRay(ray, collimation)
            % Converts a ray in the format of matRad 3.2 and earlier
            matRad_cfg = MatRad_Config.instance();
            if isfield(ray, 'collimation')
                if ~isempty(ray.collimation)
                    collimation = ray.collimation;
                end
                ray = rmfield(ray, 'collimation');
            end
            hasOldSegments = isfield(ray, 'shapes') && isfield(ray.shapes, 'leftLeafPos');
            isOld = hasOldSegments || (isfield(ray, 'shape') && ~isempty(ray.shape) && ~isfield(ray, 'shapeResolution'));
            if ~isOld
                return
            end
            if ~isstruct(collimation) || ~isfield(collimation, 'convResolution') || ~isfield(collimation, 'fieldWidth')
                matRad_cfg.dispError('The field shapes have no pixel size. Store it [mm] in stf.ray.shapeResolution.');
            end
            % the old net map already was the sum of all segments
            if isfield(ray, 'weight') && ~isempty(ray.weight)
                ray.weight = ray.weight(1);
            end
            if hasOldSegments
                shapes = struct('weight', {}, 'collimatorAngle', {}, 'devices', {});
                for k = 1:numel(ray.shapes)
                    old = ray.shapes(k);
                    shapes(k) = matRad_FieldShape.mlcSegment(old.weight, min(old.leafPairCenterPos), collimation.leafWidth, ...
                                                             [old.leftLeafPos(:) old.rightLeafPos(:)]);
                end
                ray.shapes = shapes;
                if isfield(ray, 'shape')
                    ray = rmfield(ray, 'shape');
                end
                return
            end
            nPixels = 2 * ceil(collimation.fieldWidth / (2 * collimation.convResolution));
            if ~isequal(size(ray.shape), [nPixels nPixels])
                matRad_cfg.dispError(['The field shape has %d x %d pixels, but collimation.fieldWidth = %g mm at convResolution = %g mm ' ...
                                      'requires %d x %d.'], size(ray.shape, 1), size(ray.shape, 2), collimation.fieldWidth, ...
                                     collimation.convResolution, nPixels, nPixels);
            end
            ray.shapeResolution = collimation.convResolution;
        end

        function checkDeviceDistances(stf, machine)
            % Warns if an imported plan gives other distances of its devices
            % from the source than the machine
            if ~isfield(machine.meta, 'headGeometry') || ~isstruct(machine.meta.headGeometry)
                return
            end
            tolerance = 20; % [mm]
            differing = {};
            for i = 1:numel(stf)
                for j = 1:numel(stf(i).ray)
                    if ~matRad_FieldShape.hasDevices(stf(i).ray(j))
                        continue
                    end
                    devices = matRad_FieldShape.getDevices(stf(i).ray(j).shapes(1));
                    for d = 1:numel(devices)
                        planes = matRad_VirtualSourceModel.deviceCollimatorPlanes(machine, devices{d});
                        distance = devices{d}.sourceDeviceDistance;
                        if ~isempty(distance) && (distance < planes(1) - tolerance || distance > planes(2) + tolerance)
                            differing{end + 1} = sprintf('%s %s at %g mm (machine: %g to %g mm)', devices{d}.shortName, ... %#ok<AGROW>
                                                         devices{d}.orientation, distance, planes(1), planes(2));
                        end
                    end
                end
            end
            if ~isempty(differing)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispWarning('The plan was made for another treatment head than the one of the machine: %s.', ...
                                       strjoin(unique(differing), ', '));
            end
        end

    end
end
