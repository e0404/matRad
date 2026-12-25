classdef (Abstract) matRad_BeamLimitingDevice < handle
    % matRad_BeamLimitingDevice: Abstract base class for the devices that
    %   shape a photon field, i.e. multileaf collimators and jaws
    %
    %   A device is stored as plain struct with the field type (the shortName
    %   of its class) and its parameters, e.g. in stf(i).ray.shapes(k).devices
    %   (see matRad_FieldShape), and turned into an object with create.
    %
    %   All positions are given in mm in the isocenter plane, in the frame of
    %   the device. At collimator angle 0 its x axis is x and its y axis is z
    %   in beam's eye view, as for the IEC 61217 BEAM LIMITING DEVICE system
    %   of a head first supine patient, so that DICOM positions can be used
    %   without a change of sign. The collimator angle belongs to the segment
    %   (matRad_FieldShape), since all devices rotate together.
    %
    %   Leaves and jaws may move while a segment is delivered. Their positions
    %   are then the ones at its start, and the final positions the ones at its
    %   end. The transmission is the average over a motion at constant speed.
    %
    %   The penumbra is not a parameter of a device. It follows from the
    %   machine (matRad_VirtualSourceModel.getDeviceEdgeFWHM) and is passed to
    %   getTransmission.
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

    properties (Constant, Abstract)
        shortName % identifier of the device type
        name % user readable name
    end

    properties
        orientation = 'X' % axis along which the leaves or jaws travel, 'X' or 'Y'
        leakage = 0 % transmission through the closed device relative to the open field (0 to 1)
        sourceDeviceDistance = [] % distance [mm] from the source given by an imported plan, only used to check the machine
    end

    % Octave cannot parse abstract method declarations outside of @-folders,
    % so the abstract methods are implemented here and throw an error
    methods % (Abstract)

        function transmission = getTransmission(this, x, y, blurFWHM) %#ok<STOUT,INUSD>
            % Transmission of the device on a grid in the isocenter plane
            %
            % call:
            %   transmission = this.getTransmission(x, y)
            %   transmission = this.getTransmission(x, y, blurFWHM)
            %
            % input:
            %   x, y:           equidistant pixel centers [mm] in the frame
            %                   of the device
            %   blurFWHM:       (optional) FWHM [x y] [mm] of the Gaussian
            %                   blur of the edges. Without blur along an
            %                   axis, a pixel gets the open fraction of its
            %                   width. Default: [0 0]
            %
            % output:
            %   transmission:   numel(y) x numel(x) matrix, 1 is open
            throw(MException('MATLAB:class:AbstractMember', 'getTransmission of %s needs to be implemented.', class(this)));
        end

        function opening = getOpening(this) %#ok<STOUT>
            % Bounding box [xMin xMax; yMin yMax] [mm] of the opening,
            % infinite along an axis that the device does not bound
            throw(MException('MATLAB:class:AbstractMember', 'getOpening of %s needs to be implemented.', class(this)));
        end

        function tf = isMoving(this) %#ok<STOUT>
            % True if the device moves while the segment is delivered
            throw(MException('MATLAB:class:AbstractMember', 'isMoving of %s needs to be implemented.', class(this)));
        end

        function device = getStaticDevice(this, fraction) %#ok<STOUT,INUSD>
            % Device without motion at the position after a fraction (0 to 1)
            % of the segment
            throw(MException('MATLAB:class:AbstractMember', 'getStaticDevice of %s needs to be implemented.', class(this)));
        end

    end

    methods

        function set.orientation(this, value)
            if ~(ischar(value) && any(strcmpi(value, {'X', 'Y'})))
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The orientation of a beam limiting device must be ''X'' or ''Y''.');
            end
            this.orientation = upper(value);
        end

        function set.leakage(this, value)
            if ~(isnumeric(value) && isscalar(value) && isreal(value) && value >= 0 && value <= 1)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The leakage of a beam limiting device must be between 0 and 1.');
            end
            this.leakage = double(value);
        end

        function set.sourceDeviceDistance(this, value)
            if ~isempty(value) && ~(isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value) && value > 0)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The source to device distance must be a positive distance [mm].');
            end
            this.sourceDeviceDistance = double(value);
        end

        function s = struct(this)
            % Converts the device to a plain struct with the field type and
            % its parameters
            s = struct('type', this.shortName);
            names = properties(this);
            names = names(~ismember(names, {'shortName', 'name'}));
            for i = 1:numel(names)
                s.(names{i}) = this.(names{i});
            end
        end

    end

    methods (Access = protected)

        function assignParameters(this, parameters)
            % Assigns the fields of a parameter struct to the properties of
            % the same name; the field type is ignored
            if isfield(parameters, 'type')
                parameters = rmfield(parameters, 'type');
            end
            matRad_assignPropertiesFromStruct(this, parameters, 'throwOnError', true);
        end

    end

    methods (Static)

        function device = create(input)
            % Creates a device object
            %
            % call:
            %   device = matRad_BeamLimitingDevice.create(input)
            %
            % input:
            %   input:  device object (returned as is) or struct with the
            %           field type ('mlc' or 'jaws') and its parameters
            matRad_cfg = MatRad_Config.instance();
            if isa(input, 'matRad_BeamLimitingDevice')
                device = input;
                return
            end
            if ~(isstruct(input) && isscalar(input) && isfield(input, 'type') && ischar(input.type))
                matRad_cfg.dispError('A beam limiting device must be given as device object or as struct with a field type.');
            end
            classList = matRad_BeamLimitingDevice.getAvailableDevices();
            ix = find(strcmp({classList.shortName}, input.type), 1);
            if isempty(ix)
                matRad_cfg.dispError('Unknown beam limiting device ''%s''. Available: %s.', input.type, strjoin({classList.shortName}, ', '));
            end
            device = classList(ix).handle(input);
        end

        function classList = getAvailableDevices()
            % Lists the available device classes (shortName, name, className,
            % handle)
            persistent cachedClassList
            if isempty(cachedClassList)
                metaClasses = matRad_findSubclasses('matRad_BeamLimitingDevice', 'folders', {fileparts(mfilename('fullpath'))}, ...
                                                    'includeAbstract', false);
                cachedClassList = matRad_identifyClassesByConstantProperties(metaClasses, 'shortName', 'additionalPropertyNames', {'name'});
            end
            classList = cachedClassList;
        end

        function coverage = intervalCoverage(coords, lower, upper, fwhm, lowerFinal, upperFinal)
            % Open fraction of intervals at equidistant coordinates
            %
            % call:
            %   coverage = matRad_BeamLimitingDevice.intervalCoverage(coords, lower, upper, fwhm)
            %   coverage = matRad_BeamLimitingDevice.intervalCoverage(coords, lower, upper, fwhm, lowerFinal, upperFinal)
            %
            % input:
            %   coords:         equidistant pixel centers [mm]
            %   lower, upper:   edges [mm] of the intervals, may be infinite;
            %                   an interval with upper <= lower is closed
            %   fwhm:           FWHM [mm] of the Gaussian blur of the edges,
            %                   0 gives the covered fraction of each pixel
            %   lowerFinal, upperFinal: (optional) edges [mm] at the end of a
            %                   motion at constant speed that starts at lower
            %                   and upper. The coverage is averaged over it
            %
            % output:
            %   coverage:       numel(coords) x numel(lower) matrix
            coords = double(coords(:));
            lower = double(lower(:)');
            upper = max(double(upper(:)'), lower);
            if fwhm > 0
                scale = fwhm / (2 * sqrt(log(2)));
                step = @(dist) 0.5 * erfc(-dist / scale);
                stepIntegral = @(dist) 0.5 * (dist .* erfc(-dist / scale) + scale / sqrt(pi) * exp(-(dist / scale).^2));
            else
                spacing = 1;
                if numel(coords) > 1
                    spacing = coords(2) - coords(1);
                end
                step = @(dist) min(max(dist / spacing + 0.5, 0), 1);
                stepIntegral = @(dist) spacing / 2 * step(dist).^2 + max(dist - spacing / 2, 0);
            end
            if nargin < 6
                lowerFinal = lower;
                upperFinal = upper;
            else
                lowerFinal = double(lowerFinal(:)');
                upperFinal = max(double(upperFinal(:)'), lowerFinal);
            end
            coverage = averageStep(lower, lowerFinal) - averageStep(upper, upperFinal);

            function average = averageStep(edges, edgesFinal)
                % mean of the step over a motion of its edge: difference
                % quotient of its integral
                average = step(bsxfun(@minus, coords, edges));
                moves = find(abs(edgesFinal - edges) > 1e-3);
                if ~isempty(moves)
                    change = stepIntegral(bsxfun(@minus, coords, edges(moves))) - stepIntegral(bsxfun(@minus, coords, edgesFinal(moves)));
                    average(:, moves) = bsxfun(@rdivide, change, edgesFinal(moves) - edges(moves));
                end
            end

        end

    end
end
