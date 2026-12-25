classdef matRad_BeamLimitingDeviceMLC < matRad_BeamLimitingDevice
    % matRad_BeamLimitingDeviceMLC: Multileaf collimator
    %
    %   Leaf pair k covers leafBoundaries(k) to leafBoundaries(k + 1) and is
    %   open between leafPositions(k, 1) and leafPositions(k, 2). The leaves
    %   may have different widths. The area beside the leaf bank is closed.
    %
    %   Leaves with orientation 'X' travel along x and are stacked along y,
    %   as DICOM MLCX; with orientation 'Y' it is the other way round. See
    %   matRad_BeamLimitingDevice for the coordinate system.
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
        shortName = 'mlc' % identifier of the device type
        name = 'Multileaf collimator' % user readable name
    end

    properties
        leafBoundaries = [] % ascending edges [mm] of the n leaf pairs across the leaf travel, n + 1 values
        leafPositions = [] % positions [mm] of the leaf ends along the leaf travel, n x 2
        leafPositionsFinal = [] % positions [mm] at the end of the segment if the leaves move, n x 2
    end

    methods

        function this = matRad_BeamLimitingDeviceMLC(parameters)
            % Constructor
            %
            % call:
            %   device = matRad_BeamLimitingDeviceMLC(parameters)
            %
            % input:
            %   parameters: struct with the properties of the device
            if nargin > 0
                this.assignParameters(parameters);
            end
            this.validate();
        end

        function transmission = getTransmission(this, x, y, blurFWHM)
            % Transmission of the MLC, see matRad_BeamLimitingDevice
            if nargin < 4
                blurFWHM = [0 0];
            end
            [initial, final, isOpen] = this.getOpenLeaves();
            lower = this.leafBoundaries([isOpen; false]);
            upper = this.leafBoundaries([false; isOpen]);
            if strcmp(this.orientation, 'X')
                rows = this.intervalCoverage(y, lower, upper, blurFWHM(2));
                openings = this.intervalCoverage(x, initial(:, 1), initial(:, 2), blurFWHM(1), final(:, 1), final(:, 2));
                open = rows * openings';
            else
                rows = this.intervalCoverage(x, lower, upper, blurFWHM(1));
                openings = this.intervalCoverage(y, initial(:, 1), initial(:, 2), blurFWHM(2), final(:, 1), final(:, 2));
                open = openings * rows';
            end
            transmission = this.leakage + (1 - this.leakage) * open;
        end

        function opening = getOpening(this)
            % Bounding box of the open leaf pairs, see
            % matRad_BeamLimitingDevice
            [initial, final, isOpen] = this.getOpenLeaves();
            if ~any(isOpen)
                opening = zeros(2);
                return
            end
            travel = [min([initial(:, 1); final(:, 1)]) max([initial(:, 2); final(:, 2)])];
            stack = [min(this.leafBoundaries([isOpen; false])) max(this.leafBoundaries([false; isOpen]))];
            if strcmp(this.orientation, 'X')
                opening = [travel; stack];
            else
                opening = [stack; travel];
            end
        end

        function tf = isMoving(this)
            % True if the leaves move, see matRad_BeamLimitingDevice
            tf = ~isempty(this.leafPositionsFinal) && any(abs(this.leafPositionsFinal(:) - this.leafPositions(:)) > 1e-3);
        end

        function device = getStaticDevice(this, fraction)
            % MLC at a fraction of the motion, see matRad_BeamLimitingDevice
            parameters = struct(this);
            if ~isempty(this.leafPositionsFinal)
                parameters.leafPositions = (1 - fraction) * this.leafPositions + fraction * this.leafPositionsFinal;
                parameters.leafPositionsFinal = [];
            end
            device = matRad_BeamLimitingDeviceMLC(parameters);
        end

    end

    methods (Access = protected)

        function [initial, final, isOpen] = getOpenLeaves(this)
            % Positions of the leaf pairs that are open at the start or the
            % end of the segment
            initial = this.leafPositions;
            final = this.leafPositionsFinal;
            if isempty(final)
                final = initial;
            end
            isOpen = initial(:, 2) > initial(:, 1) | final(:, 2) > final(:, 1);
            initial = initial(isOpen, :);
            final = final(isOpen, :);
        end

        function validate(this)
            % Checks the leaf boundaries and positions
            matRad_cfg = MatRad_Config.instance();
            boundaries = double(this.leafBoundaries(:)');
            positions = double(this.leafPositions);
            if numel(boundaries) < 2 || ~all(isfinite(boundaries)) || any(diff(boundaries) <= 0)
                matRad_cfg.dispError('The leafBoundaries of an MLC must be at least two ascending positions [mm].');
            end
            if ~isequal(size(positions), [numel(boundaries) - 1, 2]) || ~all(isfinite(positions(:)))
                matRad_cfg.dispError('The leafPositions of an MLC with %d leaf boundaries must be a %d x 2 matrix [mm].', ...
                                     numel(boundaries), numel(boundaries) - 1);
            end
            if ~isempty(this.leafPositionsFinal)
                if ~isequal(size(this.leafPositionsFinal), size(positions)) || ~all(isfinite(this.leafPositionsFinal(:)))
                    matRad_cfg.dispError('The leafPositionsFinal of an MLC must have the size of its leafPositions.');
                end
                this.leafPositionsFinal = double(this.leafPositionsFinal);
            end
            this.leafBoundaries = boundaries;
            this.leafPositions = positions;
        end

    end
end
