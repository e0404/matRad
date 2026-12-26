classdef matRad_BeamLimitingDeviceJaws < matRad_BeamLimitingDevice
    % matRad_BeamLimitingDeviceJaws: Pair of jaws
    %
    %   The jaws are open between positions(1) and positions(2) along their
    %   orientation and do not bound the field along the other axis. See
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
        shortName = 'jaws' % identifier of the device type
        name = 'Jaws' % user readable name
    end

    properties
        positions = [] % positions [mm] of the two jaws along their travel, ascending
        positionsFinal = [] % positions [mm] at the end of the segment if the jaws move, ascending
    end

    methods

        function this = matRad_BeamLimitingDeviceJaws(parameters)
            % Constructor
            %
            % call:
            %   device = matRad_BeamLimitingDeviceJaws(parameters)
            %
            % input:
            %   parameters: struct with the properties of the device
            if nargin > 0
                this.assignParameters(parameters);
            end
            this.validate();
        end

        function transmission = getTransmission(this, x, y, blurFWHM)
            % Transmission of the jaws, see matRad_BeamLimitingDevice
            if nargin < 4
                blurFWHM = [0 0];
            end
            final = this.positions;
            if ~isempty(this.positionsFinal)
                final = this.positionsFinal;
            end
            if strcmp(this.orientation, 'X')
                open = this.intervalCoverage(x, this.positions(1), this.positions(2), blurFWHM(1), final(1), final(2));
                open = repmat(open', numel(y), 1);
            else
                open = this.intervalCoverage(y, this.positions(1), this.positions(2), blurFWHM(2), final(1), final(2));
                open = repmat(open, 1, numel(x));
            end
            transmission = this.leakage + (1 - this.leakage) * open;
        end

        function opening = getOpening(this)
            % Bounding box of the opening, see matRad_BeamLimitingDevice
            opening = [-Inf Inf; -Inf Inf];
            allPositions = [this.positions; this.positionsFinal];
            opening(1 + strcmp(this.orientation, 'Y'), :) = [min(allPositions(:, 1)) max(allPositions(:, 2))];
        end

        function tf = isMoving(this)
            % True if the jaws move, see matRad_BeamLimitingDevice
            tf = ~isempty(this.positionsFinal) && any(abs(this.positionsFinal - this.positions) > 1e-3);
        end

        function device = getStaticDevice(this, fraction)
            % Jaws at a fraction of the motion, see matRad_BeamLimitingDevice
            parameters = struct(this);
            if ~isempty(this.positionsFinal)
                parameters.positions = (1 - fraction) * this.positions + fraction * this.positionsFinal;
                parameters.positionsFinal = [];
            end
            device = matRad_BeamLimitingDeviceJaws(parameters);
        end

    end

    methods (Access = protected)

        function validate(this)
            % Checks the jaw positions
            value = double(this.positions(:)');
            final = double(this.positionsFinal(:)');
            isValid = @(v) numel(v) == 2 && all(isfinite(v)) && v(1) <= v(2);
            if ~isValid(value) || ~(isempty(final) || isValid(final))
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The positions of a pair of jaws must be two ascending positions [mm].');
            end
            this.positions = value;
            this.positionsFinal = final;
        end

    end
end
