classdef matRad_VirtualSourceModelTacke < matRad_VirtualSourceModel
    % matRad_VirtualSourceModelTacke: minimal single-source photon model
    %
    % A single Gaussian focal spot in the target plane emits all photons of
    % the beam (one 'total' spectrum, see matRad_FluenceSpectrum). Their
    % lateral distribution is a radial table of the photon density in a
    % plane below the flattening filter: a photon starts at a point drawn
    % from the table and flies along the line from a point drawn from the
    % focal spot through its starting point. The focal spot therefore blurs
    % the table in every plane below it, and it shapes the geometric
    % penumbra of the collimators. Off-axis softening is part of the
    % spectrum (offAxisSoftening): the photons counted by the table at an
    % off-axis angle have the spectrum at that angle. The model follows
    % Tacke et al [1, 2].
    %
    % Parameters (machine.data.sourceModels.tacke):
    %
    % - focalSpotFWHM: FWHM [mm] of the Gaussian focal spot in the target
    %   plane, [x y] in the beam's eye view (x: direction of leaf motion),
    %   a scalar gives a round spot
    % - spectrum: id of the photon spectrum in machine.data.spectra
    %   (default 'total'), or a spectrum struct or object. The model has a
    %   single source, so the spectrum holds all photons (component
    %   'total')
    % - fluencePlaneDistance: distance [mm] of the plane of the fluence
    %   table from the target
    % - fluenceRadius: radii [mm] of the fluence table in its plane,
    %   increasing from 0
    % - fluence: relative photon density per unit area of the plane at
    %   fluenceRadius (a planar density, not the fluence normal to the
    %   rays), interpolated linearly and zero beyond the last radius
    % - fluenceType: 'photon' (default) if the table counts photons, whose
    %   spectrum softens off axis, or 'dose' if it is a dose-shaped profile
    %   that already contains the effect of the softening (e.g. the
    %   primaryFluence of the pencil beam engine); the spectrum of a 'dose'
    %   table is the reference spectrum at every off-axis angle
    % - fittedRadius: radius [mm] in the fluence plane up to which the
    %   table was fitted to measurements, empty if not given; beyond, the
    %   table holds an extension
    % - electronContamination: empty or a struct describing the
    %   contamination electrons, with the fields spectrum (id of the
    %   electron spectrum in machine.data.spectra), particleRatio
    %   (electrons per photon on the central axis in air at
    %   referenceDistance [mm] in a square field of side fieldSize [mm]),
    %   planeDistance (plane [mm] of the electron sources), discRadius
    %   (radius [mm] of the uniform disc of the main part), targetSigma
    %   (sigma [mm] of the Gaussian of aim points of the main part in the
    %   target plane), flatWeight (weight of the flat part relative to the
    %   main part) and flatDiscRadius (radius [mm] of the disc of the flat
    %   part, aimed evenly over the open field). Only spectrum and
    %   particleRatio are required.
    % - outputCorrection: empty or a struct with the fields fieldSize
    %   (square field sides [mm] at the isocenter) and factor (measured
    %   output factor divided by the output factor of the model). It takes
    %   the role of the head scatter factor, which a single source lacks.
    % - provenance: where the parameters come from. A fluence table is
    %   only valid together with the spectrum (and its off-axis softening)
    %   it was fitted with.
    %
    % The geometric penumbra of a collimator edge is the focal spot
    % projected through it (getEdgePenumbraFWHM). For a thick focused edge
    % between the planes [top bottom] the source points on the one side of
    % the axis see the top, those on the other side the bottom of the edge,
    % so the edge spread function is a split normal; it is approximated by
    % a Gaussian of the mean of both magnifications.
    %
    % Missing parameters are inferred from the other machine data when the
    % model is bound to a machine (bindToMachine): the fluence from
    % machine.data.primaryFluence in the isocenter plane (a dose profile
    % fitted for the pencil beam engine, fluenceType 'dose'), the focal
    % spot from the penumbra machine.data.penumbraFWHMatIso projected back
    % through the beamlet collimator (see
    % matRad_VirtualSourceModel.beamletCollimatorPlanes), per axis after
    % removing the blur of the leaf shape (beamletEdgeBlurFWHM) in
    % quadrature, so that getBeamletEdgeFWHM returns penumbraFWHMatIso
    % (this overestimates the spot, since the measured penumbra includes
    % the lateral electron transport), and the spectrum from
    % matRad_FluenceSpectrum.fromMachine.
    %
    % References
    %   [1] Tacke et al, Med. Phys. 33, 1125 (2006)
    %   [2] Tacke et al, Med. Phys. 35, 1634 (2008)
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
        shortName = 'tacke' % identifier of the model type
        name = 'Tacke single-source photon model' % user readable name
        possibleRadiationModes = {'photons'} % radiation modes the model can describe
    end

    properties
        focalSpotFWHM = [] % FWHM [mm] of the Gaussian focal spot, [x y], empty: inferred from the penumbra
        spectrum = 'total' % id of the photon spectrum in machine.data.spectra, or a spectrum struct or object
        fluencePlaneDistance = [] % distance [mm] of the plane of the fluence table from the target, empty: inferred
        fluenceRadius = [] % radii [mm] of the fluence table in its plane, empty: inferred
        fluence = [] % relative planar photon density at fluenceRadius, empty: inferred
        fluenceType = 'photon' % 'photon' (photon density, spectrum softens off axis) or 'dose' (dose-shaped profile)
        fittedRadius = [] % radius [mm] in the fluence plane up to which the table was fitted, empty: not given
        electronContamination = [] % contamination electrons (see the class description), empty: none
        outputCorrection = [] % struct with fieldSize [mm] and factor (measured / model output factor), empty: none
    end

    properties (SetAccess = protected)
        spectrumModel = [] % photon spectrum object, resolved by bindToMachine, empty if the machine holds none
        spectrumMessage = '' % note on the spectrum resolved by bindToMachine, or why there is none
        electronSpectrumModel = [] % electron spectrum object of the contamination, resolved by bindToMachine, empty if none
        electronSpectrumMessage = '' % why the electron spectrum of the contamination could not be resolved
    end

    properties (Constant, Access = protected)
        defaultPenumbraFWHM = 5 % penumbra FWHM [mm] at the isocenter assumed for machines without penumbraFWHMatIso
        quadratureStepsPerSigma = 10 % quadrature nodes per sigma of the radial blur
    end

    methods

        function this = matRad_VirtualSourceModelTacke(parameters)
            % Constructor, see class description
            %
            % call:
            %   model = matRad_VirtualSourceModelTacke()
            %   model = matRad_VirtualSourceModelTacke(parameters)
            %
            % input:
            %   parameters: struct with the parameters of the model; missing
            %               parameters are inferred by bindToMachine
            if nargin < 1
                parameters = struct();
            end
            this.assignParameters(parameters);
            validate(this);
        end

        function spectrum = getSpectrum(this)
            % Photon spectrum object of the model; raises an error with the
            % reason if the machine holds no usable spectrum
            checkBound(this);
            if isempty(this.spectrumModel)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The %s has no photon spectrum: %s', this.name, this.spectrumMessage);
            end
            spectrum = this.spectrumModel;
        end

        function spectrum = getElectronSpectrum(this)
            % Electron spectrum object of the contamination; raises an
            % error if the model has no electron contamination or the
            % machine holds no such spectrum
            checkBound(this);
            if isempty(this.electronSpectrumModel)
                matRad_cfg = MatRad_Config.instance();
                if isempty(this.electronContamination)
                    matRad_cfg.dispError('The %s has no electron contamination.', this.name);
                end
                matRad_cfg.dispError('The electron contamination of the %s has no spectrum: %s', this.name, this.electronSpectrumMessage);
            end
            spectrum = this.electronSpectrumModel;
        end

        function spectrum = getBinnedSpectrum(this, offAxisAngle, energyEdges)
            % Binned photon spectrum at the off-axis angle [deg] or the
            % reference spectrum (offAxisAngle 'reference'), see
            % matRad_FluenceSpectrum.getBinnedSpectrum; the reference
            % spectrum at every angle for fluenceType 'dose'
            if nargin < 2 || isempty(offAxisAngle)
                offAxisAngle = 0;
            end
            if nargin < 3
                energyEdges = [];
            end
            spectrumModel = this.getSpectrum();
            if strcmp(this.fluenceType, 'dose')
                spectrum = spectrumModel.getBinnedSpectrum('reference', energyEdges);
                spectrum.offAxisAngle = offAxisAngle;
            else
                spectrum = spectrumModel.getBinnedSpectrum(offAxisAngle, energyEdges);
            end
        end

        function fwhm = getEdgePenumbraFWHM(this, collimatorPlanes, distance)
            % Geometric penumbra FWHM [mm], [x y], of a collimator edge in
            % the plane at distance [mm] from the target: the focal spot
            % projected through the edge
            %
            % call:
            %   fwhm = this.getEdgePenumbraFWHM(collimatorPlanes, distance)
            %
            % input:
            %   collimatorPlanes:   distance [mm] of a thin edge, or [top
            %                       bottom] of a thick focused edge (e.g.
            %                       machine.meta.headGeometry.mlc)
            %   distance:           distance [mm] of the plane
            %
            % A thick edge gives the mean of the magnifications
            % abs(distance - c) / c of its top and bottom plane c, see the
            % class description.
            checkBound(this);
            collimatorPlanes = matRad_VirtualSourceModel.checkCollimatorPlanes(collimatorPlanes);
            distance = matRad_VirtualSourceModel.checkDistance(distance, 'distance', false);
            fwhm = this.focalSpotFWHM * mean(abs(distance - collimatorPlanes) ./ collimatorPlanes);
        end

        function fwhm = getSourceFWHM(this)
            % FWHM [mm], [x y], of the focal spot
            checkBound(this);
            fwhm = this.focalSpotFWHM;
        end

        function phi = getFluence(this, x, y, distance)
            % Relative planar photon density at the points (x, y) [mm] of
            % the plane at distance [mm] from the target, including the blur
            % by the focal spot
            %
            % call:
            %   phi = this.getFluence(x, y, distance)
            %
            % The table is projected into the plane (radii scaled with
            % distance / fluencePlaneDistance, the relative values are
            % unchanged) and convolved with the focal spot projected through
            % the fluence plane, of sigma sigmaSpot * abs(distance -
            % fluencePlaneDistance) / fluencePlaneDistance in the plane. A
            % non-round spot is blurred with the mean of its sigmas.
            checkBound(this);
            distance = matRad_VirtualSourceModel.checkDistance(distance, 'distance', false);
            if ~isnumeric(x) || ~isnumeric(y) || ~isequal(size(x), size(y)) || any(~isfinite([x(:); y(:)]))
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The points of the fluence must be finite coordinates x and y of equal size.');
            end
            radius = sqrt(double(x).^2 + double(y).^2) * this.fluencePlaneDistance / distance;
            phi = matRad_VirtualSourceModelTacke.radialGaussianBlur(this.fluenceRadius, this.fluence, radius, blurSigma(this, distance), ...
                                                                    this.quadratureStepsPerSigma);
        end

        function profile = getFluenceProfile(this, distance, spacing)
            % Radial profile [r, value] of the relative photon fluence in the
            % plane at distance [mm] from the target (see getFluence): the
            % projected knots of the table and radii spacing [mm] apart,
            % up to five sigma of the blur beyond the table
            checkBound(this);
            distance = matRad_VirtualSourceModel.checkDistance(distance, 'distance', false);
            spacing = matRad_VirtualSourceModel.checkDistance(spacing, 'spacing', false);
            scale = distance / this.fluencePlaneDistance;
            projected = this.fluenceRadius * scale;
            radii = unique([projected 0:spacing:projected(end) + 5 * blurSigma(this, distance) * scale]);
            profile = [radii(:) this.getFluence(radii(:), zeros(numel(radii), 1), distance)];
        end

        function factor = getOutputCorrection(this, fieldSize)
            % Output correction factor (measured / model output factor) for
            % square fields of side fieldSize [mm] at the isocenter,
            % interpolated linearly and held constant outside the table; 1
            % if the model has no output correction
            factor = ones(size(fieldSize));
            if isempty(this.outputCorrection)
                return
            end
            table = this.outputCorrection;
            if isscalar(table.factor)
                factor = table.factor * factor;
                return
            end
            sides = min(max(double(fieldSize), table.fieldSize(1)), table.fieldSize(end));
            factor = interp1(table.fieldSize, table.factor, sides, 'linear');
        end

    end

    methods (Access = protected)

        function msg = completeFromMachine(this, machine)
            % Fills missing parameters from the machine data and resolves
            % the spectrum ids, see the class description
            matRad_cfg = MatRad_Config.instance();
            notes = {};
            inferred = {};
            SAD = matRad_getFieldOrDefault(machine.meta, 'SAD', []);
            if isempty(SAD)
                matRad_cfg.dispError('The %s needs the source to axis distance machine.meta.SAD.', this.name);
            end

            if isempty(this.fluence)
                if ~isfield(machine.data, 'primaryFluence') || size(machine.data.primaryFluence, 2) < 2
                    matRad_cfg.dispError('The %s needs a fluence table or machine.data.primaryFluence to infer it from.', this.name);
                end
                this.fluenceRadius = machine.data.primaryFluence(:, 1)';
                this.fluence = machine.data.primaryFluence(:, 2)';
                this.fluencePlaneDistance = SAD;
                this.fluenceType = 'dose';
                inferred = [inferred {'fluencePlaneDistance', 'fluenceRadius', 'fluence', 'fluenceType'}];
                notes{end + 1} = ['Its fluence is the primary fluence profile of the pencil beam engine in the isocenter plane, a dose ' ...
                                  'profile, so the spectrum does not soften off axis.'];
            end

            if isempty(this.focalSpotFWHM)
                planes = matRad_VirtualSourceModel.beamletCollimatorPlanes(machine);
                if planes(end) >= SAD
                    matRad_cfg.dispError('The %s needs focalSpotFWHM or a collimator above the isocenter to infer it from the penumbra.', this.name);
                end
                penumbraFWHM = matRad_getFieldOrDefault(machine.data, 'penumbraFWHMatIso', []);
                if isempty(penumbraFWHM)
                    penumbraFWHM = this.defaultPenumbraFWHM;
                    notes{end + 1} = sprintf('The machine contains no penumbraFWHMatIso, %g mm is assumed.', penumbraFWHM);
                end
                % the penumbra contains the blur of the leaf shape, which
                % getBeamletEdgeFWHM adds again
                blur = matRad_VirtualSourceModel.beamletEdgeBlurFWHM(machine);
                if any(blur >= penumbraFWHM)
                    matRad_cfg.dispError(['The %s cannot infer its focal spot: the penumbra (%g mm FWHM at the isocenter) must exceed the ' ...
                                          'leaf edge blur machine.meta.headGeometry.mlcEdgeBlurFWHM (%s mm).'], this.name, penumbraFWHM, ...
                                         mat2str(blur));
                end
                this.focalSpotFWHM = sqrt(penumbraFWHM^2 - blur.^2) / mean((SAD - planes) ./ planes);
                inferred{end + 1} = 'focalSpotFWHM';
                notes{end + 1} = sprintf(['Its focal spot of %s mm FWHM is the penumbra (%g mm FWHM at the isocenter) without the leaf ' ...
                                          'edge blur projected back through the collimator at %s mm.'], mat2str(this.focalSpotFWHM, 3), ...
                                         penumbraFWHM, mat2str(unique(planes)));
            end

            % a missing spectrum is reported by getSpectrum, so that engines
            % given a spectrum of their own can still use the model
            [this.spectrumModel, this.spectrumMessage] = matRad_VirtualSourceModelTacke.resolveSpectrum(this.spectrum, machine);
            if ~isempty(this.spectrumModel)
                if ~strcmp(this.spectrumModel.particle, 'photon') || any(strcmp(this.spectrumModel.component, {'extraFocal', 'contamination'}))
                    matRad_cfg.dispError(['The %s needs a photon spectrum of all photons (component ''total''), not a %s spectrum of ' ...
                                          'component ''%s''.'], this.name, this.spectrumModel.particle, this.spectrumModel.component);
                end
                if ~isempty(this.spectrumMessage)
                    notes{end + 1} = this.spectrumMessage;
                end
                if strcmp(this.spectrumModel.component, 'primary')
                    notes{end + 1} = 'Its spectrum holds the primary photons only (component ''primary''), without the softer head scatter.';
                end
            end

            this.electronSpectrumModel = [];
            if ~isempty(this.electronContamination)
                [this.electronSpectrumModel, this.electronSpectrumMessage] = ...
                    matRad_VirtualSourceModelTacke.resolveSpectrum(this.electronContamination.spectrum, machine);
                if ~isempty(this.electronSpectrumModel) && ~strcmp(this.electronSpectrumModel.particle, 'electron')
                    matRad_cfg.dispError('The electron contamination of the %s needs an electron spectrum, not a %s spectrum.', this.name, ...
                                         this.electronSpectrumModel.particle);
                end
            end

            this.inferredProperties = unique([this.inferredProperties inferred]);
            validate(this);
            msg = '';
            if ~isempty(inferred)
                notes = [{sprintf('The %s was inferred from the machine data (%s).', this.name, strjoin(inferred, ', '))} notes];
            end
            if ~isempty(notes)
                msg = strjoin(notes, ' ');
            end
        end

    end

    methods (Static)

        function phi = radialGaussianBlur(knots, values, radius, sigma, stepsPerSigma)
            % Convolution of a radially symmetric function, linear between
            % the knots and zero beyond the last knot, with a round 2D
            % Gaussian of the given sigma, evaluated at the radii
            %
            % call:
            %   phi = matRad_VirtualSourceModelTacke.radialGaussianBlur(knots, values, radius, sigma)
            %   phi = matRad_VirtualSourceModelTacke.radialGaussianBlur(knots, values, radius, sigma, stepsPerSigma)
            %
            % The convolution in polar coordinates is::
            %
            %   phi(r) = int f(s) s / sigma^2 exp(-(r - s)^2 / (2 sigma^2)) I0e(r s / sigma^2) ds
            %
            % with the scaled modified Bessel function I0e(x) = I0(x) exp(-x),
            % integrated with the trapezoidal rule on the knots refined to
            % sigma / stepsPerSigma (default 10).
            if nargin < 5
                stepsPerSigma = 10;
            end
            knots = double(knots(:)');
            values = double(values(:)');
            shape = size(radius);
            radius = double(radius(:));
            if sigma <= 0
                phi = reshape(interp1(knots, values, radius, 'linear', 0), shape);
                return
            end
            nodes = unique([knots 0:sigma / stepsPerSigma:knots(end)]);
            f = interp1(knots, values, nodes, 'linear', 0);
            widths = diff(nodes);
            weights = ([widths 0] + [0 widths]) / 2 .* f .* nodes / sigma^2;
            phi = zeros(size(radius));
            chunkSize = max(1, floor(4e6 / numel(nodes)));
            for first = 1:chunkSize:numel(radius)
                ix = first:min(first + chunkSize - 1, numel(radius));
                r = radius(ix);
                kernel = exp(-(r - nodes).^2 / (2 * sigma^2)) .* besseli(0, r * nodes / sigma^2, 1);
                phi(ix) = kernel * weights';
            end
            phi = reshape(phi, shape);
        end

    end

    methods (Static, Access = private)

        function [spectrum, msg] = resolveSpectrum(reference, machine)
            % Spectrum object of a spectrum id in the machine or of a
            % spectrum struct or object
            if ischar(reference)
                [spectrum, msg] = matRad_FluenceSpectrum.fromMachine(machine, reference);
            else
                spectrum = matRad_FluenceSpectrum.create(reference);
                msg = '';
            end
        end

    end

    % private methods are called with function syntax: Octave denies
    % this.method() for them once the class was loaded by meta.class.fromName
    % (matRad_findSubclasses)
    methods (Access = private)

        function sigma = blurSigma(this, distance)
            % Sigma [mm] of the blur of the fluence table by the focal spot,
            % in the coordinates of the fluence plane
            sigma = mean(this.focalSpotFWHM) / sqrt(8 * log(2)) * abs(distance - this.fluencePlaneDistance) / distance;
        end

        function checkBound(this)
            % Raises an error if the model was not bound to a machine
            if ~this.isBound
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The %s has to be bound to a machine first (bindToMachine).', this.name);
            end
        end

        function validate(this)
            % Checks the given parameters; empty parameters are inferred by
            % bindToMachine
            matRad_cfg = MatRad_Config.instance();
            spot = this.focalSpotFWHM;
            if ~isempty(spot)
                if ~(isnumeric(spot) && any(numel(spot) == [1 2]) && isreal(spot) && all(isfinite(spot(:)) & spot(:) > 0))
                    matRad_cfg.dispError('focalSpotFWHM of the %s must hold one or two positive widths [mm].', this.name);
                end
                this.focalSpotFWHM = double(spot(:)') .* [1 1];
            end
            if ~(ischar(this.spectrum) || isstruct(this.spectrum) || isa(this.spectrum, 'matRad_FluenceSpectrum'))
                matRad_cfg.dispError('The spectrum of the %s must be a spectrum id, struct or object.', this.name);
            end
            validateFluence(this);
            if ~ischar(this.fluenceType) || ~any(strcmp(this.fluenceType, {'photon', 'dose'}))
                matRad_cfg.dispError('fluenceType of the %s must be ''photon'' or ''dose''.', this.name);
            end
            this.fittedRadius = matRad_VirtualSourceModel.checkDistance(this.fittedRadius, 'fittedRadius', true);
            validateElectronContamination(this);
            validateOutputCorrection(this);
        end

        function validateFluence(this)
            % Checks the fluence table: all three parameters or none
            matRad_cfg = MatRad_Config.instance();
            given = ~[isempty(this.fluencePlaneDistance) isempty(this.fluenceRadius) isempty(this.fluence)];
            if ~any(given)
                return
            end
            if ~all(given)
                matRad_cfg.dispError('The fluence table of the %s needs fluencePlaneDistance, fluenceRadius and fluence together.', this.name);
            end
            this.fluencePlaneDistance = matRad_VirtualSourceModel.checkDistance(this.fluencePlaneDistance, 'fluencePlaneDistance', false);
            radius = double(this.fluenceRadius(:)');
            values = double(this.fluence(:)');
            valid = isnumeric(this.fluenceRadius) && isnumeric(this.fluence) && numel(radius) >= 2 && numel(values) == numel(radius) && ...
                all(isfinite([radius values])) && radius(1) == 0 && all(diff(radius) > 0) && all(values >= 0) && values(1) > 0;
            if ~valid
                matRad_cfg.dispError(['The fluence table of the %s needs at least two increasing radii [mm] starting at 0 and one ' ...
                                      'finite non-negative fluence per radius, positive on the central axis.'], this.name);
            end
            this.fluenceRadius = radius;
            this.fluence = values;
        end

        function validateElectronContamination(this)
            % Checks the electron contamination struct
            matRad_cfg = MatRad_Config.instance();
            electrons = this.electronContamination;
            if isempty(electrons)
                this.electronContamination = [];
                return
            end
            if ~isstruct(electrons) || ~isscalar(electrons) || ~all(isfield(electrons, {'spectrum', 'particleRatio'}))
                matRad_cfg.dispError('The electron contamination of the %s must be a struct with at least spectrum and particleRatio.', this.name);
            end
            names = {'particleRatio', 'referenceDistance', 'fieldSize', 'planeDistance', 'discRadius', 'targetSigma', 'flatWeight', 'flatDiscRadius'};
            for i = 1:numel(names)
                if isfield(electrons, names{i})
                    value = electrons.(names{i});
                    if ~(isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value) && value >= 0)
                        matRad_cfg.dispError('electronContamination.%s of the %s must be a non-negative scalar.', names{i}, this.name);
                    end
                end
            end
        end

        function validateOutputCorrection(this)
            % Checks the output correction table
            matRad_cfg = MatRad_Config.instance();
            table = this.outputCorrection;
            if isempty(table)
                this.outputCorrection = [];
                return
            end
            valid = isstruct(table) && isscalar(table) && all(isfield(table, {'fieldSize', 'factor'})) && isnumeric(table.fieldSize) && ...
                isnumeric(table.factor) && numel(table.fieldSize) == numel(table.factor) && numel(table.fieldSize) >= 1 && ...
                all(isfinite([table.fieldSize(:); table.factor(:)])) && all(table.fieldSize(:) > 0) && all(diff(table.fieldSize(:)) > 0) && ...
                all(table.factor(:) > 0);
            if ~valid
                matRad_cfg.dispError(['The output correction of the %s must be a struct with increasing positive field sizes [mm] ' ...
                                      '(fieldSize) and one positive factor per field size (factor).'], this.name);
            end
            this.outputCorrection = struct('fieldSize', double(table.fieldSize(:)'), 'factor', double(table.factor(:)'));
        end

    end
end
