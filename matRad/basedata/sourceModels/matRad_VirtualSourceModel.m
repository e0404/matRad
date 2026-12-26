classdef (Abstract) matRad_VirtualSourceModel < handle
    % matRad_VirtualSourceModel: abstract base class of virtual source models
    %
    % A virtual source model describes the particles that leave the
    % treatment head of a machine: the geometry of its sources (e.g. a
    % Gaussian focal spot in the target plane), their fluence and the
    % spectra of their particles. Dose engines that transport particles
    % themselves (collapsed cone, Monte Carlo) take the beam from a source
    % model instead of from data fitted for one engine.
    %
    % Machine data layout:
    %
    % - machine.data.spectra.<id>: the spectra of the machine, stored once
    %   as spectrum structs (see matRad_FluenceSpectrum, e.g. total,
    %   primary, extraFocal, electronContamination); each states its
    %   particle and the beam component it holds
    % - machine.data.sourceModels.<type>: one struct per model type (the
    %   shortName of a subclass, e.g. tacke) with the parameters of the
    %   model. Spectra are referenced by their id. A field type, if
    %   present, must equal the field name.
    %
    % Contamination electrons are described in the same way by every model
    % (property electronContamination, empty: none), as a particle source:
    % a struct with the fields type ('particleSource'), spectrum (id of the
    % electron spectrum in machine.data.spectra, or a spectrum struct or
    % object), particleRatio (electrons per photon on the central axis in
    % air at referenceDistance [mm] in a square field of side fieldSize
    % [mm]) and lateralParts, a struct array of lateral parts with the
    % fields form, planeDistance, shape, radius, fwhm, aim, aimFWHM and
    % weight. Fields that the form of a part does not use are empty.
    %
    % - form 'source': a source in the plane at planeDistance [mm] from the
    %   target, a uniform disc (shape 'disc', radius [mm]) or a Gaussian
    %   (shape 'gaussian', fwhm [mm]), whose electrons fly towards a
    %   Gaussian of aim points in the target plane (aim 'target', aimFWHM
    %   [mm]) or evenly over the open field (aim 'openField') and are
    %   collimated by the head geometry
    % - form 'apertureConvolution': the field shape at the isocenter
    %   convolved with a Gaussian of fwhm [mm] there, scaled with the
    %   distance from the target, with directions along the fan lines
    %
    % The weights of the lateral parts are relative; particleRatio sets
    % the total.
    %
    % Dose engines list the model types they can use in the constant
    % supportedSourceModels, in the order of their preference, and take
    % the model from pln.propDoseCalc.sourceModel (see select): empty
    % selects the first supported model of the machine. A model type the
    % machine does not contain is inferred from the remaining machine data
    % where the subclass supports this (e.g. the Tacke model from
    % primaryFluence, penumbraFWHMatIso and the spectrum), with a message.
    %
    % Models are converted with create (struct or object) and struct (back
    % to a plain struct). The stored parameters are the public properties
    % of a subclass (assigned with matRad_assignPropertiesFromStruct).
    % bindToMachine resolves the spectrum ids of a model and completes
    % missing parameters from the machine.
    %
    % Dose engines query a bound model only through the methods of this
    % class, so that they work with every model type they support:
    %
    % - getFluence / getFluenceProfile: relative photon fluence at points
    %   of a plane, or as radial profile
    % - getSpectrum / getBinnedSpectrum: the photon spectrum object (its
    %   reference spectrum is the one of a broad reference field) and the
    %   spectrum at an off-axis angle that belongs to the fluence;
    %   hasSpectrum tells if the machine holds it
    % - getTermaSofteningFactor: TERMA in water of the off-axis spectrum
    %   relative to the central axis spectrum, the correction of engines
    %   that transport a single spectrum
    % - getEdgePenumbraFWHM: geometric penumbra of a collimator edge
    % - getBeamletEdgeFWHM: penumbra of the beamlet edges, the projected
    %   focal spot combined with the blur of the leaf shape of the machine
    %   (beamletEdgeBlurFWHM)
    % - getSourceFWHM: width of the source for Monte Carlo codes that
    %   sample a single Gaussian source
    % - getElectronSpectrum: the electron spectrum object of the
    %   contamination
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
        shortName % identifier of the model type, the field name in machine.data.sourceModels
        name % user readable name
        possibleRadiationModes % radiation modes the model can describe
    end

    properties
        provenance = '' % where the parameters come from (data, fit, conditions)
        electronContamination = [] % particle source of the contamination electrons (see the class description), empty: none
    end

    properties (SetAccess = protected)
        inferredProperties = {} % names of the parameters that were inferred from other machine data by bindToMachine
        isBound = false % true once bindToMachine resolved the references of the model
        electronSpectrumModel = [] % electron spectrum object of the contamination, resolved by bindToMachine, empty if none
        electronSpectrumMessage = '' % why the electron spectrum of the contamination could not be resolved
    end

    properties (Constant, Access = protected)
        lateralPartFields = {'form', 'planeDistance', 'shape', 'radius', 'fwhm', 'aim', 'aimFWHM', 'weight'} % fields of a lateral electron part
    end

    % Octave cannot parse abstract method declarations outside of @-folders,
    % so the abstract methods are implemented here and throw an error
    methods (Access = protected) % (Abstract)

        function msg = completeFromMachine(this, machine) %#ok<STOUT,INUSD>
            % Resolves the references of the model (e.g. spectrum ids) and
            % fills missing parameters from the machine data; returns a
            % message on what was inferred
            throw(MException('MATLAB:class:AbstractMember', 'completeFromMachine of %s needs to be implemented.', class(this)));
        end

    end

    methods % (Abstract)

        function phi = getFluence(this, x, y, distance) %#ok<STOUT,INUSD>
            % Relative photon fluence (planar density) at the points (x, y)
            % [mm] of the plane at distance [mm] from the source, in the
            % beam's eye view (x: direction of leaf motion)
            throw(MException('MATLAB:class:AbstractMember', 'getFluence of %s needs to be implemented.', class(this)));
        end

        function profile = getFluenceProfile(this, distance, spacing) %#ok<STOUT,INUSD>
            % Radial profile [r, value] of the relative photon fluence along
            % the x axis of the plane at distance [mm] from the source, with
            % radii at most spacing [mm] apart, so that linear interpolation
            % reproduces the fluence; zero beyond the last radius
            throw(MException('MATLAB:class:AbstractMember', 'getFluenceProfile of %s needs to be implemented.', class(this)));
        end

        function spectrum = getSpectrum(this) %#ok<STOUT>
            % Photon spectrum object (matRad_FluenceSpectrum) of the model
            throw(MException('MATLAB:class:AbstractMember', 'getSpectrum of %s needs to be implemented.', class(this)));
        end

        function available = hasSpectrum(this) %#ok<STOUT>
            % True if the machine holds the photon spectrum of the model, so
            % that getSpectrum and getBinnedSpectrum can be used
            throw(MException('MATLAB:class:AbstractMember', 'hasSpectrum of %s needs to be implemented.', class(this)));
        end

        function spectrum = getBinnedSpectrum(this, offAxisAngle, energyEdges) %#ok<STOUT,INUSD>
            % Binned photon spectrum (see
            % matRad_FluenceSpectrum.getBinnedSpectrum) of the photons that
            % getFluence counts at the off-axis angle [deg], or the
            % reference spectrum (offAxisAngle 'reference')
            throw(MException('MATLAB:class:AbstractMember', 'getBinnedSpectrum of %s needs to be implemented.', class(this)));
        end

        function fwhm = getEdgePenumbraFWHM(this, collimatorPlanes, distance) %#ok<STOUT,INUSD>
            % Geometric penumbra FWHM [mm], [x y], of a collimator edge in
            % the plane at distance [mm] from the source. collimatorPlanes
            % is the distance [mm] of a thin edge or [top bottom] of a thick
            % focused edge
            throw(MException('MATLAB:class:AbstractMember', 'getEdgePenumbraFWHM of %s needs to be implemented.', class(this)));
        end

        function fwhm = getSourceFWHM(this) %#ok<STOUT>
            % FWHM [mm], [x y], of a single Gaussian source in the target
            % plane that represents the model in Monte Carlo codes
            throw(MException('MATLAB:class:AbstractMember', 'getSourceFWHM of %s needs to be implemented.', class(this)));
        end

    end

    methods

        function set.provenance(this, value)
            if ~ischar(value)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The provenance of a source model must be a char array.');
            end
            this.provenance = value;
        end

        function msg = bindToMachine(this, machine)
            % Resolves the references of the model in the machine data and
            % completes missing parameters from it
            %
            % call:
            %   msg = this.bindToMachine(machine)
            %
            % input:
            %   machine:    matRad machine struct
            %
            % output:
            %   msg:        message on the inferred parameters and the
            %               spectra used, empty if there is nothing to note
            matRad_cfg = MatRad_Config.instance();
            radiationMode = '';
            if isstruct(machine) && isfield(machine, 'meta') && isfield(machine.meta, 'radiationMode')
                radiationMode = machine.meta.radiationMode;
            end
            if ~any(strcmp(radiationMode, cellstr(this.possibleRadiationModes)))
                matRad_cfg.dispError('The %s describes %s machines, not ''%s''.', this.name, strjoin(cellstr(this.possibleRadiationModes), ', '), ...
                                     radiationMode);
            end
            msg = this.completeFromMachine(machine);
            this.isBound = true;
        end

        function fwhm = getBeamletEdgeFWHM(this, machine, distance)
            % Penumbra FWHM [mm], [x y], of the beamlet edges of a machine in
            % the plane at distance [mm] from the source
            %
            % call:
            %   fwhm = this.getBeamletEdgeFWHM(machine, distance)
            %
            % The focal spot projected through the beamlet collimator
            % (getEdgePenumbraFWHM with beamletCollimatorPlanes) is convolved
            % with the Gaussian blur of the leaf shape (beamletEdgeBlurFWHM,
            % given at the isocenter and scaled with distance / SAD), so the
            % widths add in quadrature.
            planes = matRad_VirtualSourceModel.beamletCollimatorPlanes(machine);
            blur = matRad_VirtualSourceModel.beamletEdgeBlurFWHM(machine) * distance / machine.meta.SAD;
            fwhm = sqrt(this.getEdgePenumbraFWHM(planes, distance).^2 + blur.^2);
        end

        function fwhm = getDeviceEdgeFWHM(this, machine, device, distance, collimatorAngle)
            % Penumbra FWHM [mm] of the edges of a beam limiting device in
            % the plane at distance [mm] from the source, along the axes
            % [x y] of the device
            %
            % call:
            %   fwhm = this.getDeviceEdgeFWHM(machine, device, distance)
            %   fwhm = this.getDeviceEdgeFWHM(machine, device, distance, collimatorAngle)
            %
            % input:
            %   machine:            matRad machine struct
            %   device:             matRad_BeamLimitingDevice object
            %   distance:           distance [mm] of the plane
            %   collimatorAngle:    (optional) collimator angle [deg].
            %                       Default: 0
            %
            % The focal spot is projected through the planes of the device in
            % the machine (deviceCollimatorPlanes). The edges of an MLC are
            % also blurred by the shape of the leaves (beamletEdgeBlurFWHM),
            % its leaf ends along the travel of the leaves. An MLC along x at
            % collimator angle 0 gives getBeamletEdgeFWHM.
            if nargin < 5
                collimatorAngle = 0;
            end
            spot = this.getEdgePenumbraFWHM(matRad_VirtualSourceModel.deviceCollimatorPlanes(machine, device), distance);
            axesSq = [cosd(collimatorAngle) sind(collimatorAngle)].^2;
            fwhmSq = [sum(spot.^2 .* axesSq) sum(spot.^2 .* fliplr(axesSq))];
            if isa(device, 'matRad_BeamLimitingDeviceMLC')
                blur = matRad_VirtualSourceModel.beamletEdgeBlurFWHM(machine) * distance / machine.meta.SAD;
                if strcmp(device.orientation, 'Y')
                    blur = fliplr(blur);
                end
                fwhmSq = fwhmSq + blur.^2;
            end
            fwhm = sqrt(fwhmSq);
        end

        function factor = getTermaSofteningFactor(this, offAxisAngles, depths)
            % TERMA in water per photon of the spectrum at the off-axis
            % angles relative to that of the central axis spectrum
            %
            % call:
            %   factor = this.getTermaSofteningFactor(offAxisAngles, depths)
            %
            % input:
            %   offAxisAngles:  off-axis angles [deg]
            %   depths:         depths [mm] in water
            %
            % output:
            %   factor:         numel(offAxisAngles) x numel(depths) matrix
            %                   of T(theta, d) / T(0, d) with the TERMA per
            %                   photon T(d) = sum E phi(E) mu(E) exp(-mu(E) d)
            %
            % Engines that transport a single spectrum (e.g. the collapsed
            % cone kernel of the reference spectrum, one spectrum file for
            % Monte Carlo) scale the fluence with this factor to account for
            % the off-axis softening of the spectrum. It is relative to the
            % central axis, where the engines match their depth dose and
            % absolute dose to the machine data.
            centralAxis = this.getBinnedSpectrum(0);
            energyEdges = centralAxis.energyEdges;
            depths = double(depths(:)') / 10;
            [termaRef, mu] = matRad_VirtualSourceModel.termaPerPhoton(centralAxis, depths);
            factor = zeros(numel(offAxisAngles), numel(depths));
            for i = 1:numel(offAxisAngles)
                spectrum = this.getBinnedSpectrum(double(offAxisAngles(i)), energyEdges);
                factor(i, :) = matRad_VirtualSourceModel.termaPerPhoton(spectrum, depths, mu) ./ termaRef;
            end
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

        function s = struct(this)
            % Converts the model to a plain struct with the field type and
            % its parameters, e.g. for machine.data.sourceModels.<type>
            s = struct('type', this.shortName);
            names = properties(this);
            names = names(~ismember(names, matRad_VirtualSourceModel.nonParameterProperties()));
            for i = 1:numel(names)
                s.(names{i}) = this.(names{i});
            end
        end

    end

    methods (Access = protected)

        function assignParameters(this, parameters)
            % Assigns the fields of a parameter struct to the properties of
            % the same name; the field type is ignored. Unknown fields give
            % a warning, invalid values an error
            matRad_cfg = MatRad_Config.instance();
            if ~isstruct(parameters) || ~isscalar(parameters)
                matRad_cfg.dispError('The parameters of the %s must be given as struct.', this.name);
            end
            if isfield(parameters, 'type')
                parameters = rmfield(parameters, 'type');
            end
            reserved = intersect(fieldnames(parameters), matRad_VirtualSourceModel.nonParameterProperties());
            if ~isempty(reserved)
                parameters = rmfield(parameters, reserved);
            end
            % struct parameters (also struct arrays) replace the property
            % as a whole instead of being merged into it
            names = intersect(fieldnames(parameters), properties(this));
            for i = 1:numel(names)
                if isstruct(parameters.(names{i}))
                    try
                        this.(names{i}) = parameters.(names{i});
                    catch err
                        matRad_cfg.dispError('Could not assign property %s of the %s: %s', names{i}, this.name, err.message);
                    end
                    parameters = rmfield(parameters, names{i});
                end
            end
            matRad_assignPropertiesFromStruct(this, parameters, 'throwOnError', true);
        end

        function checkBound(this)
            % Raises an error if the model was not bound to a machine
            if ~this.isBound
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The %s has to be bound to a machine first (bindToMachine).', this.name);
            end
        end

        function bindElectronContamination(this, machine)
            % Resolves the electron spectrum of the contamination in the
            % machine; called by completeFromMachine of the subclasses
            this.electronSpectrumModel = [];
            this.electronSpectrumMessage = '';
            if isempty(this.electronContamination)
                return
            end
            [this.electronSpectrumModel, this.electronSpectrumMessage] = ...
                matRad_VirtualSourceModel.resolveSpectrum(this.electronContamination.spectrum, machine);
            if ~isempty(this.electronSpectrumModel) && ~strcmp(this.electronSpectrumModel.particle, 'electron')
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The electron contamination of the %s needs an electron spectrum, not a %s spectrum.', this.name, ...
                                     this.electronSpectrumModel.particle);
            end
        end

        function validateElectronContamination(this)
            % Checks the particle source of the contamination electrons;
            % called by the validation of the subclasses
            matRad_cfg = MatRad_Config.instance();
            electrons = this.electronContamination;
            if isempty(electrons)
                this.electronContamination = [];
                return
            end
            required = {'type', 'spectrum', 'particleRatio', 'lateralParts'};
            if ~isstruct(electrons) || ~isscalar(electrons) || ~all(isfield(electrons, required)) || ...
                    ~strcmp(electrons.type, 'particleSource')
                matRad_cfg.dispError('The electron contamination of the %s must be a particle source (type ''particleSource'') with %s.', ...
                                     this.name, strjoin(required(2:end), ', '));
            end
            if ~(ischar(electrons.spectrum) || isstruct(electrons.spectrum) || isa(electrons.spectrum, 'matRad_FluenceSpectrum'))
                matRad_cfg.dispError('The electron contamination of the %s needs a spectrum id, struct or object.', this.name);
            end
            matRad_VirtualSourceModel.checkNonNegative(electrons.particleRatio, 'electronContamination.particleRatio');
            names = {'referenceDistance', 'fieldSize'};
            for i = 1:numel(names)
                if isfield(electrons, names{i}) && ~isempty(electrons.(names{i}))
                    matRad_VirtualSourceModel.checkNonNegative(electrons.(names{i}), ['electronContamination.' names{i}]);
                end
            end
            parts = electrons.lateralParts;
            if ~isstruct(parts) || isempty(parts) || ~all(isfield(parts, this.lateralPartFields))
                matRad_cfg.dispError('The electron contamination of the %s needs lateralParts with the fields %s.', this.name, ...
                                     strjoin(this.lateralPartFields, ', '));
            end
            for i = 1:numel(parts)
                checkElectronPart(this, parts(i));
            end
            if ~(sum([parts.weight]) > 0)
                matRad_cfg.dispError('The weights of the lateral parts of the electron contamination of the %s must have a positive sum.', this.name);
            end
        end

        function checkElectronPart(this, part)
            % Checks one lateral part of the electron contamination
            valid = isnumeric(part.weight) && isscalar(part.weight) && isfinite(part.weight) && part.weight >= 0;
            form = '';
            if ischar(part.form)
                form = part.form;
            end
            switch form
                case 'source'
                    valid = valid && isnumeric(part.planeDistance) && isscalar(part.planeDistance) && part.planeDistance >= 0 && ...
                        ((strcmp(part.shape, 'disc') && isscalar(part.radius) && part.radius >= 0) || ...
                         (strcmp(part.shape, 'gaussian') && isscalar(part.fwhm) && part.fwhm >= 0)) && ...
                        (strcmp(part.aim, 'openField') || (strcmp(part.aim, 'target') && isscalar(part.aimFWHM) && part.aimFWHM >= 0));
                case 'apertureConvolution'
                    valid = valid && isnumeric(part.fwhm) && isscalar(part.fwhm) && part.fwhm >= 0;
                otherwise
                    valid = false;
            end
            if ~valid
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError(['Every part of the electron contamination of the %s must be of form ''source'' (planeDistance, shape ' ...
                                      '''disc'' with radius or ''gaussian'' with fwhm, aim ''target'' with aimFWHM or ''openField'', weight) ' ...
                                      'or ''apertureConvolution'' (fwhm, weight).'], this.name);
            end
        end

    end

    methods (Static)

        function model = create(input, machine)
            % Creates a source model object
            %
            % call:
            %   model = matRad_VirtualSourceModel.create(input)
            %   model = matRad_VirtualSourceModel.create(input, machine)
            %
            % input:
            %   input:      source model object (returned as is) or struct
            %               with a field type naming the model class by its
            %               shortName and its parameters
            %   machine:    (optional) machine the model is bound to (see
            %               bindToMachine)
            matRad_cfg = MatRad_Config.instance();
            if isa(input, 'matRad_VirtualSourceModel')
                model = input;
            elseif isstruct(input) && isscalar(input) && isfield(input, 'type') && ischar(input.type)
                classList = matRad_VirtualSourceModel.getAvailableModels();
                ix = find(strcmp({classList.shortName}, input.type), 1);
                if isempty(ix)
                    matRad_cfg.dispError('Unknown source model type ''%s''. Available: %s.', input.type, strjoin({classList.shortName}, ', '));
                end
                model = classList(ix).handle(input);
            else
                matRad_cfg.dispError('A source model must be given as source model object or as struct with a field type.');
            end
            if nargin > 1
                model.bindToMachine(machine);
            end
        end

        function [model, msg] = fromMachine(machine, type)
            % Returns the source model of a type stored in the machine,
            % bound to the machine. If the machine contains no such model,
            % it is inferred from the other machine data where the model
            % type allows it (msg names the inferred parameters).
            %
            % call:
            %   [model, msg] = matRad_VirtualSourceModel.fromMachine(machine, type)
            matRad_cfg = MatRad_Config.instance();
            parameters = struct();
            if ismember(type, matRad_VirtualSourceModel.machineModelTypes(machine))
                parameters = machine.data.sourceModels.(type);
                if ~isstruct(parameters) || ~isscalar(parameters)
                    matRad_cfg.dispError('machine.data.sourceModels.%s must be a struct.', type);
                end
                if isfield(parameters, 'type') && ~strcmp(parameters.type, type)
                    matRad_cfg.dispError('machine.data.sourceModels.%s holds a source model of type ''%s''.', type, parameters.type);
                end
            end
            parameters.type = type;
            model = matRad_VirtualSourceModel.create(parameters);
            msg = model.bindToMachine(machine);
        end

        function [model, msg] = select(machine, requested, supported, engineName)
            % Selects the source model for a dose engine
            %
            % call:
            %   [model, msg] = matRad_VirtualSourceModel.select(machine, requested, supported)
            %   [model, msg] = matRad_VirtualSourceModel.select(machine, requested, supported, engineName)
            %
            % input:
            %   machine:    matRad machine struct
            %   requested:  pln.propDoseCalc.sourceModel: empty (the first
            %               model type of supported that the machine
            %               contains, else the first one that can be
            %               inferred), a model type (shortName), a model
            %               struct with a field type or a model object
            %   supported:  cell array of the model types the engine can
            %               use, in the order of preference
            %   engineName: (optional) name of the engine for messages
            %
            % output:
            %   model:      source model object bound to the machine
            %   msg:        message on the model used and inferred
            %               parameters
            matRad_cfg = MatRad_Config.instance();
            if nargin < 4
                engineName = 'dose engine';
            end
            if isempty(supported)
                matRad_cfg.dispError('The %s uses no virtual source model.', engineName);
            end
            if isempty(requested)
                stored = supported(ismember(supported, matRad_VirtualSourceModel.machineModelTypes(machine)));
                candidates = [stored supported(~ismember(supported, stored))];
                errors = {};
                for i = 1:numel(candidates)
                    try
                        [model, msg] = matRad_VirtualSourceModel.fromMachine(machine, candidates{i});
                        return
                    catch err
                        errors{end + 1} = sprintf('%s: %s', candidates{i}, err.message); %#ok<AGROW>
                    end
                end
                matRad_cfg.dispError('No virtual source model of the %s (%s) available for the machine. %s', engineName, ...
                                     strjoin(supported, ', '), strjoin(errors, ' '));
            end
            if ischar(requested)
                type = requested;
            elseif isstruct(requested) && isscalar(requested) && isfield(requested, 'type')
                type = requested.type;
            elseif isa(requested, 'matRad_VirtualSourceModel')
                type = requested.shortName;
            else
                matRad_cfg.dispError('pln.propDoseCalc.sourceModel must be a source model type, struct or object.');
            end
            if ~ischar(type) || ~any(strcmp(type, supported))
                matRad_cfg.dispError('The %s supports the virtual source models %s, not ''%s''.', engineName, strjoin(supported, ', '), ...
                                     matRad_VirtualSourceModel.typeName(type));
            end
            if ischar(requested)
                [model, msg] = matRad_VirtualSourceModel.fromMachine(machine, type);
            else
                model = matRad_VirtualSourceModel.create(requested);
                msg = model.bindToMachine(machine);
            end
        end

        function types = machineModelTypes(machine)
            % Names of the source models stored in machine.data.sourceModels
            types = {};
            if isstruct(machine) && isfield(machine, 'data') && isstruct(machine.data) && isscalar(machine.data) && ...
                    isfield(machine.data, 'sourceModels') && isstruct(machine.data.sourceModels)
                types = fieldnames(machine.data.sourceModels)';
            end
        end

        function classList = getAvailableModels()
            % Lists the available source model classes (shortName, name,
            % className, handle)
            persistent cachedClassList
            if isempty(cachedClassList)
                metaClasses = matRad_findSubclasses('matRad_VirtualSourceModel', 'folders', {fileparts(mfilename('fullpath'))}, ...
                                                    'includeAbstract', false);
                cachedClassList = matRad_identifyClassesByConstantProperties(metaClasses, 'shortName', 'additionalPropertyNames', {'name'});
            end
            classList = cachedClassList;
        end

        function planes = beamletCollimatorPlanes(machine)
            % Distances [mm] from the source of the collimator that shapes
            % the beamlets: [top bottom] of the MLC leaf stack
            % (machine.meta.headGeometry.mlc) if given, else the thin edge
            % at machine.meta.SCD
            %
            % call:
            %   planes = matRad_VirtualSourceModel.beamletCollimatorPlanes(machine)
            %
            % The leaf ends (x) and leaf sides (y) of the MLC shape the
            % edges between beamlets. Jaws only shape the outer edges of a
            % field, which a beamlet does not know.
            matRad_cfg = MatRad_Config.instance();
            planes = [];
            if isfield(machine.meta, 'headGeometry') && isstruct(machine.meta.headGeometry) && isfield(machine.meta.headGeometry, 'mlc')
                planes = machine.meta.headGeometry.mlc;
            end
            if isempty(planes)
                planes = matRad_getFieldOrDefault(machine.meta, 'SCD', []);
            end
            if isempty(planes)
                matRad_cfg.dispError('The machine needs machine.meta.SCD or machine.meta.headGeometry.mlc for the collimator of the beamlets.');
            end
            planes = matRad_VirtualSourceModel.checkCollimatorPlanes(planes);
        end

        function planes = deviceCollimatorPlanes(machine, device)
            % Distances [top bottom] [mm] from the source of a beam limiting
            % device in the machine
            %
            % call:
            %   planes = matRad_VirtualSourceModel.deviceCollimatorPlanes(machine, device)
            %
            % Jaws use machine.meta.headGeometry.jawsX or jawsY. If the
            % machine has no jaws along this axis, the edges are treated as
            % the ones of the beamlet collimator.
            planes = [];
            if isa(device, 'matRad_BeamLimitingDeviceJaws') && isfield(machine.meta, 'headGeometry') && isstruct(machine.meta.headGeometry)
                planes = matRad_getFieldOrDefault(machine.meta.headGeometry, ['jaws' device.orientation], []);
            end
            if isempty(planes)
                planes = matRad_VirtualSourceModel.beamletCollimatorPlanes(machine);
            else
                planes = matRad_VirtualSourceModel.checkCollimatorPlanes(planes);
            end
        end

        function blur = beamletEdgeBlurFWHM(machine)
            % Gaussian blur FWHM [mm], [x y], of the beamlet edges at the
            % isocenter caused by the shape of the leaves
            % (machine.meta.headGeometry.mlcEdgeBlurFWHM: leaf ends in x,
            % leaf sides in y; a scalar applies to both), [0 0] if not given
            %
            % call:
            %   blur = matRad_VirtualSourceModel.beamletEdgeBlurFWHM(machine)
            %
            % It approximates the transmission ramp across rounded or
            % curved leaf ends, which a focused edge lacks, by a Gaussian
            % that is added in quadrature to the projected focal spot. The
            % geometric treatment traces rays from the focal spot through
            % the leaf profile (Tacke et al, Med. Phys. 33, 1125 (2006);
            % Fippel, Med. Phys. 30, 301 (2003)).
            blur = [];
            if isfield(machine.meta, 'headGeometry') && isstruct(machine.meta.headGeometry) && ...
                    isfield(machine.meta.headGeometry, 'mlcEdgeBlurFWHM')
                blur = machine.meta.headGeometry.mlcEdgeBlurFWHM;
            end
            if isempty(blur)
                blur = [0 0];
            end
            if ~(isnumeric(blur) && any(numel(blur) == [1 2]) && isreal(blur) && all(isfinite(blur(:)) & blur(:) >= 0))
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('machine.meta.headGeometry.mlcEdgeBlurFWHM must hold one or two non-negative widths [mm].');
            end
            blur = double(blur(:)') .* [1 1];
        end

        function apertures = rectangularFieldApertures(machine, xRange, yRange)
            % Openings of the collimators of a machine for a rectangular
            % field, as needed by matRad_VirtualSourceModelTwoSource.getPhotonFluence
            %
            % call:
            %   apertures = matRad_VirtualSourceModel.rectangularFieldApertures(machine, xRange, yRange)
            %
            % input:
            %   machine:    machine with machine.meta.headGeometry (mlc,
            %               jawsX, jawsY; [top bottom] or a thin plane, empty
            %               if the machine has no such collimator), else a
            %               thin collimator at machine.meta.SCD bounding both
            %               axes
            %   xRange:     field edges [x1 x2] [mm] at the isocenter in x
            %               (direction of leaf motion)
            %   yRange:     field edges [y1 y2] [mm] at the isocenter in y
            %
            % output:
            %   apertures:  struct array with the fields planes ([top
            %               bottom] [mm] from the source), x and y (opening
            %               [mm] at the isocenter, focused to the target;
            %               empty if the collimator does not bound the axis).
            %               The MLC bounds both axes (leaf ends in x, leaf
            %               sides in y), the jaws their own axis.
            apertures = struct('planes', {}, 'x', {}, 'y', {});
            head = struct();
            if isfield(machine.meta, 'headGeometry') && isstruct(machine.meta.headGeometry)
                head = machine.meta.headGeometry;
            end
            collimators = {'mlc', 'jawsX', 'jawsY'};
            bounds = {{xRange, yRange}, {xRange, []}, {[], yRange}};
            for i = 1:numel(collimators)
                planes = matRad_getFieldOrDefault(head, collimators{i}, []);
                if ~isempty(planes)
                    apertures(end + 1) = struct('planes', matRad_VirtualSourceModel.checkCollimatorPlanes(planes), ... %#ok<AGROW>
                                                'x', bounds{i}{1}, 'y', bounds{i}{2});
                end
            end
            if isempty(apertures)
                apertures = struct('planes', matRad_VirtualSourceModel.beamletCollimatorPlanes(machine), 'x', xRange, 'y', yRange);
            end
        end

        function planes = checkCollimatorPlanes(planes)
            % Returns the collimator planes as [top bottom] [mm] (equal for
            % a thin edge) if they are one or two increasing positive
            % distances, else raises an error
            if ~(isnumeric(planes) && any(numel(planes) == [1 2]) && isreal(planes) && all(isfinite(planes(:)) & planes(:) > 0) && ...
                 planes(1) <= planes(end))
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('Collimator planes must be one distance [mm] or two increasing distances [top bottom] from the source.');
            end
            planes = double([planes(1) planes(end)]);
        end

        function value = checkDistance(value, propertyName, allowEmpty)
            % Returns value as double if it is a positive finite scalar
            % (or empty, if allowed), else raises an error naming the
            % property
            if allowEmpty && isempty(value)
                value = [];
                return
            end
            if ~(isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value) && value > 0)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The source model parameter %s must be a positive distance [mm].', propertyName);
            end
            value = double(value);
        end

    end

    methods (Static, Access = protected)

        function names = nonParameterProperties()
            % Properties that are not stored parameters of a model
            names = {'shortName', 'name', 'possibleRadiationModes', 'inferredProperties', 'isBound', 'spectrumModel', ...
                     'spectrumMessage', 'electronSpectrumModel', 'electronSpectrumMessage', 'spectrumModels', 'spectrumMessages', ...
                     'sourceAxisDistance'};
        end

        function value = checkNonNegative(value, parameterName)
            % Returns value as double if it is a non-negative finite
            % scalar, else raises an error naming the parameter
            if ~(isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value) && value >= 0)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The source model parameter %s must be a non-negative scalar.', parameterName);
            end
            value = double(value);
        end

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

        function [terma, mu] = termaPerPhoton(spectrum, depths, mu)
            % TERMA per photon sum E phi(E) mu(E) exp(-mu(E) d) [MeV cm^2/g]
            % of a binned spectrum in water at the depths [cm], and the
            % attenuation coefficients mu [cm^2/g] of its bins
            if nargin < 3
                mu = matRad_FluenceSpectrum.massAttenuation('water', spectrum.energy(:)');
            end
            weights = spectrum.fluence(:)' .* spectrum.energy(:)' .* mu;
            terma = weights * exp(-mu(:) * depths);
        end

        function name = typeName(type)
            % Printable name of a requested model type
            if ischar(type)
                name = type;
            else
                name = class(type);
            end
        end

    end
end
