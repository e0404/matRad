classdef (Abstract) matRad_FluenceSpectrum < handle
    % matRad_FluenceSpectrum: abstract base class of particle fluence spectra
    %
    % A fluence spectrum provides the relative particle fluence per energy
    % bin, optionally depending on the off-axis angle theta between a ray and
    % the central axis of the beam (off-axis softening). The particle type is
    % free in this class and in the tabulated spectrum
    % (matRad_FluenceSpectrumHistogram); analytical photon parameterizations
    % derive from matRad_PhotonSpectrum, which fixes the particle to photons
    % (matRad_PhotonSpectrumFippel, matRad_PhotonSpectrumAliRogers).
    %
    % Spectra are stored in the machine data as plain structs (e.g.
    % machine.data.energySpectrum) with a field type that names the
    % subclass by its shortName and the parameters of the subclass. create()
    % turns such a struct, an EGSnrc spectrum file or a spectrum object into
    % a spectrum object, and struct() converts a spectrum back. The stored
    % parameters are the public properties of a spectrum class (assigned
    % with matRad_assignPropertiesFromStruct); constants that are not part
    % of the stored struct are protected.
    %
    % Spectra without own off-axis data can be softened off axis with the
    % property offAxisSoftening: with type 'hvl', the energies of the central
    % axis spectrum are scaled by s(theta) = (<mu(0)>/<mu(theta)>)^(1/nu)
    % with the ratio of the mean attenuation coefficients of water given as
    % a polynomial in theta [deg] fitted to half-value layer measurements
    % (Fippel et al 2003, equations 15 to 21). This is a photon attenuation
    % model and is only available for photon spectra.
    %
    % Every spectrum states what it describes:
    %   particle:       one of particleTypes(), default 'photon'. Subclasses
    %                   with a fixedParticle accept only that particle.
    %   plane:          where the spectrum is defined, one of planeNames():
    %                   'unspecified' (default), 'target' (below the
    %                   target, before the flattening filter),
    %                   'preCollimator' (after the flattening filter, if
    %                   any, and before the jaws and the MLC, the measurable
    %                   spectrum of the open beam) or 'phantomSurface' (in
    %                   the collimated field at the phantom surface)
    %   planeDistance:  distance [mm] of the plane from the source along the
    %                   central axis, empty if not given
    %
    % References
    %   [1] Fippel et al, Med. Phys. 30, 301 (2003)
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
        shortName % identifier of the spectrum type, used in the field type of the spectrum struct
        name % user readable name
        fixedParticle % particle type the class is restricted to, empty: any of particleTypes()
    end

    properties
        offAxisSoftening = struct('type', 'none') % off-axis softening model, see softeningFactor
        particle = 'photon' % particle type of the spectrum, one of particleTypes()
        plane = 'unspecified' % plane in which the spectrum is defined, one of planeNames()
        planeDistance = [] % distance [mm] of the plane from the source along the central axis, empty: not given
    end

    % Octave cannot parse abstract method declarations outside of @-folders,
    % so the abstract methods are implemented here and throw an error
    methods (Access = protected) % (Abstract)

        function fluence = centralAxisBinFluence(this, energyEdges) %#ok<STOUT,INUSD>
            % Unnormalized fluence per bin on the central axis
            throw(MException('MATLAB:class:AbstractMember', 'centralAxisBinFluence of %s needs to be implemented.', class(this)));
        end

        function energyEdges = defaultEnergyEdges(this) %#ok<STOUT>
            % Energy bin edges [MeV] used if no edges are requested
            throw(MException('MATLAB:class:AbstractMember', 'defaultEnergyEdges of %s needs to be implemented.', class(this)));
        end

    end

    methods

        function set.particle(this, value)
            value = matRad_FluenceSpectrum.checkOption(value, matRad_FluenceSpectrum.particleTypes(), 'particle');
            if ~isempty(this.fixedParticle) && ~strcmp(value, this.fixedParticle)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The %s describes %s fluence only, not %s fluence.', this.name, this.fixedParticle, value);
            end
            this.particle = value;
        end

        function set.plane(this, value)
            this.plane = matRad_FluenceSpectrum.checkOption(value, matRad_FluenceSpectrum.planeNames(), 'plane');
        end

        function set.planeDistance(this, value)
            if ~isempty(value) && ~(isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value) && value >= 0)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The spectrum planeDistance must be empty or a non-negative distance [mm].');
            end
            this.planeDistance = double(value);
        end

        function spectrum = getBinnedSpectrum(this, offAxisAngle, energyEdges)
            % Returns the binned spectrum at an off-axis angle
            %
            % call:
            %   spectrum = this.getBinnedSpectrum()
            %   spectrum = this.getBinnedSpectrum(offAxisAngle)
            %   spectrum = this.getBinnedSpectrum(offAxisAngle, energyEdges)
            %
            % input:
            %   offAxisAngle:   angle [deg] between the ray and the central
            %                   axis. Default: 0
            %   energyEdges:    bin edges [MeV]. Default: the native binning
            %                   of the spectrum
            %
            % output:
            %   spectrum:       struct with the fields energyEdges, energy
            %                   (bin centers [MeV]), fluence (relative
            %                   fluence per bin, normalized to a sum of one),
            %                   offAxisAngle, particle, plane and
            %                   planeDistance
            matRad_cfg = MatRad_Config.instance();
            if nargin < 2 || isempty(offAxisAngle)
                offAxisAngle = 0;
            end
            if nargin < 3 || isempty(energyEdges)
                energyEdges = this.defaultEnergyEdges();
            end
            energyEdges = double(energyEdges(:)');
            if numel(energyEdges) < 2 || any(diff(energyEdges) <= 0) || energyEdges(1) < 0
                matRad_cfg.dispError('Energy bin edges must be non-negative and strictly increasing.');
            end
            if ~isscalar(offAxisAngle) || ~isfinite(offAxisAngle) || offAxisAngle < 0
                matRad_cfg.dispError('The off-axis angle must be a non-negative scalar [deg].');
            end

            fluence = this.binFluence(energyEdges, offAxisAngle);
            fluence = max(double(fluence(:)'), 0);
            if ~(sum(fluence) > 0)
                matRad_cfg.dispError('The %s spectrum has no fluence within %g to %g MeV.', this.name, energyEdges(1), energyEdges(end));
            end
            spectrum = struct('energyEdges', energyEdges, 'energy', this.binCenters(energyEdges), ...
                              'fluence', fluence / sum(fluence), 'offAxisAngle', offAxisAngle, ...
                              'particle', this.particle, 'plane', this.plane, 'planeDistance', this.planeDistance);
        end

        function energy = meanEnergy(this, offAxisAngle, energyEdges)
            % Fluence weighted mean energy [MeV] at an off-axis angle
            if nargin < 2
                offAxisAngle = 0;
            end
            if nargin < 3
                energyEdges = [];
            end
            spectrum = this.getBinnedSpectrum(offAxisAngle, energyEdges);
            energy = sum(spectrum.fluence .* spectrum.energy);
        end

        function s = softeningFactor(this, offAxisAngle)
            % Factor s(theta) by which the energies of the central axis
            % spectrum are scaled at the off-axis angle theta [deg]
            %
            % offAxisSoftening.type 'none' gives s = 1. With type 'hvl' the
            % ratio <mu(theta)>/<mu(0)> = polyval(fliplr(coefficients),
            % theta) of the mean attenuation coefficients of water is
            % converted with mu(E) ~ E^(-exponent), theta is limited to
            % maxAngle. Defaults (Fippel et al 2003): coefficients
            % [1 0.00181 0.00202 -0.0000942], exponent 0.45, maxAngle 15.
            matRad_cfg = MatRad_Config.instance();
            model = this.offAxisSoftening;
            if isempty(model) || ~isfield(model, 'type') || strcmp(model.type, 'none')
                s = ones(size(offAxisAngle));
                return
            end
            if ~strcmp(model.type, 'hvl')
                matRad_cfg.dispError('Unknown off-axis softening model ''%s'', use ''none'' or ''hvl''.', model.type);
            end
            if ~strcmp(this.particle, 'photon')
                matRad_cfg.dispError('The half-value layer softening model applies to photon spectra only, not to %s spectra.', this.particle);
            end
            model = this.completeHvlSoftening(model);
            theta = min(max(offAxisAngle, 0), model.maxAngle);
            ratio = polyval(fliplr(model.coefficients), theta);
            s = ratio.^(-1 / model.exponent);
        end

        function writeEgsnrcSpectrum(this, fileName, offAxisAngle, energyEdges)
            % Writes the binned spectrum as EGSnrc spectrum file (counts
            % per bin), e.g. as source spectrum for Monte Carlo engines
            if nargin < 3
                offAxisAngle = 0;
            end
            if nargin < 4
                energyEdges = [];
            end
            spectrum = this.getBinnedSpectrum(offAxisAngle, energyEdges);
            fid = fopen(fileName, 'w');
            if fid < 0
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('Could not open %s for writing.', fileName);
            end
            cleaner = onCleanup(@() fclose(fid));
            plane = this.plane;
            if ~isempty(this.planeDistance)
                plane = sprintf('%s at %g mm', plane, this.planeDistance);
            end
            fprintf(fid, '%s, %s, plane %s, %g deg off axis (matRad)\n', this.name, this.particle, plane, offAxisAngle);
            fprintf(fid, '%d, %.8g, 0\n', numel(spectrum.fluence), spectrum.energyEdges(1));
            fprintf(fid, '%.8g, %.10g\n', [spectrum.energyEdges(2:end); spectrum.fluence]);
        end

        function s = struct(this)
            % Converts the spectrum to a plain struct with the field type
            % and all public properties except the class constants, e.g.
            % for machine.data.energySpectrum
            s = struct('type', this.shortName);
            names = properties(this);
            names = names(~ismember(names, {'shortName', 'name', 'fixedParticle'}));
            for i = 1:numel(names)
                s.(names{i}) = this.(names{i});
            end
        end

    end

    methods (Access = protected)

        function fluence = binFluence(this, energyEdges, offAxisAngle)
            % Unnormalized fluence per bin at an off-axis angle. The
            % default scales the energies of the central axis spectrum by
            % the softening factor s: p(E, theta) = p(E / s, 0) / s
            s = this.softeningFactor(offAxisAngle);
            fluence = this.centralAxisBinFluence(energyEdges / s);
        end

        function energy = binCenters(this, energyEdges) %#ok<INUSL>
            % Bin centers [MeV] of the given edges
            energy = 0.5 * (energyEdges(1:end - 1) + energyEdges(2:end));
        end

        function assignParameters(this, parameters)
            % Assigns the fields of a parameter struct to the properties of
            % the same name; the field type is ignored. Unknown fields give
            % a warning, invalid values an error
            if isfield(parameters, 'type')
                parameters = rmfield(parameters, 'type');
            end
            matRad_assignPropertiesFromStruct(this, parameters, 'throwOnError', true);
        end

        function fluence = interpolateInAngle(this, offAxisAngles, offAxisAngle, energyEdges, binFluenceAtIndex)
            % Interpolates the binned spectra of a table over the off-axis
            % angle linearly; binFluenceAtIndex(i, edges) returns the
            % fluence of table entry i in the bins edges. Each entry is
            % normalized over its full energy range (the default binning
            % and the requested bins), so that cropping the requested bins
            % does not change the interpolation weights. Angles outside
            % the table are clamped.
            offAxisAngles = offAxisAngles(:)';
            theta = min(max(offAxisAngle, offAxisAngles(1)), offAxisAngles(end));
            iHigh = find(offAxisAngles >= theta, 1, 'first');
            iLow = max(iHigh - 1, 1);
            defaultEdges = this.defaultEnergyEdges();
            fullRange = [min(defaultEdges(1), energyEdges(1)) max(defaultEdges(end), energyEdges(end))];
            normalizedFluence = @(i) binFluenceAtIndex(i, energyEdges) / sum(binFluenceAtIndex(i, fullRange));
            fluenceHigh = normalizedFluence(iHigh);
            if iLow == iHigh || offAxisAngles(iHigh) == theta
                fluence = fluenceHigh;
                return
            end
            fluenceLow = normalizedFluence(iLow);
            f = (theta - offAxisAngles(iLow)) / (offAxisAngles(iHigh) - offAxisAngles(iLow));
            fluence = (1 - f) * fluenceLow + f * fluenceHigh;
        end

    end

    methods (Static)

        function names = particleTypes()
            % Particle types a spectrum can describe. Ion spectra would need
            % a convention for the energy unit (MeV or MeV/u) first
            names = {'photon', 'electron', 'positron', 'neutron', 'proton'};
        end

        function names = planeNames()
            % Planes in which a spectrum can be defined, see the class
            % description
            names = {'unspecified', 'target', 'preCollimator', 'phantomSurface'};
        end

        function spectrum = create(input)
            % Creates a spectrum object
            %
            % call:
            %   spectrum = matRad_FluenceSpectrum.create(input)
            %
            % input:
            %   input:  spectrum object (returned as is), EGSnrc spectrum
            %           file (histogram), struct with a field type naming
            %           the spectrum class by its shortName and its
            %           parameters, or struct without type with the fields
            %           energy (bin centers [MeV]) or energyEdges and
            %           fluence (histogram)
            matRad_cfg = MatRad_Config.instance();
            if isa(input, 'matRad_FluenceSpectrum')
                spectrum = input;
            elseif ischar(input)
                spectrum = matRad_FluenceSpectrumHistogram(input);
            elseif isstruct(input) && isscalar(input) && ~isfield(input, 'type')
                spectrum = matRad_FluenceSpectrumHistogram(input);
            elseif isstruct(input) && isscalar(input)
                classList = matRad_FluenceSpectrum.getAvailableSpectra();
                ix = find(strcmp({classList.shortName}, input.type), 1);
                if isempty(ix)
                    matRad_cfg.dispError('Unknown fluence spectrum type ''%s''. Available: %s.', input.type, ...
                                         strjoin({classList.shortName}, ', '));
                end
                spectrum = classList(ix).handle(input);
            else
                matRad_cfg.dispError('A fluence spectrum must be given as spectrum object, struct or EGSnrc spectrum file.');
            end
        end

        function classList = getAvailableSpectra()
            % Lists the available spectrum classes (shortName, name,
            % className, handle)
            persistent cachedClassList
            if isempty(cachedClassList)
                metaClasses = matRad_findSubclasses('matRad_FluenceSpectrum', 'folders', {fileparts(mfilename('fullpath'))}, ...
                                                    'includeAbstract', false);
                cachedClassList = matRad_identifyClassesByConstantProperties(metaClasses, 'shortName', 'additionalPropertyNames', {'name'});
            end
            classList = cachedClassList;
        end

        function theta = offAxisAngleFromIsoDistance(isoDistance, SAD)
            % Off-axis angle [deg] of a point at the lateral distance
            % isoDistance [mm] from the central axis in the isocenter plane
            theta = atand(abs(isoDistance) / SAD);
        end

        function value = checkOption(value, options, propertyName)
            % Returns value if it is one of the char options, else raises
            % an error naming the property
            if ~ischar(value) || ~any(strcmp(value, options))
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The spectrum %s must be one of: %s.', propertyName, strjoin(options, ', '));
            end
        end

        function model = completeHvlSoftening(model)
            % Fills missing fields of an 'hvl' softening model with the
            % defaults of Fippel et al 2003
            defaults = struct('coefficients', [1 0.00181 0.00202 -0.0000942], 'exponent', 0.45, 'maxAngle', 15);
            names = fieldnames(defaults);
            for i = 1:numel(names)
                if ~isfield(model, names{i}) || isempty(model.(names{i}))
                    model.(names{i}) = defaults.(names{i});
                end
            end
        end

    end
end
