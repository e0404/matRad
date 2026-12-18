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
    % Spectra are stored in the machine data as plain structs (one per id
    % in machine.data.spectra, e.g. machine.data.spectra.total, see
    % fromMachine) with a field type that names the
    % subclass by its shortName and the parameters of the subclass. create()
    % turns such a struct, an EGSnrc spectrum file or a spectrum object into
    % a spectrum object, and struct() converts a spectrum back. The stored
    % parameters are the public properties of a spectrum class (assigned
    % with matRad_assignPropertiesFromStruct); constants that are not part
    % of the stored struct are protected.
    %
    % The parameters of a spectrum describe the central axis (property
    % represents 'centralAxis', default). Spectra without own off-axis data
    % can be softened off axis with the property offAxisSoftening, a struct
    % whose field type selects the model:
    %
    % - 'none': no off-axis variation (default)
    % - 'hvl': the energies of the central axis spectrum are scaled by
    %   s(theta) = (<mu(0)>/<mu(theta)>)^(1/nu) with the ratio of the mean
    %   attenuation coefficients of water given as a polynomial in theta
    %   [deg] fitted to half-value layer measurements (Fippel et al 2003,
    %   equations 15 to 21), see softeningFactor
    % - 'filter': the central axis spectrum is filtered by an effective
    %   mass thickness t(r) [g/cm^2] of material ('aluminium', default, or
    %   'tungsten'), p(E, r) = p(E, 0) exp(-mu(E) t(r)) with the mass
    %   attenuation coefficients of Ali and Rogers (2012, table 3). t is
    %   given on radial knots radius [mm] in the plane referenceDistance
    %   from the source (radius(1) = 0, massThickness(1) = 0), interpolated
    %   linearly and held constant beyond the last knot. A flattened beam
    %   softens off axis, t < 0. For Ali-Rogers spectra the 'aluminium'
    %   filter is exact, c2(r)^2 = c2^2 + t(r) [2]; for other spectra the
    %   transmission is integrated over each bin and held at its value at
    %   0.1 MeV below 0.1 MeV, since a negative thickness amplifies low
    %   energies without bound.
    %
    % Both are photon attenuation models and only available for photon
    % spectra.
    %
    % Besides the spectrum at an off-axis angle, every spectrum provides
    % its reference spectrum (getReferenceSpectrum, or getBinnedSpectrum
    % with offAxisAngle 'reference'): the fluence-weighted average over the
    % disc of radius referenceRadius in the plane referenceDistance from the
    % source, by default the central 100 cm^2 at 100 cm in which Ali and
    % Rogers scored their spectra [2]. Without off-axis variation it equals
    % the central axis spectrum. A dose engine can use the spectrum at each
    % off-axis angle or the reference spectrum for the whole field.
    %
    % If only the reference spectrum is known, set represents to
    % 'referenceAverage': the parameters then describe the reference
    % spectrum (with uniform fluence over the reference disc), which
    % getReferenceSpectrum returns as is, and the central axis spectrum is
    % derived when first needed by inverting the average of the 'filter'
    % model on a fine histogram (multiplicative fixed point iteration
    % p <- p * reference / average(p)). The inversion is available for the
    % 'filter' model only: the 'hvl' model shifts the upper end of the
    % spectrum, and off-axis tables give the central axis directly.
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
    %   component:      which particles of the beam the spectrum holds, one
    %                   of componentNames(): 'total' (default, all
    %                   particles that leave the treatment head, as needed
    %                   by single-source models such as the collapsed cone
    %                   engine), 'primary' (particles that trace back to the
    %                   target spot), 'extraFocal' (particles scattered in
    %                   the treatment head, e.g. in the flattening filter,
    %                   the primary collimator and the jaws) or
    %                   'contamination' (charged particles from the head
    %                   and the air, e.g. the contamination electrons of a
    %                   photon beam)
    %   fieldSize:      side length [mm] of the square field, in the plane
    %                   referenceDistance from the source, in which the
    %                   spectrum was determined, empty if not given. The
    %                   head scatter, and with it a 'total' spectrum,
    %                   depends on the field size.
    %
    % Radial positions (the knots of the 'filter' model and the reference
    % disc) are given in the plane referenceDistance [mm] from the source,
    % default 1000 mm, independently of the plane of the spectrum.
    %
    % References
    %   [1] Fippel et al, Med. Phys. 30, 301 (2003)
    %   [2] Ali, Rogers, Phys. Med. Biol. 57, 31 (2012)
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
        offAxisSoftening = struct('type', 'none') % off-axis softening model ('none', 'hvl' or 'filter'), see the class description
        particle = 'photon' % particle type of the spectrum, one of particleTypes()
        plane = 'unspecified' % plane in which the spectrum is defined, one of planeNames()
        planeDistance = [] % distance [mm] of the plane from the source along the central axis, empty: not given
        referenceRadius = 56.418958354775630 % radius [mm] of the reference disc, sqrt(100 cm^2 / pi)
        referenceDistance = 1000 % distance [mm] from the source of the plane of the reference disc and the radial knots
        represents = 'centralAxis' % what the parameters describe: 'centralAxis' or 'referenceAverage'
        component = 'total' % which particles the spectrum holds, one of componentNames()
        fieldSize = [] % side length [mm] of the square field of the spectrum at referenceDistance, empty: not given
    end

    properties (Access = protected)
        centralAxisCache = [] % derived central axis spectrum of a 'referenceAverage' spectrum, with the parameters it belongs to
    end

    properties (Constant, Access = protected)
        numReferenceRings = 64 % number of equal-area rings of the reference average
        maxInversionIterations = 50 % iteration limit of the central axis spectrum of a 'referenceAverage' spectrum
        inversionTolerance = 1e-9 % largest residual of the reference average, relative to its maximum
        minFilterEnergy = 0.1 % energy [MeV] below which the generic 'filter' transmission is held constant
        maxFilterPieceWidth = 0.01 % largest energy interval [MeV] with one transmission in the generic 'filter' model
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

        function set.component(this, value)
            this.component = matRad_FluenceSpectrum.checkOption(value, matRad_FluenceSpectrum.componentNames(), 'component');
        end

        function set.fieldSize(this, value)
            if ~isempty(value)
                value = matRad_FluenceSpectrum.checkPositiveScalar(value, 'fieldSize');
            end
            this.fieldSize = double(value);
        end

        function set.referenceRadius(this, value)
            this.referenceRadius = matRad_FluenceSpectrum.checkPositiveScalar(value, 'referenceRadius');
        end

        function set.referenceDistance(this, value)
            this.referenceDistance = matRad_FluenceSpectrum.checkPositiveScalar(value, 'referenceDistance');
        end

        function set.offAxisSoftening(this, value)
            this.offAxisSoftening = matRad_FluenceSpectrum.checkSofteningModel(value);
        end

        function set.represents(this, value)
            this.represents = matRad_FluenceSpectrum.checkOption(value, {'centralAxis', 'referenceAverage'}, 'represents');
        end

        function spectrum = getBinnedSpectrum(this, offAxisAngle, energyEdges)
            % Returns the binned spectrum at an off-axis angle, or the
            % reference spectrum
            %
            % call:
            %   spectrum = this.getBinnedSpectrum()
            %   spectrum = this.getBinnedSpectrum(offAxisAngle)
            %   spectrum = this.getBinnedSpectrum(offAxisAngle, energyEdges)
            %
            % input:
            %   offAxisAngle:   angle [deg] between the ray and the central
            %                   axis, or 'reference' for the reference
            %                   spectrum (see getReferenceSpectrum).
            %                   Default: 0
            %   energyEdges:    bin edges [MeV]. Default: the native binning
            %                   of the spectrum
            %
            % output:
            %   spectrum:       struct with the fields energyEdges, energy
            %                   (bin centers [MeV]), fluence (relative
            %                   fluence per bin, normalized to a sum of one),
            %                   offAxisAngle, particle, plane,
            %                   planeDistance, component and fieldSize
            matRad_cfg = MatRad_Config.instance();
            if nargin < 2 || isempty(offAxisAngle)
                offAxisAngle = 0;
            end
            if nargin < 3
                energyEdges = [];
            end
            if ischar(offAxisAngle) && strcmp(offAxisAngle, 'reference')
                spectrum = this.getReferenceSpectrum(energyEdges);
                return
            end
            if ~isnumeric(offAxisAngle) || ~isscalar(offAxisAngle) || ~isfinite(offAxisAngle) || offAxisAngle < 0
                matRad_cfg.dispError('The off-axis angle must be a non-negative scalar [deg] or ''reference''.');
            end
            energyEdges = this.checkEnergyEdges(energyEdges);
            if this.isDerivedCentralAxis()
                spectrum = this.derivedCentralAxis().getBinnedSpectrum(offAxisAngle, energyEdges);
                return
            end
            spectrum = this.binnedSpectrumStruct(energyEdges, this.binFluence(energyEdges, double(offAxisAngle)), double(offAxisAngle));
        end

        function spectrum = getReferenceSpectrum(this, energyEdges, fluenceProfile)
            % Returns the reference spectrum: the fluence-weighted average
            % of the normalized spectra over the disc of radius
            % referenceRadius in the plane referenceDistance from the source
            %
            % call:
            %   spectrum = this.getReferenceSpectrum()
            %   spectrum = this.getReferenceSpectrum(energyEdges)
            %   spectrum = this.getReferenceSpectrum(energyEdges, fluenceProfile)
            %
            % input:
            %   energyEdges:    bin edges [MeV]. Default: the native binning
            %                   of the spectrum
            %   fluenceProfile: (optional) function handle returning the
            %                   relative (planar) fluence Phi(r) at radii r
            %                   [mm] in the plane referenceDistance, e.g. an
            %                   in-air profile with horns. Default: uniform
            %
            % output:
            %   spectrum:       struct as returned by getBinnedSpectrum, with
            %                   offAxisAngle 'reference'
            %
            % The disc is divided into numReferenceRings rings of equal area,
            % each represented by the spectrum at its area midpoint.
            % Without off-axis variation the reference spectrum is the
            % central axis spectrum. A 'referenceAverage' spectrum is
            % returned as is, unless a fluence profile is given.
            matRad_cfg = MatRad_Config.instance();
            if nargin < 2
                energyEdges = [];
            end
            if nargin < 3
                fluenceProfile = [];
            end
            energyEdges = this.checkEnergyEdges(energyEdges);
            if this.isDerivedCentralAxis() && ~isempty(fluenceProfile)
                spectrum = this.derivedCentralAxis().getReferenceSpectrum(energyEdges, fluenceProfile);
                return
            end
            if ~this.hasOffAxisModel() || this.isDerivedCentralAxis()
                spectrum = this.binnedSpectrumStruct(energyEdges, this.binFluence(energyEdges, 0), 'reference');
                return
            end
            ringEdges = this.referenceRadius * sqrt((0:this.numReferenceRings) / this.numReferenceRings);
            radii = sqrt(0.5 * (ringEdges(1:end - 1).^2 + ringEdges(2:end).^2));
            if isempty(fluenceProfile)
                weights = ones(size(radii));
            elseif isa(fluenceProfile, 'function_handle')
                weights = double(fluenceProfile(radii));
            else
                matRad_cfg.dispError('The fluence profile must be a function handle of the radius [mm].');
            end
            if ~isequal(size(weights), size(radii)) || any(~isfinite(weights) | weights < 0) || ~(sum(weights) > 0)
                matRad_cfg.dispError('The fluence profile must return finite non-negative values, not all zero.');
            end
            % each ring is normalized over its full energy range, so that
            % cropping the requested bins does not change the ring weights;
            % the 'hvl' model scales the native range of the spectrum
            defaultEdges = this.defaultEnergyEdges();
            angles = atand(radii / this.referenceDistance);
            scale = ones(size(angles));
            if strcmp(this.offAxisSoftening.type, 'hvl')
                scale = this.softeningFactor(angles);
            end
            fluence = zeros(1, numel(energyEdges) - 1);
            for k = find(weights > 0)
                fullRange = [min(scale(k) * defaultEdges(1), energyEdges(1)) max(scale(k) * defaultEdges(end), energyEdges(end))];
                ringTotal = sum(this.binFluence(fullRange, angles(k)));
                if ringTotal > 0
                    fluence = fluence + weights(k) / ringTotal * max(double(this.binFluence(energyEdges, angles(k))), 0);
                end
            end
            spectrum = this.binnedSpectrumStruct(energyEdges, fluence, 'reference');
        end

        function energy = meanEnergy(this, offAxisAngle, energyEdges)
            % Fluence weighted mean energy [MeV] at an off-axis angle [deg]
            % or of the reference spectrum (offAxisAngle 'reference')
            if nargin < 2
                offAxisAngle = 0;
            end
            if nargin < 3
                energyEdges = [];
            end
            spectrum = this.getBinnedSpectrum(offAxisAngle, energyEdges);
            energy = sum(spectrum.fluence .* spectrum.energy);
        end

        function tf = hasOffAxisModel(this)
            % True if the spectrum varies with the off-axis angle (off-axis
            % softening or own off-axis data)
            tf = this.hasOffAxisTable() || ~strcmp(this.offAxisSoftening.type, 'none');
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
            % The 'filter' model does not scale energies, see
            % filterThickness.
            matRad_cfg = MatRad_Config.instance();
            model = this.offAxisSoftening;
            if strcmp(model.type, 'none')
                s = ones(size(offAxisAngle));
                return
            end
            if ~strcmp(model.type, 'hvl')
                matRad_cfg.dispError('The softening factor is defined for the ''hvl'' off-axis softening model only, not for ''%s''.', model.type);
            end
            this.checkPhotonModel();
            model = this.completeHvlSoftening(model);
            theta = min(max(offAxisAngle, 0), model.maxAngle);
            ratio = polyval(fliplr(model.coefficients), theta);
            s = ratio.^(-1 / model.exponent);
        end

        function t = filterThickness(this, offAxisAngle)
            % Effective mass thickness t [g/cm^2] of the 'filter' off-axis
            % softening model at the off-axis angle theta [deg], zero for
            % the other models
            model = this.offAxisSoftening;
            if ~strcmp(model.type, 'filter')
                t = zeros(size(offAxisAngle));
                return
            end
            this.checkPhotonModel();
            r = this.referenceDistance * tand(min(abs(offAxisAngle), 89.9));
            t = interp1(model.radius, model.massThickness, min(r, model.radius(end)), 'linear');
        end

        function writeEgsnrcSpectrum(this, fileName, offAxisAngle, energyEdges, separator)
            % Writes the binned spectrum as EGSnrc spectrum file (counts
            % per bin), e.g. as source spectrum for Monte Carlo engines
            %
            % call:
            %   this.writeEgsnrcSpectrum(fileName)
            %   this.writeEgsnrcSpectrum(fileName, offAxisAngle, energyEdges)
            %   this.writeEgsnrcSpectrum(fileName, offAxisAngle, energyEdges, separator)
            %
            % input:
            %   fileName:       file to write
            %   offAxisAngle:   off-axis angle [deg] or 'reference', see
            %                   getBinnedSpectrum. Default: 0
            %   energyEdges:    bin edges [MeV]. Default: the native binning
            %   separator:      separator of the numbers in a line. Default:
            %                   ', ' (EGSnrc); readers that accept spaces
            %                   only (e.g. ompMC) need ' '
            if nargin < 3
                offAxisAngle = 0;
            end
            if nargin < 4
                energyEdges = [];
            end
            if nargin < 5
                separator = ', ';
            end
            if ~ischar(separator) || isempty(separator) || any(~ismember(separator, ', '))
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The separator of an EGSnrc spectrum file must consist of commas and spaces.');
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
            if ischar(spectrum.offAxisAngle)
                position = sprintf('reference disc r <= %g mm at %g mm', this.referenceRadius, this.referenceDistance);
            else
                position = sprintf('%g deg off axis', spectrum.offAxisAngle);
            end
            fprintf(fid, '%s, %s (%s), plane %s, %s (matRad)\n', this.name, this.particle, this.component, plane, position);
            fprintf(fid, ['%d' separator '%.8g' separator '0\n'], numel(spectrum.fluence), spectrum.energyEdges(1));
            fprintf(fid, ['%.8g' separator '%.10g\n'], [spectrum.energyEdges(2:end); spectrum.fluence]);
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
            % default applies offAxisSoftening to the central axis
            % spectrum: 'hvl' scales the energies by the softening factor
            % s, p(E, theta) = p(E / s, 0) / s, 'filter' multiplies with the
            % transmission of the mass thickness t(theta)
            if strcmp(this.offAxisSoftening.type, 'filter')
                t = this.filterThickness(offAxisAngle);
                if t == 0
                    fluence = this.centralAxisBinFluence(energyEdges);
                else
                    fluence = this.filteredBinFluence(energyEdges, this.offAxisSoftening.material, t);
                end
                return
            end
            s = this.softeningFactor(offAxisAngle);
            fluence = this.centralAxisBinFluence(energyEdges / s);
        end

        function fluence = filteredBinFluence(this, energyEdges, material, massThickness)
            % Central axis fluence per bin filtered by massThickness
            % [g/cm^2] of material. The bins are split into pieces of at
            % most maxFilterPieceWidth, each weighted with the transmission
            % at its center; below minFilterEnergy the transmission is held
            % constant. Subclasses with an analytical filtration override
            % this.
            [pieceEdges, pieceBin] = matRad_FluenceSpectrum.subdivideBins(energyEdges, this.maxFilterPieceWidth);
            pieceCenters = max(0.5 * (pieceEdges(1:end - 1) + pieceEdges(2:end)), this.minFilterEnergy);
            transmission = exp(-matRad_FluenceSpectrum.massAttenuation(material, pieceCenters) * massThickness);
            pieceFluence = double(this.centralAxisBinFluence(pieceEdges)) .* transmission;
            fluence = accumarray(pieceBin(:), pieceFluence(:), [numel(energyEdges) - 1 1])';
        end

        function tf = hasOffAxisTable(this) %#ok<MANU>
            % True if the spectrum has own off-axis data (one entry per
            % off-axis angle); subclasses with such tables override this
            tf = false;
        end

        function tf = isDerivedCentralAxis(this)
            % True if the parameters describe the reference average and the
            % central axis spectrum has to be derived; raises an error if
            % the off-axis model cannot be inverted
            tf = strcmp(this.represents, 'referenceAverage') && this.hasOffAxisModel();
            if tf && (this.hasOffAxisTable() || ~strcmp(this.offAxisSoftening.type, 'filter'))
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError(['A ''referenceAverage'' spectrum needs the ''filter'' off-axis softening model ' ...
                                      '(or none); the ''hvl'' model and off-axis tables cannot be inverted.']);
            end
        end

        function spectrum = derivedCentralAxis(this)
            % Central axis spectrum of a 'referenceAverage' spectrum as
            % histogram, whose reference average equals the given spectrum.
            % It is cached together with the parameters it was derived from.
            parameters = struct(this);
            if ~isempty(this.centralAxisCache) && isequal(this.centralAxisCache.parameters, parameters)
                spectrum = this.centralAxisCache.spectrum;
                return
            end
            edges = matRad_FluenceSpectrum.subdivideBins(this.defaultEnergyEdges(), this.maxFilterPieceWidth);
            given = max(double(this.binFluence(edges, 0)), 0);
            given = given / sum(given);
            spectrum = matRad_FluenceSpectrumHistogram(struct('energyEdges', edges, 'fluence', given, ...
                                                              'offAxisSoftening', this.offAxisSoftening, 'particle', this.particle, ...
                                                              'plane', this.plane, 'planeDistance', this.planeDistance, ...
                                                              'referenceRadius', this.referenceRadius, ...
                                                              'referenceDistance', this.referenceDistance, ...
                                                              'component', this.component, 'fieldSize', this.fieldSize, ...
                                                              'title', sprintf('central axis of the reference %s', this.name)));
            residual = Inf;
            for iteration = 1:this.maxInversionIterations
                average = spectrum.getReferenceSpectrum(edges).fluence;
                residual = max(abs(average - given)) / max(given);
                if residual <= this.inversionTolerance
                    break
                end
                fluence = spectrum.fluence;
                valid = average > 0;
                fluence(valid) = fluence(valid) .* given(valid) ./ average(valid);
                spectrum.fluence = fluence / sum(fluence);
            end
            if residual > this.inversionTolerance
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispWarning('The central axis spectrum of the reference %s reproduces the reference to %.1e only.', ...
                                       this.name, residual);
            end
            % field assignment: struct() with a spectrum object argument
            % would call the struct overload of this class
            cache.parameters = parameters;
            cache.spectrum = spectrum;
            this.centralAxisCache = cache;
        end

        function checkPhotonModel(this)
            % Raises an error if an attenuation based softening model is
            % used for a spectrum of other particles than photons
            if ~strcmp(this.particle, 'photon')
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The ''%s'' off-axis softening model applies to photon spectra only, not to %s spectra.', ...
                                     this.offAxisSoftening.type, this.particle);
            end
        end

        function energyEdges = checkEnergyEdges(this, energyEdges)
            % Returns the requested bin edges as row vector, or the default
            % edges if empty
            if isempty(energyEdges)
                energyEdges = this.defaultEnergyEdges();
            end
            energyEdges = double(energyEdges(:)');
            if numel(energyEdges) < 2 || any(diff(energyEdges) <= 0) || energyEdges(1) < 0
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('Energy bin edges must be non-negative and strictly increasing.');
            end
        end

        function spectrum = binnedSpectrumStruct(this, energyEdges, fluence, offAxisAngle)
            % Normalizes the fluence and assembles the spectrum struct
            fluence = max(double(fluence(:)'), 0);
            if ~(sum(fluence) > 0)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The %s spectrum has no fluence within %g to %g MeV.', this.name, energyEdges(1), energyEdges(end));
            end
            spectrum = struct('energyEdges', energyEdges, 'energy', this.binCenters(energyEdges), ...
                              'fluence', fluence / sum(fluence), 'offAxisAngle', offAxisAngle, ...
                              'particle', this.particle, 'plane', this.plane, 'planeDistance', this.planeDistance, ...
                              'component', this.component, 'fieldSize', this.fieldSize);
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

        function names = componentNames()
            % Components of the beam a spectrum can hold, see the class
            % description
            names = {'total', 'primary', 'extraFocal', 'contamination'};
        end

        function [spectrum, msg] = fromMachine(machine, id)
            % Returns the spectrum stored under an id in the machine data
            %
            % call:
            %   [spectrum, msg] = matRad_FluenceSpectrum.fromMachine(machine)
            %   [spectrum, msg] = matRad_FluenceSpectrum.fromMachine(machine, id)
            %
            % input:
            %   machine:    matRad machine struct
            %   id:         name of the spectrum in machine.data.spectra.
            %               Default: 'total'
            %
            % output:
            %   spectrum:   spectrum object, empty if the machine holds no
            %               such spectrum
            %   msg:        reason for an empty spectrum, or a note on the
            %               spectrum used
            %
            % The spectra of a machine are stored once in
            % machine.data.spectra.<id> (e.g. total, primary, extraFocal,
            % electronContamination) and referenced by the source models.
            % The id 'total' falls back to machine.data.energySpectrum and,
            % for photon machines without spectrum, to the generic
            % Ali-Rogers spectrum of the nominal energy machine.data.energy
            % (4 to 25 MV) with or without flattening filter
            % (machine.data.hasFlatteningFilter, default true), see
            % matRad_PhotonSpectrumAliRogers.fromNominalEnergy.
            if nargin < 2
                id = 'total';
            end
            spectrum = [];
            msg = '';
            data = struct();
            if isstruct(machine) && isfield(machine, 'data') && isstruct(machine.data) && isscalar(machine.data)
                data = machine.data;
            end
            if isfield(data, 'spectra') && isstruct(data.spectra) && isfield(data.spectra, id)
                spectrum = matRad_FluenceSpectrum.create(data.spectra.(id));
                return
            end
            if ~strcmp(id, 'total')
                msg = sprintf('The machine contains no spectrum ''%s'' in machine.data.spectra.', id);
                return
            end
            if isfield(data, 'energySpectrum')
                spectrum = matRad_FluenceSpectrum.create(data.energySpectrum);
                return
            end
            isPhoton = isfield(machine, 'meta') && isfield(machine.meta, 'radiationMode') && strcmp(machine.meta.radiationMode, 'photons');
            if ~isPhoton || ~isfield(data, 'energy')
                msg = 'The machine contains no spectrum ''total'' in machine.data.spectra.';
                return
            end
            hasFlatteningFilter = matRad_getFieldOrDefault(data, 'hasFlatteningFilter', true);
            try
                spectrum = matRad_PhotonSpectrumAliRogers.fromNominalEnergy(data.energy, hasFlatteningFilter);
                filterNames = {'flattening filter free', 'flattened'};
                msg = sprintf('The machine contains no energy spectrum, the generic %g MV %s spectrum of Ali and Rogers is used.', ...
                              data.energy, filterNames{1 + logical(hasFlatteningFilter)});
            catch err
                msg = err.message;
            end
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

        function [pieceEdges, pieceBin] = subdivideBins(energyEdges, maxWidth)
            % Splits each bin into equal pieces of at most maxWidth [MeV];
            % pieceBin is the bin index of each piece
            numPieces = max(1, ceil(diff(energyEdges) / maxWidth));
            pieceBin = repelem(1:numel(numPieces), numPieces);
            pieceNumber = (1:sum(numPieces)) - repelem(cumsum(numPieces) - numPieces, numPieces);
            pieceWidth = diff(energyEdges) ./ numPieces;
            pieceEdges = [energyEdges(pieceBin) + (pieceNumber - 1) .* pieceWidth(pieceBin) energyEdges(end)];
        end

        function value = checkPositiveScalar(value, propertyName)
            % Returns value as double if it is a positive finite scalar,
            % else raises an error naming the property
            if ~(isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value) && value > 0)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The spectrum %s must be a positive distance [mm].', propertyName);
            end
            value = double(value);
        end

        function model = checkSofteningModel(model)
            % Checks an off-axis softening model (see the class
            % description); empty gives type 'none', a 'filter' model
            % without material uses 'aluminium'
            matRad_cfg = MatRad_Config.instance();
            if isempty(model)
                model = struct('type', 'none');
            end
            if ~isstruct(model) || ~isscalar(model) || ~isfield(model, 'type')
                matRad_cfg.dispError('The off-axis softening model must be a struct with the field type.');
            end
            model.type = matRad_FluenceSpectrum.checkOption(model.type, {'none', 'hvl', 'filter'}, 'offAxisSoftening type');
            if ~strcmp(model.type, 'filter')
                return
            end
            if ~isfield(model, 'material') || isempty(model.material)
                model.material = 'aluminium';
            end
            model.material = matRad_FluenceSpectrum.checkOption(model.material, {'aluminium', 'tungsten'}, 'offAxisSoftening material');
            if ~isfield(model, 'radius') || ~isfield(model, 'massThickness')
                matRad_cfg.dispError('The ''filter'' off-axis softening model needs the fields radius [mm] and massThickness [g/cm^2].');
            end
            radius = double(model.radius(:)');
            massThickness = double(model.massThickness(:)');
            valid = isnumeric(model.radius) && isnumeric(model.massThickness) && numel(radius) >= 2 && ...
                numel(massThickness) == numel(radius) && all(isfinite([radius massThickness])) && ...
                radius(1) == 0 && all(diff(radius) > 0) && massThickness(1) == 0;
            if ~valid
                matRad_cfg.dispError(['The ''filter'' off-axis softening model needs at least two increasing radii [mm] starting at 0 ' ...
                                      'and one finite mass thickness [g/cm^2] per radius, zero on the central axis.']);
            end
            model.radius = radius;
            model.massThickness = massThickness;
        end

        function mu = massAttenuation(material, energy)
            % Mass attenuation coefficient [cm^2/g] of 'aluminium' (1.56 keV
            % to 30 MeV) or 'tungsten' (69.5 keV to 30 MeV) at the photon
            % energies [MeV], parameterizations of Ali and Rogers (2012,
            % table 3), or of 'water' (NIST XCOM, total attenuation with
            % coherent scattering, 0.1 to 30 MeV, interpolated log-log)
            switch material
                case 'water'
                    tableEnergy = [0.1 0.15 0.2 0.3 0.4 0.5 0.6 0.8 1 1.25 1.5 2 3 4 5 6 8 10 15 20 30];
                    tableMu = [0.1707 0.1505 0.137 0.1186 0.1061 0.09687 0.08956 0.07865 0.07072 0.06323 0.05754 0.04942 ...
                               0.03969 0.03403 0.03031 0.0277 0.02429 0.02219 0.01941 0.01813 0.0171];
                    mu = exp(interp1(log(tableEnergy), log(tableMu), log(energy), 'linear', 'extrap'));
                case 'aluminium'
                    a = [6.107e-2 1.694e-2 -2.390e-3 3.116e-4 5.286e-4 2.507e-5];
                    b = [1 7.769e-1 2.434e-1 3.838e-2 3.042e-3 9.686e-5];
                    x = log(energy);
                    mu = polyval(fliplr(a), x) ./ polyval(fliplr(b), x);
                case 'tungsten'
                    a = [6.575 -3.623e1 -1.578];
                    b = [1 9.667 7.132e-1 -3.778e-4];
                    mu = exp(polyval(fliplr(a), energy) ./ polyval(fliplr(b), energy));
                otherwise
                    matRad_cfg = MatRad_Config.instance();
                    matRad_cfg.dispError('No mass attenuation coefficients for ''%s'', use ''aluminium'', ''tungsten'' or ''water''.', material);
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
