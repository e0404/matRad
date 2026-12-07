classdef (Abstract) matRad_PhotonSpectrum < handle
    % matRad_PhotonSpectrum: abstract base class of photon energy spectra
    %
    % A photon spectrum provides the relative photon fluence per energy bin,
    % optionally depending on the off-axis angle theta between a ray and the
    % central axis of the beam (off-axis softening). Subclasses implement
    % tabulated histograms (matRad_PhotonSpectrumHistogram) and analytical
    % parameterizations (matRad_PhotonSpectrumFippel,
    % matRad_PhotonSpectrumAliRogers).
    %
    % Spectra are stored in the machine data as plain structs
    % (machine.data.energySpectrum) with a field type that names the
    % subclass by its shortName and the parameters of the subclass. create()
    % turns such a struct, an EGSnrc spectrum file or a spectrum object into
    % a spectrum object, and toStruct() converts a spectrum back.
    %
    % Spectra without own off-axis data can be softened off axis with the
    % property offAxisSoftening: with type 'hvl', the energies of the central
    % axis spectrum are scaled by s(theta) = (<mu(0)>/<mu(theta)>)^(1/nu)
    % with the ratio of the mean attenuation coefficients of water given as
    % a polynomial in theta [deg] fitted to half-value layer measurements
    % (Fippel et al 2003, equations 15 to 21).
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
        parameterNames % names of the properties stored by toStruct and assigned by create
    end

    properties
        offAxisSoftening = struct('type', 'none') % off-axis softening model, see softeningFactor
    end

    % Octave cannot parse abstract method declarations outside of @-folders,
    % so the abstract methods are implemented here and throw an error
    methods (Access = protected) % (Abstract)

        function fluence = centralAxisBinFluence(this, energyEdges) %#ok<STOUT,INUSD>
            % Unnormalized photon fluence per bin on the central axis
            throw(MException('MATLAB:class:AbstractMember', 'centralAxisBinFluence of %s needs to be implemented.', class(this)));
        end

        function energyEdges = defaultEnergyEdges(this) %#ok<STOUT>
            % Energy bin edges [MeV] used if no edges are requested
            throw(MException('MATLAB:class:AbstractMember', 'defaultEnergyEdges of %s needs to be implemented.', class(this)));
        end

    end

    methods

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
            %                   (bin centers [MeV]), fluence (relative photon
            %                   fluence per bin, normalized to a sum of one)
            %                   and offAxisAngle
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
                              'fluence', fluence / sum(fluence), 'offAxisAngle', offAxisAngle);
        end

        function energy = meanEnergy(this, offAxisAngle, energyEdges)
            % Photon fluence weighted mean energy [MeV] at an off-axis angle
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
            fprintf(fid, '%s, %g deg off axis (matRad)\n', this.name, offAxisAngle);
            fprintf(fid, '%d, %.8g, 0\n', numel(spectrum.fluence), spectrum.energyEdges(1));
            fprintf(fid, '%.8g, %.10g\n', [spectrum.energyEdges(2:end); spectrum.fluence]);
        end

        function s = toStruct(this)
            % Converts the spectrum to a plain struct, e.g. for
            % machine.data.energySpectrum
            s = struct('type', this.shortName);
            names = this.parameterNames;
            for i = 1:numel(names)
                s.(names{i}) = this.(names{i});
            end
            s.offAxisSoftening = this.offAxisSoftening;
        end

    end

    methods (Access = protected)

        function fluence = binFluence(this, energyEdges, offAxisAngle)
            % Unnormalized photon fluence per bin at an off-axis angle. The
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
            % Assigns the parameters of a struct to the properties listed in
            % parameterNames and offAxisSoftening; type is ignored
            matRad_cfg = MatRad_Config.instance();
            fields = fieldnames(parameters);
            for i = 1:numel(fields)
                field = fields{i};
                if strcmp(field, 'type')
                    continue
                elseif any(strcmp(field, [this.parameterNames {'offAxisSoftening'}]))
                    this.(field) = parameters.(field);
                else
                    matRad_cfg.dispWarning('Unknown parameter ''%s'' of the %s spectrum ignored.', field, this.name);
                end
            end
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

        function spectrum = create(input)
            % Creates a spectrum object
            %
            % call:
            %   spectrum = matRad_PhotonSpectrum.create(input)
            %
            % input:
            %   input:  spectrum object (returned as is), EGSnrc spectrum
            %           file (histogram), struct with a field type naming
            %           the spectrum class by its shortName and its
            %           parameters, or struct without type with the fields
            %           energy (bin centers [MeV]) or energyEdges and
            %           fluence (histogram)
            matRad_cfg = MatRad_Config.instance();
            if isa(input, 'matRad_PhotonSpectrum')
                spectrum = input;
            elseif ischar(input)
                spectrum = matRad_PhotonSpectrumHistogram(input);
            elseif isstruct(input) && isscalar(input) && ~isfield(input, 'type')
                spectrum = matRad_PhotonSpectrumHistogram(input);
            elseif isstruct(input) && isscalar(input)
                classList = matRad_PhotonSpectrum.getAvailableSpectra();
                ix = find(strcmp({classList.shortName}, input.type), 1);
                if isempty(ix)
                    matRad_cfg.dispError('Unknown photon spectrum type ''%s''. Available: %s.', input.type, ...
                                         strjoin({classList.shortName}, ', '));
                end
                spectrum = classList(ix).handle(input);
            else
                matRad_cfg.dispError('A photon spectrum must be given as spectrum object, struct or EGSnrc spectrum file.');
            end
        end

        function classList = getAvailableSpectra()
            % Lists the available spectrum classes (shortName, name,
            % className, handle)
            persistent cachedClassList
            if isempty(cachedClassList)
                metaClasses = matRad_findSubclasses('matRad_PhotonSpectrum', 'folders', {fileparts(mfilename('fullpath'))}, ...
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
