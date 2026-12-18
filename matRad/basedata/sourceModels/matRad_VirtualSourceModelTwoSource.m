classdef matRad_VirtualSourceModelTwoSource < matRad_VirtualSourceModel
    % matRad_VirtualSourceModelTwoSource: photon model of several Gaussian sources
    %
    % The photons leave the head from a list of Gaussian photon sources,
    % usually two: the focal spot in the target plane (primary) and an
    % extra-focal source at the lower face of the flattening filter that
    % holds the photons scattered in the head. The geometry follows Fippel
    % et al [1]; the source models of AAA and Acuros XB [2] share it and
    % are converted into this form. Every source has its own spectrum: the
    % primary spectrum softens off axis (its offAxisSoftening, see
    % matRad_FluenceSpectrum), the extra-focal one does not.
    %
    % The photon fluence (planar density) of source c at a point P at the
    % distance z_P from the target is (Fippel's Eq. 5)::
    %
    %   phi_c(P) = w_c * M_c(P) * F_c(P) / (z_P - z_c)^2
    %
    % with the plane z_c and the weight w_c of the source, the mass M_c(P)
    % of its normalized Gaussian that P sees through the open collimators
    % (getVisibleSourceMass) and its intensity profile F_c at the
    % isocenter radius r_P * SAD / z_P of the ray from the target through P
    % (getSourceIntensity). The model therefore computes the head scatter
    % factor itself; it needs no output correction.
    %
    % Parameters (machine.data.sourceModels.twoSource):
    %
    % - photonSources: struct array, one entry per photon source, with the
    %   fields name ('primary', 'extraFocal' or another label; one source
    %   must be the primary), planeDistance (plane [mm] of the source from
    %   the target), fwhm (FWHM [mm] of the Gaussian source in its plane:
    %   0 for a point, a scalar for a round, [x y] for an elliptical
    %   source), weight (relative to the primary, whose weight is 1),
    %   spectrum (id of the photon spectrum in machine.data.spectra, or a
    %   spectrum struct or object; only the spectrum of the primary may
    %   vary off axis) and intensity (empty for F = 1, or a profile, see
    %   below)
    % - electronContamination: empty or a particle source with the fields
    %   type ('particleSource'), spectrum (id of the electron spectrum),
    %   particleRatio (electrons per photon on the central axis in air at
    %   referenceDistance [mm] in a square field of side fieldSize [mm])
    %   and parts (struct array of lateral parts with the fields form,
    %   planeDistance, shape, radius, fwhm, aim, aimFWHM and weight; a part
    %   of form 'source' is a disc (shape 'disc', radius [mm]) or Gaussian
    %   (shape 'gaussian', fwhm [mm]) in its plane, aimed at a Gaussian of
    %   aim points in the target plane (aim 'target', aimFWHM [mm]) or
    %   evenly over the open field (aim 'openField'); a part of form
    %   'apertureConvolution' is the field shape at the isocenter convolved
    %   with a Gaussian of fwhm [mm] there; the weights of the parts are
    %   relative)
    % - outputCorrection: empty or a struct with the fields fieldSize
    %   (square field sides [mm] at the isocenter) and factor, or jawX,
    %   jawY (jaw openings [mm] at the isocenter) and factor (numel(jawX) x
    %   numel(jawY)); the measured output factor divided by the one of the
    %   model. For an axis without jaws (e.g. x of the 160 MLC) the opening
    %   is the field width that the MLC sets along it.
    % - provenance: where the parameters come from. An intensity profile is
    %   only valid together with the spectrum (and its off-axis softening)
    %   it was fitted with.
    %
    % An intensity profile is a struct with the field form and either
    %
    % - form 'table': radius (radii [mm] at the isocenter, increasing from
    %   0) and value (F at radius, 1 on the central axis), linear between
    %   the nodes, or
    % - form 'horn': coefficients h_0 ... h_n-1 and cutoffRadius R [mm] of
    %   Fippel's horn F(r) = 1 + rho^2 * sum h_k rho^k with rho = r /
    %   100 mm,
    %
    % and optionally fittedRadius (provenance only). Beyond its end (the
    % last radius or R) a profile continues in a straight line with its
    % end slope until it reaches zero; F is never negative. A profile that
    % does not end at zero must therefore fall at its end.
    %
    % Dose engines that transport a single source use the primary source
    % through the methods of matRad_VirtualSourceModel (getFluence,
    % getSpectrum, getEdgePenumbraFWHM, ...); getPhotonFluence and
    % getSourceSpectrum give every source. A two-source model cannot be
    % inferred from pencil beam data, so a machine without
    % machine.data.sourceModels.twoSource has none.
    %
    % References
    %   [1] Fippel et al, Med. Phys. 30, 301 (2003)
    %   [2] Tillikainen et al, Phys. Med. Biol. 52, 1441 (2007)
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
        shortName = 'twoSource' % identifier of the model type
        name = 'two-source photon model' % user readable name
        possibleRadiationModes = {'photons'} % radiation modes the model can describe
    end

    properties
        photonSources = [] % struct array of the photon sources (see the class description)
        electronContamination = [] % particle source of the contamination electrons (see the class description), empty: none
        outputCorrection = [] % measured / model output factor (see the class description), empty: none
    end

    properties (SetAccess = protected)
        spectrumModels = {} % photon spectrum object per source, resolved by bindToMachine, empty if the machine holds none
        spectrumMessages = {} % note per source on the spectrum resolved by bindToMachine, or why there is none
        electronSpectrumModel = [] % electron spectrum object of the contamination, resolved by bindToMachine, empty if none
        electronSpectrumMessage = '' % why the electron spectrum of the contamination could not be resolved
        sourceAxisDistance = [] % source to axis distance [mm] of the machine, set by bindToMachine
    end

    properties (Constant, Access = protected)
        sourceFields = {'name', 'planeDistance', 'fwhm', 'weight', 'spectrum', 'intensity'} % fields of a photon source
        intensityFields = {'form', 'radius', 'value', 'coefficients', 'cutoffRadius', 'fittedRadius'} % fields of an intensity profile
        partFields = {'form', 'planeDistance', 'shape', 'radius', 'fwhm', 'aim', 'aimFWHM', 'weight'} % fields of an electron part
        hornRadius = 100 % radius [mm] that normalizes the radius of the horn
        intensityAxisTolerance = 1e-6 % allowed deviation of an intensity table from 1 on the central axis
    end

    methods

        function this = matRad_VirtualSourceModelTwoSource(parameters)
            % Constructor, see class description
            %
            % call:
            %   model = matRad_VirtualSourceModelTwoSource()
            %   model = matRad_VirtualSourceModelTwoSource(parameters)
            %
            % input:
            %   parameters: struct with the parameters of the model
            if nargin < 1
                parameters = struct();
            end
            this.assignParameters(parameters);
            validate(this);
        end

        function ix = getPrimarySourceIndex(this)
            % Index of the primary source in photonSources
            ix = find(strcmp({this.photonSources.name}, 'primary'), 1);
        end

        function spectrum = getSourceSpectrum(this, index)
            % Photon spectrum object of the photon source index; raises an
            % error with the reason if the machine holds no such spectrum
            checkBound(this);
            index = checkSourceIndex(this, index);
            if isempty(this.spectrumModels{index})
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The %s source of the %s has no photon spectrum: %s', this.photonSources(index).name, this.name, ...
                                     this.spectrumMessages{index});
            end
            spectrum = this.spectrumModels{index};
        end

        function spectrum = getSpectrum(this)
            % Photon spectrum object of the primary source
            spectrum = this.getSourceSpectrum(this.getPrimarySourceIndex());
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
            % Binned spectrum of the primary photons at the off-axis angle
            % [deg] or the reference spectrum (offAxisAngle 'reference'), see
            % matRad_FluenceSpectrum.getBinnedSpectrum
            if nargin < 2 || isempty(offAxisAngle)
                offAxisAngle = 0;
            end
            if nargin < 3
                energyEdges = [];
            end
            spectrum = this.getSpectrum().getBinnedSpectrum(offAxisAngle, energyEdges);
        end

        function fwhm = getEdgePenumbraFWHM(this, collimatorPlanes, distance)
            % Geometric penumbra FWHM [mm], [x y], of a collimator edge in
            % the plane at distance [mm] from the target: the primary source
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
            % A thick edge gives the mean of the magnifications of its top
            % and bottom plane, as for matRad_VirtualSourceModelTacke.
            checkBound(this);
            collimatorPlanes = matRad_VirtualSourceModel.checkCollimatorPlanes(collimatorPlanes);
            distance = matRad_VirtualSourceModel.checkDistance(distance, 'distance', false);
            primary = this.photonSources(this.getPrimarySourceIndex());
            if any(collimatorPlanes <= primary.planeDistance)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The collimator planes of the %s must lie below its primary source.', this.name);
            end
            magnification = abs(distance - collimatorPlanes) ./ (collimatorPlanes - primary.planeDistance);
            fwhm = primary.fwhm * mean(magnification);
        end

        function fwhm = getSourceFWHM(this)
            % FWHM [mm], [x y], of the primary source
            checkBound(this);
            fwhm = this.photonSources(this.getPrimarySourceIndex()).fwhm;
        end

        function phi = getFluence(this, x, y, distance)
            % Relative planar photon density of the primary source in an
            % open field at the points (x, y) [mm] of the plane at distance
            % [mm] from the target: its intensity profile at the isocenter
            % radius of the points (1 on the central axis)
            phi = this.getPhotonFluence(x, y, distance, [], this.getPrimarySourceIndex());
            phi = reshape(phi, size(x));
        end

        function profile = getFluenceProfile(this, distance, spacing)
            % Radial profile [r, value] of the relative photon fluence of
            % the primary source in the plane at distance [mm] from the
            % target (see getFluence): the projected nodes of its intensity
            % table and radii spacing [mm] apart, up to where it is zero
            checkBound(this);
            distance = matRad_VirtualSourceModel.checkDistance(distance, 'distance', false);
            spacing = matRad_VirtualSourceModel.checkDistance(spacing, 'spacing', false);
            intensity = this.photonSources(this.getPrimarySourceIndex()).intensity;
            if isempty(intensity)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The primary source of the %s has no intensity profile, so its fluence has no radial extent.', this.name);
            end
            scale = distance / this.sourceAxisDistance;
            [~, ~, ~, zeroRadius] = matRad_VirtualSourceModelTwoSource.intensityEnd(intensity);
            radii = 0:spacing:zeroRadius * scale;
            if strcmp(intensity.form, 'table')
                radii = [radii intensity.radius * scale];
            end
            radii = unique([radii zeroRadius * scale]);
            profile = [radii(:) this.getFluence(radii(:), zeros(numel(radii), 1), distance)];
        end

        function intensity = getSourceIntensity(this, index, isocenterRadius)
            % Intensity profile F of the photon source index at the radii
            % [mm] at the isocenter (1 if the source has no profile), see
            % the class description
            index = checkSourceIndex(this, index);
            intensity = matRad_VirtualSourceModelTwoSource.evaluateIntensity(this.photonSources(index).intensity, isocenterRadius);
        end

        function mass = getVisibleSourceMass(this, index, x, y, distance, apertures)
            % Mass of the normalized Gaussian of the photon source index
            % that the points (x, y) [mm] of the plane at distance [mm] from
            % the target see through the collimator openings
            %
            % call:
            %   mass = this.getVisibleSourceMass(index, x, y, distance, apertures)
            %
            % input:
            %   index:      index of the source in photonSources
            %   x, y:       coordinates [mm] in the plane, beam's eye view
            %   distance:   distance [mm] of the plane from the target
            %   apertures:  openings of the collimators, see
            %               matRad_VirtualSourceModel.rectangularFieldApertures;
            %               empty for an open beam (mass 1)
            %
            % A ray from the source point s to P crosses a collimator plane
            % z_k at s + (x_P - s) q_k with q_k = (z_k - z_c) / (z_P - z_c);
            % it passes if this lies in the opening [a1 a2] there. The
            % visible source points are intersected over every face that
            % bounds an axis; the mass is the product over x and y.
            checkBound(this);
            index = checkSourceIndex(this, index);
            distance = checkFluenceDistance(this, distance, x, y);
            source = this.photonSources(index);
            sigma = source.fwhm / sqrt(8 * log(2)) .* [1 1];
            if nargin < 6
                apertures = [];
            end
            mass = matRad_VirtualSourceModelTwoSource.axisMass(double(x), distance, source.planeDistance, sigma(1), apertures, 'x', ...
                                                               this.sourceAxisDistance) .* ...
                matRad_VirtualSourceModelTwoSource.axisMass(double(y), distance, source.planeDistance, sigma(2), apertures, 'y', ...
                                                            this.sourceAxisDistance);
        end

        function phi = getPhotonFluence(this, x, y, distance, apertures, index)
            % Photon fluence (planar density) of the photon sources at the
            % points (x, y) [mm] of the plane at distance [mm] from the
            % target, relative to the one of the primary source on the
            % central axis of an open beam
            %
            % call:
            %   phi = this.getPhotonFluence(x, y, distance)
            %   phi = this.getPhotonFluence(x, y, distance, apertures)
            %   phi = this.getPhotonFluence(x, y, distance, apertures, index)
            %
            % input:
            %   x, y:       coordinates [mm] in the plane, beam's eye view
            %   distance:   distance [mm] of the plane from the target
            %   apertures:  (optional) openings of the collimators, see
            %               matRad_VirtualSourceModel.rectangularFieldApertures;
            %               empty for an open beam
            %   index:      (optional) indices of the sources, default all
            %
            % output:
            %   phi:        numel(x) x numel(index) matrix of w_c * M_c * F_c
            %               * (z_P / (z_P - z_c))^2, see the class
            %               description; the sum over the columns is the
            %               total photon fluence
            checkBound(this);
            if nargin < 5
                apertures = [];
            end
            if nargin < 6
                index = 1:numel(this.photonSources);
            end
            distance = checkFluenceDistance(this, distance, x, y);
            isocenterRadius = sqrt(double(x(:)).^2 + double(y(:)).^2) * this.sourceAxisDistance / distance;
            phi = zeros(numel(x), numel(index));
            for i = 1:numel(index)
                source = this.photonSources(checkSourceIndex(this, index(i)));
                phi(:, i) = source.weight * (distance / (distance - source.planeDistance))^2 * ...
                    this.getVisibleSourceMass(index(i), x(:), y(:), distance, apertures) .* this.getSourceIntensity(index(i), isocenterRadius);
            end
        end

        function factor = getOutputCorrection(this, jawX, jawY)
            % Output correction factor (measured / model output factor),
            % interpolated linearly and held constant outside the table; 1
            % if the model has no output correction
            %
            % call:
            %   factor = this.getOutputCorrection(fieldSize)
            %   factor = this.getOutputCorrection(jawX, jawY)
            %
            % input:
            %   fieldSize:  side [mm] of square fields at the isocenter
            %   jawX, jawY: jaw openings [mm] at the isocenter (a table over
            %               field sizes uses their equivalent square)
            if nargin < 3
                jawY = jawX;
            end
            factor = ones(size(jawX));
            table = this.outputCorrection;
            if isempty(table)
                return
            end
            if isfield(table, 'fieldSize')
                sides = 2 * double(jawX) .* double(jawY) ./ (double(jawX) + double(jawY));
                factor = matRad_VirtualSourceModelTwoSource.clampedInterp(table.fieldSize, table.factor, sides);
            else
                x = min(max(double(jawX), table.jawX(1)), table.jawX(end));
                y = min(max(double(jawY), table.jawY(1)), table.jawY(end));
                factor = matRad_VirtualSourceModelTwoSource.interpTable(table.jawX, table.jawY, table.factor, x, y);
            end
        end

    end

    methods (Access = protected)

        function msg = completeFromMachine(this, machine)
            % Resolves the spectrum ids and takes the source to axis
            % distance of the machine; the model itself cannot be inferred
            matRad_cfg = MatRad_Config.instance();
            if isempty(this.photonSources)
                matRad_cfg.dispError(['The %s cannot be inferred from pencil beam data, which hold no extra-focal source; the machine ' ...
                                      'needs machine.data.sourceModels.twoSource.'], this.name);
            end
            SAD = matRad_getFieldOrDefault(machine.meta, 'SAD', []);
            if isempty(SAD)
                matRad_cfg.dispError('The %s needs the source to axis distance machine.meta.SAD.', this.name);
            end
            this.sourceAxisDistance = double(SAD);
            if any([this.photonSources.planeDistance] >= this.sourceAxisDistance)
                matRad_cfg.dispError('The photon sources of the %s must lie above the isocenter.', this.name);
            end
            notes = {};
            nSources = numel(this.photonSources);
            this.spectrumModels = cell(1, nSources);
            this.spectrumMessages = repmat({''}, 1, nSources);
            for i = 1:nSources
                [this.spectrumModels{i}, this.spectrumMessages{i}] = resolveSourceSpectrum(this, i, machine);
                if ~isempty(this.spectrumModels{i}) && ~isempty(this.spectrumMessages{i})
                    notes{end + 1} = this.spectrumMessages{i}; %#ok<AGROW>
                end
            end
            this.electronSpectrumModel = [];
            if ~isempty(this.electronContamination)
                [this.electronSpectrumModel, this.electronSpectrumMessage] = ...
                    matRad_VirtualSourceModelTwoSource.resolveSpectrum(this.electronContamination.spectrum, machine);
                if ~isempty(this.electronSpectrumModel) && ~strcmp(this.electronSpectrumModel.particle, 'electron')
                    matRad_cfg.dispError('The electron contamination of the %s needs an electron spectrum, not a %s spectrum.', this.name, ...
                                         this.electronSpectrumModel.particle);
                end
            end
            msg = strjoin(notes, ' ');
        end

    end

    methods (Static)

        function value = evaluateIntensity(intensity, isocenterRadius)
            % Intensity profile F at the radii [mm] at the isocenter, see
            % the class description; 1 for an empty profile
            %
            % call:
            %   value = matRad_VirtualSourceModelTwoSource.evaluateIntensity(intensity, isocenterRadius)
            r = abs(double(isocenterRadius));
            if isempty(intensity)
                value = ones(size(r));
                return
            end
            [endRadius, endValue, endSlope] = matRad_VirtualSourceModelTwoSource.intensityEnd(intensity);
            value = zeros(size(r));
            inside = r <= endRadius;
            if strcmp(intensity.form, 'table')
                value(inside) = interp1(intensity.radius, intensity.value, r(inside), 'linear');
            else
                rho = r(inside) / matRad_VirtualSourceModelTwoSource.hornRadius;
                value(inside) = 1 + rho.^2 .* polyval(fliplr(intensity.coefficients), rho);
            end
            if endValue > 0
                value(~inside) = endValue + endSlope * (r(~inside) - endRadius);
            end
            value = max(value, 0);
        end

    end

    methods (Static, Access = protected)

        function [endRadius, endValue, endSlope, zeroRadius] = intensityEnd(intensity)
            % End radius [mm] of an intensity profile, its value and slope
            % [1/mm] there and the radius [mm] where its continuation
            % reaches zero
            if strcmp(intensity.form, 'table')
                endRadius = intensity.radius(end);
                endValue = intensity.value(end);
                endSlope = (intensity.value(end) - intensity.value(end - 1)) / (intensity.radius(end) - intensity.radius(end - 1));
            else
                h = intensity.coefficients;
                endRadius = intensity.cutoffRadius;
                rho = endRadius / matRad_VirtualSourceModelTwoSource.hornRadius;
                k = 0:numel(h) - 1;
                endValue = 1 + rho^2 * sum(h .* rho.^k);
                endSlope = sum((k + 2) .* h .* rho.^(k + 1)) / matRad_VirtualSourceModelTwoSource.hornRadius;
            end
            zeroRadius = endRadius;
            if endValue > 0
                zeroRadius = endRadius - endValue / endSlope;
            end
        end

        function mass = axisMass(coordinate, distance, sourcePlane, sigma, apertures, axisName, SAD)
            % Visible mass of a 1D Gaussian source along one axis, see
            % getVisibleSourceMass
            lower = -inf(size(coordinate));
            upper = inf(size(coordinate));
            for i = 1:numel(apertures)
                opening = apertures(i).(axisName);
                if isempty(opening)
                    continue
                end
                for plane = unique(apertures(i).planes)
                    if plane <= sourcePlane || plane >= distance
                        continue
                    end
                    q = (plane - sourcePlane) / (distance - sourcePlane);
                    edges = opening * plane / SAD;
                    lower = max(lower, (edges(1) - q * coordinate) / (1 - q));
                    upper = min(upper, (edges(2) - q * coordinate) / (1 - q));
                end
            end
            if sigma > 0
                mass = (erfc(-upper / (sqrt(2) * sigma)) - erfc(-lower / (sqrt(2) * sigma))) / 2;
            else
                mass = ((upper > 0) + (upper == 0) / 2) - ((lower > 0) + (lower == 0) / 2);
            end
            mass = max(mass, 0);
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

        function value = clampedInterp(knots, values, points)
            % Linear interpolation held constant outside the knots
            if isscalar(knots)
                value = values * ones(size(points));
                return
            end
            value = interp1(knots, values, min(max(points, knots(1)), knots(end)), 'linear');
        end

        function value = interpTable(jawX, jawY, factor, x, y)
            % Bilinear interpolation in a table factor(jawX, jawY), also
            % with a single jaw opening along an axis
            value = zeros(size(x));
            for i = 1:numel(x)
                alongY = zeros(numel(jawX), 1);
                for j = 1:numel(jawX)
                    alongY(j) = matRad_VirtualSourceModelTwoSource.clampedInterp(jawY, factor(j, :), y(i));
                end
                value(i) = matRad_VirtualSourceModelTwoSource.clampedInterp(jawX, alongY', x(i));
            end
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

    end

    % private methods are called with function syntax: Octave denies
    % this.method() for them once the class was loaded by meta.class.fromName
    % (matRad_findSubclasses)
    methods (Access = private)

        function [spectrum, msg] = resolveSourceSpectrum(this, index, machine)
            % Resolves the spectrum of a photon source; a missing spectrum
            % is reported by getSourceSpectrum
            matRad_cfg = MatRad_Config.instance();
            source = this.photonSources(index);
            [spectrum, msg] = matRad_VirtualSourceModelTwoSource.resolveSpectrum(source.spectrum, machine);
            if isempty(spectrum)
                return
            end
            if ~strcmp(spectrum.particle, 'photon') || strcmp(spectrum.component, 'contamination')
                matRad_cfg.dispError('The %s source of the %s needs a photon spectrum, not a %s spectrum of component ''%s''.', source.name, ...
                                     this.name, spectrum.particle, spectrum.component);
            end
            if strcmp(source.name, 'primary') && any(strcmp(spectrum.component, {'total', 'extraFocal'}))
                matRad_cfg.dispError(['The primary source of the %s needs the spectrum of the primary photons (component ''primary''), not ' ...
                                      'of component ''%s''.'], this.name, spectrum.component);
            end
            if ~strcmp(source.name, 'primary') && spectrum.hasOffAxisModel()
                matRad_cfg.dispError(['The spectrum of the %s source of the %s varies off axis; only the primary spectrum may, its ' ...
                                      'intensity profile is fitted together with that softening.'], source.name, this.name);
            end
        end

        function index = checkSourceIndex(this, index)
            % Checks the index of a photon source
            if ~(isnumeric(index) && isscalar(index) && index >= 1 && index <= numel(this.photonSources) && index == round(index))
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The %s has photon sources 1 to %d.', this.name, numel(this.photonSources));
            end
        end

        function distance = checkFluenceDistance(this, distance, x, y)
            % Checks the distance and the points of a fluence query
            matRad_cfg = MatRad_Config.instance();
            distance = matRad_VirtualSourceModel.checkDistance(distance, 'distance', false);
            if distance <= max([this.photonSources.planeDistance])
                matRad_cfg.dispError('The fluence of the %s is defined below its photon sources only.', this.name);
            end
            if ~isnumeric(x) || ~isnumeric(y) || ~isequal(size(x), size(y)) || any(~isfinite([x(:); y(:)]))
                matRad_cfg.dispError('The points of the fluence must be finite coordinates x and y of equal size.');
            end
        end

        function checkBound(this)
            % Raises an error if the model was not bound to a machine
            if ~this.isBound
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The %s has to be bound to a machine first (bindToMachine).', this.name);
            end
        end

        function validate(this)
            % Checks the given parameters
            if ~isempty(this.photonSources)
                validatePhotonSources(this);
            else
                this.photonSources = [];
            end
            validateElectronContamination(this);
            validateOutputCorrection(this);
        end

        function validatePhotonSources(this)
            % Checks the photon sources and brings them into a uniform form
            matRad_cfg = MatRad_Config.instance();
            sources = this.photonSources;
            if ~isstruct(sources) || ~all(isfield(sources, {'name', 'planeDistance', 'fwhm', 'weight', 'spectrum'}))
                matRad_cfg.dispError(['The photon sources of the %s must be a struct array with the fields name, planeDistance, fwhm, ' ...
                                      'weight, spectrum and (optionally) intensity.'], this.name);
            end
            checked = cell(1, numel(sources));
            for i = 1:numel(sources)
                checked{i} = checkPhotonSource(this, sources(i));
            end
            sources = [checked{:}];
            names = {sources.name};
            if numel(unique(names)) < numel(names) || ~any(strcmp(names, 'primary'))
                matRad_cfg.dispError('The photon sources of the %s need unique names, one of them ''primary''.', this.name);
            end
            if sources(strcmp(names, 'primary')).weight ~= 1
                matRad_cfg.dispError('The weights of the %s are relative to the primary source, whose weight must be 1.', this.name);
            end
            this.photonSources = sources;
        end

        function out = checkPhotonSource(this, source)
            % Checks one photon source and returns it with all fields
            matRad_cfg = MatRad_Config.instance();
            out = cell2struct(cell(numel(this.sourceFields), 1), this.sourceFields, 1);
            if ~ischar(source.name) || isempty(source.name)
                matRad_cfg.dispError('Every photon source of the %s needs a name.', this.name);
            end
            out.name = source.name;
            out.planeDistance = matRad_VirtualSourceModelTwoSource.checkNonNegative(source.planeDistance, ...
                                                                                    sprintf('planeDistance of the %s source', source.name));
            fwhm = source.fwhm;
            if ~(isnumeric(fwhm) && any(numel(fwhm) == [1 2]) && isreal(fwhm) && all(isfinite(fwhm(:)) & fwhm(:) >= 0))
                matRad_cfg.dispError('The fwhm of the %s source of the %s must hold one or two non-negative widths [mm].', source.name, this.name);
            end
            out.fwhm = double(fwhm(:)') .* [1 1];
            weight = source.weight;
            if ~(isnumeric(weight) && isscalar(weight) && isreal(weight) && isfinite(weight) && weight > 0)
                matRad_cfg.dispError('The weight of the %s source of the %s must be a positive scalar.', source.name, this.name);
            end
            out.weight = double(weight);
            if ~(ischar(source.spectrum) || isstruct(source.spectrum) || isa(source.spectrum, 'matRad_FluenceSpectrum'))
                matRad_cfg.dispError('The spectrum of the %s source of the %s must be a spectrum id, struct or object.', source.name, this.name);
            end
            out.spectrum = source.spectrum;
            out.intensity = [];
            if isfield(source, 'intensity') && ~isempty(source.intensity)
                out.intensity = checkIntensity(this, source.intensity, source.name);
            end
        end

        function out = checkIntensity(this, intensity, sourceName)
            % Checks an intensity profile and returns it with all fields
            matRad_cfg = MatRad_Config.instance();
            if ~isstruct(intensity) || ~isscalar(intensity) || ~isfield(intensity, 'form') || ~any(strcmp(intensity.form, {'table', 'horn'}))
                matRad_cfg.dispError('The intensity of the %s source of the %s must be a struct of form ''table'' or ''horn''.', ...
                                     sourceName, this.name);
            end
            out = cell2struct(cell(numel(this.intensityFields), 1), this.intensityFields, 1);
            out.form = intensity.form;
            if strcmp(intensity.form, 'table')
                radius = double(reshape(matRad_getFieldOrDefault(intensity, 'radius', []), 1, []));
                value = double(reshape(matRad_getFieldOrDefault(intensity, 'value', []), 1, []));
                valid = numel(radius) >= 2 && numel(value) == numel(radius) && all(isfinite([radius value])) && radius(1) == 0 && ...
                    all(diff(radius) > 0) && all(value >= 0) && abs(value(1) - 1) <= this.intensityAxisTolerance;
                if ~valid
                    matRad_cfg.dispError(['The intensity table of the %s source of the %s needs at least two increasing radii [mm] starting ' ...
                                          'at 0 and one finite non-negative value per radius, 1 on the central axis (the weights of the ' ...
                                          'sources are relative to it).'], sourceName, this.name);
                end
                out.radius = radius;
                out.value = value;
            else
                coefficients = double(reshape(matRad_getFieldOrDefault(intensity, 'coefficients', []), 1, []));
                if isempty(coefficients) || any(~isfinite(coefficients))
                    matRad_cfg.dispError('The horn of the %s source of the %s needs finite coefficients.', sourceName, this.name);
                end
                out.coefficients = coefficients;
                out.cutoffRadius = matRad_VirtualSourceModel.checkDistance(matRad_getFieldOrDefault(intensity, 'cutoffRadius', []), ...
                                                                           'cutoffRadius', false);
            end
            out.fittedRadius = matRad_VirtualSourceModel.checkDistance(matRad_getFieldOrDefault(intensity, 'fittedRadius', []), 'fittedRadius', true);
            [~, endValue, endSlope] = matRad_VirtualSourceModelTwoSource.intensityEnd(out);
            if endValue > 0 && ~(endSlope < 0)
                matRad_cfg.dispError(['The intensity of the %s source of the %s must fall at its end, where it is not zero, so that its ' ...
                                      'continuation describes where the beam ends.'], sourceName, this.name);
            end
        end

        function validateElectronContamination(this)
            % Checks the particle source of the contamination electrons
            matRad_cfg = MatRad_Config.instance();
            electrons = this.electronContamination;
            if isempty(electrons)
                this.electronContamination = [];
                return
            end
            required = {'type', 'spectrum', 'particleRatio', 'parts'};
            if ~isstruct(electrons) || ~isscalar(electrons) || ~all(isfield(electrons, required)) || ...
                    ~strcmp(electrons.type, 'particleSource')
                matRad_cfg.dispError('The electron contamination of the %s must be a particle source (type ''particleSource'') with %s.', ...
                                     this.name, strjoin(required(2:end), ', '));
            end
            names = {'particleRatio', 'referenceDistance', 'fieldSize'};
            for i = 1:numel(names)
                if isfield(electrons, names{i}) && ~isempty(electrons.(names{i}))
                    matRad_VirtualSourceModelTwoSource.checkNonNegative(electrons.(names{i}), ['electronContamination.' names{i}]);
                end
            end
            parts = electrons.parts;
            if ~isstruct(parts) || isempty(parts) || ~all(isfield(parts, this.partFields))
                matRad_cfg.dispError('The electron contamination of the %s needs parts with the fields %s.', this.name, ...
                                     strjoin(this.partFields, ', '));
            end
            for i = 1:numel(parts)
                checkElectronPart(this, parts(i));
            end
            if ~(sum([parts.weight]) > 0)
                matRad_cfg.dispError('The weights of the parts of the electron contamination of the %s must have a positive sum.', this.name);
            end
        end

        function checkElectronPart(this, part)
            % Checks one lateral part of the electron contamination
            matRad_cfg = MatRad_Config.instance();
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
                matRad_cfg.dispError(['Every part of the electron contamination of the %s must be of form ''source'' (planeDistance, shape ' ...
                                      '''disc'' with radius or ''gaussian'' with fwhm, aim ''target'' with aimFWHM or ''openField'', weight) ' ...
                                      'or ''apertureConvolution'' (fwhm, weight).'], this.name);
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
            increasing = @(v) isnumeric(v) && ~isempty(v) && all(isfinite(v(:))) && all(v(:) > 0) && all(diff(v(:)) > 0);
            positive = @(v) isnumeric(v) && all(isfinite(v(:))) && all(v(:) > 0);
            if isstruct(table) && isscalar(table) && all(isfield(table, {'fieldSize', 'factor'}))
                valid = increasing(table.fieldSize) && positive(table.factor) && numel(table.factor) == numel(table.fieldSize);
                checked = struct('fieldSize', double(table.fieldSize(:)'), 'factor', double(table.factor(:)'));
            elseif isstruct(table) && isscalar(table) && all(isfield(table, {'jawX', 'jawY', 'factor'}))
                valid = increasing(table.jawX) && increasing(table.jawY) && positive(table.factor) && ...
                    isequal(size(table.factor), [numel(table.jawX) numel(table.jawY)]);
                checked = struct('jawX', double(table.jawX(:)'), 'jawY', double(table.jawY(:)'), 'factor', double(table.factor));
            else
                valid = false;
            end
            if ~valid
                matRad_cfg.dispError(['The output correction of the %s must be a struct with increasing positive field sizes [mm] ' ...
                                      '(fieldSize) and one positive factor each, or with increasing jaw openings jawX and jawY [mm] and ' ...
                                      'a numel(jawX) x numel(jawY) matrix of positive factors.'], this.name);
            end
            this.outputCorrection = checked;
        end

    end
end
