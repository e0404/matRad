classdef matRad_PhotonSpectrumAliRogers < matRad_PhotonSpectrum
    % matRad_PhotonSpectrumAliRogers: functional form of linac photon spectra
    % of Ali and Rogers (2012)
    %
    % The energy fluence spectrum (functions 12 to 14 in table 2 of [1]) is a
    % thin-target bremsstrahlung spectrum attenuated by tungsten and
    % aluminium::
    %
    %   psi(E) = [psi_thin(E) + c4 delta(E - 0.511 MeV)]
    %            exp(-mu_W(E) c1^2 - mu_Al(E) c2^2),
    %   psi_thin(E) = [1 + c3 E/Ee + (E/Ee)^2] [ln(Ee (Ee - E) / E + 1.65) - 0.5]
    %
    % for E < Ee, with the mean kinetic energy Ee of the incident electrons,
    % the effective thicknesses c1^2 and c2^2 [g/cm^2] of tungsten and
    % aluminium, and the energy fluence c4 [MeV] of the 511 keV annihilation
    % photons relative to the unnormalized continuum (c4 = 0 gives function
    % 12). The photon fluence per bin is the integral of psi(E) / E. The mass
    % attenuation coefficients use the parameterizations of table 3 of [1];
    % photons below 10 keV, which any realistic filtration absorbs and where
    % the aluminium parameterization is not valid, are neglected.
    % A Gaussian energy spread of the electrons (energySpread, standard
    % deviation in % of Ee) is modelled with four electron energies
    % Ee (1 +- 0.5 sigma) and Ee (1 +- 1.5 sigma) weighted 0.34 and 0.16
    % (function 14).
    %
    % Ali and Rogers fit on- and off-axis spectra separately, since no single
    % parameter describes the off-axis softening. Off-axis spectra are
    % therefore given as parameter vectors with one entry per off-axis angle
    % (offAxisAngles [deg]), between which the normalized spectra are
    % interpolated linearly. With a single parameter set, offAxisSoftening
    % can be used instead (see matRad_FluenceSpectrum). The 'filter' model
    % is evaluated exactly here: an aluminium (tungsten) mass thickness t(r)
    % gives the Ali-Rogers spectrum with c2(r)^2 = c2^2 + t(r)
    % (c1(r)^2 = c1^2 + t(r)), so the spectrum at every radius, e.g. the
    % focal spectrum of a flattened beam softened off axis, stays an
    % Ali-Rogers spectrum.
    %
    % The fits of Ali and Rogers to the spectra of nine linac beams, each
    % with and without flattening filter, on and off axis [2], are
    % available as presets (fromPreset). fromNominalEnergy interpolates
    % them to a generic spectrum of any nominal energy between 4 and 25 MV.
    %
    % call:
    %   spectrum = matRad_PhotonSpectrumAliRogers(parameters)
    %   spectrum = matRad_PhotonSpectrumAliRogers.fromPreset(presetName)
    %   spectrum = matRad_PhotonSpectrumAliRogers.fromNominalEnergy(nominalEnergy, hasFlatteningFilter)
    %
    % input:
    %   parameters:          struct with the fields electronEnergy [MeV],
    %                        c1 and c2 [g^(1/2)/cm], c3, and optionally c4
    %                        [MeV], energySpread [%], offAxisAngles [deg]
    %                        and offAxisSoftening
    %   presetName:          one of presetNames(), see fromPreset
    %   nominalEnergy:       nominal energy [MV] between 4 and 25
    %   hasFlatteningFilter: (optional) false for a flattening filter free
    %                        beam, default true
    %
    % References
    %   [1] Ali, Rogers, Phys. Med. Biol. 57, 31 (2012)
    %   [2] Ali, Rogers, Report CLRP 11-01, Carleton University (2011)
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
        shortName = 'aliRogers' % identifier of the spectrum type
        name = 'Ali-Rogers photon spectrum' % user readable name
    end

    properties (Constant, Access = protected)
        numDefaultBins = 100 % number of bins of the default binning
        annihilationEnergy = 0.511 % energy [MeV] of the annihilation photons
        lowEnergyCutOff = 0.01 % photons below this energy [MeV] are neglected
        maxPieceWidth = 0.05 % largest energy interval [MeV] of one 8-point quadrature
    end

    properties
        electronEnergy % mean kinetic energy Ee [MeV] of the incident electrons
        c1 % square root of the effective tungsten thickness [g^(1/2)/cm]
        c2 % square root of the effective aluminium thickness [g^(1/2)/cm]
        c3 % coefficient of the linear term of the thin-target spectrum
        c4 = 0 % energy fluence [MeV] of the 511 keV photons relative to the unnormalized continuum
        energySpread = 0 % standard deviation [% of Ee] of the electron energy
        offAxisAngles = 0 % off-axis angles [deg] of the parameter entries
    end

    methods

        function this = matRad_PhotonSpectrumAliRogers(parameters)
            % Constructor, see class description
            matRad_cfg = MatRad_Config.instance();
            if nargin < 1 || ~isstruct(parameters) || ~isscalar(parameters)
                matRad_cfg.dispError('The Ali-Rogers spectrum needs a struct with the parameters electronEnergy, c1, c2 and c3.');
            end
            this.assignParameters(parameters);
            validate(this);
        end

    end

    methods (Access = protected)

        function fluence = centralAxisBinFluence(this, energyEdges)
            % Photon fluence per bin on the central axis
            if numel(this.offAxisAngles) > 1
                fluence = this.interpolateInAngle(this.offAxisAngles, 0, energyEdges, @(i, edges) binFluenceOfEntry(this, i, edges));
            else
                fluence = binFluenceOfEntry(this, 1, energyEdges);
            end
        end

        function fluence = binFluence(this, energyEdges, offAxisAngle)
            % Interpolates the off-axis parameter entries, or softens the
            % central axis spectrum if only one entry is given
            if numel(this.offAxisAngles) > 1
                fluence = this.interpolateInAngle(this.offAxisAngles, offAxisAngle, energyEdges, @(i, edges) binFluenceOfEntry(this, i, edges));
            else
                fluence = binFluence@matRad_PhotonSpectrum(this, energyEdges, offAxisAngle);
            end
        end

        function fluence = filteredBinFluence(this, energyEdges, material, massThickness)
            % Exact filtration: the mass thickness adds to c1^2
            % ('tungsten') or c2^2 ('aluminium')
            checkFilteredThickness(this, material, massThickness);
            extraThickness = [strcmp(material, 'tungsten') strcmp(material, 'aluminium')] * massThickness;
            fluence = binFluenceOfEntry(this, 1, energyEdges, extraThickness);
        end

        function tf = hasOffAxisTable(this)
            % True for an off-axis parameter table
            tf = numel(this.offAxisAngles) > 1;
        end

        function energyEdges = defaultEnergyEdges(this)
            % Equidistant bins up to the highest electron energy
            maxEnergy = max(this.electronEnergy(:) .* (1 + 1.5 * this.energySpread(:) / 100));
            energyEdges = linspace(0, maxEnergy, this.numDefaultBins + 1);
        end

    end

    % private methods are called with function syntax: Octave denies
    % this.method() for them once the class was loaded by meta.class.fromName
    % (matRad_findSubclasses)
    methods (Access = private)

        function fluence = binFluenceOfEntry(this, i, energyEdges, extraThickness)
            % Photon fluence per bin of parameter entry i (unnormalized),
            % optionally with additional tungsten and aluminium mass
            % thicknesses extraThickness [g/cm^2]
            if nargin < 4
                extraThickness = [0 0];
            end
            entry = @(p) p(min(i, numel(p)));
            Ee = entry(this.electronEnergy);
            spread = entry(this.energySpread) / 100;
            if spread > 0
                electronEnergies = Ee * (1 + [-1.5 -0.5 0.5 1.5] * spread);
                weights = [0.16 0.34 0.34 0.16];
            else
                electronEnergies = Ee;
                weights = 1;
            end
            thickness = [entry(this.c1)^2 entry(this.c2)^2] + extraThickness;
            fluence = zeros(1, numel(energyEdges) - 1);
            for j = 1:numel(electronEnergies)
                fluence = fluence + weights(j) * this.continuumBinFluence(energyEdges, electronEnergies(j), entry(this.c3), thickness);
            end
            % the 511 keV line is part of psi_thin and thus filtered as well
            % (function 13)
            ix = find(energyEdges(1:end - 1) <= this.annihilationEnergy & energyEdges(2:end) > this.annihilationEnergy, 1);
            if ~isempty(ix)
                fluence(ix) = fluence(ix) + entry(this.c4) / this.annihilationEnergy * this.filtration(this.annihilationEnergy, thickness);
            end
        end

        function validate(this)
            % Checks the parameters and the size of the off-axis table
            matRad_cfg = MatRad_Config.instance();
            this.offAxisAngles = double(this.offAxisAngles(:)');
            numAngles = numel(this.offAxisAngles);
            names = {'electronEnergy', 'c1', 'c2', 'c3', 'c4', 'energySpread'};
            for k = 1:numel(names)
                value = this.(names{k});
                if isempty(value) || ~isnumeric(value) || ~(numel(value) == 1 || numel(value) == numAngles) || any(~isfinite(value(:)))
                    matRad_cfg.dispError('Ali-Rogers parameter %s must be a finite scalar or have one entry per off-axis angle.', names{k});
                end
                this.(names{k}) = double(value(:)');
            end
            if any(this.electronEnergy <= 0) || any(this.c4 < 0) || any(this.energySpread < 0) || any(this.energySpread >= 100 / 1.5)
                matRad_cfg.dispError('Ali-Rogers spectra need electronEnergy > 0, c4 >= 0 and 0 <= energySpread < 66.7 %%.');
            end
            if any(diff(this.offAxisAngles) <= 0) || any(this.offAxisAngles < 0)
                matRad_cfg.dispError('The off-axis angles of the Ali-Rogers spectrum must be increasing and non-negative.');
            end
            if strcmp(this.offAxisSoftening.type, 'filter')
                checkFilteredThickness(this, this.offAxisSoftening.material, this.offAxisSoftening.massThickness);
            end
        end

        function checkFilteredThickness(this, material, massThickness)
            % Raises an error if the 'filter' mass thicknesses [g/cm^2]
            % remove more of the material than the spectrum contains: a
            % negative total thickness c1^2 + t ('tungsten') or c2^2 + t
            % ('aluminium') would amplify low energies without bound
            coefficient = 'c2';
            if strcmp(material, 'tungsten')
                coefficient = 'c1';
            end
            thickness = min(this.(coefficient).^2);
            if thickness + min(massThickness) < 0
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError(['The ''filter'' off-axis softening removes %g g/cm^2 of %s, more than the Ali-Rogers spectrum ' ...
                                      'contains (%s^2 = %g g/cm^2).'], -min(massThickness), material, coefficient, thickness);
            end
        end

    end

    methods (Static)

        function fluence = continuumBinFluence(energyEdges, electronEnergy, c3, thickness)
            % Photon fluence per bin of the attenuated thin-target continuum,
            % integral of psi(E) / E with 8-point Gauss-Legendre quadrature
            [nodes, nodeWeights] = matRad_PhotonSpectrumAliRogers.gaussLegendre8();
            lo = max(energyEdges(1:end - 1), matRad_PhotonSpectrumAliRogers.lowEnergyCutOff);
            hi = min(energyEdges(2:end), electronEnergy);
            valid = hi > lo;
            fluence = zeros(1, numel(lo));
            if ~any(valid)
                return
            end
            % split the bins into pieces of at most maxPieceWidth, so that
            % coarse bins are integrated as accurately as fine ones
            binIx = find(valid);
            numPieces = max(1, ceil((hi(binIx) - lo(binIx)) / matRad_PhotonSpectrumAliRogers.maxPieceWidth));
            pieceBin = repelem(binIx, numPieces);
            pieceNumber = (1:sum(numPieces)) - repelem(cumsum(numPieces) - numPieces, numPieces);
            pieceWidth = (hi(pieceBin) - lo(pieceBin)) ./ repelem(numPieces, numPieces);
            pieceLo = lo(pieceBin) + (pieceNumber - 1) .* pieceWidth;
            half = 0.5 * pieceWidth';
            E = (pieceLo' + half) + half * nodes;
            ratio = E / electronEnergy;
            psiThin = (1 + c3 * ratio + ratio.^2) .* (log(electronEnergy * (electronEnergy - E) ./ E + 1.65) - 0.5);
            psi = max(psiThin, 0) .* matRad_PhotonSpectrumAliRogers.filtration(E, thickness);
            pieceFluence = half .* ((psi ./ E) * nodeWeights(:));
            fluence = accumarray(pieceBin(:), pieceFluence(:), [numel(lo) 1])';
        end

        function transmission = filtration(energy, thickness)
            % Transmission exp(-mu_W(E) c1^2 - mu_Al(E) c2^2) through the
            % effective tungsten and aluminium thicknesses [g/cm^2]
            transmission = exp(-matRad_FluenceSpectrum.massAttenuation('tungsten', energy) * thickness(1) - ...
                               matRad_FluenceSpectrum.massAttenuation('aluminium', energy) * thickness(2));
        end

        function names = presetNames()
            % Names of the presets: the nine linac beams of Ali and Rogers
            % with flattening filter (e.g. 'varian6') and without
            % (suffix FFF, e.g. 'varian6FFF')
            presets = matRad_PhotonSpectrumAliRogers.presetTable();
            names = presets.name;
        end

        function spectrum = fromPreset(presetName)
            % Spectrum of one of the nine linac beams of Ali and Rogers:
            % Varian Clinac 4, 6, 10, 15 and 18 MV, Elekta SL25 6 and 25 MV
            % and Siemens KD 6 and 18 MV, with flattening filter or, with
            % the suffix FFF, without (function 13 with the parameters of
            % table 1 of [2]). The spectra were scored at 100 cm SSD in a
            % 40 x 40 cm^2 field, in the central 100 cm^2 and in the rim
            % between 15 and 20 cm radius [1]. A preset is an off-axis
            % table of both fits: the central fit up to the edge of the
            % 100 cm^2 disc (3.23 deg), the off-axis fit at the
            % area-weighted mean radius of the rim (17.62 cm, 9.99 deg),
            % interpolated linearly in between and constant beyond. The
            % reference spectrum of a preset is therefore the central fit,
            % which is all the collapsed cone engine uses. The spectrum on
            % the central axis itself is harder than the disc average, so
            % getBinnedSpectrum(0) of a preset is slightly too soft (the
            % Siemens PRIMUS 6 MV spectrum of photons_Generic.mat has a mean
            % energy of 1.78 MeV on the axis and 1.72 MeV over the disc).
            % The presets are 'total' spectra (all photons, including head
            % scatter) at the phantom surface at 1000 mm with fieldSize
            % 400 mm.
            % The spectra without flattening filter were simulated by
            % removing the filter from the same beam models (copper plates
            % of 2 mm and 6 mm replace it in the Varian and Elekta 6 MV
            % beams), not taken from dedicated FFF linacs.
            matRad_cfg = MatRad_Config.instance();
            presets = matRad_PhotonSpectrumAliRogers.presetTable();
            ix = find(strcmpi(presetName, presets.name), 1);
            if ~ischar(presetName) || isempty(ix)
                matRad_cfg.dispError('Unknown Ali-Rogers preset. Available: %s.', strjoin(presets.name, ', '));
            end
            rows = [presets.central(ix, :); presets.offAxis(ix, :)];
            spectrum = matRad_PhotonSpectrumAliRogers(struct('c1', rows(:, 1)', 'c2', rows(:, 2)', 'c3', rows(:, 3)', ...
                                                             'c4', rows(:, 4)' / 100, 'electronEnergy', rows(:, 5)', ...
                                                             'offAxisAngles', presets.offAxisAngles, ...
                                                             'plane', 'phantomSurface', 'planeDistance', 1000, ...
                                                             'component', 'total', 'fieldSize', 400));
        end

        function spectrum = fromNominalEnergy(nominalEnergy, hasFlatteningFilter)
            % Generic spectrum of a beam of nominal energy [MV] between 4
            % and 25 MV, with or without flattening filter, from the
            % presets of the Varian beams (4, 6, 10, 15 and 18 MV) and the
            % Elekta 25 MV beam. At these energies the preset itself is
            % returned. In between, the normalized spectra of the two
            % neighbouring beams are interpolated linearly in the nominal
            % energy, on the energy axis scaled by the electron energy Ee
            % (interpolated likewise), for the central and the off-axis
            % entry; the 511 keV line stays at 511 keV. The result is a
            % histogram (matRad_FluenceSpectrumHistogram) with the off-axis
            % angles of the presets. The fit parameters are not
            % interpolated: apart from Ee they are no physical quantities
            % and change irregularly between beams [2].
            matRad_cfg = MatRad_Config.instance();
            if nargin < 2
                hasFlatteningFilter = true;
            end
            if ~isnumeric(nominalEnergy) || ~isscalar(nominalEnergy) || ~isfinite(nominalEnergy)
                matRad_cfg.dispError('The nominal energy must be a finite scalar [MV].');
            end
            if ~isscalar(hasFlatteningFilter) || ~(islogical(hasFlatteningFilter) || any(hasFlatteningFilter == [0 1]))
                matRad_cfg.dispError('hasFlatteningFilter must be true or false.');
            end
            energies = [4 6 10 15 18 25];
            names = {'varian4', 'varian6', 'varian10', 'varian15', 'varian18', 'elekta25'};
            if ~hasFlatteningFilter
                names = strcat(names, 'FFF');
            end
            if nominalEnergy < energies(1) || nominalEnergy > energies(end)
                matRad_cfg.dispError(['No generic photon spectrum for %g MV: the Ali-Rogers presets cover %g to %g MV. ', ...
                                      'Give a spectrum in machine.data.energySpectrum or pln.propDoseCalc.energySpectrum.'], ...
                                     nominalEnergy, energies(1), energies(end));
            end
            ix = find(energies == nominalEnergy, 1);
            if ~isempty(ix)
                spectrum = matRad_PhotonSpectrumAliRogers.fromPreset(names{ix});
                return
            end
            iHigh = find(energies > nominalEnergy, 1);
            iLow = iHigh - 1;
            w = (nominalEnergy - energies(iLow)) / (energies(iHigh) - energies(iLow));
            low = matRad_PhotonSpectrumAliRogers.fromPreset(names{iLow});
            high = matRad_PhotonSpectrumAliRogers.fromPreset(names{iHigh});
            electronEnergy = (1 - w) * low.electronEnergy + w * high.electronEnergy;
            edges = linspace(0, max(electronEnergy), ceil(max(electronEnergy) / 0.05) + 1);
            fluence = zeros(numel(electronEnergy), numel(edges) - 1);
            for row = 1:numel(electronEnergy)
                fluence(row, :) = (1 - w) * matRad_PhotonSpectrumAliRogers.scaledEntryFluence(low, row, electronEnergy(row), edges) + ...
                                  w * matRad_PhotonSpectrumAliRogers.scaledEntryFluence(high, row, electronEnergy(row), edges);
            end
            filterNames = {'without flattening filter', 'with flattening filter'};
            spectrum = matRad_FluenceSpectrumHistogram(struct('energyEdges', edges, 'fluence', fluence, ...
                                                              'offAxisAngles', low.offAxisAngles, ...
                                                              'plane', 'phantomSurface', 'planeDistance', 1000, ...
                                                              'component', 'total', 'fieldSize', 400, ...
                                                              'title', sprintf('%g MV %s, interpolated between %s and %s', ...
                                                                               nominalEnergy, filterNames{1 + logical(hasFlatteningFilter)}, ...
                                                                               names{iLow}, names{iHigh})));
        end

        function [nodes, weights] = gaussLegendre8()
            % Nodes and weights of the 8-point Gauss-Legendre quadrature on
            % [-1, 1]
            nodes = [-0.9602898564975363 -0.7966664774136267 -0.5255324099163290 -0.1834346424956498 ...
                     0.1834346424956498 0.5255324099163290 0.7966664774136267 0.9602898564975363];
            weights = [0.1012285362903763 0.2223810344533745 0.3137066458778873 0.3626837833783620 ...
                       0.3626837833783620 0.3137066458778873 0.2223810344533745 0.1012285362903763];
        end

    end

    methods (Static, Access = private)

        function presets = presetTable()
            % Fit parameters of table 1 of [2] (function 13): one row per
            % beam with [c1 [g^(1/2)/cm], c2 [g^(1/2)/cm], c3,
            % c4 * 100 [MeV], Ee [MeV]] of the central and the off-axis fit.
            % The negative c4 of the off-axis fit of 'siemens18FFF'
            % (-1.182e-2 MeV) is set to 0.
            presets.name = {'varian4', 'varian4FFF', 'varian6', 'varian6FFF', 'varian10', 'varian10FFF', ...
                            'varian15', 'varian15FFF', 'varian18', 'varian18FFF', 'elekta6', 'elekta6FFF', ...
                            'elekta25', 'elekta25FFF', 'siemens6', 'siemens6FFF', 'siemens18', 'siemens18FFF'};
            presets.central = [3.824 3.522 -1.222  0.308  3.75
                               1.225 2.708 -0.988  0.159  3.75
                               1.222 5.147 -1.186  0.881  5.76
                               1.071 3.170 -1.035  0.477  5.77
                               0.702 6.226 -1.285  3.891 10.46
                               0.460 3.091 -0.985  0.540 10.47
                               4.614 3.804 -1.060 14.034 14.58
                               0.980 3.517 -0.905  2.421 14.60
                               3.347 5.847 -1.228 43.160 18.33
                               0.877 3.817 -0.928  4.333 18.39
                               1.320 5.072 -1.109  2.526  6.49
                               1.247 3.962 -1.084  1.686  6.49
                               0.000 7.504 -1.274 57.864 19.02
                               0.919 5.492 -0.963  8.277 19.07
                               1.184 4.840 -1.161  1.416  6.83
                               1.126 3.057 -1.032  0.925  6.83
                               1.213 6.142 -1.126 12.522 14.94
                               1.135 3.562 -0.837  4.290 14.96];
            presets.offAxis = [2.718 3.302 -1.245  0.330  3.71
                               1.199 2.771 -1.108  0.195  3.70
                               1.087 3.865 -1.203  0.790  5.66
                               1.015 3.249 -1.176  0.732  5.68
                               0.709 4.445 -1.295  2.535 10.03
                               0.430 3.127 -1.181  1.150 10.03
                               2.092 3.640 -1.185  3.867 14.16
                               0.859 3.480 -1.130  3.839 14.16
                               1.101 4.865 -1.294  6.754 17.74
                               0.715 3.808 -1.202  5.367 17.78
                               1.172 3.751 -1.173  2.154  6.33
                               1.210 3.719 -1.176  2.251  6.33
                               0.453 6.020 -1.338 14.650 18.41
                               0.599 5.268 -1.243 12.290 18.39
                               1.041 3.626 -1.179  1.290  6.65
                               1.002 3.334 -1.163  1.302  6.65
                               1.832 4.610 -1.209  0.497 14.46
                               1.562 4.020 -1.157  0.000 14.54];
            % edge of the central 100 cm^2 disc and area-weighted mean
            % radius of the rim between 150 and 200 mm, at 1000 mm
            rimRadius = 2 / 3 * (200^3 - 150^3) / (200^2 - 150^2);
            presets.offAxisAngles = atand([sqrt(100 / pi) * 10, rimRadius] / 1000);
        end

        function fluence = scaledEntryFluence(preset, row, electronEnergy, energyEdges)
            % Normalized fluence of entry row of a preset in the bins
            % energyEdges, with the continuum scaled from the electron
            % energy of the entry to electronEnergy and the 511 keV line
            % kept in place
            entry = struct('c1', preset.c1(row), 'c2', preset.c2(row), 'c3', preset.c3(row), 'c4', preset.c4(row), ...
                           'electronEnergy', preset.electronEnergy(row));
            full = matRad_PhotonSpectrumAliRogers(entry);
            entry.c4 = 0;
            continuum = matRad_PhotonSpectrumAliRogers(entry);
            lineEnergy = matRad_PhotonSpectrumAliRogers.annihilationEnergy;
            % fraction of the line: outside its bin the full spectrum is
            % the continuum scaled by (1 - fraction)
            ownEdges = linspace(0, entry.electronEnergy, 101);
            fullFluence = full.getBinnedSpectrum(0, ownEdges).fluence;
            continuumFluence = continuum.getBinnedSpectrum(0, ownEdges).fluence;
            outsideLine = ~(ownEdges(1:end - 1) <= lineEnergy & ownEdges(2:end) > lineEnergy);
            lineFraction = 1 - sum(fullFluence(outsideLine)) / sum(continuumFluence(outsideLine));
            scaled = continuum.getBinnedSpectrum(0, energyEdges * entry.electronEnergy / electronEnergy);
            fluence = (1 - lineFraction) * scaled.fluence / sum(scaled.fluence);
            lineBin = find(energyEdges(1:end - 1) <= lineEnergy & energyEdges(2:end) > lineEnergy, 1);
            fluence(lineBin) = fluence(lineBin) + lineFraction;
        end

    end

end
