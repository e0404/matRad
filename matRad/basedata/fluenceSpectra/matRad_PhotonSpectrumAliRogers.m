classdef matRad_PhotonSpectrumAliRogers < matRad_PhotonSpectrum
    % matRad_PhotonSpectrumAliRogers: functional form of linac photon spectra
    % of Ali and Rogers (2012)
    %
    % The energy fluence spectrum (functions 12 to 14 in table 2 of [1]) is a
    % thin-target bremsstrahlung spectrum attenuated by tungsten and
    % aluminium,
    %   psi(E) = [psi_thin(E) + c4 delta(E - 0.511 MeV)]
    %            exp(-mu_W(E) c1^2 - mu_Al(E) c2^2),
    %   psi_thin(E) = [1 + c3 E/Ee + (E/Ee)^2] [ln(Ee (Ee - E) / E + 1.65) - 0.5]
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
    % call:
    %   spectrum = matRad_PhotonSpectrumAliRogers(parameters)
    %   spectrum = matRad_PhotonSpectrumAliRogers.fromPreset(presetName)
    %
    % input:
    %   parameters: struct with the fields electronEnergy [MeV], c1 and c2
    %               [g^(1/2)/cm], c3, and optionally c4 [MeV], energySpread
    %               [%], offAxisAngles [deg] and offAxisSoftening
    %   presetName: one of presetNames(), the fits of table 5 of [1]
    %
    % References
    %   [1] Ali, Rogers, Phys. Med. Biol. 57, 31 (2012)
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
            extraThickness = [strcmp(material, 'tungsten') strcmp(material, 'aluminium')] * massThickness;
            fluence = binFluenceOfEntry(this, 1, energyEdges, extraThickness);
        end

        function tf = hasOffAxisModel(this)
            % True for an off-axis parameter table or a softening model
            tf = numel(this.offAxisAngles) > 1 || hasOffAxisModel@matRad_PhotonSpectrum(this);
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
            % Names of the fits of table 5 of Ali and Rogers (2012)
            names = {'varian4', 'varian6', 'varian10', 'varian15', 'varian18', 'elekta6', 'elekta25', 'siemens6', 'siemens18'};
        end

        function spectrum = fromPreset(presetName)
            % Spectrum of one of the nine validated linac beams of Ali and
            % Rogers (2012, table 5, function 13, central axis, with
            % flattening filter): Varian Clinac 4, 6, 10, 15 and 18 MV,
            % Elekta SL25 6 and 25 MV, Siemens KD 6 and 18 MV. The fitted
            % spectra were scored in the central 100 cm^2 of a 40 x 40 cm^2
            % field at 100 cm SSD, so the presets are 'phantomSurface'
            % spectra with planeDistance 1000 mm.
            matRad_cfg = MatRad_Config.instance();
            % columns: c1 [g^(1/2)/cm], c2 [g^(1/2)/cm], c3, c4 * 100 [MeV], Ee [MeV]
            table = [3.824 3.522 -1.222  0.308  3.75
                     1.222 5.147 -1.186  0.881  5.76
                     0.702 6.226 -1.285  3.891 10.46
                     4.614 3.804 -1.060 14.034 14.58
                     3.347 5.847 -1.228 43.160 18.33
                     1.320 5.072 -1.109  2.526  6.49
                     0.000 7.504 -1.274 57.864 19.02
                     1.184 4.840 -1.161  1.416  6.83
                     1.213 6.142 -1.126 12.522 14.94];
            ix = find(strcmpi(presetName, matRad_PhotonSpectrumAliRogers.presetNames()), 1);
            if isempty(ix)
                matRad_cfg.dispError('Unknown Ali-Rogers preset ''%s''. Available: %s.', presetName, ...
                                     strjoin(matRad_PhotonSpectrumAliRogers.presetNames(), ', '));
            end
            row = table(ix, :);
            spectrum = matRad_PhotonSpectrumAliRogers(struct('c1', row(1), 'c2', row(2), 'c3', row(3), 'c4', row(4) / 100, ...
                                                             'electronEnergy', row(5), 'plane', 'phantomSurface', ...
                                                             'planeDistance', 1000));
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
end
