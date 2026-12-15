classdef matRad_FluenceSpectrumHistogram < matRad_FluenceSpectrum
    % matRad_FluenceSpectrumHistogram: tabulated fluence spectrum of any particle
    %
    % The spectrum is given as relative fluence per energy bin,
    % either for the central axis only (one row of fluence) or for several
    % off-axis angles (one row per entry of offAxisAngles), between which the
    % normalized spectra are interpolated linearly. A spectrum without
    % off-axis data can be softened with offAxisSoftening (see
    % matRad_FluenceSpectrum). Rebinning assumes a constant fluence per unit
    % energy within each bin. The reference spectrum averages the rows (or
    % the softened spectrum) over the reference disc.
    %
    % call:
    %   spectrum = matRad_FluenceSpectrumHistogram(fileName)
    %   spectrum = matRad_FluenceSpectrumHistogram(parameters)
    %
    % input:
    %   fileName:   EGSnrc spectrum file, see matRad_readEgsnrcSpectrum
    %   parameters: struct with the fields fluence and energyEdges [MeV] or
    %               energy (bin centers [MeV], the edges are placed in the
    %               middle between the centers), and optionally
    %               offAxisAngles [deg], title, offAxisSoftening and the
    %               metadata particle, plane and planeDistance (see
    %               matRad_FluenceSpectrum)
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
        shortName = 'histogram' % identifier of the spectrum type
        name = 'Tabulated fluence spectrum' % user readable name
        fixedParticle = '' % any particle type
    end

    properties
        energyEdges % bin edges [MeV], 1 x (nBins + 1)
        energy % bin centers [MeV], 1 x nBins
        fluence % relative fluence per bin, nAngles x nBins
        offAxisAngles = 0 % off-axis angles [deg] of the rows of fluence
        title = '' % description of the spectrum
    end

    methods

        function this = matRad_FluenceSpectrumHistogram(input)
            % Constructor, see class description
            matRad_cfg = MatRad_Config.instance();
            if ischar(input)
                data = matRad_readEgsnrcSpectrum(input);
                parameters = struct('energyEdges', data.energyEdges, 'energy', data.energy, 'fluence', data.fluence, ...
                                    'title', data.title);
            elseif isstruct(input) && isscalar(input)
                parameters = input;
            else
                matRad_cfg.dispError('A histogram spectrum needs an EGSnrc spectrum file or a struct.');
            end
            this.assignParameters(parameters);
            completeBins(this);
        end

    end

    methods (Access = protected)

        function fluence = centralAxisBinFluence(this, energyEdges)
            % Central axis fluence rebinned to energyEdges
            if numel(this.offAxisAngles) > 1
                fluence = this.interpolateInAngle(this.offAxisAngles, 0, energyEdges, @(i, edges) rebin(this, this.fluence(i, :), edges));
            else
                fluence = rebin(this, this.fluence, energyEdges);
            end
        end

        function fluence = binFluence(this, energyEdges, offAxisAngle)
            % Interpolates tabulated off-axis spectra, or softens the
            % central axis spectrum if only one row is given
            if numel(this.offAxisAngles) > 1
                fluence = this.interpolateInAngle(this.offAxisAngles, offAxisAngle, energyEdges, ...
                                                  @(i, edges) rebin(this, this.fluence(i, :), edges));
            else
                fluence = binFluence@matRad_FluenceSpectrum(this, energyEdges, offAxisAngle);
            end
        end

        function energyEdges = defaultEnergyEdges(this)
            % Native binning of the histogram
            energyEdges = this.energyEdges;
        end

        function tf = hasOffAxisModel(this)
            % True for several off-axis rows or a softening model
            tf = numel(this.offAxisAngles) > 1 || hasOffAxisModel@matRad_FluenceSpectrum(this);
        end

        function energy = binCenters(this, energyEdges)
            % The given bin centers for the native binning, else the middle
            % of the bins
            if isequal(energyEdges, this.energyEdges)
                energy = this.energy;
            else
                energy = binCenters@matRad_FluenceSpectrum(this, energyEdges);
            end
        end

    end

    % private methods are called with function syntax: Octave denies
    % this.method() for them once the class was loaded by meta.class.fromName
    % (matRad_findSubclasses)
    methods (Access = private)

        function completeBins(this)
            % Checks the data and derives the bin edges from the centers or
            % vice versa
            matRad_cfg = MatRad_Config.instance();
            if isempty(this.fluence) || (isempty(this.energy) && isempty(this.energyEdges))
                matRad_cfg.dispError('A histogram spectrum needs fluence and energy or energyEdges.');
            end
            this.offAxisAngles = double(this.offAxisAngles(:)');
            numAngles = numel(this.offAxisAngles);
            if isvector(this.fluence)
                this.fluence = this.fluence(:)';
            end
            this.fluence = double(this.fluence);
            numBins = size(this.fluence, 2);
            if size(this.fluence, 1) ~= numAngles || any(diff(this.offAxisAngles) <= 0) || any(this.offAxisAngles < 0)
                matRad_cfg.dispError('The histogram spectrum needs one row of fluence per off-axis angle (increasing, >= 0).');
            end
            if any(~isfinite(this.fluence(:)) | this.fluence(:) < 0) || any(sum(this.fluence, 2) <= 0)
                matRad_cfg.dispError('The fluence of a histogram spectrum must be non-negative with a positive sum.');
            end
            if isempty(this.energyEdges)
                this.energy = double(this.energy(:)');
                this.energyEdges = this.edgesFromCenters(this.energy);
            end
            this.energyEdges = double(this.energyEdges(:)');
            if numel(this.energyEdges) ~= numBins + 1 || any(diff(this.energyEdges) <= 0) || this.energyEdges(1) < 0
                matRad_cfg.dispError('The histogram spectrum needs nBins + 1 increasing, non-negative energy bin edges.');
            end
            if isempty(this.energy)
                this.energy = 0.5 * (this.energyEdges(1:end - 1) + this.energyEdges(2:end));
            end
            this.energy = double(this.energy(:)');
            if numel(this.energy) ~= numBins
                matRad_cfg.dispError('The histogram spectrum needs one energy per bin.');
            end
        end

        function fluence = rebin(this, binFluence, energyEdges)
            % Fluence of the native bins in the given bins, with constant
            % fluence per unit energy within each native bin
            cumulative = [0 cumsum(binFluence)];
            edges = min(max(energyEdges, this.energyEdges(1)), this.energyEdges(end));
            fluence = diff(interp1(this.energyEdges, cumulative, edges, 'linear'));
        end

    end

    methods (Static)

        function edges = edgesFromCenters(energy)
            % Bin edges in the middle between bin centers; the outer edges
            % mirror the neighboring half widths (a single bin gets +-5 %)
            if isscalar(energy)
                edges = energy * [0.95 1.05];
                return
            end
            middle = 0.5 * (energy(1:end - 1) + energy(2:end));
            edges = [max(0, 2 * energy(1) - middle(1)) middle 2 * energy(end) - middle(end)];
        end

    end
end
