classdef matRad_PhotonSpectrumFippel < matRad_PhotonSpectrum
    % matRad_PhotonSpectrumFippel: analytical photon spectrum of the virtual
    % energy fluence model of Fippel et al (2003)
    %
    % The central axis photon fluence spectrum is
    %   p(E) ~ E^l exp(-b E),   minEnergy <= E <= maxEnergy,
    % with the most probable energy l / b and the mean energy (l + 1) / b
    % (equations 12 to 14). Off axis, the energies are scaled by the
    % softening factor s(theta) of the half-value layer model (equations 15
    % to 21), which is the default offAxisSoftening of this class.
    %
    % call:
    %   spectrum = matRad_PhotonSpectrumFippel(parameters)
    %
    % input:
    %   parameters: struct with the fields l, b [1/MeV], minEnergy and
    %               maxEnergy [MeV], and optionally offAxisSoftening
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

    properties (Constant)
        shortName = 'fippel' % identifier of the spectrum type
        name = 'Fippel virtual energy fluence spectrum' % user readable name
        parameterNames = {'l', 'b', 'minEnergy', 'maxEnergy'} % stored parameters
        numDefaultBins = 100 % number of bins of the default binning
    end

    properties
        l % exponent of the energy (> -1)
        b % exponential coefficient [1/MeV] (> 0)
        minEnergy = 0 % lowest photon energy [MeV]
        maxEnergy % highest photon energy [MeV]
    end

    methods

        function this = matRad_PhotonSpectrumFippel(parameters)
            % Constructor, see class description
            matRad_cfg = MatRad_Config.instance();
            this.offAxisSoftening = struct('type', 'hvl');
            if nargin < 1 || ~isstruct(parameters) || ~isscalar(parameters)
                matRad_cfg.dispError('The Fippel spectrum needs a struct with the parameters l, b, minEnergy and maxEnergy.');
            end
            this.assignParameters(parameters);
            validate(this);
        end

    end

    methods (Access = protected)

        function fluence = centralAxisBinFluence(this, energyEdges)
            % Integral of E^l exp(-b E) over the bins (up to a constant),
            % with the regularized lower incomplete gamma function
            lo = min(max(energyEdges(1:end - 1), this.minEnergy), this.maxEnergy);
            hi = min(max(energyEdges(2:end), this.minEnergy), this.maxEnergy);
            fluence = gammainc(this.b * hi, this.l + 1) - gammainc(this.b * lo, this.l + 1);
        end

        function energyEdges = defaultEnergyEdges(this)
            % Equidistant bins from minEnergy to maxEnergy
            energyEdges = linspace(this.minEnergy, this.maxEnergy, this.numDefaultBins + 1);
        end

    end

    % private methods are called with function syntax: Octave denies
    % this.method() for them once the class was loaded by meta.class.fromName
    % (matRad_findSubclasses)
    methods (Access = private)

        function validate(this)
            % Checks the parameters
            matRad_cfg = MatRad_Config.instance();
            valid = isscalar(this.l) && this.l > -1 && isscalar(this.b) && this.b > 0 && ...
                isscalar(this.minEnergy) && this.minEnergy >= 0 && isscalar(this.maxEnergy) && this.maxEnergy > this.minEnergy;
            if ~valid
                matRad_cfg.dispError('The Fippel spectrum needs l > -1, b > 0 and 0 <= minEnergy < maxEnergy.');
            end
        end

    end
end
