classdef matRad_DoseVariance < matRad_ScalarQuantity
    % matRad_DoseVariance integral variance of the physical dose over the
    % scenarios of the scenario model, per structure: v(i) = w' * Omega_i * w
    % with Omega_i = dij.physicalDoseOmega{i,ct}. Used for PROB robustness.
    % Structures without Omega have zero variance.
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
        quantityName = 'doseVariance'
        requiredSubquantities = {}
        fractionExponent = 2  % variance of a dose: scales with numOfFractions^2 for errors that are the same in every fraction
    end

    methods

        function tf = isEvaluatedPerCtScenario(~)
            % accumulated over the error scenarios of each CT scenario
            tf = true;
        end

        function tf = isAccumulatedOverCtScenarios(~, dij)
            % pln.propOpt.prob4D = 'all': one Omega per structure over all CT scenarios
            tf = isfield(dij, 'physicalDoseOmega') && size(dij.physicalDoseOmega, 2) == 1;
        end

        function n = getResultSize(~, dij)
            n = size(dij.physicalDoseOmega, 1);
        end

        function v = getResult(this, dij, w, scen)
            % cache per CT scenario (the CT scenario id is a valid scenario index)
            v = getResult@matRad_ScalarQuantity(this, dij, w, this.getProbabilisticIndex(dij, scen));
        end

        function v = computeQuantity(this, dij, w, scen)
            omega = this.getOmega(dij, scen);
            factor = this.getScaleFactor(dij);
            v = zeros(numel(omega), 1);
            for i = 1:numel(omega)
                if ~isempty(omega{i})
                    v(i) = factor^2 * (w' * omega{i} * w);
                end
            end
        end

        function wGrad = projectGradient(this, dij, fGrad, w, scen)
            omega = this.getOmega(dij, scen);
            factor = this.getScaleFactor(dij);
            wGrad = zeros(numel(w), size(fGrad, 2));
            for i = 1:numel(omega)
                if ~isempty(omega{i}) && any(fGrad(i, :))
                    wGrad = wGrad + (2 * factor^2 * (omega{i} * w)) * fGrad(i, :);
                end
            end
        end

        function dij = prepareDij(~, dij, cst, pln)
            if nargin < 4
                pln = [];
            end
            dij = matRad_ExpectedDose.prepareProbabilisticDij(dij, cst, pln);
        end

    end

    methods (Access = protected)

        function omega = getOmega(this, dij, scen)
            if ~isfield(dij, 'physicalDoseOmega')
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('dij.physicalDoseOmega required for quantity ''%s'' not found!', this.quantityName);
            end
            omega = dij.physicalDoseOmega(:, this.getProbabilisticIndex(dij, scen));
        end

        function ix = getProbabilisticIndex(this, dij, scen)
            % column of the Omega matrices: the CT scenario of scen, or 1 if
            % they are accumulated over all CT scenarios
            if this.isAccumulatedOverCtScenarios(dij)
                ix = 1;
            else
                ix = this.getCtScenario(dij, scen);
            end
        end

    end
end
