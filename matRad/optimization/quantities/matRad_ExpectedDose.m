classdef matRad_ExpectedDose < matRad_DijQuantity
    % matRad_ExpectedDose expected physical dose over the scenarios of the
    % scenario model, E[d] = dij.physicalDoseExp{ct} * w. Used for PROB
    % robustness. The expected influence is computed per CT scenario, so all
    % scenarios on the same CT share one result.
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
        quantityName = 'expectedDose'
        requiredSubquantities = {}
        fractionExponent = 1  % dose
        dijField = 'physicalDoseExp'
    end

    methods

        function tf = isEvaluatedPerCtScenario(~)
            % accumulated over the error scenarios of each CT scenario
            tf = true;
        end

        function tf = isAccumulatedOverCtScenarios(this, dij)
            % pln.propOpt.prob4D = 'all': one expectation over all CT scenarios
            tf = isfield(dij, this.dijField) && isscalar(dij.(this.dijField));
        end

        function d = getResult(this, dij, w, scen)
            % cache per CT scenario (the CT scenario id is a valid scenario index)
            d = getResult@matRad_DijQuantity(this, dij, w, this.getProbabilisticIndex(dij, scen));
        end

        function d = computeQuantity(this, dij, w, scen)
            d = computeQuantity@matRad_DijQuantity(this, dij, this.getScaleFactor(dij) * w, scen);
        end

        function wGrad = projectGradient(this, dij, fGrad, w, scen)
            wGrad = this.getScaleFactor(dij) * projectGradient@matRad_DijQuantity(this, dij, fGrad, w, scen);
        end

        function dij = prepareDij(~, dij, cst, pln)
            if nargin < 4
                pln = [];
            end
            dij = matRad_ExpectedDose.prepareProbabilisticDij(dij, cst, pln);
        end

    end

    methods (Static)

        function dij = prepareProbabilisticDij(dij, cst, pln)
            % computes dij.physicalDoseExp / physicalDoseOmega if not present
            % or not matching pln.propOpt.prob4D: 'phase' (per CT scenario)
            % or 'all' (over the scenarios of all CT scenarios)
            matRad_cfg = MatRad_Config.instance();
            mode4D = matRad_ExpectedDose.getProbabilisticMode4D(pln);
            if all(isfield(dij, {'physicalDoseExp', 'physicalDoseOmega'}))
                % both modes are equal for a single CT scenario
                isSingleCt = size(dij.physicalDose, 1) == 1;
                isAll = isscalar(dij.physicalDoseExp);
                if isempty(mode4D) || isSingleCt || isAll == strcmp(mode4D, 'all')
                    return
                end
                matRad_cfg.dispInfo('Recomputing the probabilistic quantities for pln.propOpt.prob4D = ''%s''.\n', mode4D);
            end
            if isempty(mode4D)
                mode4D = matRad_cfg.defaults.propOpt.prob4D;
            end

            if ~isstruct(pln) || ~isfield(pln, 'multScen') || ~isa(pln.multScen, 'matRad_ScenarioModel')
                matRad_cfg.dispError(['Probabilistic optimization requires dij.physicalDoseExp and dij.physicalDoseOmega ' ...
                                      'or a pln with a scenario model to compute them!']);
            end
            if pln.multScen.totNumScen == 1
                matRad_cfg.dispWarning(['Probabilistic optimization with a single scenario: the expected dose equals ' ...
                                        'the nominal dose and the variance vanishes.']);
            end

            dij = matRad_calculateProbabilisticQuantities(dij, cst, pln, mode4D, {'physicalDose'});
        end

        function mode4D = getProbabilisticMode4D(pln)
            % pln.propOpt.prob4D, empty if not set
            mode4D = '';
            if isstruct(pln) && isfield(pln, 'propOpt') && isfield(pln.propOpt, 'prob4D') && ~isempty(pln.propOpt.prob4D)
                mode4D = pln.propOpt.prob4D;
                if ~any(strcmp(mode4D, {'phase', 'all'}))
                    matRad_cfg = MatRad_Config.instance();
                    matRad_cfg.dispError('pln.propOpt.prob4D must be ''phase'' or ''all'', not ''%s''!', mode4D);
                end
            end
        end

    end

    methods (Access = protected)

        function D = getInfluenceMatrix(this, dij, scen)
            if ~isfield(dij, this.dijField)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('dij.%s required for quantity ''%s'' not found!', this.dijField, this.quantityName);
            end
            D = dij.(this.dijField){this.getProbabilisticIndex(dij, scen)};
        end

        function ix = getProbabilisticIndex(this, dij, scen)
            % index of the expected influence: the CT scenario of scen, or 1
            % if it is accumulated over all CT scenarios
            if this.isAccumulatedOverCtScenarios(dij)
                ix = 1;
            else
                ix = this.getCtScenario(dij, scen);
            end
        end

    end
end
