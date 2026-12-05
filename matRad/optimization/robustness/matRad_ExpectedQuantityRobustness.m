classdef matRad_ExpectedQuantityRobustness < matRad_RobustnessOperator
    % matRad_ExpectedQuantityRobustness Objective or constraint on the
    % expected quantity, the mean of the quantity over the scenarios
    % (robustness 'EXPQ', pyRadPlan 'expected_quantity')
    %
    %   F = penalty * f(sum_s w_s * d_s),    w_s = p_s / sum_s p_s
    %
    % with the probabilities p_s of the scenarios used for optimization
    % (matRad_BackProjection.scenarioProb), normalized to sum to one so that
    % the expected quantity is a mean also for a subset of the scenarios.
    %
    % In contrast to 'PROB' (matRad_ProbabilisticRobustness) the expectation
    % is computed from the scenarios of the dij, for any quantity, and no
    % variance term is added. In contrast to 'STOCH'
    % (matRad_ExpectedValueRobustness) the function is evaluated once on the
    % expected quantity instead of being averaged over the scenarios.
    %
    % With several CT scenarios, all scenarios are read on the contour of the
    % CT scenario of the first scenario, as the quantity is averaged per voxel.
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
        shortName = 'EXPQ'
        aliases = {'expected_quantity'}
        scope = 'objective'
    end

    methods

        function inputs = getInputs(this, backProjection, dij, cst, cstIndex, optiFunc)
            % the quantity of the function on all scenarios used for
            % optimization, all on the contour of the first of them
            inputs = getInputs@matRad_RobustnessOperator(this, backProjection, dij, cst, cstIndex, optiFunc);
            [inputs.voxels] = deal(inputs(1).voxels);
        end

        function f = evaluate(this, entries, values)
            optiFunc = entries(1).optiFunc;
            f = optiFunc.penalty * optiFunc.computeDoseObjectiveFunction(this.reduce(entries(1), values{1}));
        end

        function grads = gradient(this, entries, values)
            optiFunc = entries(1).optiFunc;
            [dReduced, selectors] = this.reduce(entries(1), values{1});
            delta = optiFunc.penalty * optiFunc.computeDoseObjectiveGradient(dReduced);
            grads = {cellfun(@(selector) delta * selector, selectors, 'UniformOutput', false)};
        end

        function [dReduced, selectors] = reduce(~, entry, values)
            % mean of the quantity over the scenarios, weighted with the
            % normalized scenario probabilities, which are the selectors
            weights = [entry.inputs.weight];
            if sum(weights) > 0
                weights = weights / sum(weights);
            end
            dReduced = [values{:}] * weights(:);
            selectors = num2cell(reshape(weights, 1, []));
        end

        function tf = supportsConstraints(~)
            tf = true;
        end

    end
end
