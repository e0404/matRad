classdef matRad_ProbabilisticRobustness < matRad_RobustnessOperator
    % matRad_ProbabilisticRobustness Probabilistic optimization on the
    % expected dose and the dose variance (robustness 'PROB')
    %
    % An objective is evaluated on the expected dose (quantity 'expectedDose')
    % and the integral variance of the dose in the structure (quantity
    % 'doseVariance') is added once per structure, weighted with the penalty
    % of the first PROB objective of the structure:
    %
    %   F = sum_ct penalty * f(E[d]_ct) + penalty_1 * sum_ct Var_ct / n_ct
    %
    % with n_ct the number of voxels of the structure. Expected dose and
    % variance exist on the nominal scenario of every CT scenario, or once for
    % all CT scenarios on the union of the contours (pln.propOpt.prob4D), see
    % matRad_BackProjection.getProbabilisticEvaluation. Only the physical dose
    % is supported.
    %
    % A constraint is evaluated on the expected dose of the first of these
    % scenarios, without variance.
    %
    % pyRadPlan's 'expected_quantity' operator has no variance term and is
    % therefore not equivalent, so it is not an alias of this operator.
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
        shortName = 'PROB'
        aliases = {}
        scope = 'objective'
    end

    methods

        function inputs = getInputs(~, backProjection, dij, cst, cstIndex, optiFunc)
            % expected dose on the probabilistic scenarios, followed by the
            % variance of the structure (element cstIndex of the
            % 'doseVariance' result) on the same scenarios for objectives.
            % The weights are 1, expectation and variance already include
            % the scenario probabilities.
            quantityName = backProjection.getEvaluatedQuantityName(optiFunc);
            [scenarios, voxels] = backProjection.getProbabilisticEvaluation(dij, cst{cstIndex, 4});
            scenarios = num2cell(reshape(scenarios, 1, []));
            inputs = struct('quantityName', quantityName, 'scenario', scenarios, 'voxels', voxels, 'weight', 1);
            if isa(optiFunc, 'DoseObjectives.matRad_DoseObjective')
                variance = struct('quantityName', 'doseVariance', 'scenario', scenarios, 'voxels', cstIndex, 'weight', 1);
                inputs = [inputs variance];
            end
        end

        function f = evaluate(this, entries, values)
            optiFunc = entries(1).optiFunc;
            isVariance = strcmp({entries(1).inputs.quantityName}, 'doseVariance');
            f = sum(this.penalizedValues(optiFunc, values{1}(~isVariance)));
            if entries(1).isFirstOfStructure
                numOfVoxels = cellfun(@numel, values{1}(~isVariance));
                f = f + optiFunc.penalty * sum([values{1}{isVariance}] ./ numOfVoxels);
            end
        end

        function grads = gradient(this, entries, values)
            optiFunc = entries(1).optiFunc;
            isVariance = strcmp({entries(1).inputs.quantityName}, 'doseVariance');
            grads = cell(size(values{1}));
            grads(~isVariance) = this.penalizedGradients(optiFunc, values{1}(~isVariance));
            if entries(1).isFirstOfStructure
                numOfVoxels = cellfun(@numel, values{1}(~isVariance));
                grads(isVariance) = num2cell(optiFunc.penalty ./ numOfVoxels);
            else
                grads(isVariance) = {0};
            end
            grads = {grads};
        end

        function [dReduced, selectors] = reduce(~, ~, values)
            % expected dose of the first probabilistic scenario
            dReduced = values{1};
            selectors = num2cell([1 zeros(1, numel(values) - 1)]);
        end

        function tf = supportsConstraints(~)
            tf = true;
        end

    end
end
