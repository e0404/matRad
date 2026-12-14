classdef matRad_ExpectedValueRobustness < matRad_RobustnessOperator
    % matRad_ExpectedValueRobustness Stochastic optimization, the expected
    % value of the objective over the scenarios (robustness 'STOCH', pyRadPlan
    % 'expected_value')
    %
    %   F = sum_s p_s * penalty * f(d_s)
    %
    % with the probabilities p_s of the scenarios used for optimization
    % (matRad_BackProjection.scenarioProb). The probabilities are used as they
    % are, i.e. they are not normalized to sum to one (pyRadPlan normalizes
    % them, so values differ by that constant).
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
        shortName = 'STOCH'
        aliases = {'expected_value'}
        scope = 'objective'
    end

    methods

        function f = evaluate(this, entries, values)
            weights = [entries(1).inputs.weight];
            f = weights * this.penalizedValues(entries(1).optiFunc, values{1});
        end

        function grads = gradient(this, entries, values)
            grads = {this.penalizedGradients(entries(1).optiFunc, values{1}, [entries(1).inputs.weight])};
        end

    end
end
