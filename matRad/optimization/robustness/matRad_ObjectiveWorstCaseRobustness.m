classdef matRad_ObjectiveWorstCaseRobustness < matRad_RobustnessOperator
    % matRad_ObjectiveWorstCaseRobustness Objective-wise worst case
    % (robustness 'OWC', pyRadPlan 'objective_worst_case')
    %
    % (Smooth) maximum of the objective over the scenarios:
    %
    %   F = smoothMax_s (penalty * f(d_s))
    %
    % with the approximation useMaxApprox (see
    % matRad_RobustnessOperator.smoothMax). The derivative with respect to the
    % quantity of scenario s is (d smoothMax / d f_s) * penalty * f'(d_s).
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
        shortName = 'OWC'
        aliases = {'objective_worst_case'}
        scope = 'objective'
    end

    methods

        function f = evaluate(this, entries, values)
            f = this.maxApprox(this.penalizedValues(entries(1).optiFunc, values{1}));
        end

        function grads = gradient(this, entries, values)
            optiFunc = entries(1).optiFunc;
            [~, fMaxGrad] = this.maxApprox(this.penalizedValues(optiFunc, values{1}));
            grads = {this.penalizedGradients(optiFunc, values{1}, fMaxGrad)};
        end

    end
end
