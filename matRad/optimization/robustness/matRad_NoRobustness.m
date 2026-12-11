classdef matRad_NoRobustness < matRad_RobustnessOperator
    % matRad_NoRobustness Objectives / constraints without robustness
    % (robustness 'none')
    %
    % An objective is evaluated on the nominal scenario of every CT scenario
    % used for optimization (matRad_BackProjection.nominalCtScenarios), the
    % values are summed without weights:
    %
    %   F = sum_ct penalty * f(d_ct)
    %
    % A constraint is evaluated on the nominal scenario of the first of these
    % CT scenarios.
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
        shortName = 'none'
        aliases = {}
        scope = 'objective'
    end

    methods

        function f = evaluate(this, entries, values)
            f = sum(this.penalizedValues(entries(1).optiFunc, values{1}));
        end

        function grads = gradient(this, entries, values)
            grads = {this.penalizedGradients(entries(1).optiFunc, values{1})};
        end

        function [dReduced, selectors] = reduce(~, ~, values)
            % first nominal scenario
            dReduced = values{1};
            selectors = num2cell([1 zeros(1, numel(values) - 1)]);
        end

        function tf = supportsConstraints(~)
            tf = true;
        end

    end

    methods (Access = protected)

        function positions = selectScenarios(~, backProjection)
            positions = backProjection.nominalCtScenarios;
        end

    end
end
