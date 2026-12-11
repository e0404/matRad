classdef matRad_CompositeWorstCaseRobustness < matRad_RobustnessOperator
    % matRad_CompositeWorstCaseRobustness Composite worst case (robustness
    % 'COWC', pyRadPlan 'composite_worst_case')
    %
    % One term for all objectives with this robustness: the (smooth) maximum
    % over the scenarios of the sum of their penalized objective values
    %
    %   F = smoothMax_s F_s,  F_s = sum_j penalty_j * f_j(d_s)
    %
    % with the approximation useMaxApprox (see
    % matRad_RobustnessOperator.smoothMax). As long as all F_s <= 0, the exact
    % maximum is used. The derivative of objective j with respect to the
    % quantity of scenario s is (d smoothMax / d F_s) * penalty_j * f_j'(d_s).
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
        shortName = 'COWC'
        aliases = {'composite_worst_case'}
        scope = 'composite'
    end

    methods

        function f = evaluate(this, entries, values)
            f = this.compositeMax(entries, values);
        end

        function grads = gradient(this, entries, values)
            [~, fMaxGrad] = this.compositeMax(entries, values);
            grads = cell(size(values));
            for e = 1:numel(entries)
                grads{e} = this.penalizedGradients(entries(e).optiFunc, values{e}, fMaxGrad);
            end
        end

    end

    % not protected: Octave 8 denies the access from evaluate / gradient
    methods (Hidden)

        function [fMax, fMaxGrad] = compositeMax(this, entries, values)
            % maximum over the scenarios of the summed objectives and its
            % derivative w.r.t. the summed objective of each scenario
            fComposite = zeros(numel(values{1}), 1);
            for e = 1:numel(entries)
                fComposite = fComposite + this.penalizedValues(entries(e).optiFunc, values{e});
            end
            if max(fComposite) > 0
                [fMax, fMaxGrad] = this.maxApprox(fComposite);
            else
                [fMax, fMaxGrad] = matRad_RobustnessOperator.smoothMax(fComposite, 'none');
            end
        end

    end
end
