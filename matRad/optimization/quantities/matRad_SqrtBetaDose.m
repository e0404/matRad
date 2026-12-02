classdef matRad_SqrtBetaDose < matRad_DijQuantity
    % matRad_SqrtBetaDose sqrt(beta) x dose. Uses dij.mSqrtBetaDose if available,
    % otherwise sqrt(bx) .* physicalDose with the tissue parameters of the dij and
    % the shared quantity 'physicalDose'.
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
        quantityName = 'sqrtBetaDose'
        requiredSubquantities = {'physicalDose'}  % only without dij.mSqrtBetaDose
        fractionExponent = 0.5  % total effect = alphaDose + sqrtBetaDose^2 stays consistent
        dijField = 'mSqrtBetaDose'
    end

    methods

        function d = computeQuantity(this, dij, w, scen)
            if isfield(dij, this.dijField)
                d = computeQuantity@matRad_DijQuantity(this, dij, w, scen);
            else
                d = this.getVoxelScaling(dij, scen) .* this.getSubResult('physicalDose', dij, w, scen);
            end
        end

        function wGrad = projectGradient(this, dij, fGrad, w, scen)
            if isfield(dij, this.dijField)
                wGrad = projectGradient@matRad_DijQuantity(this, dij, fGrad, w, scen);
            else
                voxelGrad = this.scaleVoxelGradient(fGrad, this.getVoxelScaling(dij, scen));
                wGrad = this.getSubQuantity('physicalDose').projectGradient(dij, voxelGrad, w, scen);
            end
        end

        function dij = prepareDij(this, dij, cst, ~)
            if ~isfield(dij, this.dijField)
                dij = matRad_prepareBiologicalOptimizationDij(dij, cst);
            end
        end

    end

    methods (Access = protected)

        function names = selectSubquantities(this, dij)
            names = {};
            if ~isfield(dij, this.dijField)
                names = {'physicalDose'};
            end
        end

        function s = getVoxelScaling(this, dij, scen)
            s = sqrt(dij.bx{this.getCtScenario(dij, scen)});
        end

    end
end
