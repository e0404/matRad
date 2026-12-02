classdef matRad_RBExDose < matRad_DistributionQuantity
% matRad_RBExDose variable RBE-weighted dose from LQ effect, i.e. the
% photon dose with ax * RBExDose + bx * RBExDose^2 = effect:
% 2 * effect / (sqrt(ax^2 + 4 * bx * effect) + ax)
% This form of the solution is numerically stable for small bx and also
% holds for voxels with bx = 0 and ax > 0 (RBExDose = effect / ax). Voxels
% without tissue parameters (ax = bx = 0) have zero RBExDose.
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
        quantityName = 'RBExDose'
        requiredSubquantities = {'effect'}
        fractionExponent = 1  % dose
    end

    methods
        function RBExDose = computeQuantity(this, dij, w, scen)
            effect = this.subQuantities.effect.getResult(dij, w, scen);
            ctScen = this.getCtScenario(dij, scen);
            ax = dij.ax{ctScen};
            bx = dij.bx{ctScen};

            denominator = sqrt(max(ax.^2 + 4 * bx .* effect, 0)) + ax;
            ix = denominator > 0;

            RBExDose = zeros(dij.doseGrid.numOfVoxels, 1);
            RBExDose(ix) = 2 * effect(ix) ./ denominator(ix);
        end

        function wGrad = projectGradient(this, dij, fGrad, w, scen)
            RBExDose = this.getResult(dij, w, scen);
            ctScen = this.getCtScenario(dij, scen);

            % derivative of the effect wrt RBExDose, inverted where positive
            dEffect_dRBExDose = dij.ax{ctScen} + 2 * dij.bx{ctScen} .* RBExDose;
            ix = dEffect_dRBExDose > 0;

            dRBExDose_dEffect = zeros(dij.doseGrid.numOfVoxels, 1);
            dRBExDose_dEffect(ix) = 1 ./ dEffect_dRBExDose(ix);

            wGrad = this.subQuantities.effect.projectGradient(dij, this.scaleVoxelGradient(fGrad, dRBExDose_dEffect), w, scen);
        end

        function dij = prepareDij(~, dij, cst, ~)
            dij = matRad_prepareBiologicalOptimizationDij(dij, cst);
        end
    end
end
