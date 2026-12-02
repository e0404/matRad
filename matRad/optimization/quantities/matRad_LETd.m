classdef matRad_LETd < matRad_DistributionQuantity
    % matRad_LETd dose-averaged LET (in keV/um): LETxDose ./ physicalDose in
    % voxels with physicalDose > 0, exactly 0 elsewhere. Requires dij.mLETDose.
    %
    % In contrast to dose-like quantities, the dose-averaged LET does not
    % depend on the number of fractions, so its prescription must not be scaled
    % by the number of fractions. Note that matRad_fractionateCstFunctions
    % currently divides the dose parameters of all quantities by
    % pln.numOfFractions.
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
        quantityName = 'LETd'
        requiredSubquantities = {'LETxDose', 'physicalDose'}
    end

    methods

        function LETd = computeQuantity(this, dij, w, scen)
            LETxDose = this.subQuantities.LETxDose.getResult(dij, w, scen);
            dose = this.subQuantities.physicalDose.getResult(dij, w, scen);
            ix = dose > 0;

            LETd = zeros(dij.doseGrid.numOfVoxels, 1);
            LETd(ix) = LETxDose(ix) ./ dose(ix);
        end

        function wGrad = projectGradient(this, dij, fGrad, w, scen)
            % quotient rule, zero in voxels without dose
            LETxDose = this.subQuantities.LETxDose.getResult(dij, w, scen);
            dose = this.subQuantities.physicalDose.getResult(dij, w, scen);
            ix = dose > 0;

            dLETd_dLETxDose = zeros(dij.doseGrid.numOfVoxels, 1);
            dLETd_dLETxDose(ix) = 1 ./ dose(ix);
            dLETd_dDose = zeros(dij.doseGrid.numOfVoxels, 1);
            dLETd_dDose(ix) = -LETxDose(ix) ./ dose(ix).^2;

            wGrad = this.subQuantities.LETxDose.projectGradient(dij, this.scaleVoxelGradient(fGrad, dLETd_dLETxDose), w, scen) + ...
                    this.subQuantities.physicalDose.projectGradient(dij, this.scaleVoxelGradient(fGrad, dLETd_dDose), w, scen);
        end

    end

end
