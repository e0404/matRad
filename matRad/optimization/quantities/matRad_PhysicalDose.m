classdef matRad_PhysicalDose < matRad_DijQuantity
% matRad_PhysicalDose physical dose. Honors the weight scaling
% dij.scaleFactor (used by the DAO preconditioner) if present.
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
        quantityName = 'physicalDose'
        requiredSubquantities = {}
        fractionExponent = 1  % dose
        dijField = 'physicalDose'
    end

    methods

        function d = computeQuantity(this, dij, w, scen)
            d = computeQuantity@matRad_DijQuantity(this, dij, this.getScaleFactor(dij) * w, scen);
        end

        function wGrad = projectGradient(this, dij, fGrad, w, scen)
            wGrad = this.getScaleFactor(dij) * projectGradient@matRad_DijQuantity(this, dij, fGrad, w, scen);
        end

    end

end
