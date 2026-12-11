classdef matRad_LETxDose < matRad_DijQuantity
    % matRad_LETxDose LET x dose (dij.mLETDose * w, in keV/um x Gy), linear in
    % the bixel weights. For the dose-averaged LET itself see matRad_LETd.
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
        quantityName = 'LETxDose'
        requiredSubquantities = {}
        fractionExponent = 1  % extensive, like the dose
        dijField = 'mLETDose'
    end
end
