classdef (Abstract) matRad_ScalarQuantity < matRad_FluenceDependentQuantity
    % matRad_ScalarQuantity Superclass for quantities with one scalar value per
    % structure. computeQuantity returns a vector with one entry per cst row,
    % projectGradient takes the gradient wrt these values as nStructures x k
    % matrix and returns nBixel x k.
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
end
