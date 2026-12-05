classdef matRad_VoxelWorstCaseRobustness < matRad_VoxelWorstCaseRobustnessBase
    % matRad_VoxelWorstCaseRobustness Voxel-wise worst case (robustness
    % 'VWWC', pyRadPlan 'voxel_worst_case')
    %
    % The objective / constraint is evaluated on the voxel-wise worst case
    % quantity: the minimum over the scenarios in targets, the maximum in all
    % other structures. See matRad_VoxelWorstCaseRobustnessBase.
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
        shortName = 'VWWC'
        aliases = {'voxel_worst_case'}
        scope = 'objective'
        targetReduction = 'min'
    end
end
