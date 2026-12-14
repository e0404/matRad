classdef matRad_InvertedVoxelWorstCaseRobustness < matRad_VoxelWorstCaseRobustnessBase
    % matRad_InvertedVoxelWorstCaseRobustness Inverted voxel-wise worst case
    % (robustness 'VWWC_INV', pyRadPlan 'voxel_worst_case_inverted')
    %
    % As the voxel-wise worst case (matRad_VoxelWorstCaseRobustness) with the
    % reductions swapped: the maximum over the scenarios in targets and the
    % minimum in all other structures, e.g. to optimize the conformity of the
    % dose. See matRad_VoxelWorstCaseRobustnessBase.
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
        shortName = 'VWWC_INV'
        aliases = {'voxel_worst_case_inverted'}
        scope = 'objective'
        targetReduction = 'max'
    end
end
