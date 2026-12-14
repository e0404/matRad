function jacobStruct = matRad_getJacobianStructure(optiProb, w, dij, cst)
% matRad IPOPT callback: jacobian structure function for inverse planning
% supporting max dose constraint, min dose constraint, min mean dose constraint,
% max mean dose constraint, min EUD constraint, max EUD constraint, max DVH
% constraint, min DVH constraint
%
% call:
%   jacobStruct = matRad_getJacobStruct(optiProb,w,dij,cst)
%
% input:
%   optiProb: matRad optimization problem
%   w:        beamlet/ pencil beam weight vector
%   dij: dose influence matrix
%   cst: matRad cst struct
%
% output:
%   jacobStruct: jacobian of constraint function
%
% References
%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Copyright 2016-2026 the matRad development team.
%
% This file is part of the matRad project. It is subject to the license
% terms in the LICENSE file found in the top-level directory of this
% distribution and at https://github.com/e0404/matRad/LICENSE.md. No part
% of the matRad project, including this file, may be copied, modified,
% propagated, or distributed except according to the terms contained in the
% LICENSE file.
%
jacobStruct = sparse([]);

% compute the structure for every constraint of every VOI
for i = 1:size(cst, 1)
    % Only take OAR or target VOI.
    if ~any(cellfun(@isempty, cst{i, 4})) && any(strcmp(cst{i, 3}, {'OAR', 'TARGET', 'EXTERNAL'}))
        for j = 1:numel(cst{i, 6})
            constraint = cst{i, 6}{j};

            % only perform computations for constraints
            if isa(constraint, 'DoseConstraints.matRad_DoseConstraint')
                % get the jacobian structure depending on dose
                jacobDoseStruct = constraint.getDoseConstraintJacobianStructure(numel(cst{i, 4}{1}));
                nRows = size(jacobDoseStruct, 2);

                % bixels influencing the structure in any of the scenarios
                % the robustness operator of the constraint reads (e.g. all
                % scenarios for the voxel-wise worst case)
                inputs = optiProb.getRobustnessOperator(constraint.robustness).getInputs(optiProb.BP, dij, cst, i, constraint);
                isInfluencing = sparse(1, size(dij.physicalDose{inputs(1).scenario}, 2));
                for k = 1:numel(inputs)
                    isInfluencing = isInfluencing + spones(sum(dij.physicalDose{inputs(k).scenario}(inputs(k).voxels, :), 1));
                end
                jacobStruct = [jacobStruct; repmat(spones(isInfluencing), nRows, 1)]; %#ok<AGROW>
            end
        end
    end
end
