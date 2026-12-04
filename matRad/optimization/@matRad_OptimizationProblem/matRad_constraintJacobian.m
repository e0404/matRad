function jacob = matRad_constraintJacobian(optiProb, w, dij, cst)
% matRad IPOPT callback: jacobian function for inverse planning
% supporting max dose constraint, min dose constraint, min mean dose constraint,
% max mean dose constraint, min EUD constraint, max EUD constraint, max DVH
% constraint, min DVH constraint
%
% call:
%   jacob = matRad_jacobFunc(optiProb,w,dij,cst)
%
% input:
%   optiProb: option struct defining the type of optimization
%   w:    bixel weight vector
%   dij:  dose influence matrix
%   cst:  matRad cst struct
%
% output:
%   jacob: jacobian of constraint function
%
% References
%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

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
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% get current quantities, d.(quantityName){scen}
optiProb.BP.compute(dij, w);
d = optiProb.BP.GetResult();

% voxel-wise constraint jacobians: one block per constraint and input of its
% robustness operator, projected onto the weights in the scenario
% scenarioUsed. The jacobian w.r.t. input k is selectors{k} .* (jacobian
% w.r.t. the reduced vector), see matRad_RobustnessOperator.reduce.
blocks = struct('quantityName', {}, 'scenario', {}, 'rows', {}, 'jacob', {});
numOfConstraints = 0;

% all blocks are projected in the first nominal scenario
scenarioUsed = optiProb.BP.scenarios(optiProb.BP.nominalCtScenarios(1));

terms = optiProb.getRobustTerms(dij, cst, 'constraint');
for t = 1:numel(terms)
    entry = terms(t).entries(1);
    values = optiProb.getRobustTermValues(d, terms(t));
    [dReduced, selectors] = terms(t).operator.reduce(entry, values{1});
    jacobSub = entry.optiFunc.computeDoseConstraintJacobian(dReduced);

    nConst = size(jacobSub, 2);
    if nConst == 0
        continue
    end
    rows = numOfConstraints + (1:nConst);
    numOfConstraints = numOfConstraints + nConst;

    for k = find(cellfun(@(selector) any(selector(:) ~= 0), selectors))
        input = entry.inputs(k);
        fJacobSub = sparse(dij.doseGrid.numOfVoxels, nConst);
        % explicit scaling of the rows: Octave does not broadcast with sparse matrices
        numOfRows = size(jacobSub, 1);
        fJacobSub(input.voxels, :) = sparse(1:numOfRows, 1:numOfRows, selectors{k}, numOfRows, numOfRows) * jacobSub;
        blocks(end + 1) = struct('quantityName', input.quantityName, 'scenario', scenarioUsed, 'rows', rows, 'jacob', fJacobSub); %#ok<AGROW>
    end
end

if numOfConstraints == 0
    jacob = sparse([]);
    return
end

% project the voxel-wise jacobians onto the weights, once per quantity and
% scenario
jacob = sparse(numOfConstraints, dij.totalNumOfBixels);
while ~isempty(blocks)
    isGroup = strcmp({blocks.quantityName}, blocks(1).quantityName) & [blocks.scenario] == blocks(1).scenario;
    rows = [blocks(isGroup).rows];
    fJacob = [blocks(isGroup).jacob];
    projected = optiProb.BP.getQuantity(blocks(1).quantityName).projectGradient(dij, fJacob, w, blocks(1).scenario);
    % rows may repeat if a constraint has several inputs in the group
    jacob = jacob + sparse(rows, 1:numel(rows), 1, numOfConstraints, numel(rows)) * projected';
    blocks = blocks(~isGroup);
end
