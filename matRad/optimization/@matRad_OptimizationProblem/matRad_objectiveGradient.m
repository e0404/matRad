function weightGradient = matRad_objectiveGradient(optiProb, w, dij, cst)
% matRad IPOPT callback: gradient function for inverse planning
% supporting mean dose objectives, EUD objectives, squared overdosage,
% squared underdosage, squared deviation and DVH objectives
%
% call:
%   g = matRad_gradFuncWrapper(optiProb,w,dij,cst)
%
% input:
%   optiProb: option struct defining the type of optimization
%   w:       bixel weight vector
%   dij:     dose influence matrix
%   cst:     matRad cst struct
%
% output:
%   g: gradient of objective function
%
% References
%   [1] http://www.sciencedirect.com/science/article/pii/S0958394701000577
%   [2] http://www.sciencedirect.com/science/article/pii/S0360301601025858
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

% objective gradient wrt each quantity, fGrad.(quantityName){scen}, summed
% over the robust terms (matRad_RobustnessOperator)
fGrad = struct();
terms = optiProb.getRobustTerms(dij, cst, 'objective');
for t = 1:numel(terms)
    values = optiProb.getRobustTermValues(d, terms(t));
    grads = terms(t).operator.gradient(terms(t).entries, values);
    fGrad = optiProb.addRobustTermGradient(fGrad, dij, terms(t), grads);
end

optiProb.BP.computeGradient(dij, fGrad, w);
weightGradient = optiProb.BP.GetGradient();

% Objectives acting on the fluence itself. Their gradient is already a
% gradient w.r.t. the weights, so no chain rule / backprojection is needed.
for i = 1:numel(optiProb.fluenceObjectives)
    fluenceObjective = optiProb.fluenceObjectives{i};
    weightGradient = weightGradient + fluenceObjective.penalty * fluenceObjective.computeFluenceObjectiveGradient(w);
end
