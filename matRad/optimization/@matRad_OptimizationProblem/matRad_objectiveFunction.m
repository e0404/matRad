function f = matRad_objectiveFunction(optiProb, w, dij, cst)
% matRad IPOPT objective function wrapper
%
% call:
%   f = matRad_objectiveFuncWrapper(optiProb,w,dij,cst)
%
% input:
%   optiProb: matRad optimization problem
%   w:        beamlet/ pencil beam weight vector
%   dij:      matRad dose influence struct
%   cst:      matRad cst struct
%   scenario: index of dij scenario to consider (optional: default 1)
%
% output:
%   f: objective function value
%
% References
%   -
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
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% get current quantities, d.(quantityName){scen}
optiProb.BP.compute(dij, w);
d = optiProb.BP.GetResult();

% sum of the robust terms: one per objective, one for all objectives of a
% composite robustness operator (matRad_RobustnessOperator)
f = 0;
terms = optiProb.getRobustTerms(dij, cst, 'objective');
for t = 1:numel(terms)
    values = optiProb.getRobustTermValues(d, terms(t));
    f = f + terms(t).operator.evaluate(terms(t).entries, values);
end

% Objectives acting on the fluence itself. They do not pass through the
% backprojection, so they are simply added on top of the dose objectives.
for i = 1:numel(optiProb.fluenceObjectives)
    fluenceObjective = optiProb.fluenceObjectives{i};
    f = f + fluenceObjective.penalty * fluenceObjective.computeFluenceObjectiveFunction(w);
end
