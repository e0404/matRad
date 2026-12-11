function c = matRad_constraintFunctions(optiProb, w, dij, cst)
% matRad IPOPT callback: constraint function for inverse planning
% supporting max dose constraint, min dose constraint, min mean dose constraint,
% max mean dose constraint, min EUD constraint, max EUD constraint,
% max DVH constraint, min DVH constraint
%
% call:
%   c = matRad_constraintFunctions(optiProb,w,dij,cst)
%
% input:
%   optiProb:   option struct defining the type of optimization
%   w:          bixel weight vector
%   dij:        dose influence matrix
%   cst:        matRad cst struct
%
% output:
%   c:          value of constraints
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

% every constraint is evaluated on the vector its robustness operator
% reduces its inputs to (matRad_RobustnessOperator.reduce)
c = [];
terms = optiProb.getRobustTerms(dij, cst, 'constraint');
for t = 1:numel(terms)
    entry = terms(t).entries(1);
    values = optiProb.getRobustTermValues(d, terms(t));
    dReduced = terms(t).operator.reduce(entry, values{1});
    c = [c; entry.optiFunc.computeDoseConstraintFunction(dReduced)]; %#ok<AGROW>
end
