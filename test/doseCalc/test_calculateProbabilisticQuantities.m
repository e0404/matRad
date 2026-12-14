function test_suite = test_calculateProbabilisticQuantities
% Tests for matRad_calculateProbabilisticQuantities, in particular that the
% scenario probabilities are paired with the dose influence of the same
% scenario for multiple and sparse CT scenarios (#935)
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

test_functions = localfunctions();

initTestSuite;

function [dij, cst, pln] = helper_syntheticProblem(model)
numOfVoxels = 6;
numOfBixels = 2;
voi = [2; 3; 5];

dij = struct();
dij.doseGrid.numOfVoxels = numOfVoxels;
dij.totalNumOfBixels = numOfBixels;
dij.physicalDose = cell(size(model.scenMask));
for scenIx = model.scenNum2scenIx()'
    % dose influence depends on the full scenario index
    dij.physicalDose{scenIx} = sparse(scenIx * reshape(1:numOfVoxels * numOfBixels, numOfVoxels, numOfBixels));
end

objective = DoseObjectives.matRad_SquaredDeviation(1, 1);
objective.robustness = 'PROB';
cst = {0, 'Target', 'TARGET', repmat({voi}, 1, model.numOfAvailableCtScen), struct(), {objective}};

pln = struct();
pln.multScen = model;
pln.bioModel = struct('bioOpt', false);

function [expDose, omega] = helper_reference(dij, cst, model, ctScenIds)
% Reference with explicit pairing of scenario number and dose influence,
% scenario probabilities conditional on the CT scenarios ctScenIds
voi = cst{1, 4}{1};
isInCt = ismember(model.linearMask(:, 1), ctScenIds);
probSum = sum(model.scenProb(isInCt));
expDose = sparse(dij.doseGrid.numOfVoxels, dij.totalNumOfBixels);
omega = zeros(dij.totalNumOfBixels);
for s = 1:model.totNumScen
    if ~ismember(model.linearMask(s, 1), ctScenIds)
        continue
    end
    D = dij.physicalDose{model.sub2scenIx(model.linearMask(s, 1), model.linearMask(s, 2), model.linearMask(s, 3))};
    p = model.scenProb(s) / probSum;
    expDose = expDose + p * D;
    omega = omega + p * (D(voi, :)' * D(voi, :));
end
omega = omega - expDose(voi, :)' * expDose(voi, :);

function test_phaseModeMultipleCtScenarios
ct.numOfCtScen = 3;
model = matRad_WorstCaseScenarios(ct);
model.ctScenProb = [1 0.2; 2 0.3; 3 0.5];
[dij, cst, pln] = helper_syntheticProblem(model);

dij = matRad_calculateProbabilisticQuantities(dij, cst, pln, 'phase');

for ctScen = 1:3
    [expDose, omega] = helper_reference(dij, cst, model, ctScen);
    assertElementsAlmostEqual(full(dij.physicalDoseExp{ctScen}), full(expDose));
    assertElementsAlmostEqual(dij.physicalDoseOmega{1, ctScen}, omega);
end

function test_phaseModeExpectationIsConditionalOnCtScenario
% the expected influence of a CT scenario does not scale with the
% probability of the CT scenario: identical influence on all scenarios of a
% CT scenario gives back exactly that influence
ct.numOfCtScen = 3;
model = matRad_WorstCaseScenarios(ct);
model.ctScenProb = [1 0.2; 2 0.3; 3 0.5];
[dij, cst, pln] = helper_syntheticProblem(model);
for scenIx = model.scenNum2scenIx()'
    [ctScen, ~, ~] = ind2sub(size(dij.physicalDose), scenIx);
    dij.physicalDose{scenIx} = sparse(ctScen * ones(dij.doseGrid.numOfVoxels, dij.totalNumOfBixels));
end

dij = matRad_calculateProbabilisticQuantities(dij, cst, pln, 'phase');

for ctScen = 1:3
    assertElementsAlmostEqual(full(dij.physicalDoseExp{ctScen}), ctScen * ones(dij.doseGrid.numOfVoxels, dij.totalNumOfBixels));
    assertElementsAlmostEqual(dij.physicalDoseOmega{1, ctScen}, zeros(dij.totalNumOfBixels), 'absolute', 1e-10);
end

function test_omegaGivesIntegralVariance
% w' * Omega * w is the probability weighted second moment of the VOI dose
% minus the squared expected VOI dose (weights p, not p^2)
ct.numOfCtScen = 1;
model = matRad_WorstCaseScenarios(ct);
[dij, cst, pln] = helper_syntheticProblem(model);
dij = matRad_calculateProbabilisticQuantities(dij, cst, pln, 'phase');

voi = cst{1, 4}{1};
w = [0.7; 1.3];
secondMoment = 0;
expDose = zeros(numel(voi), 1);
condScenProb = model.scenProb(:) ./ sum(model.scenProb);
for s = 1:model.totNumScen
    d = dij.physicalDose{model.sub2scenIx(model.linearMask(s, 1), model.linearMask(s, 2), model.linearMask(s, 3))}(voi, :) * w;
    secondMoment = secondMoment + condScenProb(s) * (d' * d);
    expDose = expDose + condScenProb(s) * d;
end
assertElementsAlmostEqual(w' * dij.physicalDoseOmega{1, 1} * w, secondMoment - expDose' * expDose, 'relative', 1e-10);

function test_phaseModeSparseCtScenarios
ct.numOfCtScen = 3;
model = matRad_WorstCaseScenarios(ct);
model.ctScenProb = [3 0.5; 2 0.5];
[dij, cst, pln] = helper_syntheticProblem(model);

dij = matRad_calculateProbabilisticQuantities(dij, cst, pln);

assertTrue(isempty(dij.physicalDoseExp{1}));
for ctScen = [2 3]
    [expDose, omega] = helper_reference(dij, cst, model, ctScen);
    assertElementsAlmostEqual(full(dij.physicalDoseExp{ctScen}), full(expDose));
    assertElementsAlmostEqual(dij.physicalDoseOmega{1, ctScen}, omega);
end

function test_allModeMultipleCtScenarios
ct.numOfCtScen = 2;
model = matRad_RandomScenarios(ct);
model.nSamples = 4;
[dij, cst, pln] = helper_syntheticProblem(model);

dij = matRad_calculateProbabilisticQuantities(dij, cst, pln, 'all');

[expDose, omega] = helper_reference(dij, cst, model, [1 2]);
assertEqual(numel(dij.physicalDoseExp), 1);
assertElementsAlmostEqual(full(dij.physicalDoseExp{1}), full(expDose));
assertElementsAlmostEqual(dij.physicalDoseOmega{1, 1}, omega);

function test_allModeUsesUnionOfVoiVoxels
% the VOI changes between the CT scenarios: 'all' uses the union of the
% contours, 'phase' the contour of each CT scenario
ct.numOfCtScen = 2;
model = matRad_WorstCaseScenarios(ct);
[dij, cst, pln] = helper_syntheticProblem(model);
cst{1, 4} = {[2; 3], [3; 5]};

dijAll = matRad_calculateProbabilisticQuantities(dij, cst, pln, 'all');
cstUnion = cst;
cstUnion{1, 4} = {[2; 3; 5]};
[expDose, omega] = helper_reference(dij, cstUnion, model, [1 2]);
assertEqual(size(dijAll.physicalDoseOmega), [1 1]);
assertElementsAlmostEqual(full(dijAll.physicalDoseExp{1}), full(expDose));
assertElementsAlmostEqual(dijAll.physicalDoseOmega{1, 1}, omega);

dijPhase = matRad_calculateProbabilisticQuantities(dij, cst, pln, 'phase');
for ctScen = 1:2
    cstCt = cst;
    cstCt{1, 4} = cst{1, 4}(ctScen);
    [~, omega] = helper_reference(dij, cstCt, model, ctScen);
    assertElementsAlmostEqual(dijPhase.physicalDoseOmega{1, ctScen}, omega);
end

function test_prepareProbabilisticDijFollowsProb4D
ct.numOfCtScen = 2;
model = matRad_WorstCaseScenarios(ct);
[dij, cst, pln] = helper_syntheticProblem(model);

pln.propOpt.prob4D = 'all';
dijAll = matRad_ExpectedDose.prepareProbabilisticDij(dij, cst, pln);
assertEqual(numel(dijAll.physicalDoseExp), 1);

% precomputed quantities of the other mode are recomputed
pln.propOpt.prob4D = 'phase';
dijPhase = matRad_ExpectedDose.prepareProbabilisticDij(dijAll, cst, pln);
assertEqual(numel(dijPhase.physicalDoseExp), 2);

% without prob4D, precomputed quantities are kept
dijKept = matRad_ExpectedDose.prepareProbabilisticDij(dijAll, cst, rmfield(pln, 'propOpt'));
assertEqual(numel(dijKept.physicalDoseExp), 1);

% default without precomputed quantities: per CT scenario
dijDefault = matRad_ExpectedDose.prepareProbabilisticDij(dij, cst, rmfield(pln, 'propOpt'));
assertEqual(numel(dijDefault.physicalDoseExp), 2);

pln.propOpt.prob4D = 'none';
assertExceptionThrown(@() matRad_ExpectedDose.prepareProbabilisticDij(dij, cst, pln), 'matRad:Error');
