function test_suite = test_optimizationQuantityScenarios
% Tests for the scenario handling of the optimization quantities: dose
% influence per scenario, tissue parameters per CT scenario, result caching
% per scenario and quantities that exist once per CT scenario (expectedDose,
% doseVariance) on a dij with 2 CT scenarios x 2 setup scenarios.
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

function test_dijQuantityUsesInfluenceOfScenario
[dij, w] = helper_scenarioDij();
for name = {'physicalDose', 'LETxDose'}
    quantity = helper_quantity(name{1});
    for scen = 1:4
        if strcmp(name{1}, 'physicalDose')
            D = dij.physicalDose{scen};
        else
            D = dij.mLETDose{scen};
        end
        assertElementsAlmostEqual(quantity.getResult(dij, w, scen), D * w);
    end
end

function test_biologicalQuantitiesUseTissueOfCtScenario
% scenario 4 is CT scenario 2 with a setup error: the dose influence of
% scenario 4 and the tissue parameters of CT scenario 2 are used
[dij, w] = helper_scenarioDij();
dose = dij.physicalDose{4} * w;
ax = dij.ax{2};
bx = dij.bx{2};
effect = ax .* dose + bx .* dose.^2;
assertElementsAlmostEqual(helper_quantity('effect').getResult(dij, w, 4), effect);

ix = dij.ixDose{2};
BED = zeros(size(effect));
BED(ix) = effect(ix) ./ ax(ix);
assertElementsAlmostEqual(helper_quantity('BED').getResult(dij, w, 4), BED);

gamma = dij.gamma{2};
RBExDose = zeros(size(effect));
RBExDose(ix) = sqrt(effect(ix) ./ bx(ix) + gamma(ix).^2) - gamma(ix);
% the dij has no LQ dose influence but a constant RBE: request the LQ inversion
quantity = helper_quantity('RBExDose');
quantity.calculationPath = 'LQ';
assertElementsAlmostEqual(quantity.getResult(dij, w, 4), RBExDose);
assertElementsAlmostEqual(helper_quantity('RBExDose').getResult(dij, w, 4), dij.RBE * dose);

function test_LETdUsesInfluenceOfScenario
[dij, w] = helper_scenarioDij();
quantity = helper_quantity('LETd');
for scen = 1:4
    dose = dij.physicalDose{scen} * w;
    LETd = zeros(size(dose));
    LETd(dose > 0) = (dij.mLETDose{scen}(dose > 0, :) * w) ./ dose(dose > 0);
    assertElementsAlmostEqual(quantity.getResult(dij, w, scen), LETd);
end

function test_gradientsOnErrorScenarioOfSecondCt
[dij, w] = helper_scenarioDij();
c = (1:dij.doseGrid.numOfVoxels)';
for name = {'physicalDose', 'LETxDose', 'LETd', 'alphaDose', 'sqrtBetaDose', 'effect', 'RBExDose', 'BED'}
    quantity = helper_quantity(name{1});
    f = @(x) c' * helper_quantity(name{1}).computeQuantity(dij, x, 4);
    grad = quantity.projectGradient(dij, c, w, 4);
    assertElementsAlmostEqual(grad, helper_finiteDifference(f, w), 'relative', 1e-5);
end

function test_cacheIsKeptPerScenario
[dij, w] = helper_scenarioDij();
quantity = helper_quantity('physicalDose');
d1 = quantity.getResult(dij, w, 1);
d4 = quantity.getResult(dij, w, 4);
assertFalse(isequal(d1, d4));

% same weights: both scenarios come from the cache
dijChanged = dij;
dijChanged.physicalDose = cellfun(@(D) 2 * D, dij.physicalDose, 'UniformOutput', false);
assertEqual(quantity.getResult(dijChanged, w, 1), d1);
assertEqual(quantity.getResult(dijChanged, w, 4), d4);

% new weights invalidate all scenarios
assertElementsAlmostEqual(quantity.getResult(dijChanged, w + 1, 4), dijChanged.physicalDose{4} * (w + 1));
assertElementsAlmostEqual(quantity.getResult(dijChanged, w + 1, 1), dijChanged.physicalDose{1} * (w + 1));

function test_onlyProbabilisticQuantitiesArePerCtScenario
for name = {'physicalDose', 'LETxDose', 'LETd', 'alphaDose', 'sqrtBetaDose', 'effect', 'RBExDose', 'BED'}
    assertFalse(helper_quantity(name{1}).isEvaluatedPerCtScenario());
end
assertTrue(helper_quantity('expectedDose').isEvaluatedPerCtScenario());
assertTrue(helper_quantity('doseVariance').isEvaluatedPerCtScenario());

function test_expectedDoseAndVarianceOfCtScenario
% any scenario of a CT scenario gives the expectation of that CT scenario
[dij, w] = helper_scenarioDij();
expectedDose = helper_quantity('expectedDose');
doseVariance = helper_quantity('doseVariance');
for scen = 1:4
    ctScen = 2 - mod(scen, 2); % 1, 2, 1, 2
    assertElementsAlmostEqual(expectedDose.getResult(dij, w, scen), dij.physicalDoseExp{ctScen} * w);
    expectedVariance = [w' * dij.physicalDoseOmega{1, ctScen} * w; w' * dij.physicalDoseOmega{2, ctScen} * w];
    assertElementsAlmostEqual(doseVariance.getResult(dij, w, scen), expectedVariance);
end

function test_quantitiesAccumulatedOverAllCtScenarios
% pln.propOpt.prob4D = 'all': a single expectation / Omega column used for
% every scenario and evaluated once
[dij, w] = helper_scenarioDij();
expectedDose = helper_quantity('expectedDose');
doseVariance = helper_quantity('doseVariance');
assertFalse(expectedDose.isAccumulatedOverCtScenarios(dij));
assertFalse(doseVariance.isAccumulatedOverCtScenarios(dij));

dij.physicalDoseExp = {0.5 * (dij.physicalDoseExp{1} + dij.physicalDoseExp{2})};
dij.physicalDoseOmega = dij.physicalDoseOmega(:, 1);
assertTrue(expectedDose.isAccumulatedOverCtScenarios(dij));
assertTrue(doseVariance.isAccumulatedOverCtScenarios(dij));
for scen = 1:4
    assertElementsAlmostEqual(expectedDose.getResult(dij, w, scen), dij.physicalDoseExp{1} * w);
    assertElementsAlmostEqual(doseVariance.getResult(dij, w, scen), ...
                              [w' * dij.physicalDoseOmega{1} * w; w' * dij.physicalDoseOmega{2} * w]);
end
assertFalse(helper_quantity('physicalDose').isAccumulatedOverCtScenarios(dij));

bp = matRad_BackProjection();
bp.scenarios = 1:4;
bp.nominalCtScenarios = [1 2];
assertEqual(bp.getEvaluationScenarios('expectedDose', dij), 1);
assertEqual(bp.getEvaluationScenarios('doseVariance', dij), 1);
assertEqual(bp.getEvaluationScenarios('physicalDose', dij), 1:4);

% only CT scenario 2 used for optimization
bp.scenarios = [2 4];
bp.nominalCtScenarios = 1;
assertEqual(bp.getEvaluationScenarios('expectedDose', dij), 2);

function test_probabilisticEvaluationVoxels
[dij, ~] = helper_scenarioDij();
bp = matRad_BackProjection();
bp.scenarios = 1:4;
bp.nominalCtScenarios = [1 2];
contours = {[1; 2], [2; 5]};

[scens, voxels] = bp.getProbabilisticEvaluation(dij, contours);
assertEqual(scens, [1 2]);
assertEqual(voxels, contours);

dij.physicalDoseExp = dij.physicalDoseExp(1);
[scens, voxels] = bp.getProbabilisticEvaluation(dij, contours);
assertEqual(scens, 1);
assertEqual(voxels, {[1; 2; 5]});

function test_evaluationScenariosOfBackProjection
[dij, ~] = helper_scenarioDij();
bp = matRad_BackProjection();
bp.scenarios = 1:4;
bp.nominalCtScenarios = [1 2];
assertEqual(bp.getEvaluationScenarios('physicalDose'), 1:4);
assertEqual(bp.getEvaluationScenarios('RBExDose'), 1:4);
assertEqual(bp.getEvaluationScenarios('expectedDose'), [1 2]);
assertEqual(bp.getEvaluationScenarios(bp.getQuantity('doseVariance')), [1 2]);

% only CT scenario 2 used for optimization
bp.scenarios = [2 4];
bp.nominalCtScenarios = 1;
assertEqual(bp.getEvaluationScenarios('physicalDose'), [2 4]);
assertEqual(bp.getEvaluationScenarios('expectedDose'), 2);

function test_emptyGradientMatchesEvaluationScenarios
[dij, ~] = helper_scenarioDij();
bp = matRad_BackProjection();
bp.scenarios = 1:4;
bp.nominalCtScenarios = [1 2];

grad = bp.getEmptyGradient(dij, 'physicalDose');
assertEqual(size(grad), size(dij.physicalDose));
assertTrue(all(cellfun(@(g) isequal(g, zeros(dij.doseGrid.numOfVoxels, 1)), grad(:))));

grad = bp.getEmptyGradient(dij, 'expectedDose');
assertEqual(find(~cellfun(@isempty, grad))', [1 2]);
assertEqual(grad{1}, zeros(dij.doseGrid.numOfVoxels, 1));

grad = bp.getEmptyGradient(dij, 'doseVariance');
assertEqual(find(~cellfun(@isempty, grad))', [1 2]);
assertEqual(grad{2}, zeros(2, 1));

function test_backProjectionGradientSumsOverScenarios
[dij, w] = helper_scenarioDij();
bp = matRad_BackProjection();
bp.defaultQuantity = 'effect';
bp.scenarios = 1:4;
bp.nominalCtScenarios = [1 2];
c = (1:dij.doseGrid.numOfVoxels)';
fGrad.effect = repmat({c}, size(dij.physicalDose));
bp.computeGradient(dij, fGrad, w);

expected = zeros(dij.totalNumOfBixels, 1);
for scen = 1:4
    expected = expected + bp.getQuantity('effect').projectGradient(dij, c, w, scen);
end
assertElementsAlmostEqual(bp.GetGradient(), expected);

function [dij, w] = helper_scenarioDij()
% 2 CT scenarios (rows) x 2 setup scenarios (columns), biological fields
% only as tissue parameters (alpha / beta dose from the physical dose)
numOfVoxels = 5;
dij.doseGrid.numOfVoxels = numOfVoxels;
dij.totalNumOfBixels = 3;
D = sparse([1 0 0.5; 0.2 1 0; 0 0.3 1; 0 0 0; 0.5 0.5 0.5]);
dij.physicalDose = {D, 0.9 * D; 1.2 * D(:, [2 3 1]), 1.1 * D(:, [3 1 2])};
dij.mLETDose = cellfun(@(X) 2.5 * X + 0.1 * spones(X), dij.physicalDose, 'UniformOutput', false);
dij.ax = {[0.1; 0.2; 0.3; 0; 0.1], [0.15; 0.1; 0.25; 0; 0.2]};
dij.bx = {[0.05; 0.05; 0.03; 0; 0.02], [0.03; 0.04; 0.05; 0; 0.01]};
dij.ixDose = cellfun(@(b) b ~= 0, dij.bx, 'UniformOutput', false);
dij.gamma = cell(1, 2);
for ct = 1:2
    dij.gamma{ct} = zeros(numOfVoxels, 1);
    ix = dij.ixDose{ct};
    dij.gamma{ct}(ix) = dij.ax{ct}(ix) ./ (2 * dij.bx{ct}(ix));
end
dij.RBE = 1.1;

% expectation and covariance per CT scenario with equal probabilities
voi = {[1; 2; 3], [4; 5]};
dij.physicalDoseExp = cell(1, 2);
dij.physicalDoseOmega = cell(2, 2);
for ct = 1:2
    D1 = dij.physicalDose{ct, 1};
    D2 = dij.physicalDose{ct, 2};
    dij.physicalDoseExp{ct} = 0.5 * (D1 + D2);
    for v = 1:2
        E = dij.physicalDoseExp{ct}(voi{v}, :);
        dij.physicalDoseOmega{v, ct} = full(0.5 * (D1(voi{v}, :)' * D1(voi{v}, :) + D2(voi{v}, :)' * D2(voi{v}, :)) - E' * E);
    end
end
w = [1; 2; 0.5];

function quantity = helper_quantity(name)
bp = matRad_BackProjection();
quantity = bp.addQuantity(name);

function g = helper_finiteDifference(f, w)
h = 1e-6;
g = zeros(size(w));
for i = 1:numel(w)
    e = zeros(size(w));
    e(i) = h;
    g(i) = (f(w + e) - f(w - e)) / (2 * h);
end
