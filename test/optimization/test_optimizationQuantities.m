function test_suite = test_optimizationQuantities

test_functions = localfunctions();

initTestSuite;

function test_availableQuantities
names = {matRad_OptimizationQuantity.getAvailableQuantities().quantityName};
expected = {'physicalDose', 'alphaDose', 'sqrtBetaDose', 'LETxDose', 'LETd', 'effect', 'RBExDose', 'BED', ...
            'expectedDose', 'doseVariance'};
assertTrue(all(ismember(expected, names)));
% deprecated name, only accepted as an alias of RBExDose
assertFalse(any(strcmp(names, 'constantRBExDose')));

function test_quantityClassHierarchy
% matRad_OptimizationQuantity -> matRad_FluenceDependentQuantity -> distribution / scalar quantity -> concrete quantities
classList = matRad_OptimizationQuantity.getAvailableQuantities();
assertFalse(isempty(classList));
for i = 1:numel(classList)
    quantity = matRad_OptimizationQuantity.create(classList(i).quantityName);
    assertTrue(isa(quantity, 'matRad_OptimizationQuantity'));
    assertTrue(isa(quantity, 'matRad_FluenceDependentQuantity'));
    assertTrue(isa(quantity, 'matRad_DistributionQuantity') || isa(quantity, 'matRad_ScalarQuantity'));
end
assertTrue(isa(helper_quantity('physicalDose'), 'matRad_DijQuantity'));
assertTrue(isa(helper_quantity('effect'), 'matRad_DistributionQuantity'));
assertFalse(isa(helper_quantity('effect'), 'matRad_ScalarQuantity'));

% the abstract classes are not offered as quantities
classNames = {classList.className};
abstractClasses = {'matRad_OptimizationQuantity', 'matRad_FluenceDependentQuantity', 'matRad_DistributionQuantity', ...
                   'matRad_ScalarQuantity', 'matRad_DijQuantity'};
assertFalse(any(ismember(abstractClasses, classNames)));

function test_fluenceDependentInterface
% computation, cache and scenario flags are available on every quantity
[dij, w] = helper_quantityDij(true);
quantity = helper_quantity('physicalDose');
assertEqual(quantity.getResultSize(dij), dij.doseGrid.numOfVoxels);
assertFalse(quantity.isEvaluatedPerCtScenario());
assertFalse(quantity.isAccumulatedOverCtScenarios(dij));
d = quantity.getResult(dij, w, 1);
assertEqual(d, quantity.computeQuantity(dij, w, 1));
assertEqual(quantity.wCache, w);
assertEqual(numel(quantity.dCache), 1);
quantity.reset();
assertTrue(isempty(quantity.dCache) && isempty(quantity.wCache));
% the fraction rule is part of the top-level class
assertEqual(quantity.getFractionExponent(), 1);

function test_unknownQuantityFails
assertExceptionThrown(@() matRad_OptimizationQuantity.create('notAQuantity'), 'matRad:Error');

function test_dijQuantityValues
[dij, w] = helper_quantityDij(true);
assertElementsAlmostEqual(helper_eval('physicalDose', dij, w), dij.physicalDose{1} * w);
assertElementsAlmostEqual(helper_eval('alphaDose', dij, w), dij.mAlphaDose{1} * w);
assertElementsAlmostEqual(helper_eval('sqrtBetaDose', dij, w), dij.mSqrtBetaDose{1} * w);
assertElementsAlmostEqual(helper_eval('LETxDose', dij, w), dij.mLETDose{1} * w);

function test_biologicalQuantityValues
[dij, w] = helper_quantityDij(true);
effect = dij.mAlphaDose{1} * w + (dij.mSqrtBetaDose{1} * w).^2;
assertElementsAlmostEqual(helper_eval('effect', dij, w), effect);
ix = dij.ixDose{1};
BED = zeros(size(effect));
BED(ix) = effect(ix) ./ dij.ax{1}(ix);
assertElementsAlmostEqual(helper_eval('BED', dij, w), BED);
RBExDose = zeros(size(effect));
RBExDose(ix) = sqrt(effect(ix) ./ dij.bx{1}(ix) + dij.gamma{1}(ix).^2) - dij.gamma{1}(ix);
assertElementsAlmostEqual(helper_eval('RBExDose', dij, w), RBExDose);
% dij.gamma is not needed
assertElementsAlmostEqual(helper_eval('RBExDose', rmfield(dij, 'gamma'), w), RBExDose);
% the dij holds LQ dose influence and a constant RBE: the constant RBE is
% used on request only
quantity = helper_quantity('RBExDose');
quantity.calculationPath = 'constantRBE';
assertElementsAlmostEqual(quantity.getResult(dij, w, 1), dij.RBE * dij.physicalDose{1} * w);

function test_RBExDoseWithoutBeta
% voxels with bx == 0 and ax > 0: RBExDose = effect / ax. Voxels without
% tissue parameters and voxels without dose stay zero.
[dij, w] = helper_quantityDij(false);
dij = rmfield(dij, 'gamma');
dij.ax = {[0.1; 0.2; 0.3; 0; 0]};
dij.bx = {[0.05; 0; 0; 0; 0]};
dij.ixDose = {dij.bx{1} ~= 0};
dose = dij.physicalDose{1} * w;
quantity = helper_quantity('RBExDose');
quantity.calculationPath = 'LQ';
RBExDose = quantity.getResult(dij, w, 1);
assertTrue(all(isfinite(RBExDose)));
% the effect from the tissue parameters is ax .* dose + bx .* dose.^2, so RBExDose is the dose
assertElementsAlmostEqual(RBExDose(1:3), dose(1:3));
assertEqual(RBExDose(4:5), [0; 0]);

c = (1:dij.doseGrid.numOfVoxels)' / dij.doseGrid.numOfVoxels;
f = @(x) c' * helper_evalInstance(quantity, dij, x);
grad = quantity.projectGradient(dij, c, w, 1);
assertTrue(all(isfinite(grad)));
assertElementsAlmostEqual(grad, helper_finiteDifference(f, w), 'relative', 1e-5);

function test_RBExDoseIsStableForSmallBeta
% the gamma form sqrt(effect / bx + gamma^2) - gamma cancels for bx -> 0
[dij, w] = helper_quantityDij(false);
dij.bx = {[1e-18; 1e-18; 1e-18; 0; 1e-18]};
dij.ixDose = {dij.bx{1} ~= 0};
dose = dij.physicalDose{1} * w;
quantity = helper_quantity('RBExDose');
quantity.calculationPath = 'LQ';
RBExDose = quantity.getResult(dij, w, 1);
assertElementsAlmostEqual(RBExDose([1 2 3 5]), dose([1 2 3 5]), 'relative', 1e-10);

function test_LETdIsDoseAveragedLET
% LETxDose ./ physicalDose, exactly zero in voxels without dose (voxel 4)
[dij, w] = helper_quantityDij(true);
dose = dij.physicalDose{1} * w;
LETxDose = dij.mLETDose{1} * w;
LETd = helper_eval('LETd', dij, w);
assertEqual(dose(4), 0);
assertEqual(LETd(4), 0);
assertTrue(all(isfinite(LETd)));
ix = dose > 0;
assertElementsAlmostEqual(LETd(ix), LETxDose(ix) ./ dose(ix));
assertTrue(all(LETd(ix) > 1) && all(LETd(ix) < 4));
% independent of the weight scale, unlike LETxDose
assertElementsAlmostEqual(helper_eval('LETd', dij, 3 * w), LETd);
assertElementsAlmostEqual(helper_eval('LETxDose', dij, 3 * w), 3 * LETxDose);

function test_LETdGradientWithZeroDoseVoxels
% no dose at all (w = 0) and a voxel without dose: finite, zero gradient
[dij, w] = helper_quantityDij(true);
quantity = helper_quantity('LETd');
c = ones(dij.doseGrid.numOfVoxels, 1);
assertEqual(quantity.getResult(dij, zeros(size(w)), 1), zeros(dij.doseGrid.numOfVoxels, 1));
assertEqual(full(quantity.projectGradient(dij, c, zeros(size(w)), 1)), zeros(size(w)));

% the gradient wrt the voxel without dose does not contribute
e4 = zeros(dij.doseGrid.numOfVoxels, 1);
e4(4) = 1;
assertEqual(full(quantity.projectGradient(dij, e4, w, 1)), zeros(size(w)));
grad = quantity.projectGradient(dij, c + 5 * e4, w, 1);
assertTrue(all(isfinite(grad)));
assertElementsAlmostEqual(grad, quantity.projectGradient(dij, c, w, 1));

% sparse matrix gradient as passed by the constraint Jacobian
C = sparse([1 0; 0 2; 1 1; 4 4; 3 0]);
J = quantity.projectGradient(dij, C, w, 1);
assertEqual(size(J), [dij.totalNumOfBixels 2]);
for k = 1:2
    f = @(x) full(C(:, k))' * helper_evalInstance(quantity, dij, x);
    assertElementsAlmostEqual(full(J(:, k)), helper_finiteDifference(f, w), 'relative', 1e-5);
end

function test_effectWithoutAlphaBetaDij
% the fallback uses the physical dose, dij.RBE (set in the helper) is ignored
[dij, w] = helper_quantityDij(false);
dose = dij.physicalDose{1} * w;
effect = dij.ax{1} .* dose + dij.bx{1} .* dose.^2;
assertElementsAlmostEqual(helper_eval('effect', dij, w), effect);

function test_gradientsMatchFiniteDifferences
for withAlphaBetaDij = [true false]
    [dij, w] = helper_quantityDij(withAlphaBetaDij);
    % RBExDose: LQ inversion with, constant RBE without alpha / beta dose influence
    names = {'physicalDose', 'alphaDose', 'sqrtBetaDose', 'effect', 'RBExDose', 'BED'};
    if withAlphaBetaDij
        names = [names {'LETxDose', 'LETd'}];
    end
    c = (1:dij.doseGrid.numOfVoxels)' / dij.doseGrid.numOfVoxels;
    for name = names
        quantity = helper_quantity(name{1});
        f = @(x) c' * helper_evalInstance(quantity, dij, x);
        grad = quantity.projectGradient(dij, c, w, 1);
        assertElementsAlmostEqual(grad, helper_finiteDifference(f, w), 'relative', 1e-5);
    end
end

function test_matrixGradientEqualsColumnwiseGradient
% sparse (as passed by the constraint Jacobian) and full matrix gradients,
% with and without the alpha / sqrt(beta) dose influence, scalar and voxel-wise RBE
C = sparse([1 0; 0 2; 1 1; 0 0; 3 0]);
names = {'physicalDose', 'alphaDose', 'sqrtBetaDose', 'effect', 'RBExDose', 'BED'};
for withAlphaBetaDij = [true false]
    for voxelWiseRBE = [false true]
        [dij, w] = helper_quantityDij(withAlphaBetaDij);
        if voxelWiseRBE
            dij.RBE = [1.1; 1.2; 1; 1.1; 1.3];
        end
        for name = names
            quantity = helper_quantity(name{1});
            quantity.getResult(dij, w, 1);
            J = quantity.projectGradient(dij, C, w, 1);
            JFull = quantity.projectGradient(dij, full(C), w, 1);
            assertEqual(size(J), [dij.totalNumOfBixels 2]);
            assertElementsAlmostEqual(full(J), full(JFull));
            assertElementsAlmostEqual(full(J(:, 1)), quantity.projectGradient(dij, full(C(:, 1)), w, 1));
            assertElementsAlmostEqual(full(J(:, 2)), quantity.projectGradient(dij, full(C(:, 2)), w, 1));
        end
    end
end

function test_resultIsCachedForSameWeights
[dij, w] = helper_quantityDij(true);
quantity = matRad_OptimizationQuantity.create('physicalDose');
d1 = quantity.getResult(dij, w, 1);
dijChanged = dij;
dijChanged.physicalDose{1} = 2 * dij.physicalDose{1};
assertEqual(quantity.getResult(dijChanged, w, 1), d1);
assertElementsAlmostEqual(quantity.getResult(dijChanged, 2 * w, 1), 4 * d1);

function test_backProjectionInstantiatesSharedSubquantities
cst = helper_cst({'', 'RBExDose', 'BED'});
bp = matRad_BackProjection();
bp.defaultQuantity = 'physicalDose';
bp.instantiateQuantities(cst);
assertEqual(sort(bp.optimizationQuantities), sort({'physicalDose', 'RBExDose'}));
assertEqual(bp.constraintQuantities, {'BED'});
assertTrue(all(isfield(bp.quantities, {'physicalDose', 'RBExDose', 'BED', 'effect', 'alphaDose', 'sqrtBetaDose'})));
% RBExDose and BED share the effect instance of the back projection: a
% result computed through one handle fills the cache seen through the others
% (handle comparison with == is not available in Octave)
[dij, w] = helper_quantityDij(true);
assertTrue(isempty(bp.quantities.effect.wCache));
assertTrue(isempty(bp.quantities.BED.subQuantities.effect.wCache));
bp.quantities.RBExDose.subQuantities.effect.getResult(dij, w, 1);
assertEqual(bp.quantities.effect.wCache, w);
assertEqual(bp.quantities.BED.subQuantities.effect.wCache, w);
bp.quantities.effect.reset();
assertTrue(isempty(bp.quantities.RBExDose.subQuantities.effect.wCache));
assertTrue(isempty(bp.quantities.BED.subQuantities.effect.wCache));

function test_backProjectionComputeAndGradient
[dij, w] = helper_quantityDij(true);
cst = helper_cst({'physicalDose', 'effect', 'effect'});
bp = matRad_BackProjection();
bp.instantiateQuantities(cst);
bp.compute(dij, w);
d = bp.GetResult();
assertElementsAlmostEqual(d.physicalDose{1}, dij.physicalDose{1} * w);
assertFalse(isfield(d, 'BED'));

c = ones(dij.doseGrid.numOfVoxels, 1);
fGrad.physicalDose = {c};
fGrad.effect = {c};
bp.computeGradient(dij, fGrad, w);
expected = bp.quantities.physicalDose.projectGradient(dij, c, w, 1) + bp.quantities.effect.projectGradient(dij, c, w, 1);
assertElementsAlmostEqual(bp.GetGradient(), expected);

function test_setBiologicalDosePrescriptions
obj = DoseObjectives.matRad_SquaredOverdosing(1, 2);
obj = matRad_Effect.setBiologicalDosePrescriptions(obj, 0.5, 0.05);
assertElementsAlmostEqual(obj.parameters{1}, 1.2);
obj = DoseObjectives.matRad_SquaredOverdosing(1, 2);
obj = matRad_BED.setBiologicalDosePrescriptions(obj, 0.5, 0.05);
assertElementsAlmostEqual(obj.parameters{1}, 2.4);
obj = DoseObjectives.matRad_SquaredOverdosing(1, 2);
obj = matRad_RBExDose.setBiologicalDosePrescriptions(obj, 0.5, 0.05);
assertElementsAlmostEqual(obj.parameters{1}, 2);

function test_quantityStructRoundTrip
obj = DoseObjectives.matRad_SquaredOverdosing(1, 2);
obj.quantity = 'LETxDose';
s = struct(obj);
assertEqual(s.quantity, 'LETxDose');
obj2 = matRad_DoseOptimizationFunction.createInstanceFromStruct(s);
assertEqual(obj2.quantity, 'LETxDose');

function test_deprecatedProjectionsSetDefaultQuantity
assertEqual(matRad_DoseProjection().defaultQuantity, 'physicalDose');
bp = matRad_ConstantRBEProjection();
assertEqual(bp.defaultQuantity, 'RBExDose');
assertEqual(bp.getQuantity('RBExDose').calculationPath, 'constantRBE');
assertEqual(matRad_EffectProjection().defaultQuantity, 'effect');
assertEqual(matRad_VariableRBEProjection().defaultQuantity, 'RBExDose');
assertEqual(matRad_BEDProjection().defaultQuantity, 'BED');

function test_physicalDoseHonorsScaleFactor
[dij, w] = helper_quantityDij(true);
dij.scaleFactor = 2.5;
assertElementsAlmostEqual(helper_eval('physicalDose', dij, w), dij.physicalDose{1} * (2.5 * w));
quantity = helper_quantity('physicalDose');
fGrad = [1; 0; 2; 0; 1];
f = @(x) fGrad' * quantity.computeQuantity(dij, x, 1);
assertElementsAlmostEqual(quantity.projectGradient(dij, fGrad, w, 1), helper_finiteDifference(f, w));

function test_backProjectionWithoutCstUsesDefaultQuantity
[dij, w] = helper_quantityDij(true);
bp = matRad_BackProjection();
bp.defaultQuantity = 'LETxDose';
bp.compute(dij, w);
d = bp.GetResult();
assertEqual(fieldnames(d), {'LETxDose'});
assertElementsAlmostEqual(d.LETxDose{1}, dij.mLETDose{1} * w);

function test_expectedDoseAndDoseVariance
[dij, w] = helper_probabilisticDij();
assertElementsAlmostEqual(helper_eval('expectedDose', dij, w), dij.physicalDoseExp{1} * w);
assertElementsAlmostEqual(helper_eval('doseVariance', dij, w), [w' * dij.physicalDoseOmega{1} * w; 0]);

% gradients against finite differences, with matrix input
fGradExp = [1 0; 0 2; 1 1; 0 0; 3 0];
fGradVar = [2 1; 5 0];
for c = 1:2
    q = helper_quantity('expectedDose');
    f = @(x) fGradExp(:, c)' * q.computeQuantity(dij, x, 1);
    gExp = q.projectGradient(dij, fGradExp, w, 1);
    assertElementsAlmostEqual(gExp(:, c), helper_finiteDifference(f, w));

    q = helper_quantity('doseVariance');
    f = @(x) fGradVar(:, c)' * q.computeQuantity(dij, x, 1);
    gVar = q.projectGradient(dij, fGradVar, w, 1);
    assertElementsAlmostEqual(gVar(:, c), helper_finiteDifference(f, w), 'relative', 1e-6);
end

function test_doseVarianceIsScalarPerStructure
[dij, ~] = helper_probabilisticDij();
quantity = helper_quantity('doseVariance');
assertTrue(isa(quantity, 'matRad_ScalarQuantity'));
assertEqual(quantity.getResultSize(dij), 2);
assertTrue(isa(helper_quantity('expectedDose'), 'matRad_DistributionQuantity'));

function test_probabilisticQuantitiesNeedScenarioModel
[dij, ~] = helper_quantityDij(true);
cst = helper_cst({'physicalDose', 'physicalDose', 'physicalDose'});
quantity = helper_quantity('expectedDose');
assertExceptionThrown(@() quantity.prepareDij(dij, cst), 'matRad:Error');

function test_probRobustnessOnlyForPhysicalDose
bp = matRad_BackProjection();
cst = helper_cst({'RBExDose', 'RBExDose', 'RBExDose'});
cst{1, 6}{1}.robustness = 'PROB';
assertExceptionThrown(@() bp.instantiateQuantities(cst), 'matRad:Error');

cst = helper_cst({'physicalDose', 'physicalDose', 'physicalDose'});
cst{1, 6}{1}.robustness = 'PROB';
bp.instantiateQuantities(cst);
assertTrue(all(ismember({'doseVariance', 'expectedDose', 'physicalDose'}, bp.optimizationQuantities)));
assertEqual(bp.getEvaluatedQuantityName(cst{1, 6}{1}), 'expectedDose');

function [dij, w] = helper_probabilisticDij()
[dij, w] = helper_quantityDij(true);
dij.physicalDoseExp = {0.9 * dij.physicalDose{1}};
A = [1 0.2 0; 0.1 1 0.3; 0 0.4 0.8];
dij.physicalDoseOmega = {A' * A; []};

function [dij, w] = helper_quantityDij(withAlphaBetaDij)
numOfVoxels = 5;
dij.doseGrid.numOfVoxels = numOfVoxels;
dij.totalNumOfBixels = 3;
dij.physicalDose = {sparse([1 0 0.5; 0.2 1 0; 0 0.3 1; 0 0 0; 0.5 0.5 0.5])};
if withAlphaBetaDij
    dij.mAlphaDose = {dij.physicalDose{1} .* 0.3};
    dij.mSqrtBetaDose = {dij.physicalDose{1} .* sqrt(0.04)};
    % LET varies per bixel so that the dose-averaged LET depends on the weights
    dij.mLETDose = {dij.physicalDose{1} * diag([2 3 1.5])};
end
dij.ax = {[0.1; 0.2; 0.3; 0; 0.1]};
dij.bx = {[0.05; 0.05; 0.03; 0; 0.02]};
dij.ixDose = {dij.bx{1} ~= 0};
dij.gamma = {zeros(numOfVoxels, 1)};
dij.gamma{1}(dij.ixDose{1}) = dij.ax{1}(dij.ixDose{1}) ./ (2 * dij.bx{1}(dij.ixDose{1}));
dij.RBE = 1.1;
w = [1; 2; 0.5];

function quantity = helper_quantity(name)
bp = matRad_BackProjection();
quantity = bp.addQuantity(name);

function d = helper_eval(name, dij, w)
d = helper_evalInstance(helper_quantity(name), dij, w);

function d = helper_evalInstance(quantity, dij, w)
d = quantity.getResult(dij, w, 1);

function g = helper_finiteDifference(f, w)
h = 1e-6;
g = zeros(size(w));
for i = 1:numel(w)
    e = zeros(size(w));
    e(i) = h;
    g(i) = (f(w + e) - f(w - e)) / (2 * h);
end

function cst = helper_cst(quantities)
% Two objectives and one constraint on a single target
cst = cell(1, 6);
cst{1, 1} = 0;
cst{1, 2} = 'Target';
cst{1, 3} = 'TARGET';
cst{1, 4} = {[1; 2; 3]};
cst{1, 5} = struct('alphaX', 0.1, 'betaX', 0.05);
obj1 = DoseObjectives.matRad_SquaredDeviation(100, 2);
obj1.quantity = quantities{1};
obj2 = DoseObjectives.matRad_SquaredOverdosing(10, 2);
obj2.quantity = quantities{2};
constr = DoseConstraints.matRad_MinMaxDose(0, 3);
constr.quantity = quantities{3};
cst{1, 6} = {obj1, obj2, constr};
