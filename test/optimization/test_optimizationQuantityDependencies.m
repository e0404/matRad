function test_suite = test_optimizationQuantityDependencies
% tests how the optimization quantities depend on the dij and on each other:
% the computation of RBExDose chosen from the dij, the deprecated quantity
% name constantRBExDose, subquantities selected for a dij and shared between
% quantities (alphaDose / sqrtBetaDose through physicalDose), the weight
% scaling dij.scaleFactor, cyclic dependencies and empty scenarios

test_functions = localfunctions();

initTestSuite;

function test_RBExDosePathIsChosenFromDij
quantity = helper_quantity('RBExDose');
assertEqual(quantity.calculationPath, 'auto');
assertEqual(quantity.getCalculationPath(helper_dij('LQ')), 'LQ');
assertEqual(quantity.getCalculationPath(helper_dij('constantRBE')), 'constantRBE');
% LQ dose influence wins over a constant RBE in the same dij
assertEqual(quantity.getCalculationPath(helper_dij('both')), 'LQ');
% voxel-wise RBE
dij = helper_dij('constantRBE');
dij.RBE = [1.1; 1.2; 1; 1.1; 1.3];
assertEqual(quantity.getCalculationPath(dij), 'constantRBE');
% only one of the LQ matrices is not an LQ dij
dij = rmfield(helper_dij('both'), 'mSqrtBetaDose');
assertEqual(quantity.getCalculationPath(dij), 'constantRBE');

function test_RBExDoseWithoutBiologicalDijFails
% neither LQ dose influence nor a finite RBE: no silent RBE of 1
[dij, w] = helper_dij('physical');
quantity = helper_quantity('RBExDose');
assertExceptionThrown(@() quantity.getCalculationPath(dij), 'matRad:Error');
assertExceptionThrown(@() quantity.getResult(dij, w, 1), 'matRad:Error');
assertExceptionThrown(@() quantity.prepareDij(dij, helper_cst({'RBExDose'})), 'matRad:Error');
dij.RBE = NaN;
assertExceptionThrown(@() quantity.getCalculationPath(dij), 'matRad:Error');

bp = matRad_BackProjection();
assertExceptionThrown(@() bp.instantiateQuantities(helper_cst({'RBExDose'}), dij), 'matRad:Error');
% without dij the error is raised by the preparation of the dij
bp.instantiateQuantities(helper_cst({'RBExDose'}));
assertExceptionThrown(@() bp.prepareDij(dij, helper_cst({'RBExDose'})), 'matRad:Error');

quantity.calculationPath = 'notAPath';
assertExceptionThrown(@() quantity.getCalculationPath(helper_dij('LQ')), 'matRad:Error');

function test_explicitRBExDoseOnConstantRBEDij
% an objective with quantity = 'RBExDose' on a dij with a constant RBE is
% RBE x dose, like the default quantity, and not the physical dose
[dij, w] = helper_dij('constantRBE');
expected = dij.RBE * (dij.physicalDose{1} * w);
for defaultQuantity = {'RBExDose', 'physicalDose'}
    for withDij = [true false]
        cst = helper_cst({'RBExDose', ''});
        bp = matRad_BackProjection();
        bp.defaultQuantity = defaultQuantity{1};
        if withDij
            bp.instantiateQuantities(cst, dij);
        else
            bp.instantiateQuantities(cst);
        end
        dijPrepared = bp.prepareDij(dij, cst);
        bp.compute(dijPrepared, w);
        d = bp.GetResult();
        assertElementsAlmostEqual(d.RBExDose{1}, expected);
    end
end

function test_RBExDoseSubquantitiesDependOnDij
cst = helper_cst({'RBExDose'});
bp = matRad_BackProjection();

bp.instantiateQuantities(cst, helper_dij('constantRBE'));
assertEqual(sort(fieldnames(bp.quantities)), {'RBExDose'; 'physicalDose'});
assertEqual(bp.quantities.RBExDose.getRequiredSubquantities(helper_dij('constantRBE')), {'physicalDose'});

bp.instantiateQuantities(cst, helper_dij('LQ'));
assertEqual(sort(fieldnames(bp.quantities)), sort({'RBExDose'; 'effect'; 'alphaDose'; 'sqrtBetaDose'}));

% effect from the tissue parameters: alphaDose and sqrtBetaDose need the physical dose
bp.instantiateQuantities(helper_cst({'effect'}), helper_dij('constantRBE'));
assertEqual(sort(fieldnames(bp.quantities)), sort({'effect'; 'alphaDose'; 'sqrtBetaDose'; 'physicalDose'}));

% without dij all possible subquantities are instantiated ...
bp.instantiateQuantities(cst);
assertEqual(sort(fieldnames(bp.quantities)), sort({'RBExDose'; 'effect'; 'alphaDose'; 'sqrtBetaDose'; 'physicalDose'}));
assertEqual(sort(bp.quantities.RBExDose.getRequiredSubquantities()), {'effect', 'physicalDose'});
% ... but only the ones needed for the dij are prepared: no tissue parameters for a constant RBE
[dij, w] = helper_dij('constantRBE');
assertEqual(sort(bp.getRequiredQuantityNames(dij)), {'RBExDose', 'physicalDose'});
dijPrepared = bp.prepareDij(rmfield(dij, {'ax', 'bx', 'ixDose'}), cst);
assertFalse(any(isfield(dijPrepared, {'ax', 'bx', 'ixDose'})));
assertElementsAlmostEqual(bp.quantities.RBExDose.getResult(dijPrepared, w, 1), dij.RBE * (dij.physicalDose{1} * w));
% and both computations work, depending on the dij (new weights: results are cached)
[dij, w] = helper_dij('LQ');
w = 2 * w;
effect = dij.mAlphaDose{1} * w + (dij.mSqrtBetaDose{1} * w).^2;
expected = 2 * effect ./ (sqrt(dij.ax{1}.^2 + 4 * dij.bx{1} .* effect) + dij.ax{1});
expected(dij.ax{1} == 0) = 0;
assertElementsAlmostEqual(bp.quantities.RBExDose.getResult(dij, w, 1), expected);

function test_missingSubquantityFails
% quantities instantiated for an LQ dij cannot be evaluated with a constant RBE dij
bp = matRad_BackProjection();
bp.instantiateQuantities(helper_cst({'RBExDose'}), helper_dij('LQ'));
[dij, w] = helper_dij('constantRBE');
assertExceptionThrown(@() bp.quantities.RBExDose.getResult(dij, w, 1), 'matRad:Error');

function test_biologicalModelDecidesAmbiguousDij
% a dij with LQ dose influence and a constant RBE: the constant RBE model of
% the plan selects RBE x dose, for the default and an explicit RBExDose
[dij, w] = helper_dij('both');
cst = helper_cst({'RBExDose', ''});

bp = matRad_BackProjection();
bp.defaultQuantity = 'RBExDose';
bp.setBiologicalModel(matRad_ConstantRBE());
bp.instantiateQuantities(cst, dij);
assertEqual(sort(fieldnames(bp.quantities)), {'RBExDose'; 'physicalDose'});
assertEqual(bp.quantities.RBExDose.getCalculationPath(dij), 'constantRBE');
assertElementsAlmostEqual(bp.quantities.RBExDose.getResult(dij, w, 1), dij.RBE * (dij.physicalDose{1} * w));

% other models leave the choice to the dij
bp = matRad_BackProjection();
bp.setBiologicalModel(matRad_EmptyBiologicalModel());
bp.instantiateQuantities(cst, dij);
assertEqual(bp.quantities.RBExDose.getCalculationPath(dij), 'LQ');

function test_deprecatedConstantRBExDoseWarnsAndResolves
matRad_cfg = MatRad_Config.instance();
keepLog = matRad_cfg.keepLog;
matRad_cfg.keepLog = true;
numOfMessages = size(matRad_cfg.messageLog, 1);

[name, properties] = matRad_OptimizationQuantity.resolveQuantityName('constantRBExDose');
newMessages = matRad_cfg.messageLog(numOfMessages + 1:end, 1);
matRad_cfg.keepLog = keepLog;

assertEqual(name, 'RBExDose');
assertEqual(properties.calculationPath, 'constantRBE');
assertEqual(newMessages, {'DEP'});

% other names are not changed
[name, properties] = matRad_OptimizationQuantity.resolveQuantityName('effect');
assertEqual(name, 'effect');
assertTrue(isempty(fieldnames(properties)));
assertEqual(matRad_OptimizationQuantity.resolveQuantityName(''), '');

function test_deprecatedConstantRBExDoseIsAccepted
% as quantity of an objective, as default quantity and by create. It forces
% the constant RBE also on a dij with LQ dose influence, as it used to
[dij, w] = helper_dij('both');
expected = dij.RBE * (dij.physicalDose{1} * w);

quantity = matRad_OptimizationQuantity.create('constantRBExDose');
assertEqual(class(quantity), 'matRad_RBExDose');
assertEqual(quantity.calculationPath, 'constantRBE');

cst = helper_cst({'constantRBExDose'});
bp = matRad_BackProjection();
assertEqual(bp.getQuantityName(cst{1, 6}{1}), 'RBExDose');
bp.instantiateQuantities(cst, dij);
assertEqual(bp.optimizationQuantities, {'RBExDose'});
assertEqual(sort(fieldnames(bp.quantities)), {'RBExDose'; 'physicalDose'});
bp.compute(dij, w);
d = bp.GetResult();
assertEqual(fieldnames(d), {'RBExDose'});
assertElementsAlmostEqual(d.RBExDose{1}, expected);

bp = matRad_BackProjection();
bp.defaultQuantity = 'constantRBExDose';
assertEqual(bp.defaultQuantity, 'RBExDose');
bp.instantiateQuantities(helper_cst({''}), dij);
assertElementsAlmostEqual(bp.getQuantity('RBExDose').getResult(dij, w, 1), expected);
assertElementsAlmostEqual(bp.getQuantity('constantRBExDose').getResult(dij, w, 1), expected);

% old dij without dij.RBE: default RBE of 1.1
[dij, w] = helper_dij('physical');
bp = matRad_BackProjection();
bp.instantiateQuantities(cst, dij);
dij = bp.prepareDij(dij, cst);
assertEqual(dij.RBE, 1.1);
assertElementsAlmostEqual(bp.quantities.RBExDose.getResult(dij, w, 1), 1.1 * (dij.physicalDose{1} * w));

function test_fallbacksShareThePhysicalDose
% alphaDose and sqrtBetaDose without their dij matrices use the shared
% physicalDose instance: its result is computed once
[dij, w] = helper_dij('constantRBE');
cst = helper_cst({'effect', 'physicalDose'});
bp = matRad_BackProjection();
bp.instantiateQuantities(cst, dij);

dose = dij.physicalDose{1} * w;
assertTrue(isempty(bp.quantities.physicalDose.wCache));
assertElementsAlmostEqual(bp.quantities.alphaDose.getResult(dij, w, 1), dij.ax{1} .* dose);
% the result of the shared instance is cached (handle comparison with == is
% not available in Octave)
assertEqual(bp.quantities.physicalDose.wCache, w);
assertEqual(bp.quantities.sqrtBetaDose.subQuantities.physicalDose.wCache, w);

% a changed dose influence is not seen with the same weights: the cached
% physical dose is used
dijChanged = dij;
dijChanged.physicalDose{1} = 2 * dij.physicalDose{1};
assertElementsAlmostEqual(bp.quantities.sqrtBetaDose.getResult(dijChanged, w, 1), sqrt(dij.bx{1}) .* dose);
assertElementsAlmostEqual(bp.quantities.effect.getResult(dijChanged, w, 1), dij.ax{1} .* dose + dij.bx{1} .* dose.^2);

% with the dij matrices the physical dose is not needed
bp.instantiateQuantities(helper_cst({'effect'}), helper_dij('LQ'));
assertFalse(isfield(bp.quantities, 'physicalDose'));
assertTrue(isempty(fieldnames(bp.quantities.alphaDose.subQuantities)));

function test_scaleFactorScalesAllQuantities
% dij.scaleFactor scales the weights for every quantity
factor = 2.5;
for type = {'both', 'constantRBE'}
    [dij, w] = helper_dij(type{1});
    dijScaled = dij;
    dijScaled.scaleFactor = factor;
    for name = helper_quantityNames(type{1})
        assertElementsAlmostEqual(helper_quantity(name{1}).getResult(dijScaled, w, 1), ...
                                  helper_quantity(name{1}).getResult(dij, factor * w, 1), 'relative', 1e-12);
    end
end
assertElementsAlmostEqual(helper_quantity('doseVariance').getResult(dijScaled, w, 1), ...
                          helper_quantity('doseVariance').getResult(dij, factor * w, 1), 'relative', 1e-12);

function test_gradientsWithScaleFactorMatchFiniteDifferences
% vector, full matrix and sparse matrix voxel gradients
C = [1 0; 0.5 2; 1 1; 4 4; 3 0.2];
for type = {'both', 'constantRBE'}
    [dij, w] = helper_dij(type{1});
    dij.scaleFactor = 2.5;
    for name = helper_quantityNames(type{1})
        quantity = helper_quantity(name{1});
        J = quantity.projectGradient(dij, C, w, 1);
        JSparse = quantity.projectGradient(dij, sparse(C), w, 1);
        assertEqual(size(J), [dij.totalNumOfBixels 2]);
        assertElementsAlmostEqual(full(JSparse), full(J));
        for k = 1:2
            f = @(x) C(:, k)' * helper_quantity(name{1}).getResult(dij, x, 1);
            assertElementsAlmostEqual(full(J(:, k)), helper_finiteDifference(f, w), 'relative', 1e-5);
            assertElementsAlmostEqual(full(quantity.projectGradient(dij, C(:, k), w, 1)), full(J(:, k)));
        end
    end
end

% doseVariance: one value per structure
quantity = helper_quantity('doseVariance');
fGrad = [2; 5];
f = @(x) fGrad' * quantity.computeQuantity(dij, x, 1);
assertElementsAlmostEqual(quantity.projectGradient(dij, fGrad, w, 1), helper_finiteDifference(f, w), 'relative', 1e-5);

function test_cyclicSubquantitiesFail
% the fixture quantities matRad_TestCyclicQuantityA / B require each other
matRad_cfg = MatRad_Config.instance();
userfolders = matRad_cfg.userfolders;
fixtureFolder = fileparts(mfilename('fullpath'));
matRad_cfg.userfolders = [userfolders {fixtureFolder}];
try
    names = {matRad_OptimizationQuantity.getAvailableQuantities().quantityName};
    bp = matRad_BackProjection();
    message = '';
    try
        bp.addQuantity('testCyclicQuantityA');
    catch ME
        message = ME.message;
    end
catch ME
    helper_restoreUserfolders(userfolders, fixtureFolder);
    rethrow(ME);
end
helper_restoreUserfolders(userfolders, fixtureFolder);

assertTrue(all(ismember({'testCyclicQuantityA', 'testCyclicQuantityB'}, names)));
assertFalse(isempty(strfind(message, 'Cyclic dependency'))); %#ok<STREMP>
assertFalse(isempty(strfind(message, 'testCyclicQuantityA -> testCyclicQuantityB -> testCyclicQuantityA'))); %#ok<STREMP>
assertTrue(isempty(fieldnames(bp.quantities)));

function test_BEDAndRBExDoseAgreeWithoutBeta
% voxels with bx == 0 and ax > 0: BED = RBExDose = effect / ax, voxels
% without tissue parameters are zero in both
[dij, w] = helper_dij('LQ');
dij.bx = {[0.05; 0; 0; 0; 0]};
dij.ixDose = {dij.bx{1} ~= 0};
effect = dij.mAlphaDose{1} * w + (dij.mSqrtBetaDose{1} * w).^2;

BED = helper_quantity('BED').getResult(dij, w, 1);
RBExDose = helper_quantity('RBExDose').getResult(dij, w, 1);
assertElementsAlmostEqual(BED([1 2 3 5]), effect([1 2 3 5]) ./ dij.ax{1}([1 2 3 5]));
assertElementsAlmostEqual(RBExDose([2 3 5]), BED([2 3 5]));
assertEqual(BED(4), 0);
assertEqual(RBExDose(4), 0);

quantity = helper_quantity('BED');
c = (1:dij.doseGrid.numOfVoxels)' / dij.doseGrid.numOfVoxels;
f = @(x) c' * helper_quantity('BED').getResult(dij, x, 1);
assertElementsAlmostEqual(quantity.projectGradient(dij, c, w, 1), helper_finiteDifference(f, w), 'relative', 1e-5);

function test_emptyScenarioFailsForComposedQuantities
[dij, w] = helper_dij('both');
for name = {'physicalDose', 'mAlphaDose', 'mSqrtBetaDose', 'mLETDose'}
    dij.(name{1}){2} = [];
end
for name = {'effect', 'RBExDose', 'BED', 'LETd'}
    quantity = helper_quantity(name{1});
    assertExceptionThrown(@() quantity.getResult(dij, w, 2), 'matRad:Error');
end
% also for the quantities computed from the physical dose
dij = rmfield(dij, {'mAlphaDose', 'mSqrtBetaDose'});
for name = {'alphaDose', 'sqrtBetaDose', 'effect', 'RBExDose'}
    quantity = helper_quantity(name{1});
    assertExceptionThrown(@() quantity.getResult(dij, w, 2), 'matRad:Error');
end

function helper_restoreUserfolders(userfolders, fixtureFolder)
% resetting the user folders removes the fixture (= test) folder from the path
matRad_cfg = MatRad_Config.instance();
matRad_cfg.userfolders = userfolders;
addpath(fixtureFolder);

function names = helper_quantityNames(type)
names = {'physicalDose', 'alphaDose', 'sqrtBetaDose', 'effect', 'RBExDose', 'BED', 'expectedDose'};
if strcmp(type, 'both')
    names = [names {'LETxDose', 'LETd'}];
end

function [dij, w] = helper_dij(type)
% type: 'physical' (dose only), 'constantRBE' (dij.RBE), 'LQ' (alpha / sqrt(beta)
% dose influence) or 'both'. All have tissue parameters.
numOfVoxels = 5;
dij.doseGrid.numOfVoxels = numOfVoxels;
dij.totalNumOfBixels = 3;
D = sparse([1 0 0.5; 0.2 1 0; 0 0.3 1; 0 0 0; 0.5 0.5 0.5]);
dij.physicalDose = {D};
dij.ax = {[0.1; 0.2; 0.3; 0; 0.1]};
dij.bx = {[0.05; 0.05; 0.03; 0; 0.02]};
dij.ixDose = {dij.bx{1} ~= 0};
if any(strcmp(type, {'LQ', 'both'}))
    % alpha and beta vary per bixel
    dij.mAlphaDose = {D * diag([0.3 0.25 0.4])};
    dij.mSqrtBetaDose = {D * diag(sqrt([0.04 0.05 0.03]))};
    dij.mLETDose = {D * diag([2 3 1.5])};
end
if any(strcmp(type, {'constantRBE', 'both'}))
    dij.RBE = 1.1;
end
dij.physicalDoseExp = {0.9 * D};
A = [1 0.2 0; 0.1 1 0.3; 0 0.4 0.8];
dij.physicalDoseOmega = {A' * A; []};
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

function cst = helper_cst(quantities)
% one objective per quantity on a single target
cst = cell(1, 6);
cst{1, 1} = 0;
cst{1, 2} = 'Target';
cst{1, 3} = 'TARGET';
cst{1, 4} = {[1; 2; 3]};
cst{1, 5} = struct('alphaX', 0.1, 'betaX', 0.05);
cst{1, 6} = cell(1, numel(quantities));
for i = 1:numel(quantities)
    cst{1, 6}{i} = DoseObjectives.matRad_SquaredDeviation(100, 2);
    cst{1, 6}{i}.quantity = quantities{i};
end
