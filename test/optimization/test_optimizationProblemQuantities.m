function test_suite = test_optimizationProblemQuantities

test_functions = localfunctions();

initTestSuite;

function test_objectiveGradientMatchesFiniteDifferences
robustness = {'none', 'STOCH', 'VWWC', 'VWWC_INV', 'COWC', 'OWC'};
quantities = {'physicalDose', 'effect', 'RBExDose', 'BED', 'LETxDose', 'LETd'};
for r = robustness
    for q = quantities
        [optiProb, dij, cst, w] = helper_problem(r{1}, {q{1}, 'physicalDose'});
        g = optiProb.matRad_objectiveGradient(w, dij, cst);
        f = @(x) optiProb.matRad_objectiveFunction(x, dij, cst);
        assertElementsAlmostEqual(g, helper_finiteDifference(f, w), 'relative', 1e-4);
    end
end

function test_mixedQuantitiesInOneStructure
[optiProb, dij, cst, w] = helper_problem('none', {'RBExDose', 'LETxDose'});
cst{1, 6}{end + 1} = DoseObjectives.matRad_SquaredUnderdosing(5, 1);
cst{1, 6}{end}.quantity = 'BED';
optiProb.BP.instantiateQuantities(cst);
g = optiProb.matRad_objectiveGradient(w, dij, cst);
f = @(x) optiProb.matRad_objectiveFunction(x, dij, cst);
assertElementsAlmostEqual(g, helper_finiteDifference(f, w), 'relative', 1e-4);

function test_constraintJacobianMatchesFiniteDifferences
for q = {'physicalDose', 'effect', 'RBExDose', 'BED', 'constantRBExDose', 'LETxDose', 'LETd'}
    [optiProb, dij, cst, w] = helper_problem('none', {'physicalDose', 'physicalDose'});
    cst{1, 6}{end + 1} = DoseConstraints.matRad_MinMaxMeanDose(0, 2);
    cst{1, 6}{end}.quantity = q{1};
    cst{2, 6}{end + 1} = DoseConstraints.matRad_MinMaxEUD(5, 0, 1);
    cst{2, 6}{end}.quantity = 'physicalDose';
    optiProb.BP.instantiateQuantities(cst);

    J = full(optiProb.matRad_constraintJacobian(w, dij, cst));
    c = @(x) optiProb.matRad_constraintFunctions(x, dij, cst);
    assertEqual(size(J), [numel(c(w)) numel(w)]);
    for k = 1:size(J, 1)
        fk = @(x) helper_select(c(x), k);
        assertElementsAlmostEqual(J(k, :)', helper_finiteDifference(fk, w), 'relative', 1e-4);
    end
end

function test_gradientsOnSubsetOfScenarios
% scenario 1 in dij is not used, the nominal scenario is dij scenario 2
for r = {'none', 'STOCH', 'VWWC', 'COWC', 'OWC'}
    [optiProb, dij, cst, w] = helper_problem(r{1}, {'RBExDose', 'physicalDose'});
    optiProb.BP.scenarios = [2 3];
    optiProb.BP.scenarioProb = [0.3 0.7];
    optiProb.BP.nominalCtScenarios = 1;
    g = optiProb.matRad_objectiveGradient(w, dij, cst);
    f = @(x) optiProb.matRad_objectiveFunction(x, dij, cst);
    assertElementsAlmostEqual(g, helper_finiteDifference(f, w), 'relative', 1e-4);
end

function test_constraintsOnSubsetOfScenarios
[optiProb, dij, cst, w] = helper_problem('none', {'physicalDose', 'physicalDose'});
cst{1, 6}{end + 1} = DoseConstraints.matRad_MinMaxMeanDose(0, 2);
cst{1, 6}{end}.quantity = 'effect';
optiProb.BP.instantiateQuantities(cst);
optiProb.BP.scenarios = [2 3];
optiProb.BP.scenarioProb = [0.5 0.5];
optiProb.BP.nominalCtScenarios = 1;

% constraint evaluated in the nominal scenario, dij scenario 2
c = optiProb.matRad_constraintFunctions(w, dij, cst);
effect = dij.mAlphaDose{2} * w + (dij.mSqrtBetaDose{2} * w).^2;
assertElementsAlmostEqual(c, mean(effect(cst{1, 4}{1})));

J = full(optiProb.matRad_constraintJacobian(w, dij, cst));
fc = @(x) optiProb.matRad_constraintFunctions(x, dij, cst);
assertElementsAlmostEqual(J', helper_finiteDifference(fc, w), 'relative', 1e-4);

function test_fluenceObjectivesInCst
[optiProb, dij, cst, w] = helper_problem('none', {'RBExDose', 'physicalDose'});
dij.numOfBeams = 1;
dij.numOfRaysPerBeam = dij.totalNumOfBixels;
dij.beamNum = ones(dij.totalNumOfBixels, 1);
cst{1, 6}{end + 1} = FluenceObjectives.matRad_FluenceVariance(10);

% fluence objectives in the cst must not be treated as dose functions
optiProb.BP.instantiateQuantities(cst);
optiProb.fluenceObjectives = matRad_getFluenceObjectives(struct(), cst, dij);
assertEqual(numel(optiProb.fluenceObjectives), 1);

g = optiProb.matRad_objectiveGradient(w, dij, cst);
f = @(x) optiProb.matRad_objectiveFunction(x, dij, cst);
assertElementsAlmostEqual(g, helper_finiteDifference(f, w), 'relative', 1e-4);

optiProbDose = matRad_OptimizationProblem(optiProb.BP);
fluenceObj = optiProb.fluenceObjectives{1};
assertElementsAlmostEqual(f(w) - optiProbDose.matRad_objectiveFunction(w, dij, cst), ...
                          fluenceObj.penalty * fluenceObj.computeFluenceObjectiveFunction(w));

function test_probObjectiveValueAndGradient
[optiProb, dij, cst, w] = helper_problem('PROB', {'physicalDose', 'physicalDose'});
% second PROB objective in the target: the variance is still added only once
cst{1, 6}{end + 1} = DoseObjectives.matRad_SquaredUnderdosing(50, 1.4);
cst{1, 6}{end}.robustness = 'PROB';
optiProb.BP.instantiateQuantities(cst);

expDose = dij.physicalDoseExp{1} * w;
fRef = 0;
for i = 1:size(cst, 1)
    voi = cst{i, 4}{1};
    for j = 1:numel(cst{i, 6})
        fRef = fRef + cst{i, 6}{j}.penalty * cst{i, 6}{j}.computeDoseObjectiveFunction(expDose(voi));
    end
    fRef = fRef + cst{i, 6}{1}.penalty / numel(voi) * (w' * dij.physicalDoseOmega{i, 1} * w);
end
assertElementsAlmostEqual(optiProb.matRad_objectiveFunction(w, dij, cst), fRef);

g = optiProb.matRad_objectiveGradient(w, dij, cst);
f = @(x) optiProb.matRad_objectiveFunction(x, dij, cst);
assertElementsAlmostEqual(g, helper_finiteDifference(f, w), 'relative', 1e-4);

function test_probMixedWithScenarioRobustness
[optiProb, dij, cst, w] = helper_problem('PROB', {'physicalDose', 'physicalDose'});
cst{2, 6}{1}.robustness = 'STOCH';
cst{2, 6}{end + 1} = DoseObjectives.matRad_SquaredOverdosing(20, 0.3);
cst{2, 6}{end}.robustness = 'COWC';
optiProb.BP.instantiateQuantities(cst);
g = optiProb.matRad_objectiveGradient(w, dij, cst);
f = @(x) optiProb.matRad_objectiveFunction(x, dij, cst);
assertElementsAlmostEqual(g, helper_finiteDifference(f, w), 'relative', 1e-4);

% expected dose and variance only exist on the nominal scenario of the CT
optiProb.BP.compute(dij, w);
d = optiProb.BP.GetResult();
assertFalse(isempty(d.expectedDose{1}));
assertTrue(isempty(d.expectedDose{2}));
assertTrue(isempty(d.doseVariance{2}));

function test_probOnMultipleCtScenarios
% two CT scenarios with one error scenario each: PROB uses the expected dose
% and variance of every CT scenario, STOCH all four scenarios
[dij, cst, p] = helper_twoCtProblem();
pCt = [0.5 0.5];            % conditional probabilities within a CT

scen = {[1 3], [2 4]}; % linear scenario indices per CT
dij.physicalDoseExp = cell(1, 2);
dij.physicalDoseOmega = cell(2, 2);
for ct = 1:2
    dij.physicalDoseExp{ct} = pCt(1) * dij.physicalDose{scen{ct}(1)} + pCt(2) * dij.physicalDose{scen{ct}(2)};
    for i = 1:2
        voi = cst{i, 4}{ct};
        omega = -full(dij.physicalDoseExp{ct}(voi, :)' * dij.physicalDoseExp{ct}(voi, :));
        for s = 1:2
            omega = omega + pCt(s) * full(dij.physicalDose{scen{ct}(s)}(voi, :)' * dij.physicalDose{scen{ct}(s)}(voi, :));
        end
        dij.physicalDoseOmega{i, ct} = omega;
    end
end

bp = matRad_BackProjection();
bp.instantiateQuantities(cst);
bp.scenarios = 1:4;
bp.scenarioProb = p;
bp.nominalCtScenarios = [1 2];
optiProb = matRad_OptimizationProblem(bp);
w = [1; 1.5; 0.5];

fRef = 0;
for ct = 1:2
    voi = cst{1, 4}{ct};
    expDose = dij.physicalDoseExp{ct} * w;
    fRef = fRef + cst{1, 6}{1}.penalty * cst{1, 6}{1}.computeDoseObjectiveFunction(expDose(voi));
    fRef = fRef + cst{1, 6}{1}.penalty / numel(voi) * (w' * dij.physicalDoseOmega{1, ct} * w);
end
for s = 1:4
    [ct, ~] = ind2sub([2 2], s);
    dose = dij.physicalDose{s} * w;
    fRef = fRef + p(s) * cst{2, 6}{1}.penalty * cst{2, 6}{1}.computeDoseObjectiveFunction(dose(cst{2, 4}{ct}));
end
assertElementsAlmostEqual(optiProb.matRad_objectiveFunction(w, dij, cst), fRef);

g = optiProb.matRad_objectiveGradient(w, dij, cst);
f = @(x) optiProb.matRad_objectiveFunction(x, dij, cst);
assertElementsAlmostEqual(g, helper_finiteDifference(f, w), 'relative', 1e-4);

d = optiProb.BP.GetResult();
assertTrue(all(~cellfun(@isempty, d.expectedDose([1 2]))));
assertTrue(all(cellfun(@isempty, d.expectedDose([3 4]))));
assertTrue(all(cellfun(@isempty, d.doseVariance([3 4]))));

function test_probOverAllCtScenarios
% pln.propOpt.prob4D = 'all': one expected dose and variance over the four
% scenarios of both CT scenarios, evaluated once on the union of the
% contours of the CT scenarios. The OAR contour differs between the CT
% scenarios.
[dij, cst, p] = helper_twoCtProblem();
cst{2, 6}{1}.robustness = 'PROB';
cst{1, 6}{end + 1} = DoseConstraints.matRad_MinMaxMeanDose(0, 5);
cst{1, 6}{end}.robustness = 'PROB';

dij.physicalDoseExp = {sparse(dij.doseGrid.numOfVoxels, dij.totalNumOfBixels)};
for s = 1:4
    dij.physicalDoseExp{1} = dij.physicalDoseExp{1} + p(s) * dij.physicalDose{s};
end
dij.physicalDoseOmega = cell(2, 1);
for i = 1:2
    voi = unique(vertcat(cst{i, 4}{:}));
    omega = -full(dij.physicalDoseExp{1}(voi, :)' * dij.physicalDoseExp{1}(voi, :));
    for s = 1:4
        omega = omega + p(s) * full(dij.physicalDose{s}(voi, :)' * dij.physicalDose{s}(voi, :));
    end
    dij.physicalDoseOmega{i, 1} = omega;
end

bp = matRad_BackProjection();
bp.instantiateQuantities(cst);
bp.scenarios = [1 2];
bp.scenarioProb = [0.5 0.5];
bp.nominalCtScenarios = [1 2];
optiProb = matRad_OptimizationProblem(bp);
w = [1; 1.5; 0.5];

[probScen, probVoxels] = bp.getProbabilisticEvaluation(dij, cst{2, 4});
assertEqual(probScen, 1);
assertEqual(probVoxels, {[4; 5; 6]});

expDose = dij.physicalDoseExp{1} * w;
fRef = 0;
for i = 1:2
    voi = unique(vertcat(cst{i, 4}{:}));
    objective = cst{i, 6}{1};
    fRef = fRef + objective.penalty * objective.computeDoseObjectiveFunction(expDose(voi));
    fRef = fRef + objective.penalty / numel(voi) * (w' * dij.physicalDoseOmega{i, 1} * w);
end
assertElementsAlmostEqual(optiProb.matRad_objectiveFunction(w, dij, cst), fRef);

g = optiProb.matRad_objectiveGradient(w, dij, cst);
f = @(x) optiProb.matRad_objectiveFunction(x, dij, cst);
assertElementsAlmostEqual(g, helper_finiteDifference(f, w), 'relative', 1e-4);

d = optiProb.BP.GetResult();
assertFalse(isempty(d.expectedDose{1}));
assertTrue(isempty(d.expectedDose{2}));
assertTrue(isempty(d.doseVariance{2}));

assertElementsAlmostEqual(optiProb.matRad_constraintFunctions(w, dij, cst), mean(expDose(1:3)));
J = full(optiProb.matRad_constraintJacobian(w, dij, cst));
fc = @(x) optiProb.matRad_constraintFunctions(x, dij, cst);
assertElementsAlmostEqual(J', helper_finiteDifference(fc, w), 'relative', 1e-4);

function test_perCtQuantityRejectedWithScenarioRobustness
[optiProb, ~, cst, ~] = helper_problem('STOCH', {'physicalDose', 'physicalDose'});
cst{1, 6}{1}.quantity = 'expectedDose';
assertExceptionThrown(@() optiProb.BP.instantiateQuantities(cst), 'matRad:Error');

function test_probConstraintOnExpectedDose
[optiProb, dij, cst, w] = helper_problem('none', {'physicalDose', 'physicalDose'});
cst{1, 6}{end + 1} = DoseConstraints.matRad_MinMaxMeanDose(0, 2);
cst{1, 6}{end}.robustness = 'PROB';
optiProb.BP.instantiateQuantities(cst);

expDose = dij.physicalDoseExp{1} * w;
c = optiProb.matRad_constraintFunctions(w, dij, cst);
assertElementsAlmostEqual(c, mean(expDose(cst{1, 4}{1})));

J = full(optiProb.matRad_constraintJacobian(w, dij, cst));
fc = @(x) optiProb.matRad_constraintFunctions(x, dij, cst);
assertElementsAlmostEqual(J', helper_finiteDifference(fc, w), 'relative', 1e-4);

function test_probRejectsBiologicalQuantities
for q = {'RBExDose', 'effect', 'BED', 'constantRBExDose'}
    [optiProb, ~, cst, ~] = helper_problem('none', {'physicalDose', 'physicalDose'});
    cst{1, 6}{1}.quantity = q{1};
    cst{1, 6}{1}.robustness = 'PROB';
    assertExceptionThrown(@() optiProb.BP.instantiateQuantities(cst), 'matRad:Error');
end

function dij = helper_addProbabilisticDij(dij, cst, p)
% expected influence and integral covariance over the scenarios of one CT
dij.physicalDoseExp = {sparse(size(dij.physicalDose{1}, 1), size(dij.physicalDose{1}, 2))};
for s = 1:numel(p)
    dij.physicalDoseExp{1} = dij.physicalDoseExp{1} + p(s) * dij.physicalDose{s};
end
dij.physicalDoseOmega = cell(size(cst, 1), 1);
for i = 1:size(cst, 1)
    voi = cst{i, 4}{1};
    omega = -full(dij.physicalDoseExp{1}(voi, :)' * dij.physicalDoseExp{1}(voi, :));
    for s = 1:numel(p)
        omega = omega + p(s) * full(dij.physicalDose{s}(voi, :)' * dij.physicalDose{s}(voi, :));
    end
    dij.physicalDoseOmega{i, 1} = omega;
end

function [dij, cst, p] = helper_twoCtProblem()
% 2 CT scenarios x 2 shift scenarios, PROB target and STOCH OAR whose
% contour differs between the CT scenarios. p: scenario probabilities in
% linear order
D1 = sparse([1 0 0.5; 0.2 1 0; 0 0.3 1; 0.1 0.1 0.1; 0.5 0.5 0.5; 0 0.2 0.4]);
D2 = sparse([0.8 0.1 0.5; 0.3 0.9 0; 0 0.4 0.9; 0.2 0.1 0.1; 0.4 0.6 0.5; 0.1 0.2 0.3]);
D3 = sparse([0.6 0.3 0.2; 0.1 1.2 0.1; 0.2 0.1 0.7; 0.3 0.2 0; 0.2 0.4 0.6; 0.1 0 0.5]);
D4 = 0.9 * D3 + 0.05;
dij.doseGrid.numOfVoxels = 6;
dij.totalNumOfBixels = 3;
dij.physicalDose = {D1, D2; D3, D4}; % CT x shift
p = [0.25 0.25 0.25 0.25];

cst = cell(2, 6);
cst(1, 1:5) = {0, 'Target', 'TARGET', {[1; 2; 3], [1; 2; 3]}, struct('alphaX', 0.1, 'betaX', 0.05)};
cst(2, 1:5) = {1, 'OAR', 'OAR', {[4; 5], [4; 6]}, struct('alphaX', 0.2, 'betaX', 0.04)};
cst{1, 6} = {DoseObjectives.matRad_SquaredDeviation(100, 1.5)};
cst{1, 6}{1}.robustness = 'PROB';
cst{2, 6} = {DoseObjectives.matRad_SquaredOverdosing(10, 0.5)};
cst{2, 6}{1}.robustness = 'STOCH';

function v = helper_select(x, k)
v = x(k);

function [optiProb, dij, cst, w] = helper_problem(robustness, quantities)
numOfVoxels = 6;
dij.doseGrid.numOfVoxels = numOfVoxels;
dij.totalNumOfBixels = 3;
D1 = sparse([1 0 0.5; 0.2 1 0; 0 0.3 1; 0.1 0.1 0.1; 0.5 0.5 0.5; 0 0.2 0.4]);
D2 = sparse([0.8 0.1 0.5; 0.3 0.9 0; 0 0.4 0.9; 0.2 0.1 0.1; 0.4 0.6 0.5; 0.1 0.2 0.3]);
D3 = sparse([0.6 0.3 0.2; 0.1 1.2 0.1; 0.2 0.1 0.7; 0.3 0.2 0; 0.2 0.4 0.6; 0.1 0 0.5]);
dij.physicalDose = {D1, D2, D3};
dij.mAlphaDose = {0.3 * D1, 0.35 * D2, 0.32 * D3};
dij.mSqrtBetaDose = {sqrt(0.04) * D1, sqrt(0.05) * D2, sqrt(0.045) * D3};
dij.mLETDose = {2 * D1, 2.5 * D2, 2.2 * D3};
dij.RBE = 1.1;

cst = cell(2, 6);
cst{1, 1} = 0;
cst{1, 2} = 'Target';
cst{1, 3} = 'TARGET';
cst{1, 4} = {[1; 2; 3]};
cst{1, 5} = struct('alphaX', 0.1, 'betaX', 0.05);
cst{2, 1} = 1;
cst{2, 2} = 'OAR';
cst{2, 3} = 'OAR';
cst{2, 4} = {[4; 5; 6]};
cst{2, 5} = struct('alphaX', 0.2, 'betaX', 0.04);

obj1 = DoseObjectives.matRad_SquaredDeviation(100, 1.5);
obj1.quantity = quantities{1};
obj1.robustness = robustness;
obj2 = DoseObjectives.matRad_SquaredOverdosing(10, 0.5);
obj2.quantity = quantities{2};
obj2.robustness = robustness;
cst{1, 6} = {obj1};
cst{2, 6} = {obj2};

bp = matRad_BackProjection();
bp.instantiateQuantities(cst);
cstFull = cst;
cstFull{1, 6}{end + 1} = DoseObjectives.matRad_MeanDose(1, 0);
cstFull{1, 6}{end}.quantity = 'RBExDose';
cstFull{1, 6}{end + 1} = DoseObjectives.matRad_MeanDose(1, 0);
cstFull{1, 6}{end}.quantity = 'BED';
helperBp = matRad_BackProjection();
helperBp.instantiateQuantities(cstFull);
dij = helper_addProbabilisticDij(dij, cst, [0.2 0.3 0.5]);
dij = helperBp.prepareDij(dij, cst);

bp.scenarios = [1 2];
bp.scenarioProb = [0.4 0.6];
bp.nominalCtScenarios = 1;
optiProb = matRad_OptimizationProblem(bp);
w = [1; 1.5; 0.5];

function g = helper_finiteDifference(f, w)
h = 1e-6;
g = zeros(size(w));
for i = 1:numel(w)
    e = zeros(size(w));
    e(i) = h;
    g(i) = (f(w + e) - f(w - e)) / (2 * h);
end
