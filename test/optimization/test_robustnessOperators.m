function test_suite = test_robustnessOperators
% Tests of the robustness operators (matRad_RobustnessOperator and its
% subclasses): registry and alias resolution, the values and gradients of
% each operator on tiny vectors, the smooth maximum, the robust terms of the
% optimization problem and the acceptance of aliases in the robustness
% setting of objectives / constraints.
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

function test_registryListsAllOperators
classList = matRad_RobustnessOperator.getAvailableOperators();
names = {classList.shortName};
assertEqual(names{1}, 'none');
expected = {'none', 'STOCH', 'PROB', 'EXPQ', 'VWWC', 'VWWC_INV', 'COWC', 'OWC'};
assertEqual(sort(names), sort(expected));
assertEqual(classList(strcmp(names, 'COWC')).scope, 'composite');
for name = setdiff(expected, {'COWC'})
    assertEqual(classList(strcmp(names, name{1})).scope, 'objective');
end
% every robustness setting of the objectives has an operator
assertTrue(all(ismember(DoseObjectives.matRad_DoseObjective.availableRobustness(), names)));
assertTrue(all(ismember(DoseConstraints.matRad_DoseConstraint.availableRobustness(), names)));

function test_resolveNameAndAliases
pairs = {'expected_value', 'STOCH'; 'voxel_worst_case', 'VWWC'; 'voxel_worst_case_inverted', 'VWWC_INV'; ...
         'objective_worst_case', 'OWC'; 'composite_worst_case', 'COWC'; 'stoch', 'STOCH'; 'PROB', 'PROB'; 'none', 'none'; ...
         'expected_quantity', 'EXPQ'};
for i = 1:size(pairs, 1)
    assertEqual(matRad_RobustnessOperator.resolveName(pairs{i, 1}), pairs{i, 2});
end
[name, isKnown] = matRad_RobustnessOperator.resolveName('foo');
assertFalse(isKnown);
assertTrue(isempty(name));
assertExceptionThrown(@() matRad_RobustnessOperator.resolveName('foo'), 'matRad:Error');

function test_createOperators
classNames = struct('none', 'matRad_NoRobustness', 'STOCH', 'matRad_ExpectedValueRobustness', ...
                    'PROB', 'matRad_ProbabilisticRobustness', 'VWWC', 'matRad_VoxelWorstCaseRobustness', ...
                    'VWWC_INV', 'matRad_InvertedVoxelWorstCaseRobustness', 'COWC', 'matRad_CompositeWorstCaseRobustness', ...
                    'OWC', 'matRad_ObjectiveWorstCaseRobustness', 'EXPQ', 'matRad_ExpectedQuantityRobustness');
for name = fieldnames(classNames)'
    operator = matRad_RobustnessOperator.create(name{1});
    assertTrue(isa(operator, classNames.(name{1})));
    assertEqual(operator.shortName, name{1});
    assertEqual(operator.supportsConstraints(), any(strcmp(name{1}, {'none', 'PROB', 'EXPQ', 'VWWC', 'VWWC_INV'})));
end
assertTrue(isa(matRad_RobustnessOperator.create('objective_worst_case'), 'matRad_ObjectiveWorstCaseRobustness'));

function test_smoothMax
f = [0.5; 2; 1.2];
[val, grad] = matRad_RobustnessOperator.smoothMax(f, 'logsumexp', 30);
assertElementsAlmostEqual(val, log(sum(exp(f))));
assertElementsAlmostEqual(grad, exp(f) / sum(exp(f)));

p = 8;
[val, grad] = matRad_RobustnessOperator.smoothMax(f, 'pnorm', p);
assertElementsAlmostEqual(val, (mean(f.^p))^(1 / p));
assertElementsAlmostEqual(grad, helper_finiteDifferenceVector(@(x) matRad_RobustnessOperator.smoothMax(x, 'pnorm', p), f), 'relative', 1e-6);

[val, grad] = matRad_RobustnessOperator.smoothMax([1; 3; 3], 'none', 30);
assertEqual(val, 3);
assertEqual(grad, [0; 1; 0]);

% p-norm needs a positive maximum, otherwise the exact maximum is used
[val, grad] = matRad_RobustnessOperator.smoothMax([-1; -0.5], 'pnorm', 30);
assertEqual(val, -0.5);
assertEqual(grad, [0; 1]);

% unknown approximation: exact maximum
[val, grad] = matRad_RobustnessOperator.smoothMax(f, 'foo', 30);
assertEqual(val, 2);
assertEqual(grad, [0; 1; 0]);

function test_smoothMaxGradientsMatchFiniteDifferences
f = [0.5; 2; 1.2; 1.9];
for method = {'logsumexp', 'pnorm'}
    [~, grad] = matRad_RobustnessOperator.smoothMax(f, method{1}, 20);
    fd = helper_finiteDifferenceVector(@(x) matRad_RobustnessOperator.smoothMax(x, method{1}, 20), f);
    assertElementsAlmostEqual(grad, fd, 'relative', 1e-6);
end

function test_noRobustnessValue
obj = DoseObjectives.matRad_SquaredDeviation(10, 1);
values = {{[1; 2], [0.5; 1.5]}};
entries = helper_entries({obj}, {'TARGET'}, [0.4 0.6]);
operator = matRad_NoRobustness();
assertElementsAlmostEqual(operator.evaluate(entries, values), 10 * (mean(([1; 2] - 1).^2) + mean(([0.5; 1.5] - 1).^2)));
helper_checkGradient(operator, entries, values);

function test_expectedValueValue
obj = DoseObjectives.matRad_SquaredDeviation(10, 1);
values = {{[1; 2], [0.5; 1.5]}};
entries = helper_entries({obj}, {'TARGET'}, [0.4 0.6]);
operator = matRad_ExpectedValueRobustness();
fRef = 10 * (0.4 * mean(([1; 2] - 1).^2) + 0.6 * mean(([0.5; 1.5] - 1).^2));
assertElementsAlmostEqual(operator.evaluate(entries, values), fRef);
helper_checkGradient(operator, entries, values);

function test_expectedQuantityValue
% objective on the mean over the scenarios with normalized probabilities
obj = DoseObjectives.matRad_SquaredDeviation(10, 1);
values = {{[1; 2], [0.5; 1.5]}};
entries = helper_entries({obj}, {'TARGET'}, [0.2 0.6]);
operator = matRad_ExpectedQuantityRobustness();
dMean = 0.25 * [1; 2] + 0.75 * [0.5; 1.5];
assertElementsAlmostEqual(operator.evaluate(entries, values), 10 * mean((dMean - 1).^2));
helper_checkGradient(operator, entries, values);
[dReduced, selectors] = operator.reduce(entries(1), values{1});
assertElementsAlmostEqual(dReduced, dMean);
assertElementsAlmostEqual([selectors{:}], [0.25 0.75]);

function test_expectedQuantityInProblem
% objective and constraint on the scenario mean of the dose, gradient and
% jacobian against finite differences
[optiProb, dij, cst, w] = helper_problem();
cst{1, 6} = {helper_function(DoseObjectives.matRad_SquaredDeviation(100, 1.5), 'expected_quantity')};
cst{2, 6} = {helper_function(DoseConstraints.matRad_MinMaxMeanDose(0, 0.5), 'EXPQ')};
assertEqual(cst{1, 6}{1}.robustness, 'EXPQ');
optiProb.BP.instantiateQuantities(cst);

prob = optiProb.BP.scenarioProb(:) / sum(optiProb.BP.scenarioProb);
scen = optiProb.BP.scenarios;
dMean = zeros(size(dij.physicalDose{scen(1)}, 1), 1);
for s = 1:numel(scen)
    dMean = dMean + prob(s) * (dij.physicalDose{scen(s)} * w);
end
f = optiProb.matRad_objectiveFunction(w, dij, cst);
assertElementsAlmostEqual(f, 100 * mean((dMean(cst{1, 4}{1}) - 1.5).^2));
c = optiProb.matRad_constraintFunctions(w, dij, cst);
assertElementsAlmostEqual(c, mean(dMean(cst{2, 4}{1})));

g = optiProb.matRad_objectiveGradient(w, dij, cst);
gRef = helper_finiteDifferenceVector(@(x) optiProb.matRad_objectiveFunction(x, dij, cst), w);
assertElementsAlmostEqual(g(:), gRef(:), 'absolute', 1e-5);
J = full(optiProb.matRad_constraintJacobian(w, dij, cst));
jRef = helper_finiteDifferenceVector(@(x) optiProb.matRad_constraintFunctions(x, dij, cst), w);
assertElementsAlmostEqual(J(:), jRef(:), 'absolute', 1e-6);
jStruct = optiProb.matRad_getJacobianStructure(w, dij, cst);
assertTrue(all(jStruct(J ~= 0) ~= 0));

function test_probabilisticValue
% inputs: expected dose of two CT scenarios, then their variances
obj = DoseObjectives.matRad_SquaredDeviation(10, 1);
values = {{[1; 2], [0.5; 1.5; 1], 0.3, 0.6}};
entries = helper_entries({obj}, {'TARGET'}, [1 1 1 1]);
inputs = entries.inputs;
[inputs(3:4).quantityName] = deal('doseVariance');
entries.inputs = inputs;
operator = matRad_ProbabilisticRobustness();
fExp = 10 * (mean(([1; 2] - 1).^2) + mean(([0.5; 1.5; 1] - 1).^2));
assertElementsAlmostEqual(operator.evaluate(entries, values), fExp + 10 * (0.3 / 2 + 0.6 / 3));
helper_checkGradient(operator, entries, values);

% the variance is only added for the first PROB objective of a structure
entries.isFirstOfStructure = false;
assertElementsAlmostEqual(operator.evaluate(entries, values), fExp);
grads = operator.gradient(entries, values);
assertEqual(grads{1}(3:4), {0, 0});
helper_checkGradient(operator, entries, values);

function test_voxelWorstCaseValue
obj = DoseObjectives.matRad_SquaredDeviation(10, 1);
values = {{[1; 2; 0.4], [0.5; 2.5; 0.6]}};
dMin = [0.5; 2; 0.4];
dMax = [1; 2.5; 0.6];
cases = {'matRad_VoxelWorstCaseRobustness', 'TARGET', dMin; 'matRad_VoxelWorstCaseRobustness', 'OAR', dMax; ...
         'matRad_InvertedVoxelWorstCaseRobustness', 'TARGET', dMax; 'matRad_InvertedVoxelWorstCaseRobustness', 'OAR', dMin};
for i = 1:size(cases, 1)
    operator = feval(cases{i, 1});
    entries = helper_entries({obj}, cases(i, 2), [0.5 0.5]);
    assertElementsAlmostEqual(operator.evaluate(entries, values), 10 * mean((cases{i, 3} - 1).^2));
    helper_checkGradient(operator, entries, values);

    [dReduced, selectors] = operator.reduce(entries, values{1});
    assertEqual(dReduced, cases{i, 3});
    assertEqual(selectors{1} + selectors{2}, ones(3, 1));
end

function test_voxelWorstCaseTreatsOtherStructuresLikeOars
obj = DoseObjectives.matRad_SquaredOverdosing(10, 1);
values = {{[1; 2], [1.5; 0.5]}};
operator = matRad_VoxelWorstCaseRobustness();
fExternal = operator.evaluate(helper_entries({obj}, {'EXTERNAL'}, [0.5 0.5]), values);
fOar = operator.evaluate(helper_entries({obj}, {'OAR'}, [0.5 0.5]), values);
assertEqual(fExternal, fOar);

function test_objectiveWorstCaseValue
obj = DoseObjectives.matRad_SquaredDeviation(10, 1);
values = {{[1; 2], [0.5; 1.5], [1.2; 0.9]}};
entries = helper_entries({obj}, {'OAR'}, [0.2 0.3 0.5]);
fScen = 10 * [mean(([1; 2] - 1).^2); mean(([0.5; 1.5] - 1).^2); mean(([1.2; 0.9] - 1).^2)];
for method = {'logsumexp', 'pnorm', 'none'}
    operator = matRad_ObjectiveWorstCaseRobustness();
    operator.useMaxApprox = method{1};
    operator.p = 10;
    assertElementsAlmostEqual(operator.evaluate(entries, values), matRad_RobustnessOperator.smoothMax(fScen, method{1}, 10));
    helper_checkGradient(operator, entries, values);
end

function test_compositeWorstCaseValue
obj1 = DoseObjectives.matRad_SquaredDeviation(10, 1);
obj2 = DoseObjectives.matRad_SquaredOverdosing(4, 0.5);
values = {{[1; 2], [0.5; 1.5]}, {[0.2; 0.9; 0.7], [0.8; 0.4; 0.6]}};
entries = helper_entries({obj1, obj2}, {'TARGET', 'OAR'}, [0.5 0.5]);
fScen = 10 * [mean(([1; 2] - 1).^2); mean(([0.5; 1.5] - 1).^2)] + ...
        4 * [mean(max([0.2; 0.9; 0.7] - 0.5, 0).^2); mean(max([0.8; 0.4; 0.6] - 0.5, 0).^2)];
for method = {'logsumexp', 'pnorm', 'none'}
    operator = matRad_CompositeWorstCaseRobustness();
    operator.useMaxApprox = method{1};
    assertElementsAlmostEqual(operator.evaluate(entries, values), matRad_RobustnessOperator.smoothMax(fScen, method{1}, 30));
    helper_checkGradient(operator, entries, values);
end

function test_compositeWorstCaseUsesExactMaximumForNonPositiveValues
% value and gradient consistently use the exact maximum if all F_s <= 0
obj1 = DoseObjectives.matRad_SquaredDeviation(-10, 1);
obj2 = DoseObjectives.matRad_SquaredOverdosing(-4, 0.5);
values = {{[1; 2], [0.5; 1.6]}, {[0.2; 0.9; 0.7], [0.8; 0.4; 0.6]}};
entries = helper_entries({obj1, obj2}, {'TARGET', 'OAR'}, [0.5 0.5]);
fScen = -10 * [mean(([1; 2] - 1).^2); mean(([0.5; 1.6] - 1).^2)] - ...
        4 * [mean(max([0.2; 0.9; 0.7] - 0.5, 0).^2); mean(max([0.8; 0.4; 0.6] - 0.5, 0).^2)];
operator = matRad_CompositeWorstCaseRobustness();
assertElementsAlmostEqual(operator.evaluate(entries, values), max(fScen));
helper_checkGradient(operator, entries, values);

function test_constraintsNeedReduction
operator = matRad_ObjectiveWorstCaseRobustness();
entries = helper_entries({DoseConstraints.matRad_MinMaxMeanDose(0, 1)}, {'OAR'}, [0.5 0.5]);
assertExceptionThrown(@() operator.reduce(entries, {[1; 2], [2; 3]}), 'matRad:Error');

function test_robustTermsOfProblem
[optiProb, dij, cst] = helper_problem();
cst{1, 6} = {helper_function(DoseObjectives.matRad_SquaredDeviation(100, 1.5), 'COWC'), ...
             helper_function(DoseObjectives.matRad_SquaredUnderdosing(10, 1.4), 'PROB'), ...
             helper_function(DoseObjectives.matRad_SquaredDeviation(5, 1.5), 'PROB'), ...
             helper_function(DoseConstraints.matRad_MinMaxMeanDose(0, 2), 'VWWC')};
cst{2, 6} = {helper_function(DoseObjectives.matRad_SquaredOverdosing(10, 0.5), 'STOCH'), ...
             helper_function(DoseObjectives.matRad_SquaredOverdosing(3, 0.4), 'COWC')};
optiProb.BP.instantiateQuantities(cst);

terms = optiProb.getRobustTerms(dij, cst, 'objective');
assertEqual(arrayfun(@(t) t.operator.shortName, terms, 'UniformOutput', false), {'COWC', 'PROB', 'PROB', 'STOCH'});
% one composite term for both COWC objectives, at the first of them
assertEqual([terms(1).entries.cstIndex], [1 2]);
assertEqual([terms(2).entries.isFirstOfStructure terms(3).entries.isFirstOfStructure], [true false]);
% PROB reads the expected dose and the variance of the structure
assertEqual({terms(2).entries.inputs.quantityName}, {'expectedDose', 'doseVariance'});
assertEqual(terms(2).entries.inputs(2).voxels, 1);
% default inputs: all scenarios with their probabilities
inputs = terms(4).entries.inputs;
assertEqual([inputs.scenario], [1 2]);
assertEqual([inputs.weight], [0.4 0.6]);
assertEqual({inputs.voxels}, {[4; 5; 6], [4; 5; 6]});

constraintTerms = optiProb.getRobustTerms(dij, cst, 'constraint');
assertEqual(numel(constraintTerms), 1);
assertTrue(isa(constraintTerms.operator, 'matRad_VoxelWorstCaseRobustness'));

function test_noRobustnessUsesNominalCtScenarios
[optiProb, dij, cst] = helper_problem();
cst{1, 6} = {DoseObjectives.matRad_SquaredDeviation(100, 1.5)};
dij.physicalDose = {dij.physicalDose{1}, dij.physicalDose{2}; dij.physicalDose{3}, dij.physicalDose{1}};
cst{1, 4} = {[1; 2; 3], [1; 2]};
optiProb.BP.scenarios = 1:4;
optiProb.BP.scenarioProb = [0.25 0.25 0.25 0.25];
optiProb.BP.nominalCtScenarios = [1 2];
terms = optiProb.getRobustTerms(dij, cst, 'objective');
inputs = terms.entries.inputs;
assertEqual([inputs.scenario], [1 2]);
assertEqual({inputs.voxels}, {[1; 2; 3], [1; 2]});

% voxel-wise worst case cannot be used over several CT scenarios
cst{1, 6}{1}.robustness = 'VWWC';
assertExceptionThrown(@() optiProb.getRobustTerms(dij, cst, 'objective'), 'matRad:Error');

function test_problemConfiguresOperators
[optiProb, ~, ~] = helper_problem();
optiProb.useMaxApprox = 'pnorm';
optiProb.p = 12;
operator = optiProb.getRobustnessOperator('objective_worst_case');
assertEqual(operator.shortName, 'OWC');
assertEqual(operator.useMaxApprox, 'pnorm');
assertEqual(operator.p, 12);
% the instance is cached, the settings follow the problem
optiProb.useMaxApprox = 'none';
operator2 = optiProb.getRobustnessOperator('OWC');
assertEqual(operator.useMaxApprox, 'none');
operator2.p = 99;
assertEqual(operator.p, 99);

function test_voxelWorstCaseConstraint
% maximum mean dose constraint on the voxel-wise worst case dose of an OAR
[optiProb, dij, cst, w] = helper_problem();
cst{1, 6} = {DoseObjectives.matRad_SquaredDeviation(100, 1.5)};
cst{2, 6} = {helper_function(DoseConstraints.matRad_MinMaxMeanDose(0, 0.5), 'VWWC')};
optiProb.BP.instantiateQuantities(cst);

dScen = [dij.physicalDose{1} * w, dij.physicalDose{2} * w];
voxels = cst{2, 4}{1};
c = optiProb.matRad_constraintFunctions(w, dij, cst);
assertElementsAlmostEqual(c, mean(max(dScen(voxels, :), [], 2)));

% in a target, the minimum is used
cst{2, 3} = 'TARGET';
c = optiProb.matRad_constraintFunctions(w, dij, cst);
assertElementsAlmostEqual(c, mean(min(dScen(voxels, :), [], 2)));

% jacobian of a voxel-wise (sparse) constraint jacobian
cst{2, 6}{end + 1} = helper_function(DoseConstraints.matRad_MinMaxDose(0, 0.6, 'voxelwise'), 'VWWC');
J = optiProb.matRad_constraintJacobian(w, dij, cst);
assertEqual(size(J), [4 3]);

function test_voxelWorstCaseConstraintJacobian
% regression: the jacobian of a voxel-wise worst case constraint takes each
% voxel from the scenario its worst case comes from (it was projected in the
% nominal scenario only), and the jacobian structure covers the influence in
% all scenarios (it was taken from dij scenario 1 only)
[optiProb, dij, cst, w] = helper_problem();
% bixel 3 does not influence the OAR in scenario 1, but in scenario 2
dij.physicalDose{1}(4:6, 3) = 0;
cst{1, 6} = {DoseObjectives.matRad_SquaredDeviation(100, 1.5), ...
             helper_function(DoseConstraints.matRad_MinMaxDose(1, 3, 'voxelwise'), 'VWWC_INV')};
cst{2, 6} = {helper_function(DoseConstraints.matRad_MinMaxDose(0, 0.6, 'voxelwise'), 'VWWC'), ...
             helper_function(DoseConstraints.matRad_MinMaxMeanDose(0, 0.5), 'VWWC')};
optiProb.BP.instantiateQuantities(cst);

J = full(optiProb.matRad_constraintJacobian(w, dij, cst));
c = @(x) optiProb.matRad_constraintFunctions(x, dij, cst);
assertEqual(size(J), [numel(c(w)) numel(w)]);
for k = 1:size(J, 1)
    fd = helper_finiteDifferenceVector(@(x) helper_select(c(x), k), w);
    assertElementsAlmostEqual(J(k, :)', fd, 'absolute', 1e-6);
end

jacobStruct = full(optiProb.matRad_getJacobianStructure(w, dij, cst));
assertEqual(size(jacobStruct), size(J));
assertTrue(all(J(:) == 0 | jacobStruct(:) ~= 0));
assertTrue(any(J(4:end, 3) ~= 0));

function test_setterAcceptsAliases
obj = DoseObjectives.matRad_SquaredDeviation(10, 1);
obj.robustness = 'expected_value';
assertEqual(obj.robustness, 'STOCH');
obj.robustness = 'composite_worst_case';
assertEqual(obj.robustness, 'COWC');
obj.robustness = 'objective_worst_case';
assertEqual(obj.robustness, 'OWC');
obj.robustness = 'voxel_worst_case_inverted';
assertEqual(obj.robustness, 'VWWC_INV');

constraint = DoseConstraints.matRad_MinMaxMeanDose(0, 1);
constraint.robustness = 'voxel_worst_case';
assertEqual(constraint.robustness, 'VWWC');
% aliases of settings that are not available for constraints are rejected
assertExceptionThrown(@() helper_setRobustness(constraint, 'expected_value'), 'matRad:Error');
assertExceptionThrown(@() helper_setRobustness(obj, 'foo'), 'matRad:Error');

function obj = helper_setRobustness(obj, robustness)
obj.robustness = robustness;

function v = helper_select(x, k)
v = x(k);

function optiFunc = helper_function(optiFunc, robustness)
optiFunc.robustness = robustness;

function entries = helper_entries(optiFuncs, voiTypes, weights)
% entries of a term with one input per weight for each function
inputs = struct('quantityName', 'physicalDose', 'scenario', num2cell(1:numel(weights)), 'voxels', [], 'weight', num2cell(weights));
entries = struct('optiFunc', optiFuncs, 'voiType', voiTypes, 'cstIndex', 1, 'isFirstOfStructure', true, 'inputs', {inputs});

function helper_checkGradient(operator, entries, values)
% finite difference check of the gradient of the operator w.r.t. its inputs
grads = operator.gradient(entries, values);
h = 1e-6;
for e = 1:numel(values)
    for k = 1:numel(values{e})
        for v = 1:numel(values{e}{k})
            valuesUp = values;
            valuesDown = values;
            valuesUp{e}{k}(v) = valuesUp{e}{k}(v) + h;
            valuesDown{e}{k}(v) = valuesDown{e}{k}(v) - h;
            fd = (operator.evaluate(entries, valuesUp) - operator.evaluate(entries, valuesDown)) / (2 * h);
            gradient = grads{e}{k};
            if isscalar(gradient)
                gradient = repmat(gradient, size(values{e}{k}));
            end
            assertElementsAlmostEqual(gradient(v), fd, 'absolute', 1e-6);
        end
    end
end

function g = helper_finiteDifferenceVector(f, x)
h = 1e-6;
g = zeros(size(x));
for i = 1:numel(x)
    e = zeros(size(x));
    e(i) = h;
    g(i) = (f(x + e) - f(x - e)) / (2 * h);
end

function [optiProb, dij, cst, w] = helper_problem()
% two scenarios, two structures, physical dose and probabilistic dij
dij.doseGrid.numOfVoxels = 6;
dij.totalNumOfBixels = 3;
D1 = sparse([1 0 0.5; 0.2 1 0; 0 0.3 1; 0.1 0.1 0.1; 0.5 0.5 0.5; 0 0.2 0.4]);
D2 = sparse([0.8 0.1 0.5; 0.3 0.9 0; 0 0.4 0.9; 0.2 0.1 0.1; 0.4 0.6 0.5; 0.1 0.2 0.3]);
D3 = sparse([0.6 0.3 0.2; 0.1 1.2 0.1; 0.2 0.1 0.7; 0.3 0.2 0; 0.2 0.4 0.6; 0.1 0 0.5]);
dij.physicalDose = {D1, D2, D3};

cst = cell(2, 6);
cst(1, 1:5) = {0, 'Target', 'TARGET', {[1; 2; 3]}, struct('alphaX', 0.1, 'betaX', 0.05)};
cst(2, 1:5) = {1, 'OAR', 'OAR', {[4; 5; 6]}, struct('alphaX', 0.2, 'betaX', 0.04)};
cst{1, 6} = {};
cst{2, 6} = {};

bp = matRad_BackProjection();
bp.scenarios = [1 2];
bp.scenarioProb = [0.4 0.6];
bp.nominalCtScenarios = 1;
optiProb = matRad_OptimizationProblem(bp);
w = [1; 1.5; 0.5];
