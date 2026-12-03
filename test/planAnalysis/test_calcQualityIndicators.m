function test_suite = test_calcQualityIndicators
% tests the reference dose of the target quality indicators (conformity and
% homogeneity index) in matRad_calcQualityIndicators

test_functions = localfunctions();

initTestSuite;

function test_referenceDosePerFraction
% dose parameters are given for the whole treatment, the dose cube for a
% single fraction
[cst, pln, doseCube] = helper_plan({DoseObjectives.matRad_SquaredDeviation(100, 60)});
qi = matRad_calcQualityIndicators(cst, pln, doseCube);
assertTrue(isfield(qi, 'CI_2Gy'));
assertTrue(isfield(qi, 'HI_2Gy'));
assertElementsAlmostEqual(qi(1).CI_2Gy, 1);

function test_referenceDoseIsLowestUnderdosingObjective
% the number of fractions is applied once, also with several objectives
objectives = {DoseObjectives.matRad_SquaredDeviation(100, 66), ...
              DoseObjectives.matRad_SquaredUnderdosing(100, 60), ...
              DoseObjectives.matRad_SquaredOverdosing(100, 30)};
[cst, pln, doseCube] = helper_plan(objectives);
qi = matRad_calcQualityIndicators(cst, pln, doseCube);
assertTrue(isfield(qi, 'HI_2Gy'));
assertEqual(nnz(strncmp(fieldnames(qi), 'HI_', 3)), 1);

function test_referenceDoseIgnoresOtherQuantities
% parameters of objectives on quantities that are not a dose are not dose
% prescriptions
letObjective = DoseObjectives.matRad_SquaredUnderdosing(100, 3);
letObjective.quantity = 'LETd';
effectObjective = DoseObjectives.matRad_SquaredDeviation(100, 6);
effectObjective.quantity = 'effect';
[cst, pln, doseCube] = helper_plan({letObjective, DoseObjectives.matRad_SquaredDeviation(100, 60), effectObjective});
qi = matRad_calcQualityIndicators(cst, pln, doseCube);
assertTrue(isfield(qi, 'HI_2Gy'));
assertEqual(nnz(strncmp(fieldnames(qi), 'HI_', 3)), 1);

function test_referenceDoseOfExplicitDoseQuantities
for name = {'physicalDose', 'RBExDose'}
    objective = DoseObjectives.matRad_SquaredDeviation(100, 60);
    objective.quantity = name{1};
    [cst, pln, doseCube] = helper_plan({objective});
    qi = matRad_calcQualityIndicators(cst, pln, doseCube);
    assertTrue(isfield(qi, 'HI_2Gy'));
end

function test_noReferenceDoseWithoutDosePrescription
objective = DoseObjectives.matRad_SquaredDeviation(100, 6);
objective.quantity = 'effect';
[cst, pln, doseCube] = helper_plan({objective, DoseObjectives.matRad_SquaredOverdosing(100, 60)});
qi = matRad_calcQualityIndicators(cst, pln, doseCube);
names = fieldnames(qi);
assertFalse(any(strncmp(names, 'HI_', 3)));
assertFalse(any(strncmp(names, 'CI_', 3)));

function [cst, pln, doseCube] = helper_plan(objectives)
% 2 Gy per fraction in the target, no dose elsewhere
doseCube = zeros(4, 4, 2);
target = (1:8)';
doseCube(target) = 2;

cst = cell(1, 6);
cst{1, 1} = 0;
cst{1, 2} = 'Target';
cst{1, 3} = 'TARGET';
cst{1, 4} = {target};
cst{1, 5} = struct('alphaX', 0.1, 'betaX', 0.05, 'Priority', 1);
cst{1, 6} = objectives;

pln.numOfFractions = 30;
