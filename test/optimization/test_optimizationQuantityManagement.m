function test_suite = test_optimizationQuantityManagement
% Tests for the dij preparation, error handling and bookkeeping of the
% optimization quantities in matRad_BackProjection: missing / empty dij
% fields, defaults added by prepareDij, prescription conversion, result
% sizes, re-instantiation and the deprecated single scenario interface.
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

function test_missingDijFieldFails
[dij, w] = helper_dij();
quantity = helper_quantity('LETxDose');
assertExceptionThrown(@() quantity.computeQuantity(dij, w, 1), 'matRad:Error');
assertExceptionThrown(@() quantity.projectGradient(dij, ones(dij.doseGrid.numOfVoxels, 1), w, 1), 'matRad:Error');

function test_LETdNeedsLETDoseInfluence
[dij, w] = helper_dij();
quantity = helper_quantity('LETd');
assertExceptionThrown(@() quantity.computeQuantity(dij, w, 1), 'matRad:Error');

function test_LETdInstantiatesSubquantities
bp = matRad_BackProjection();
bp.instantiateQuantities(helper_cst('LETd'));
assertEqual(bp.optimizationQuantities, {'LETd'});
assertEqual(sort(fieldnames(bp.quantities)), sort({'LETd'; 'LETxDose'; 'physicalDose'}));

function test_emptyScenarioGivesEmptyResult
[dij, w] = helper_dij();
dij.physicalDose{2} = [];
quantity = helper_quantity('physicalDose');
assertTrue(isempty(quantity.computeQuantity(dij, w, 2)));
assertTrue(isempty(quantity.projectGradient(dij, ones(dij.doseGrid.numOfVoxels, 1), w, 2)));

function test_deprecatedConstantRBExDoseDefaultsToRBE11
% the deprecated quantity name keeps its default RBE for a dij without dij.RBE
[dij, w] = helper_dij();
quantity = helper_quantity('constantRBExDose');
dijPrepared = quantity.prepareDij(dij, helper_cst('constantRBExDose'));
assertEqual(dijPrepared.RBE, 1.1);
assertElementsAlmostEqual(quantity.getResult(dijPrepared, w, 1), 1.1 * dij.physicalDose{1} * w);

dij.RBE = 1.3;
dijPrepared = quantity.prepareDij(dij, helper_cst('constantRBExDose'));
assertEqual(dijPrepared.RBE, 1.3);

function test_linearQuantitiesDoNotChangeDij
[dij, ~] = helper_dij();
dij.mAlphaDose = {0.3 * dij.physicalDose{1}};
dij.mSqrtBetaDose = {0.2 * dij.physicalDose{1}};
dij.mLETDose = {2 * dij.physicalDose{1}};
cst = helper_cst('physicalDose');
for name = {'physicalDose', 'LETxDose', 'alphaDose', 'sqrtBetaDose'}
    assertEqual(helper_quantity(name{1}).prepareDij(dij, cst), dij);
end

function test_biologicalQuantitiesPrepareTissueParameters
% ax / bx are added from the alphaX / betaX of the cst
[dij, w] = helper_dij();
bp = matRad_BackProjection();
cst = helper_cst('BED');
bp.instantiateQuantities(cst);
dij = bp.prepareDij(dij, cst);
assertTrue(all(isfield(dij, {'ax', 'bx', 'ixDose'})));

voi = cst{1, 4}{1};
assertElementsAlmostEqual(dij.ax{1}(voi), cst{1, 5}.alphaX * ones(size(voi)));
assertElementsAlmostEqual(dij.bx{1}(voi), cst{1, 5}.betaX * ones(size(voi)));

% effect from the physical dose and the tissue parameters of the target
dose = dij.physicalDose{1} * w;
effect = bp.getQuantity('effect').getResult(dij, w, 1);
assertElementsAlmostEqual(effect(voi), cst{1, 5}.alphaX * dose(voi) + cst{1, 5}.betaX * dose(voi).^2);

function test_physicalQuantitiesKeepDoseParameters
for name = {'physicalDose', 'LETxDose', 'LETd', 'RBExDose', 'expectedDose'}
    objective = DoseObjectives.matRad_SquaredOverdosing(1, 2);
    objective = helper_quantity(name{1}).setBiologicalDosePrescriptions(objective, 0.1, 0.05);
    assertEqual(objective.parameters{1}, 2);
end

function test_resultSizes
[dij, ~] = helper_dij();
dij.physicalDoseOmega = cell(4, 1);
for name = {'physicalDose', 'LETxDose', 'LETd', 'effect', 'RBExDose', 'BED', 'expectedDose'}
    assertEqual(helper_quantity(name{1}).getResultSize(dij), dij.doseGrid.numOfVoxels);
end
assertEqual(helper_quantity('doseVariance').getResultSize(dij), 4);

function test_instantiateQuantitiesReplacesInstances
bp = matRad_BackProjection();
bp.instantiateQuantities(helper_cst('RBExDose'));
effect = bp.quantities.effect;

bp.instantiateQuantities(helper_cst('LETxDose'));
assertEqual(fieldnames(bp.quantities), {'LETxDose'});
assertEqual(bp.optimizationQuantities, {'LETxDose'});

bp.instantiateQuantities(helper_cst('RBExDose'));
% a new effect instance: a result computed with the old one does not fill
% its cache (handle comparison with == is not available in Octave)
[dij, w] = helper_dij();
dij.mAlphaDose = cellfun(@(D) 0.3 * D, dij.physicalDose, 'UniformOutput', false);
dij.mSqrtBetaDose = cellfun(@(D) 0.2 * D, dij.physicalDose, 'UniformOutput', false);
effect.getResult(dij, w, 1);
assertEqual(effect.wCache, w);
assertTrue(isempty(bp.quantities.effect.wCache));
assertTrue(isempty(bp.quantities.RBExDose.subQuantities.effect.wCache));

function test_quantityInObjectiveAndConstraintIsShared
cst = helper_cst('LETxDose');
cst{1, 6}{end + 1} = DoseConstraints.matRad_MinMaxMeanDose(0, 5);
cst{1, 6}{end}.quantity = 'LETxDose';
bp = matRad_BackProjection();
bp.instantiateQuantities(cst);
assertEqual(bp.optimizationQuantities, {'LETxDose'});
assertEqual(bp.constraintQuantities, {'LETxDose'});
assertEqual(fieldnames(bp.quantities), {'LETxDose'});

function test_emptyQuantityUsesDefaultQuantity
cst = helper_cst('');
bp = matRad_BackProjection();
bp.defaultQuantity = 'effect';
bp.instantiateQuantities(cst);
assertEqual(bp.optimizationQuantities, {'effect'});
assertEqual(bp.getQuantityName(cst{1, 6}{1}), 'effect');
% getQuantity returns the instance held by the back projection: a result
% computed with it fills the cache of bp.quantities.effect (handle
% comparison with == is not available in Octave)
[dij, w] = helper_dij();
dij.mAlphaDose = cellfun(@(D) 0.3 * D, dij.physicalDose, 'UniformOutput', false);
dij.mSqrtBetaDose = cellfun(@(D) 0.2 * D, dij.physicalDose, 'UniformOutput', false);
quantity = bp.getQuantity(cst{1, 6}{1});
assertEqual(class(quantity), 'matRad_Effect');
assertTrue(isempty(bp.quantities.effect.wCache));
quantity.getResult(dij, w, 1);
assertEqual(bp.quantities.effect.wCache, w);

function test_deprecatedSingleScenarioInterface
[dij, w] = helper_dij();
bp = matRad_BackProjection();
bp.defaultQuantity = 'physicalDose';
assertElementsAlmostEqual(bp.computeSingleScenario(dij, 2, w), dij.physicalDose{2} * w);
c = (1:dij.doseGrid.numOfVoxels)';
assertElementsAlmostEqual(bp.projectSingleScenarioGradient(dij, {[], c}, 2, w), dij.physicalDose{2}' * c);

function [dij, w] = helper_dij()
numOfVoxels = 6;
dij.doseGrid.numOfVoxels = numOfVoxels;
dij.totalNumOfBixels = 3;
D = sparse([1 0 0.5; 0.2 1 0; 0 0.3 1; 0 0 0; 0.5 0.5 0.5; 0.1 0.2 0.3]);
dij.physicalDose = {D, 0.8 * D};
w = [1; 2; 0.5];

function cst = helper_cst(quantity)
% one objective on a target structure
cst = cell(1, 6);
cst{1, 1} = 0;
cst{1, 2} = 'Target';
cst{1, 3} = 'TARGET';
cst{1, 4} = {[1; 2; 3; 5]};
cst{1, 5} = struct('alphaX', 0.1, 'betaX', 0.05);
objective = DoseObjectives.matRad_SquaredDeviation(100, 2);
objective.quantity = quantity;
cst{1, 6} = {objective};

function quantity = helper_quantity(name)
bp = matRad_BackProjection();
quantity = bp.addQuantity(name);
