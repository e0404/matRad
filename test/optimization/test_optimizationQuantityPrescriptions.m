function test_suite = test_optimizationQuantityPrescriptions
% tests the resolution of the prescriptions of objectives / constraints for
% their optimization quantity (matRad_BackProjection.prepareCst):
% an empty quantity is a dose prescription that is fractionated and then
% converted to the default quantity, an explicit quantity is a literal
% value of that quantity fractionated with the rule of the quantity

test_functions = localfunctions();

initTestSuite;

function test_fractionExponents
exponents = struct('physicalDose', 1, 'RBExDose', 1, 'effect', 1, 'alphaDose', 1, ...
                   'BED', 1, 'LETxDose', 1, 'expectedDose', 1, 'sqrtBetaDose', 0.5, 'LETd', 0, 'doseVariance', 2);
bp = matRad_BackProjection();
for name = fieldnames(exponents)'
    assertEqual(bp.addQuantity(name{1}).getFractionExponent(), exponents.(name{1}));
end
assertTrue(isempty(matRad_TestQuantityWithoutFractionRule().getFractionExponent()));

function test_automaticEffectPrescription
% fractionate the dose first, then convert it to the effect
[alphaX, betaX, numOfFractions, dose] = helper_parameters();
cst = helper_prepare('effect', '', dose, numOfFractions);
dFx = dose / numOfFractions;
assertEqual(cst{1, 6}{1}.parameters{1}, alphaX * dFx + betaX * dFx^2);
assertEqual(cst{1, 6}{1}.quantity, 'effect');
assertTrue(cst{1, 6}{1}.isPrescriptionResolved);
% not the fractionated effect of the total dose
assertTrue(abs(cst{1, 6}{1}.parameters{1} - (alphaX * dose + betaX * dose^2) / numOfFractions) > 1);

function test_automaticBEDPrescription
[alphaX, betaX, numOfFractions, dose] = helper_parameters();
cst = helper_prepare('BED', '', dose, numOfFractions);
dFx = dose / numOfFractions;
assertEqual(cst{1, 6}{1}.parameters{1}, dFx * (1 + dFx / (alphaX / betaX)));
assertEqual(cst{1, 6}{1}.quantity, 'BED');

function test_automaticDosePrescriptions
[~, ~, numOfFractions, dose] = helper_parameters();
for name = {'physicalDose', 'RBExDose'}
    cst = helper_prepare(name{1}, '', dose, numOfFractions);
    assertEqual(cst{1, 6}{1}.parameters{1}, dose / numOfFractions);
    assertEqual(cst{1, 6}{1}.quantity, name{1});
end
% the deprecated name resolves to RBExDose, as default and as literal quantity
cst = helper_prepare('constantRBExDose', '', dose, numOfFractions);
assertEqual(cst{1, 6}{1}.parameters{1}, dose / numOfFractions);
assertEqual(cst{1, 6}{1}.quantity, 'RBExDose');
cst = helper_prepare('physicalDose', 'constantRBExDose', dose, numOfFractions);
assertEqual(cst{1, 6}{1}.parameters{1}, dose / numOfFractions);
assertEqual(cst{1, 6}{1}.quantity, 'RBExDose');

function test_literalPrescriptions
% no biological conversion, fractionation with the rule of the quantity
[~, ~, numOfFractions, value] = helper_parameters();
for name = {'effect', 'BED', 'LETxDose', 'physicalDose', 'RBExDose', 'alphaDose'}
    cst = helper_prepare('effect', name{1}, value, numOfFractions);
    assertEqual(cst{1, 6}{1}.parameters{1}, value / numOfFractions);
    assertEqual(cst{1, 6}{1}.quantity, name{1});
end

cst = helper_prepare('effect', 'sqrtBetaDose', value, numOfFractions);
assertElementsAlmostEqual(cst{1, 6}{1}.parameters{1}, value / sqrt(numOfFractions), 'relative', 1e-14);

cst = helper_prepare('effect', 'LETd', value, numOfFractions);
assertEqual(cst{1, 6}{1}.parameters{1}, value);

function test_literalQuantityEqualToDefaultIsNotConverted
[~, ~, numOfFractions, value] = helper_parameters();
cst = helper_prepare('effect', 'effect', value, numOfFractions);
assertEqual(cst{1, 6}{1}.parameters{1}, value / numOfFractions);

function test_singleFractionKeepsLiteralPrescriptions
value = 3;
for name = {'effect', 'BED', 'LETxDose', 'physicalDose', 'sqrtBetaDose', 'LETd'}
    cst = helper_prepare('physicalDose', name{1}, value, 1);
    assertEqual(cst{1, 6}{1}.parameters{1}, value);
end
cst = helper_prepare('physicalDose', '', value, 1);
assertEqual(cst{1, 6}{1}.parameters{1}, value);

function test_onlyDoseParametersAreRescaled
bp = matRad_BackProjection();
cst = helper_cst({DoseObjectives.matRad_MinDVH(10, 60, 95), FluenceObjectives.matRad_FluenceVariance(10)});
cst = bp.prepareCst(cst, 30);
assertEqual(cst{1, 6}{1}.parameters, {2, 95});
assertEqual(cst{1, 6}{1}.penalty, 10);
assertTrue(isa(cst{1, 6}{2}, 'FluenceObjectives.matRad_FluenceVariance'));

function test_inputCstIsNotModified
objective = DoseObjectives.matRad_SquaredDeviation(100, 60);
cst = helper_cst({objective});
bp = matRad_BackProjection();
bp.defaultQuantity = 'effect';
prepared = bp.prepareCst(cst, 30);
assertEqual(cst{1, 6}{1}.parameters{1}, 60);
assertEqual(cst{1, 6}{1}.quantity, '');
assertFalse(cst{1, 6}{1}.isPrescriptionResolved);
assertTrue(prepared{1, 6}{1}.parameters{1} ~= 60);

function test_preparationIsNotAppliedTwice
bp = matRad_BackProjection();
bp.defaultQuantity = 'effect';
cst = helper_cst({DoseObjectives.matRad_SquaredDeviation(100, 60), DoseConstraints.matRad_MinMaxDose(50, 66)});
cst{1, 6}{2}.quantity = 'physicalDose';
once = bp.prepareCst(cst, 30);
twice = bp.prepareCst(once, 30);
for j = 1:2
    assertEqual(twice{1, 6}{j}.parameters, once{1, 6}{j}.parameters);
    assertEqual(twice{1, 6}{j}.quantity, once{1, 6}{j}.quantity);
end

function test_legacyStructsAreAutomatic
% old struct array format and saved struct format without quantity
[alphaX, betaX] = helper_parameters();
bp = matRad_BackProjection();
bp.defaultQuantity = 'effect';
cst = helper_cst({});
cst{1, 6} = struct('type', 'square deviation', 'penalty', 100, 'dose', 60, 'EUD', NaN, 'volume', NaN, 'robustness', 'none');
cst = bp.prepareCst(cst, 30);
assertTrue(isa(cst{1, 6}{1}, 'DoseObjectives.matRad_SquaredDeviation'));
assertEqual(cst{1, 6}{1}.parameters{1}, alphaX * 2 + betaX * 2^2);

s = struct(DoseObjectives.matRad_SquaredDeviation(100, 60));
s = rmfield(s, 'quantity');
cst = helper_cst({s});
cst = bp.prepareCst(cst, 30);
assertEqual(cst{1, 6}{1}.parameters{1}, alphaX * 2 + betaX * 2^2);

function test_quantityWithoutFractionRule
quantity = matRad_TestQuantityWithoutFractionRule();
objective = DoseObjectives.matRad_SquaredOverdosing(1, 6);
assertExceptionThrown(@() quantity.fractionatePrescription(objective, 30), 'matRad:Error');
objective = quantity.fractionatePrescription(objective, 1);
assertEqual(objective.parameters{1}, 6);

function test_probObjectiveFollowsPhysicalDose
bp = matRad_BackProjection();
objective = DoseObjectives.matRad_SquaredDeviation(100, 60);
objective.robustness = 'PROB';
literal = objective;
literal.quantity = 'physicalDose';
cst = bp.prepareCst(helper_cst({objective, literal}), 30);
for j = 1:2
    assertEqual(cst{1, 6}{j}.parameters{1}, 2);
    assertEqual(cst{1, 6}{j}.quantity, 'physicalDose');
    assertEqual(bp.getEvaluatedQuantityName(cst{1, 6}{j}), 'expectedDose');
end

function test_constraintBounds
% automatic constraint: dose bounds converted to the default quantity,
% literal constraint: bounds in the quantity
[alphaX, betaX, numOfFractions] = helper_parameters();
automatic = DoseConstraints.matRad_MinMaxDose(30, 60);
literalEffect = DoseConstraints.matRad_MinMaxMeanDose(3, 6);
literalEffect.quantity = 'effect';
literalLETd = DoseConstraints.matRad_MinMaxMeanDose(0, 4);
literalLETd.quantity = 'LETd';

bp = matRad_BackProjection();
bp.defaultQuantity = 'effect';
cst = bp.prepareCst(helper_cst({automatic, literalEffect, literalLETd}), numOfFractions);
bp.instantiateQuantities(cst);
optiProb = matRad_OptimizationProblem(bp);
[cl, cu] = optiProb.matRad_getConstraintBounds(cst);

d = [30 60] / numOfFractions;
effect = alphaX * d + betaX * d.^2;
numOfVoxels = numel(cst{1, 4}{1});
[clRef, cuRef] = helper_bounds(DoseConstraints.matRad_MinMaxDose(effect(1), effect(2)), numOfVoxels);
assertElementsAlmostEqual(cl, [clRef; 3 / numOfFractions; 0]);
assertElementsAlmostEqual(cu, [cuRef; 6 / numOfFractions; 4]);

function test_optimizationProblemUsesPreparedPrescriptions
% regression for plans without explicit quantities and a biological
% default quantity: objective value and gradient equal the ones obtained
% with the conversion of the fractionated dose prescription done by hand
[alphaX, betaX, numOfFractions, dose] = helper_parameters();
[dij, w] = helper_dij();
for name = {'effect', 'BED', 'RBExDose', 'physicalDose'}
    bp = matRad_BackProjection();
    bp.defaultQuantity = name{1};
    cstUser = helper_cst({DoseObjectives.matRad_SquaredDeviation(100, dose), DoseObjectives.matRad_SquaredOverdosing(20, 0.5 * dose)});
    cst = bp.prepareCst(cstUser, numOfFractions);
    bp.instantiateQuantities(cst);
    dijPrepared = bp.prepareDij(dij, cst);
    optiProb = matRad_OptimizationProblem(bp);

    % reference: quantity and its derivative wrt the weights by hand
    voi = cst{1, 4}{1};
    doseVoi = dij.physicalDose{1}(voi, :) * w;
    effect = dij.mAlphaDose{1}(voi, :) * w + (dij.mSqrtBetaDose{1}(voi, :) * w).^2;
    effectJacobian = dij.mAlphaDose{1}(voi, :) + ...
        bsxfun(@times, 2 * dij.mSqrtBetaDose{1}(voi, :) * w, full(dij.mSqrtBetaDose{1}(voi, :)));
    dFx = [dose 0.5 * dose] / numOfFractions;
    switch name{1}
        case 'effect'
            q = effect;
            qJacobian = effectJacobian;
            reference = alphaX * dFx + betaX * dFx.^2;
        case 'BED'
            q = effect / alphaX;
            qJacobian = effectJacobian / alphaX;
            reference = dFx .* (1 + dFx ./ (alphaX / betaX));
        case 'RBExDose'
            root = sqrt(alphaX^2 + 4 * betaX * effect);
            q = (root - alphaX) / (2 * betaX);
            qJacobian = bsxfun(@times, 1 ./ root, full(effectJacobian));
            reference = dFx;
        case 'physicalDose'
            q = doseVoi;
            qJacobian = dij.physicalDose{1}(voi, :);
            reference = dFx;
    end
    objectives = {DoseObjectives.matRad_SquaredDeviation(100, reference(1)), DoseObjectives.matRad_SquaredOverdosing(20, reference(2))};
    fRef = 0;
    gRef = zeros(numel(w), 1);
    for j = 1:2
        fRef = fRef + objectives{j}.penalty * objectives{j}.computeDoseObjectiveFunction(q);
        gRef = gRef + objectives{j}.penalty * (full(qJacobian)' * objectives{j}.computeDoseObjectiveGradient(q));
    end

    assertElementsAlmostEqual(optiProb.matRad_objectiveFunction(w, dijPrepared, cst), fRef, 'relative', 1e-10);
    assertElementsAlmostEqual(optiProb.matRad_objectiveGradient(w, dijPrepared, cst), gRef, 'relative', 1e-8);
end

function test_initOptimizationPreparesCst
% matRad_initOptimization resolves the prescriptions exactly once and the
% initial weights of automatic and equivalent literal plans agree
[alphaX, betaX, numOfFractions, dose] = helper_parameters();
[dij, ~] = helper_dij();
dij.ctGrid = dij.doseGrid;
pln = struct('numOfFractions', numOfFractions, 'radiationMode', 'protons', 'bioModel', 'MCN');
pln.propOpt = struct('quantityOpt', 'effect', 'clearUnusedVoxels', false);
dFx = dose / numOfFractions;
effectFx = alphaX * dFx + betaX * dFx^2;

cstUser = helper_cst({DoseObjectives.matRad_SquaredDeviation(100, dose)});
[~, cst, ~, wAutomatic] = matRad_initOptimization(dij, cstUser, pln);
assertEqual(cst{1, 6}{1}.parameters{1}, effectFx);
assertEqual(cst{1, 6}{1}.quantity, 'effect');
assertEqual(cstUser{1, 6}{1}.parameters{1}, dose);

% reference of the weight initialization: mean target effect meets the
% effect of the fractionated dose
voi = cst{1, 4}{1};
a = sum(dij.mAlphaDose{1}(voi, :), 2);
b = sum(dij.mSqrtBetaDose{1}(voi, :), 2);
p = sum(a) / sum(b.^2);
q = -(effectFx * numel(voi)) / sum(b.^2);
assertElementsAlmostEqual(wAutomatic, (-(p / 2) + sqrt((p^2) / 4 - q)) * ones(dij.totalNumOfBixels, 1));

% literal effect prescription of the whole treatment
cstUser{1, 6}{1} = DoseObjectives.matRad_SquaredDeviation(100, effectFx * numOfFractions);
cstUser{1, 6}{1}.quantity = 'effect';
[~, cst, ~, wLiteral] = matRad_initOptimization(dij, cstUser, pln);
assertElementsAlmostEqual(cst{1, 6}{1}.parameters{1}, effectFx);
assertElementsAlmostEqual(wLiteral, wAutomatic);

function test_unpreparedCstWarning
% a cst that was not prepared is evaluated as it is, which is reported
[~, ~, numOfFractions, dose] = helper_parameters();
cstUser = helper_cst({DoseObjectives.matRad_SquaredDeviation(100, dose)});
[dij, ~] = helper_dij();

bp = matRad_BackProjection();
logEntries = helper_captureLog(@() bp.instantiateQuantities(cstUser, dij));
assertTrue(helper_logContains(logEntries, 'WARNING', 'not prepared'));

cst = bp.prepareCst(cstUser, numOfFractions);
logEntries = helper_captureLog(@() bp.instantiateQuantities(cst, dij));
assertFalse(helper_logContains(logEntries, 'WARNING', 'not prepared'));

% the regular setup prepares the cst
dij.ctGrid = dij.doseGrid;
pln = struct('numOfFractions', numOfFractions, 'radiationMode', 'protons', 'bioModel', 'MCN');
pln.propOpt = struct('quantityOpt', 'effect', 'clearUnusedVoxels', false);
logEntries = helper_captureLog(@() matRad_initOptimization(dij, cstUser, pln));
assertFalse(helper_logContains(logEntries, 'WARNING', 'not prepared'));

function test_initWeightsUseDefaultQuantityPrescription
% values of different quantities are not compared for the weight
% initialization: the dose prescription for the default quantity drives it,
% whatever the values of the objectives on other quantities
[~, ~, numOfFractions, dose] = helper_parameters();
[dij, ~] = helper_dij();
dij.ctGrid = dij.doseGrid;
pln = struct('numOfFractions', numOfFractions, 'radiationMode', 'protons', 'bioModel', 'MCN');
pln.propOpt = struct('quantityOpt', 'effect', 'clearUnusedVoxels', false);

doseObjective = DoseObjectives.matRad_SquaredDeviation(100, dose);
[~, ~, ~, wReference] = matRad_initOptimization(dij, helper_cst({doseObjective}), pln);

bedObjective = DoseObjectives.matRad_SquaredDeviation(100, 100 * dose);
bedObjective.quantity = 'BED';
physObjective = DoseObjectives.matRad_SquaredOverdosing(100, 2 * dose);
physObjective.quantity = 'physicalDose';
[~, ~, ~, wInit] = matRad_initOptimization(dij, helper_cst({bedObjective, doseObjective, physObjective}), pln);
assertElementsAlmostEqual(wInit, wReference);

% without a prescription for the default quantity, the first dose-like
% quantity with a target prescription is used on its own
[~, ~, ~, wInit] = matRad_initOptimization(dij, helper_cst({bedObjective, physObjective}), pln);
physDose = dij.physicalDose{1} * ones(dij.totalNumOfBixels, 1);
voi = [1; 2; 3; 5];
assertElementsAlmostEqual(wInit, 2 * dose / numOfFractions / mean(physDose(voi)) * ones(dij.totalNumOfBixels, 1));

function test_initOptimizationExplicitRBExDoseWithConstantRBE
% an explicit RBExDose objective of a constant RBE plan applies dij.RBE
[~, ~, numOfFractions, dose] = helper_parameters();
[dij, w] = helper_dij();
dij = rmfield(dij, {'mAlphaDose', 'mSqrtBetaDose'});
dij.ctGrid = dij.doseGrid;
dij.RBE = 1.1;
pln = struct('numOfFractions', numOfFractions, 'radiationMode', 'protons', 'bioModel', 'constRBE');
pln.propOpt = struct('quantityOpt', 'physicalDose', 'clearUnusedVoxels', false);

objective = DoseObjectives.matRad_SquaredDeviation(100, dose);
objective.quantity = 'RBExDose';
[dij, cst, ~, wInit, optiProb] = matRad_initOptimization(dij, helper_cst({objective}), pln);

assertEqual(optiProb.BP.getQuantity('RBExDose').getCalculationPath(dij), 'constantRBE');
optiProb.BP.compute(dij, w);
d = optiProb.BP.GetResult();
assertElementsAlmostEqual(d.RBExDose{1}, 1.1 * (dij.physicalDose{1} * w));

% the initial weights reach the RBE weighted prescription per fraction
rbeDose = 1.1 * (dij.physicalDose{1} * wInit);
assertElementsAlmostEqual(mean(rbeDose(cst{1, 4}{1})), dose / numOfFractions);

function [alphaX, betaX, numOfFractions, dose] = helper_parameters()
alphaX = 0.1;
betaX = 0.05;
numOfFractions = 30;
dose = 60;

function cst = helper_prepare(defaultQuantity, quantity, parameter, numOfFractions)
objective = DoseObjectives.matRad_SquaredDeviation(100, parameter);
objective.quantity = quantity;
bp = matRad_BackProjection();
bp.defaultQuantity = defaultQuantity;
cst = bp.prepareCst(helper_cst({objective}), numOfFractions);

function cst = helper_cst(optiFuncs)
[alphaX, betaX] = helper_parameters();
cst = cell(1, 6);
cst{1, 1} = 0;
cst{1, 2} = 'Target';
cst{1, 3} = 'TARGET';
cst{1, 4} = {[1; 2; 3; 5]};
cst{1, 5} = struct('alphaX', alphaX, 'betaX', betaX, 'Priority', 1);
cst{1, 6} = optiFuncs;

function [dij, w] = helper_dij()
numOfVoxels = 6;
dij.doseGrid.numOfVoxels = numOfVoxels;
dij.doseGrid.dimensions = [1 numOfVoxels 1];
dij.doseGrid.x = 1:numOfVoxels;
dij.doseGrid.y = 1;
dij.doseGrid.z = 1;
dij.totalNumOfBixels = 3;
D = sparse([1 0 0.5; 0.2 1 0; 0 0.3 1; 0 0 0; 0.5 0.5 0.5; 0.1 0.2 0.3]);
dij.physicalDose = {D};
dij.mAlphaDose = {0.3 * D};
dij.mSqrtBetaDose = {0.2 * D};
w = [1; 2; 0.5];

function [cl, cu] = helper_bounds(constraint, numOfVoxels)
cl = constraint.lowerBounds(numOfVoxels);
cu = constraint.upperBounds(numOfVoxels);
