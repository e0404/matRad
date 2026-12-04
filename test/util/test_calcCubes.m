function test_suite = test_calcCubes
% Tests for matRad_calcCubes, in particular the aggregation of uncertainty
% quantities (standard deviation and variance) over bixels and beams.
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

function dij = helper_createDij(numOfBeams, beamNum, numOfVoxels)
% two bixels per beam hitting a grid of numOfVoxels voxels
dij.numOfBeams = numOfBeams;
dij.beamNum = beamNum(:);
dij.doseGrid.dimensions = [numOfVoxels 1 1];
numOfBixels = numel(beamNum);
dij.physicalDose = {ones(numOfVoxels, numOfBixels)};
dij.physicalDose_std = {0.1 * ones(numOfVoxels, numOfBixels)};
dij.physicalDose_MCvar = {0.01 * ones(numOfVoxels, numOfBixels)};

function test_calcCubesPhysicalDoseIsLinear
dij = helper_createDij(1, [1; 1], 1);
resultGUI = matRad_calcCubes([1; 2], dij);
assertElementsAlmostEqual(resultGUI.physicalDose, 3, 'absolute', 1e-12);
assertElementsAlmostEqual(resultGUI.physicalDose_beam1, 3, 'absolute', 1e-12);

function test_calcCubesStdIsAddedQuadraticallyWithWeights
dij = helper_createDij(1, [1; 1], 1);
resultGUI = matRad_calcCubes([1; 2], dij);
expected = sqrt(1^2 + 2^2) * 0.1;
assertElementsAlmostEqual(resultGUI.physicalDose_std, expected, 'absolute', 1e-12);
assertElementsAlmostEqual(resultGUI.physicalDose_std_beam1, expected, 'absolute', 1e-12);

function test_calcCubesBatchStdIsAddedQuadraticallyWithWeights
dij = helper_createDij(1, [1; 1], 1);
dij.physicalDose_batchStd = dij.physicalDose_std;
resultGUI = matRad_calcCubes([1; 2], dij);
assertElementsAlmostEqual(resultGUI.physicalDose_batchStd, sqrt(5) * 0.1, 'absolute', 1e-12);

function test_calcCubesVarianceIsWeightedWithSquaredWeights
dij = helper_createDij(1, [1; 1], 1);
resultGUI = matRad_calcCubes([1; 2], dij);
expected = (1^2 + 2^2) * 0.01;
assertElementsAlmostEqual(resultGUI.physicalDose_MCvar, expected, 'absolute', 1e-12);
assertElementsAlmostEqual(resultGUI.physicalDose_MCvar_beam1, expected, 'absolute', 1e-12);

function test_calcCubesUncertaintyPerBeam
% two beams with two bixels each
dij = helper_createDij(2, [1; 1; 2; 2], 1);
w = [1; 2; 3; 4];
resultGUI = matRad_calcCubes(w, dij);

assertElementsAlmostEqual(resultGUI.physicalDose_std_beam1, sqrt(1 + 4) * 0.1, 'absolute', 1e-12);
assertElementsAlmostEqual(resultGUI.physicalDose_std_beam2, sqrt(9 + 16) * 0.1, 'absolute', 1e-12);
assertElementsAlmostEqual(resultGUI.physicalDose_std, sqrt(1 + 4 + 9 + 16) * 0.1, 'absolute', 1e-12);

assertElementsAlmostEqual(resultGUI.physicalDose_MCvar_beam1, (1 + 4) * 0.01, 'absolute', 1e-12);
assertElementsAlmostEqual(resultGUI.physicalDose_MCvar_beam2, (9 + 16) * 0.01, 'absolute', 1e-12);
assertElementsAlmostEqual(resultGUI.physicalDose_MCvar, (1 + 4 + 9 + 16) * 0.01, 'absolute', 1e-12);

function test_calcCubesUncertaintyDoseToWaterAndSparse
dij = helper_createDij(1, [1; 1], 2);
dij.doseToWater = {sparse(dij.physicalDose{1})};
dij.doseToWater_std = {sparse(dij.physicalDose_std{1})};
dij.doseToWater_MCvar = {sparse(dij.physicalDose_MCvar{1})};
resultGUI = matRad_calcCubes([1; 2], dij);
assertEqual(size(resultGUI.doseToWater_std), [2 1]);
assertElementsAlmostEqual(resultGUI.doseToWater, [3; 3], 'absolute', 1e-12);
assertElementsAlmostEqual(resultGUI.doseToWater_std, sqrt(5) * 0.1 * [1; 1], 'absolute', 1e-12);
assertElementsAlmostEqual(resultGUI.doseToWater_MCvar, 0.05 * [1; 1], 'absolute', 1e-12);

function test_calcCubesUncertaintyNaNsAreSetToZero
dij = helper_createDij(1, [1; 1], 2);
dij.physicalDose_std{1}(1, 1) = NaN;
dij.physicalDose_MCvar{1}(2, 1) = NaN;
resultGUI = matRad_calcCubes([1; 2], dij);
assertFalse(any(isnan(resultGUI.physicalDose_std(:))));
assertFalse(any(isnan(resultGUI.physicalDose_MCvar(:))));

function test_calcCubesUncertaintyForUnitWeights
% forward calculations of Monte Carlo engines call matRad_calcCubes with ones;
% several bixel columns still add up in quadrature
dij = helper_createDij(1, [1; 1], 1);
resultGUI = matRad_calcCubes(ones(2, 1), dij);
assertElementsAlmostEqual(resultGUI.physicalDose_std, sqrt(2) * 0.1, 'absolute', 1e-12);
assertElementsAlmostEqual(resultGUI.physicalDose_MCvar, 2 * 0.01, 'absolute', 1e-12);

function test_calcCubesResamplesDoseGridWithSameDimensions
% a dose grid at 3.1 mm on a CT with 22 voxels at 3 mm has the same
% dimensions as the CT, but different voxel positions, so the dose still
% has to be resampled to the CT grid (#937)
ctGrid.resolution = struct('x', 3, 'y', 3, 'z', 3);
ctGrid.x = 3 * (1:22);
ctGrid.y = 3 * (1:4);
ctGrid.z = 3 * (1:4);
ctGrid.dimensions = [numel(ctGrid.y) numel(ctGrid.x) numel(ctGrid.z)];
ctGrid.numOfVoxels = prod(ctGrid.dimensions);

doseGrid.resolution = struct('x', 3.1, 'y', 3, 'z', 3);
[doseGrid.x, doseGrid.y, doseGrid.z] = matRad_createDoseGridAxes(ctGrid, doseGrid.resolution);
doseGrid.dimensions = [numel(doseGrid.y) numel(doseGrid.x) numel(doseGrid.z)];
doseGrid.numOfVoxels = prod(doseGrid.dimensions);
assertEqual(doseGrid.dimensions, ctGrid.dimensions);

% dose linear in x, so linear interpolation is exact
[xDose, ~, ~] = meshgrid(doseGrid.x, doseGrid.y, doseGrid.z);
dij.numOfBeams = 1;
dij.beamNum = 1;
dij.ctGrid = ctGrid;
dij.doseGrid = doseGrid;
dij.physicalDose = {sparse(xDose(:))};

resultGUI = matRad_calcCubes(1, dij);
[xCt, ~, ~] = meshgrid(ctGrid.x, ctGrid.y, ctGrid.z);
assertEqual(size(resultGUI.physicalDose), ctGrid.dimensions);
assertElementsAlmostEqual(resultGUI.physicalDose, xCt, 'absolute', 1e-10);

function [dij, w] = helper_createBioDij()
% two beams (bixels 1,2 and bixel 3) on five voxels: voxel 2 has bx == 0,
% voxel 4 gets no dose and voxel 5 a dose below the dose weighting threshold
dij.numOfBeams = 2;
dij.beamNum = [1; 1; 2];
dij.doseGrid.dimensions = [5 1 1];
dij.physicalDose = {sparse([1 0 0; 0.5 0.5 1; 0 0 2; 0 0 0; 0.001 0 0])};
dij.mAlphaDose = {sparse(diag([0.2 0.3 0.4 0.5 0.6])) * dij.physicalDose{1}};
dij.mSqrtBetaDose = {sparse(diag([0.1 0.2 0.3 0.2 0.1])) * dij.physicalDose{1}};
dij.ax = {0.1 * ones(5, 1)};
dij.bx = {[0.05; 0; 0.05; 0.05; 0.05]};
w = [1; 2; 1];

function names = helper_cubeNames(baseNames, numOfBeams)
% names of the cubes including the per-beam cubes, sorted like resultGUI
names = baseNames;
for i = 1:numOfBeams
    names = [names cellfun(@(name) sprintf('%s_beam%d', name, i), baseNames, 'UniformOutput', false)]; %#ok<AGROW>
end
names = sort([names {'w'}])';

function test_calcCubesFieldsWithoutBiologicalData
% no RBE, no LQ dose influence: only the dose cubes, and no error
dij = helper_createDij(2, [1; 1; 2], 3);
dij = rmfield(dij, {'physicalDose_std', 'physicalDose_MCvar'});
resultGUI = matRad_calcCubes([1; 2; 3], dij);
assertEqual(sort(fieldnames(resultGUI)), helper_cubeNames({'physicalDose'}, 2));
assertEqual(fieldnames(resultGUI), fieldnames(orderfields(resultGUI)));
assertEqual(resultGUI.w, [1; 2; 3]);
assertEqual(size(resultGUI.physicalDose), [3 1]);
assertEqual(resultGUI.physicalDose_beam1, [3; 3; 3]);
assertEqual(resultGUI.physicalDose_beam2, [3; 3; 3]);
assertEqual(resultGUI.physicalDose, [6; 6; 6]);

function test_calcCubesMUAndMeta
dij = helper_createDij(1, [1; 1], 1);
dij.numParticlesPerMU = [1e6; 2e6];
dij.meta = struct('engine', 'test');
resultGUI = matRad_calcCubes([1; 2], dij);
assertEqual(resultGUI.MU, [1; 1]);
assertEqual(resultGUI.meta, dij.meta);

function test_calcCubesConstantRBE
dij = helper_createDij(2, [1; 1; 2], 2);
dij = rmfield(dij, {'physicalDose_std', 'physicalDose_MCvar'});
dij.RBE = 1.1;
resultGUI = matRad_calcCubes([1; 2; 3], dij);
assertEqual(sort(fieldnames(resultGUI)), helper_cubeNames({'physicalDose', 'RBExDose'}, 2));
assertEqual(resultGUI.RBExDose, resultGUI.physicalDose * 1.1);
assertEqual(resultGUI.RBExDose_beam1, resultGUI.physicalDose_beam1 * 1.1);
assertEqual(resultGUI.RBExDose_beam2, resultGUI.physicalDose_beam2 * 1.1);

function test_calcCubesConstantRBEHasPriorityOverLQMatrices
% a scalar dij.RBE is used also if the dij holds LQ dose influence
[dij, w] = helper_createBioDij();
dij = rmfield(dij, {'ax', 'bx'});
dij.RBE = 1.1;
resultGUI = matRad_calcCubes(w, dij);
assertEqual(sort(fieldnames(resultGUI)), helper_cubeNames({'physicalDose', 'RBExDose'}, 2));
assertEqual(resultGUI.RBExDose, resultGUI.physicalDose * 1.1);

function test_calcCubesVoxelWiseRBEIsIgnored
% only a scalar dij.RBE gives an RBExDose cube
dij = helper_createDij(1, [1; 1], 2);
dij.RBE = [1.1; 1.1];
resultGUI = matRad_calcCubes([1; 2], dij);
assertFalse(isfield(resultGUI, 'RBExDose'));

function test_calcCubesIgnoresScaleFactor
% dij.scaleFactor (DAO preconditioner) is applied by the optimization
% quantities, but w are the final weights for resultGUI
[dij, w] = helper_createBioDij();
dij.mLETDose = {2 * dij.physicalDose{1}};
reference = matRad_calcCubes(w, dij);
dij.scaleFactor = 3;
resultGUI = matRad_calcCubes(w, dij);
assertEqual(resultGUI, reference);
assertEqual(resultGUI.physicalDose, [1; 2.5; 2; 0; 0.001]);

function test_calcCubesLETIsMaskedWithDoseThreshold
dij = helper_createDij(2, [1; 1; 2], 3);
dij.physicalDose = {[1 0 0; 0.5 0.5 1; 0.001 0 0]};
dij.mLETDose = {[2 0 0; 1 2 3; 0.004 0 0]};
w = [1; 2; 1];
resultGUI = matRad_calcCubes(w, dij);
% voxel 3 is below 1 % of the maximum dose
assertElementsAlmostEqual(resultGUI.LET, [2; 8 / 2.5; 0], 'absolute', 1e-12);
assertEqual(resultGUI.LET(3), 0);
% the beams use the threshold of the total dose
assertElementsAlmostEqual(resultGUI.LET_beam1, [2; 5 / 1.5; 0], 'absolute', 1e-12);
assertElementsAlmostEqual(resultGUI.LET_beam2, [0; 3; 0], 'absolute', 1e-12);

dij.doseWeightingThreshold = 0.5;
resultGUI = matRad_calcCubes(w, dij);
assertElementsAlmostEqual(resultGUI.LET, [0; 8 / 2.5; 0], 'absolute', 1e-12);

function test_calcCubesLQFieldsAndValues
[dij, w] = helper_createBioDij();
resultGUI = matRad_calcCubes(w, dij);

baseNames = {'physicalDose', 'effect', 'RBExDose', 'RBE', 'alpha', 'beta', 'alphaDoseCube', 'SqrtBetaDoseCube', 'BED'};
assertEqual(fieldnames(resultGUI), helper_cubeNames(baseNames, 2));

beamWeights = {w, w .* (dij.beamNum == 1), w .* (dij.beamNum == 2)};
suffixes = {'', '_beam1', '_beam2'};
ax = dij.ax{1};
bx = dij.bx{1};
totalDose = dij.physicalDose{1} * w;
threshold = 0.01 * max(totalDose);
for i = 1:3
    dose = full(dij.physicalDose{1} * beamWeights{i});
    alphaDose = full(dij.mAlphaDose{1} * beamWeights{i});
    sqrtBetaDose = full(dij.mSqrtBetaDose{1} * beamWeights{i});
    effect = alphaDose + sqrtBetaDose.^2;
    ix = bx ~= 0 & dose > 0;
    ixWeighted = bx ~= 0 & dose > threshold;
    ixBED = ax > 0 & bx > 0 & totalDose > threshold;

    expected = struct();
    expected.physicalDose = dose;
    expected.effect = effect;
    expected.RBExDose = zeros(5, 1);
    expected.RBExDose(ix) = (sqrt(ax(ix).^2 + 4 * bx(ix) .* effect(ix)) - ax(ix)) ./ (2 * bx(ix));
    expected.RBE = zeros(5, 1);
    expected.RBE(ixWeighted) = expected.RBExDose(ixWeighted) ./ dose(ixWeighted);
    expected.alpha = zeros(5, 1);
    expected.alpha(ix) = alphaDose(ix) ./ dose(ix);
    expected.beta = zeros(5, 1);
    expected.beta(ix) = (sqrtBetaDose(ix) ./ dose(ix)).^2;
    expected.alphaDoseCube = zeros(5, 1);
    expected.alphaDoseCube(ix) = alphaDose(ix);
    expected.SqrtBetaDoseCube = zeros(5, 1);
    expected.SqrtBetaDoseCube(ix) = sqrtBetaDose(ix);
    expected.BED = zeros(5, 1);
    expected.BED(ixBED) = effect(ixBED) ./ ax(ixBED);

    for name = baseNames
        cube = resultGUI.([name{1} suffixes{i}]);
        assertEqual(size(cube), [5 1]);
        assertElementsAlmostEqual(cube, expected.(name{1}), 'absolute', 1e-12);
        % the masked voxels are exactly zero
        assertEqual(cube == 0, expected.(name{1}) == 0);
    end
end

% voxel 2 (bx == 0, ax > 0) and voxel 4 (no dose) are empty in the masked cubes
for name = {'RBExDose', 'RBE', 'alpha', 'beta', 'alphaDoseCube', 'SqrtBetaDoseCube', 'BED'}
    assertEqual(resultGUI.(name{1})([2 4]), [0; 0]);
end
assertTrue(resultGUI.effect(2) > 0);
% voxel 5 is below the dose weighting threshold: no RBE and BED, but RBExDose
assertEqual(resultGUI.RBE(5), 0);
assertEqual(resultGUI.BED(5), 0);
assertTrue(resultGUI.RBExDose(5) > 0);

function test_calcCubesBEDFromTissueParametersOnly
% ax / bx without LQ dose influence: BED of the physical dose, no RBExDose
dij = helper_createDij(1, [1; 1], 3);
dij.physicalDose = {[1 0; 1 1; 0.001 0]};
dij.ax = {[0.1; 0.1; 0.1]};
dij.bx = {[0.05; 0; 0.05]};
resultGUI = matRad_calcCubes([1; 2], dij);
assertFalse(isfield(resultGUI, 'RBExDose'));
assertFalse(isfield(resultGUI, 'effect'));
assertElementsAlmostEqual(resultGUI.BED, [(0.1 * 1 + 0.05 * 1^2) / 0.1; 0; 0], 'absolute', 1e-12);
assertEqual(resultGUI.BED([2 3]), [0; 0]);

% with a constant RBE the BED is computed from the RBE weighted dose
dij.RBE = 1.1;
resultGUI = matRad_calcCubes([1; 2], dij);
assertElementsAlmostEqual(resultGUI.BED, [(0.1 * 1.1 + 0.05 * 1.1^2) / 0.1; 0; 0], 'absolute', 1e-12);
assertElementsAlmostEqual(resultGUI.BED_beam1, resultGUI.BED, 'absolute', 1e-12);

function test_calcCubesRBEModels
% Monte Carlo dij with dose influence of several RBE models
[dij, w] = helper_createBioDij();
reference = matRad_calcCubes(w, dij);

dij.RBE_models = {'MCN', 'WED'};
dij.mAlphaDose_MCN = dij.mAlphaDose;
dij.mSqrtBetaDose_MCN = dij.mSqrtBetaDose;
dij.mAlphaDose_WED = {2 * dij.mAlphaDose{1}};
dij.mSqrtBetaDose_WED = {2 * dij.mSqrtBetaDose{1}};
dij = rmfield(dij, {'mAlphaDose', 'mSqrtBetaDose'});
resultGUI = matRad_calcCubes(w, dij);

modelCubes = {'effect', 'RBExDose', 'RBE', 'alpha', 'beta', 'alphaDoseCube', 'SqrtBetaDoseCube'};
for name = modelCubes
    for suffix = {'', '_beam1', '_beam2'}
        assertFalse(isfield(resultGUI, [name{1} suffix{1}]));
        assertEqual(resultGUI.([name{1} '_MCN' suffix{1}]), reference.([name{1} suffix{1}]));
        assertTrue(isfield(resultGUI, [name{1} '_WED' suffix{1}]));
    end
end
assertElementsAlmostEqual(resultGUI.alphaDoseCube_WED, 2 * reference.alphaDoseCube, 'absolute', 1e-12);
assertElementsAlmostEqual(resultGUI.effect_WED, full(dij.mAlphaDose_WED{1} * w + (dij.mSqrtBetaDose_WED{1} * w).^2), 'absolute', 1e-12);
assertTrue(all(resultGUI.RBExDose_WED >= resultGUI.RBExDose_MCN));

% a single model loses its suffix
dij.RBE_models = {'MCN'};
resultGUI = matRad_calcCubes(w, dij);
for name = modelCubes
    for suffix = {'', '_beam1', '_beam2'}
        assertFalse(isfield(resultGUI, [name{1} '_MCN' suffix{1}]));
        assertEqual(resultGUI.([name{1} suffix{1}]), reference.([name{1} suffix{1}]));
    end
end

function test_calcCubesScenarioSelectsTissueParameters
% scenNum addresses the dose influence, its CT scenario the tissue parameters
[dij, w] = helper_createBioDij();
reference = matRad_calcCubes(w, dij);
dij.physicalDose = {[]; dij.physicalDose{1}};
dij.mAlphaDose = {[]; dij.mAlphaDose{1}};
dij.mSqrtBetaDose = {[]; dij.mSqrtBetaDose{1}};
dij.ax = {zeros(5, 1); dij.ax{1}};
dij.bx = {zeros(5, 1); dij.bx{1}};
resultGUI = matRad_calcCubes(w, dij, 2);
assertEqual(resultGUI, reference);

function test_calcCubesMatchesStoredResults
% the cubes stored with the test data were computed by matRad_calcCubes
radiationModes = {'photons', 'protons', 'helium', 'carbon'};
for i = 1:numel(radiationModes)
    testData = load([radiationModes{i} '_testData.mat'], 'dij', 'resultGUI');
    resultGUI = matRad_calcCubes(testData.resultGUI.w, testData.dij);
    names = fieldnames(testData.resultGUI);
    assertEqual(fieldnames(resultGUI), names);
    for j = 1:numel(names)
        assertEqual(size(resultGUI.(names{j})), size(testData.resultGUI.(names{j})));
        assertElementsAlmostEqual(resultGUI.(names{j}), testData.resultGUI.(names{j}), 'relative', 1e-8, 1e-10);
    end
end

function test_calcCubesResamplesBiologicalCubes
% all cubes are resampled to the CT grid if it differs from the dose grid
testData = load('carbon_testData.mat', 'dij', 'resultGUI');
dij = testData.dij;
dij.ctGrid.resolution = struct('x', 5, 'y', 5, 'z', 5);
dij.ctGrid.x = min(dij.doseGrid.x):5:max(dij.doseGrid.x);
dij.ctGrid.y = min(dij.doseGrid.y):5:max(dij.doseGrid.y);
dij.ctGrid.z = min(dij.doseGrid.z):5:max(dij.doseGrid.z);
dij.ctGrid.dimensions = [numel(dij.ctGrid.y) numel(dij.ctGrid.x) numel(dij.ctGrid.z)];
dij.ctGrid.numOfVoxels = prod(dij.ctGrid.dimensions);
resultGUI = matRad_calcCubes(testData.resultGUI.w, dij);
assertEqual(fieldnames(resultGUI), fieldnames(testData.resultGUI));
for name = {'physicalDose', 'RBExDose', 'effect', 'BED', 'LET', 'alpha', 'RBExDose_beam1'}
    assertEqual(size(resultGUI.(name{1})), dij.ctGrid.dimensions);
    % the dose grid points are a subset of the CT grid points
    assertElementsAlmostEqual(resultGUI.(name{1})(1:2:end, 1:2:end, 1:2:end), testData.resultGUI.(name{1}), 'relative', 1e-8, 1e-10);
end
