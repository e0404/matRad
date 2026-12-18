function test_suite = test_calcBrachyDose

test_functions = localfunctions();

initTestSuite;

% test the engine defaults
function test_defaults()
matRad_cfg = MatRad_Config.instance();
engine = DoseEngines.matRad_TG43BrachyEngine;
assertEqual(engine.TG43approximation, '2D');
assertEqual(engine.DistanceCutoff, 130);
% no engine-specific dose grid, the matRad default is used
assertEqual(engine.doseGrid.resolution, matRad_cfg.defaults.propDoseCalc.doseGrid.resolution);

% test that the TG43 approximation set in pln is used (not overwritten by the default)
function test_approximationFromPln()
pln.radiationMode = 'brachy';
pln.machine = 'LDR';
pln.propDoseCalc.TG43approximation = '1D';
engine = DoseEngines.matRad_TG43BrachyEngine(pln);
assertEqual(engine.TG43approximation, '1D');

% unknown TG43 approximations are rejected before any dose is computed
function test_unknownApproximation()
load brachy_testData.mat ct cst pln stf;
engine = DoseEngines.matRad_TG43BrachyEngine(pln);
engine.TG43approximation = '3D';
assertExceptionThrown(@() engine.calcDoseInfluence(ct, cst, stf));

% the sparse influence matrix has one column per seed and only contains
% non-negative dose within the distance cutoff
function test_sparseDoseInfluence()
% HDR basedata only supports the 2D formalism
cases = {'LDR', '1D'; 'LDR', '2D'; 'HDR', '2D'};
for i = 1:size(cases, 1)
    load brachy_testData.mat ct cst pln stf;
    pln.machine = cases{i, 1};
    stf.machine = cases{i, 1};
    pln.propDoseCalc.TG43approximation = cases{i, 2};
    dij = matRad_calcDoseInfluence(ct, cst, stf, pln);
    D = dij.physicalDose{1};
    assertTrue(issparse(D));
    assertEqual(size(D), [dij.doseGrid.numOfVoxels stf.totalNumOfBixels]);
    assertTrue(all(nonzeros(D) > 0));
    assertTrue(all(any(D, 1))); % every seed deposits dose
end

% a short distance cutoff leaves seeds away from the dose grid without dose
function test_seedOutsideCutoff()
load brachy_testData.mat ct cst pln stf;
stf.seedPoints.x(1) = stf.seedPoints.x(1) + 1000; % far outside the dose grid
engine = DoseEngines.matRad_TG43BrachyEngine(pln);
engine.DistanceCutoff = 20;
dij = engine.calcDoseInfluence(ct, cst, stf);
D = dij.physicalDose{1};
assertEqual(nnz(D(:, 1)), 0);
assertTrue(nnz(D(:, 2)) > 0);
% the cutoff limits the extent of the dose of each seed
engineFar = DoseEngines.matRad_TG43BrachyEngine(pln);
dijFar = engineFar.calcDoseInfluence(ct, cst, stf);
assertTrue(nnz(dijFar.physicalDose{1}(:, 2)) > nnz(D(:, 2)));

function test_getTG43EngineFromPln()
testData = load('brachy_testData.mat');
engine = DoseEngines.matRad_DoseEngineBase.getEngineFromPln(testData.pln);
assertTrue(isa(engine, 'DoseEngines.matRad_TG43BrachyEngine'));

function test_loadMachineForTG43()
for machineName = {'HDR', 'LDR'}
    machine = DoseEngines.matRad_TG43BrachyEngine.loadMachine('brachy', machineName{1});
    assertTrue(isstruct(machine));
    assertTrue(isfield(machine, 'meta'));
    assertTrue(isfield(machine.meta, 'radiationMode'));
    assertTrue(strcmp(machine.meta.radiationMode, 'brachy'));
end

% forward dose with unit seed weights against the reference in the test data
function test_calcDoseTG43brachy()
testData = load('brachy_testData.mat');
w = ones(testData.stf.totalNumOfBixels, 1);
resultGUI = matRad_calcDoseForward(testData.ct, testData.cst, testData.stf, testData.pln, w);

assertTrue(isequal(setdiff(fieldnames(resultGUI), {'w'}), setdiff(fieldnames(testData.resultGUI), {'w'})));
assertTrue(isequal(testData.ct.cubeDim, size(resultGUI.physicalDose)));
assertEqual(resultGUI.w, w);
assertElementsAlmostEqual(resultGUI.physicalDose, testData.resultGUI.physicalDose, 'relative', 1e-4, 1e-6);

% the 1D formalism (LDR basedata) is close to the 2D formalism away from the seeds
function test_calcDose1DvsTG43brachy2D()
testData = load('brachy_testData.mat');
testData.pln.machine = 'LDR';
testData.stf.machine = 'LDR';
w = ones(testData.stf.totalNumOfBixels, 1);
testData.pln.propDoseCalc.TG43approximation = '2D';
result2D = matRad_calcDoseForward(testData.ct, testData.cst, testData.stf, testData.pln, w);
testData.pln.propDoseCalc.TG43approximation = '1D';
result1D = matRad_calcDoseForward(testData.ct, testData.cst, testData.stf, testData.pln, w);
dose2D = result2D.physicalDose(:);
dose1D = result1D.physicalDose(:);
assertEqual(dose1D > 0, dose2D > 0);
assertElementsAlmostEqual(sum(dose1D), sum(dose2D), 'relative', 0.1);

function test_isAvailableTG43()
testData = load('brachy_testData.mat');
assertTrue(DoseEngines.matRad_TG43BrachyEngine.isAvailable(testData.pln));
testData.pln.machine = 'LDR';
assertTrue(DoseEngines.matRad_TG43BrachyEngine.isAvailable(testData.pln));

function test_nonSupportedSettings()
% external beam modalities are not supported by the TG43 engine
testData = load('photons_testData.mat');
assertFalse(DoseEngines.matRad_TG43BrachyEngine.isAvailable(testData.pln));

% machine without basic fields
[available, msg] = DoseEngines.matRad_TG43BrachyEngine.isAvailable(testData.pln, struct());
assertFalse(available);
[available, msg] = DoseEngines.matRad_TG43BrachyEngine.isAvailable(testData.pln, []);
assertFalse(available);
assertFalse(isempty(msg));

% brachy machine without anisotropy data
machine = DoseEngines.matRad_TG43BrachyEngine.loadMachine('brachy', 'HDR');
machine.data = rmfield(machine.data, 'AnisotropyFunctionValue');
[available, msg] = DoseEngines.matRad_TG43BrachyEngine.isAvailable(testData.pln, machine);
assertFalse(available);
assertFalse(isempty(msg));

function test_calcDoseForwardWrongWeights()
load brachy_testData.mat ct cst pln stf;
engine = DoseEngines.matRad_TG43BrachyEngine(pln);
assertExceptionThrown(@() engine.calcDoseForward(ct, cst, stf));
assertExceptionThrown(@() engine.calcDoseForward(ct, cst, stf, []));
assertExceptionThrown(@() engine.calcDoseForward(ct, cst, stf, ones(stf.totalNumOfBixels + 1, 1)));

% basedata of the wrong formalism is detected
function test_missingBasedataFields()
engine = DoseEngines.matRad_TG43BrachyEngine;
load referenceDoseCalculation refDos;
machine1D = refDos.TG43_1D.basedata;
machine2D = refDos.TG43_2D.basedata;
r = refDos.coords.r;
theta = refDos.coords.theta;

m = machine1D;
m.data = rmfield(m.data, 'AnisotropyFactorRadialDistance');
assertExceptionThrown(@() engine.getDoseRate1D_poly(m, r));

m = machine2D;
m.data = rmfield(m.data, 'AnisotropyRadialDistances');
assertExceptionThrown(@() engine.getDoseRate2D_poly(m, r, theta));

% the extrapolation of the radial dose function beyond the tabulated range
% stays positive
function test_radialDoseFunctionNonNegative()
gLTab = {[1 2 3 4 5 6], [1 0.8 0.6 0.4 0.2 0.05]};
gL = DoseEngines.matRad_TG43BrachyEngine.radialDoseFunction([0.5 3 6.2 20], gLTab);
assertEqual(gL(1), 1);
assertTrue(all(gL > 0));
assertTrue(gL(4) < gL(3));

function test_getDistMtx
% check calculated distance matrix against values calculated
% on a spreadsheet (same folder as test) for 3x3 test point mtx
seedPoints.x = [2, 1, 2];
seedPoints.y = [2, 3, 1];
seedPoints.z = [1, 5, 1];
dosePoints.x = [0, 1, 1];
dosePoints.y = [0, 2, 3];
dosePoints.z = [0, 1, 2];
verifyDistanceMatrix = [3, 5.9, 2.4; 1, 4.1, 1.4; 1.7, 3, 2.45];
[funcDistanceMatrix, ~] = matRad_getDistanceMatrix(seedPoints, dosePoints);

assertElementsAlmostEqual(funcDistanceMatrix.dist, verifyDistanceMatrix, 'absolute', 0.1);

function test_getThetMtx
engine = DoseEngines.matRad_TG43BrachyEngine;
% check calculated angle matrix against values calculated
% on a spreadsheet (same folder as test) for 3x3 test point mtx
seedPoints.x = [2, 1, 2];
seedPoints.y = [2, 3, 1];
seedPoints.z = [1, 5, 1];
dosePoints.x = [0, 1, 1];
dosePoints.y = [0, 2, 3];
dosePoints.z = [0, 1, 2];
SeedDirection = sqrt(1 / 3) * ones(1, 3);
verifyThetaMatrix = [164.2, 151.4, 160.5; 125.3, 134.4, 90; 70.5, 125.3, 61.9];
[DistanceMatrix, ~] = matRad_getDistanceMatrix(seedPoints, dosePoints);
[funcThetaMatrix, ~] = engine.getThetaMatrix(SeedDirection, DistanceMatrix);

assertElementsAlmostEqual(funcThetaMatrix, verifyThetaMatrix, 'absolute', 0.1);

function test_verifyDose1D

engine = DoseEngines.matRad_TG43BrachyEngine;
% verify if the calculated dose fits precalculated TG43.
% The criterion is more than 99% gamma pass rate for 3mm and
% 3%. For more information on gamma analysis, see help of the
% matRad_gammaPassRate3D function

% as a test, 10% of the points in a 81 x 81 grid are evaluated
load referenceDoseCalculation refDos;

machine = refDos.TG43_1D.basedata;
r = refDos.coords.r;
grids = refDos.coords.grids;

doseCal = engine.getDoseRate1D_poly(machine, r);
doseRef = refDos.TG43_1D.fullDose;

[gammaPassRate, ~] = ...
    matRad_gammaPassRate2D(doseRef, doseCal, grids, 3, 3, 0.1);

assertTrue(gammaPassRate > 0.99);

% extrapolation of the 1D anisotropy function to small distances against the
% values published in Tables II and XII of the TG-43 supplement (Rivard 2007)
function test_anisotropyFactor1DExtrapolation
% active length, rmin, PhiAn(rmin), r, published PhiAn(r)
ref = [0.376 1.0 0.933 0.25 1.160; ... % Implant Sciences 3500
       0.376 1.0 0.933 0.50 0.977; ...
       0.381 1.0 0.942 0.25 1.172; ... % Source Tech Medical STM1251
       0.381 1.0 0.942 0.50 0.986; ...
       0.300 1.0 0.967 0.10 1.173; ... % Amersham 6733
       0.300 1.0 0.967 0.15 1.246; ...
       0.300 1.0 0.967 0.25 1.112; ...
       0.300 0.5 0.957 0.10 1.127; ... % IsoAid IAI-125A
       0.300 0.5 0.957 0.15 1.197; ...
       0.300 0.5 0.957 0.25 1.069];
capsule = [0.04 0.225]; % radius and half length in cm

for i = 1:size(ref, 1)
    PhiAnTab = {[ref(i, 2) 5], [ref(i, 3) 0.95]};
    PhiAn = DoseEngines.matRad_TG43BrachyEngine.anisotropyFactor1D(ref(i, 4), PhiAnTab, ref(i, 1), capsule);
    assertElementsAlmostEqual(PhiAn, ref(i, 5), 'relative', 0.005);
end

% the excluded polar angles inside the capsule change continuously with the
% distance, also where the capsule ends (half length and corner distance)
function test_anisotropyFactor1DCapsuleContinuity
capsule = [0.04 0.225]; % radius and half length in cm
L = 0.3;
rCorner = sqrt(sum(capsule.^2));
for r = [capsule(2) rCorner]
    relIntG = DoseEngines.matRad_TG43BrachyEngine.relativeSolidAngleIntegral(r * [1 - 1e-6, 1 + 1e-6], L, capsule);
    assertElementsAlmostEqual(relIntG(1), relIntG(2), 'relative', 1e-3);
end
% beyond the corner distance no polar angle is inside the capsule
relIntG = DoseEngines.matRad_TG43BrachyEngine.relativeSolidAngleIntegral(2 * rCorner, L, capsule);
assertElementsAlmostEqual(relIntG, DoseEngines.matRad_TG43BrachyEngine.relativeSolidAngleIntegral(2 * rCorner, L, []));

function test_anisotropyFactor1DInterpolation
PhiAnTab = {[0.5 1 2], [1.2 1 0.9]};
r = [0.5 1.5; 2 10];
PhiAn = DoseEngines.matRad_TG43BrachyEngine.anisotropyFactor1D(r, PhiAnTab, 0.3);
% log-linear between data points, nearest neighbor beyond the last one
assertElementsAlmostEqual(PhiAn, [1.2 sqrt(0.9); 0.9 0.9]);

% the 1D dose rate stays finite at the seed position
function test_doseRate1DAtSource
engine = DoseEngines.matRad_TG43BrachyEngine;
load('brachy_LDR.mat', 'machine');
doseRate = engine.getDoseRate1D_poly(machine, [0 0.4 1 2 5 10]);
assertTrue(all(isfinite(doseRate)));
assertElementsAlmostEqual(doseRate(1), doseRate(2));
assertTrue(all(diff(doseRate(2:end)) < 0));

% a missing source strength defaults to 1 U in both formalisms
function test_defaultSourceStrength
engine = DoseEngines.matRad_TG43BrachyEngine;
load('brachy_LDR.mat', 'machine');
machine.data.SourceStrengthImplanted = 1;
machineNoStrength = machine;
machineNoStrength.data = rmfield(machine.data, 'SourceStrengthImplanted');
r = [5 10 50];
theta = [30 90 120];
assertElementsAlmostEqual(engine.getDoseRate1D_poly(machineNoStrength, r), engine.getDoseRate1D_poly(machine, r));
assertElementsAlmostEqual(engine.getDoseRate2D_poly(machineNoStrength, r, theta), engine.getDoseRate2D_poly(machine, r, theta));

% missing base data is reported by name in both formalisms
function test_missingMachineField
engine = DoseEngines.matRad_TG43BrachyEngine;
load('brachy_LDR.mat', 'machine');
machine.data = rmfield(machine.data, 'lambda');
doseRateFunctions = {@() engine.getDoseRate1D_poly(machine, 10), @() engine.getDoseRate2D_poly(machine, 10, 90)};
for i = 1:numel(doseRateFunctions)
    message = '';
    try
        doseRateFunctions{i}();
    catch ME
        message = ME.message;
    end
    assertFalse(isempty(strfind(message, 'missing field "lambda"')));
end

% examples given for Eqs. (3) and (4) in the TG-43 supplement (Rivard 2007)
function test_radialDoseFunction
radialDoseFunction = @(r, gLTab) DoseEngines.matRad_TG43BrachyEngine.radialDoseFunction(r, gLTab);
assertElementsAlmostEqual(radialDoseFunction(1.5, {[1 2], [1 0.8]}), 0.894, 'absolute', 5e-4);
assertElementsAlmostEqual(radialDoseFunction(6, {[4 5], [0.510 0.391]}), 0.300, 'absolute', 5e-4);
% tabulated values are reproduced, nearest neighbor below the first one
gLTab = {[0.5 1 2 5], [1.05 1 0.8 0.3]};
assertElementsAlmostEqual(radialDoseFunction([0.1 gLTab{1}], gLTab), [1.05 gLTab{2}]);

function test_anisotropyFunction2DInterp
anisotropyFunction = @(r, theta, FTab) DoseEngines.matRad_TG43BrachyEngine.anisotropyFunction2DInterp(r, theta, FTab);
% table up to 80 deg: mirrored at 90 deg, where the function is 1
FTab = {[1 2], [0 40 80], [0.4 0.6; 0.8 0.9; 0.98 0.96]};
assertElementsAlmostEqual(anisotropyFunction([1 1 1.5 1 1], [0 180 140 90 85], FTab), [0.4 0.4 0.85 1 0.99]);
% nearest neighbor for small and large distances
assertElementsAlmostEqual(anisotropyFunction([0.1 10], [40 40], FTab), [0.8 0.9]);
% table over all angles is not mirrored
FTab = {[1 2], [0 90 180], [0.4 0.6; 1 1; 0.2 0.3]};
assertElementsAlmostEqual(anisotropyFunction([1 5], [180 180], FTab), [0.2 0.3]);

% angle subtended by the source from the positions of its ends
function test_calcBeta
L = 0.3;
r = [0.1 0.1 0.14 0.5 5];
theta = [45 90 150 20 90];
d = r .* sind(theta);
z = r .* cosd(theta);
beta = atan((z + L / 2) ./ d) - atan((z - L / 2) ./ d);
assertElementsAlmostEqual(DoseEngines.matRad_TG43BrachyEngine.calcBeta(r, theta, L), beta);

% a scalar distance or polar angle is expanded for all points
function test_doseRate2DScalarAngle
engine = DoseEngines.matRad_TG43BrachyEngine;
machines = {'brachy_HDR.mat', 'brachy_LDR.mat'};
for i = 1:numel(machines)
    load(machines{i}, 'machine');
    % the first point is inside the capsule and is moved to its surface, which
    % must not change the polar angle of the second point
    doseRate = engine.getDoseRate2D_poly(machine, [0.2 10], 10);
    assertEqual(size(doseRate), [1 2]);
    assertElementsAlmostEqual(doseRate, engine.getDoseRate2D_poly(machine, [0.2 10], [10 10]));
    doseRate = engine.getDoseRate2D_poly(machine, 10, [0.5 10]);
    assertElementsAlmostEqual(doseRate, engine.getDoseRate2D_poly(machine, [10 10], [0.5 10]));
end

% the 2D dose rate stays finite in the source and agrees with the 1D dose rate
% after averaging over the solid angle
function test_doseRate2DCloseToSource
engine = DoseEngines.matRad_TG43BrachyEngine;
load('brachy_LDR.mat', 'machine');
doseRate = engine.getDoseRate2D_poly(machine, [0 1 1 2 0.4], [90 0 180 0 90]);
assertTrue(all(isfinite(doseRate) & doseRate > 0));
assertElementsAlmostEqual(doseRate(1), doseRate(5));
assertElementsAlmostEqual(doseRate(2), doseRate(3));

theta = 0.5:179.5;
for r = [3 5 10 50 120]
    doseRate = engine.getDoseRate2D_poly(machine, r * ones(size(theta)), theta);
    meanDoseRate = sum(doseRate .* sind(theta)) / sum(sind(theta));
    assertElementsAlmostEqual(meanDoseRate, engine.getDoseRate1D_poly(machine, r), 'relative', 0.03);
end

function test_verifyDose2D

engine = DoseEngines.matRad_TG43BrachyEngine;
load referenceDoseCalculation refDos;

machine = refDos.TG43_2D.basedata;
grids = refDos.coords.grids;
r = refDos.coords.r;
theta = refDos.coords.theta;

doseCal = engine.getDoseRate2D_poly(machine, r, theta);
doseRef = refDos.TG43_2D.fullDose;

[gammaPassRate, ~] = ...
    matRad_gammaPassRate2D(doseRef, doseCal, grids, 3, 3, 0.1);

assertTrue(gammaPassRate > 0.99);
