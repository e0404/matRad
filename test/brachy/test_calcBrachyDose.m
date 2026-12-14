function test_suite = test_calcBrachyDose

test_functions =localfunctions();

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

% without source strength, a unit air kerma strength is assumed
function test_defaultSourceStrength()
engine = DoseEngines.matRad_TG43BrachyEngine;
load referenceDoseCalculation refDos;
machine = refDos.TG43_1D.basedata;
r = refDos.coords.r;
machineUnit = machine;
machineUnit.data.SourceStrengthImplanted = 1;
if isfield(machine.data, 'SourceStrengthImplanted')
    machine.data = rmfield(machine.data, 'SourceStrengthImplanted');
end
assertElementsAlmostEqual(engine.getDoseRate1D_poly(machine, r), engine.getDoseRate1D_poly(machineUnit, r));

% the linear extrapolation of the radial dose function is clipped at zero
function test_radialDoseFunctionNonNegative()
gLTab = {[1 2 3 4 5 6], [1 0.8 0.6 0.4 0.2 0.05]};
gL = DoseEngines.matRad_TG43BrachyEngine.radialDoseFunction([0.5 3 6.2 20], gLTab);
assertEqual(gL(1), 1);
assertTrue(gL(3) > 0);
assertEqual(gL(4), 0);
assertTrue(all(gL >= 0));

function test_getDistMtx
    % check calculated distance matrix against values calculated
    % on a spreadsheet (same folder as test) for 3x3 test point mtx
    seedPoints.x = [2,1,2];
    seedPoints.y = [2,3,1];
    seedPoints.z = [1,5,1];
    dosePoints.x = [0,1,1];
    dosePoints.y = [0,2,3];
    dosePoints.z = [0,1,2];
    verifyDistanceMatrix = [3,5.9,2.4;1,4.1,1.4;1.7,3,2.45];
    [funcDistanceMatrix,~] = matRad_getDistanceMatrix(seedPoints,dosePoints);
    
    assertElementsAlmostEqual(funcDistanceMatrix.dist,verifyDistanceMatrix,'absolute',0.1);

function test_getThetMtx
    engine = DoseEngines.matRad_TG43BrachyEngine;
    % check calculated angle matrix against values calculated
    % on a spreadsheet (same folder as test) for 3x3 test point mtx
    seedPoints.x = [2,1,2];
    seedPoints.y = [2,3,1];
    seedPoints.z = [1,5,1];
    dosePoints.x = [0,1,1];
    dosePoints.y = [0,2,3];
    dosePoints.z = [0,1,2];
    SeedDirection = sqrt(1/3)*ones(1,3);
    verifyThetaMatrix = [164.2,151.4,160.5;125.3,134.4,90;70.5,125.3,61.9];
    [DistanceMatrix,~] = matRad_getDistanceMatrix(seedPoints,dosePoints);
    [funcThetaMatrix,~] = engine.getThetaMatrix(SeedDirection,DistanceMatrix);
    
    assertElementsAlmostEqual(funcThetaMatrix,verifyThetaMatrix,'absolute',0.1)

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
    
    doseCal = engine.getDoseRate1D_poly(machine,r);
    doseRef = refDos.TG43_1D.fullDose;
    
    [gammaPassRate,~] = ...
        matRad_gammaPassRate2D(doseRef,doseCal, grids, 3 , 3 , 0.1);
    
    assertTrue(gammaPassRate > 0.99)

function test_verifyDose2D

    engine = DoseEngines.matRad_TG43BrachyEngine;
    load referenceDoseCalculation refDos;
    
    machine = refDos.TG43_2D.basedata;
    grids = refDos.coords.grids;
    r = refDos.coords.r;
    theta = refDos.coords.theta;
    
    doseCal = engine.getDoseRate2D_poly(machine,r,theta);
    doseRef = refDos.TG43_2D.fullDose;
    
    [gammaPassRate,~] = ...
        matRad_gammaPassRate2D(doseRef,doseCal, grids, 3 , 3 , 0.1);
    
    assertTrue(gammaPassRate > 0.99)




