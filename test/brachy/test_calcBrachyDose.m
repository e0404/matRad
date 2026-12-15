function test_suite = test_calcBrachyDose

test_functions =localfunctions();

initTestSuite;

% test if dij struct has required shape
function test_rightOutput()
    engine = DoseEngines.matRad_TG43BrachyEngine;
    pln.bioModel = matRad_bioModel('brachy', 'none');
    pln.radiationMode = {'brachy'};
    engine.assignPropertiesFromPln(pln);

    load PROSTATE.mat ct cst;
    load examplePlnAndStf.mat pln stf;
    pln.propDoseCalc.durationImplanted = Inf;
    
    
    dij = engine.setCalcDose(ct,cst,stf);
    assertTrue(isfield(dij,'doseGrid'));
    assertTrue(isfield(dij,'physicalDose'));
    assertTrue(iscell(dij.physicalDose));
    
    clear ct cst pln;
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
    
    doseCal = engine.getDoseRate2D_poly(machine,r,theta);
    doseRef = refDos.TG43_2D.fullDose;
    
    [gammaPassRate,~] = ...
        matRad_gammaPassRate2D(doseRef,doseCal, grids, 3 , 3 , 0.1);
    
    assertTrue(gammaPassRate > 0.99)




