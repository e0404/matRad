function test_suite = test_bixelScatter
% scatter of the bixels of the SVD pencil beam engine in wide fields

test_functions = localfunctions();

initTestSuite;

function [ct, cst, pln, stf] = helper_waterField(halfWidth, bixelWidth)
% open square field of bixels on a water phantom, 300 mm wide and 200 mm deep
ct = struct('cubeDim', [20 30 30], 'resolution', struct('x', 10, 'y', 10, 'z', 10), 'numOfCtScen', 1);
ct.cubeHU = {zeros(ct.cubeDim)};
cst = {0, 'Body', 'OAR', {(1:prod(ct.cubeDim))'}, struct('Priority', 2), []; ...
       1, 'Target', 'TARGET', {sub2ind(ct.cubeDim, 10, 15, 15)}, struct('Priority', 1), []};

pln = struct('radiationMode', 'photons', 'machine', 'Generic', 'numOfFractions', 1, 'multScen', 'nomScen');
pln.propStf = struct('gantryAngles', 0, 'couchAngles', 0, 'bixelWidth', bixelWidth, 'isoCenter', matRad_getIsoCenter(cst, ct, 0));
pln.propDoseCalc.engine = 'SVDPB';
pln.propDoseCalc.doseGrid.resolution = ct.resolution;
pln.propDoseCalc.geometricLateralCutOff = 50;
pln.propDoseCalc.dosimetricLateralCutOff = 1;
pln.propDoseCalc.kernelCutOff = 170;
stf = matRad_generateStf(ct, cst, pln);

center = -halfWidth + bixelWidth / 2:bixelWidth:halfWidth;
[x, z] = meshgrid(center, center);
ray = repmat(stf.ray(1), 1, numel(x));
for i = 1:numel(x)
    ray(i).rayPos_bev = [x(i) 0 z(i)];
    ray(i).targetPoint_bev = [2 * x(i) stf.SAD 2 * z(i)];
    ray(i).rayPos = ray(i).rayPos_bev;
    ray(i).targetPoint = ray(i).targetPoint_bev;
end
stf.ray = ray;
stf.numOfRays = numel(ray);
stf.numOfBixelsPerRay = ones(1, numel(ray));
stf.totalNumOfBixels = numel(ray);

function dose = helper_openFieldDose(ct, cst, stf, pln)
dij = matRad_calcDoseInfluence(ct, cst, stf, pln);
dose = reshape(full(sum(dij.physicalDose{1}, 2)), dij.doseGrid.dimensions);

function test_bixelsMatchFieldBasedDose
% the bixels of a wide field sum up to the field-based dose, which always
% contains the scatter within the field
[ct, cst, pln, stf] = helper_waterField(80, 20);
pln.propDoseCalc.enableDijSampling = false;
doseBixels = helper_openFieldDose(ct, cst, stf, pln);

stfField = matRad_FieldShape.toFieldBeam(stf, 160);
stfField.ray.shape = ones(320);
stfField.ray.shapeResolution = 0.5;
resultField = matRad_calcDoseForward(ct, cst, stfField, pln);

axis = {3:18, 15:16, 15:16};
assertElementsAlmostEqual(doseBixels(axis{:}), resultField.physicalDose(axis{:}), 'relative', 5e-3);

function test_cutOffLimitsBixels
[ct, cst, pln, stf] = helper_waterField(80, 20);
pln.propDoseCalc.enableDijSampling = false;
dijFull = matRad_calcDoseInfluence(ct, cst, stf, pln);
% only the geometric cut-off
pln.propDoseCalc.dosimetricLateralCutOff = 0;
dijLimited = matRad_calcDoseInfluence(ct, cst, stf, pln);

isInside = dijLimited.physicalDose{1} ~= 0;
assertElementsAlmostEqual(full(dijLimited.physicalDose{1}(isInside)), full(dijFull.physicalDose{1}(isInside)), 'relative', 1e-10);

% in the isocenter plane, a bixel reaches 50 mm + half of its diagonal
rayPos = reshape([stf.ray.rayPos_bev], 3, []);
column = find(rayPos(1, :) == 10 & rayPos(3, :) == 10);
bixelFull = reshape(full(dijFull.physicalDose{1}(:, column)), ct.cubeDim);
bixelLimited = reshape(full(dijLimited.physicalDose{1}(:, column)), ct.cubeDim);
assertTrue(bixelLimited(10, 22, 16) > 0); % 60 mm from the ray
assertEqual(bixelLimited(10, 23, 16), 0); % 70 mm from the ray
assertTrue(bixelFull(10, 23, 16) > 0);

function test_cutOffAdaptsToFieldSize
% the reach of the bixels grows with the extent of the beam, such that the dose
% in the middle of the beam keeps the requested fraction
reach = zeros(1, 3);
halfWidth = [20 60 100];
for i = 1:3
    [ct, cst, pln, stf] = helper_waterField(halfWidth(i), 20);
    pln.propDoseCalc.enableDijSampling = false;
    doseFull = helper_openFieldDose(ct, cst, stf, pln);
    pln.propDoseCalc.dosimetricLateralCutOff = 0.99;
    engine = DoseEngines.matRad_PhotonPencilBeamSVDEngine(pln);
    dij = engine.calcDoseInfluence(ct, cst, stf);
    dose = reshape(full(sum(dij.physicalDose{1}, 2)), ct.cubeDim);
    reach(i) = engine.bixelLateralCutOff;
    assertTrue(all(all(all(dose(3:19, 15:16, 15:16) >= 0.985 * doseFull(3:19, 15:16, 15:16)))));
end
assertElementsAlmostEqual(reach(1), 50 + 20 / sqrt(2)); % the geometric cut-off suffices
assertTrue(all(diff(reach) > 10));
assertTrue(reach(3) < 170 + 20 / 2);

function test_cutOffIsSetPerBeam
% a beam gets the same dose, whatever the other beams of the plan are
[ct, cst, pln, stfWide] = helper_waterField(100, 20);
[~, ~, ~, stfNarrow] = helper_waterField(20, 20);
pln.propDoseCalc.dosimetricLateralCutOff = 0.99;
pln.propDoseCalc.enableDijSampling = false;
pln.propStf.gantryAngles = [0 0];
pln.propStf.couchAngles = [0 0];
dijNarrow = matRad_calcDoseInfluence(ct, cst, stfNarrow, pln);
dij = matRad_calcDoseInfluence(ct, cst, [stfWide stfNarrow], pln);
assertElementsAlmostEqual(full(dij.physicalDose{1}(:, dij.beamNum == 2)), full(dijNarrow.physicalDose{1}));

function test_cutOffWithConvolvedPrimaryFluence
% the reach does not depend on the treatment of the primary fluence
[ct, cst, pln, stf] = helper_waterField(60, 40);
pln.propDoseCalc.dosimetricLateralCutOff = 0.99;
reach = zeros(1, 2);
option = {'weighted', 'convolved'};
for i = 1:2
    engine = DoseEngines.matRad_PhotonPencilBeamSVDEngine(pln);
    engine.bixelPrimaryFluence = option{i};
    engine.calcDoseInfluence(ct, cst, stf);
    reach(i) = engine.bixelLateralCutOff;
end
assertElementsAlmostEqual(reach(1), reach(2));

function test_invalidCutOff
[ct, cst, pln, stf] = helper_waterField(20, 20);
for value = [-0.1 1.1 NaN]
    pln.propDoseCalc.dosimetricLateralCutOff = value;
    assertExceptionThrown(@() matRad_calcDoseInfluence(ct, cst, stf, pln));
end

function test_wideBixelsAndSinglePrecision
% the reach stays within the convolved kernels, also for wide bixels
[ct, cst, pln, stf] = helper_waterField(80, 80);
pln.propDoseCalc.enableDijSampling = false;
doseWide = helper_openFieldDose(ct, cst, stf, pln);
assertTrue(all(isfinite(doseWide(:))));
pln.propDoseCalc.precision = 'single';
doseSingle = helper_openFieldDose(ct, cst, stf, pln);
assertElementsAlmostEqual(double(doseSingle), doseWide, 'relative', 1e-3, 1e-4 * max(doseWide(:)));

function test_fullScatterReachesBixelDiagonal
% the corners of a wide bixel are farther from its ray than its edges, so its
% scatter reaches farthest along the diagonal
[ct, cst, pln, stf] = helper_waterField(80, 80);
pln.propDoseCalc.geometricLateralCutOff = 60; % include the voxel below
pln.propDoseCalc.enableDijSampling = false;
precision = {'double', 'single'};
for i = 1:2
    pln.propDoseCalc.precision = precision{i};
    engine = DoseEngines.matRad_PhotonPencilBeamSVDEngine(pln);
    dij = engine.calcDoseInfluence(ct, cst, stf);
    assertElementsAlmostEqual(double(engine.bixelLateralCutOff), 170 + 80 / sqrt(2), 'relative', 1e-6);

    % in the isocenter plane, 212 mm from the ray at x = z = -40 mm
    rayPos = reshape([stf.ray.rayPos_bev], 3, []);
    column = find(rayPos(1, :) == -40 & rayPos(3, :) == -40);
    bixel = reshape(full(dij.physicalDose{1}(:, column)), ct.cubeDim);
    assertTrue(bixel(10, 26, 26) > 0);
    assertTrue(all(isfinite(bixel(:))));
end

function test_thinningPreservesDose
% far voxels are thinned out before their dose is calculated, which must not
% change the expected dose
[ct, cst, pln, stf] = helper_waterField(80, 20);
pln.propDoseCalc.enableDijSampling = false;
doseFull = helper_openFieldDose(ct, cst, stf, pln);
pln.propDoseCalc.enableDijSampling = true;
doseSampled = helper_openFieldDose(ct, cst, stf, pln);
assertEqual(doseSampled, helper_openFieldDose(ct, cst, stf, pln));
assertFalse(isequal(doseSampled, doseFull));
assertElementsAlmostEqual(sum(doseSampled(:)), sum(doseFull(:)), 'relative', 5e-3);
% also in the voxels far outside of the field, which only get thinned scatter
isFar = false(size(doseFull));
isFar(:, :, [1:2 29:30]) = true;
isFar = isFar & doseFull > 0;
assertTrue(any(isFar(:)));
assertElementsAlmostEqual(sum(doseSampled(isFar)), sum(doseFull(isFar)), 'relative', 5e-2);

function test_thinningIsOptional
[ct, cst, pln, stf] = helper_waterField(80, 20);
engine = DoseEngines.matRad_PhotonPencilBeamSVDEngine(pln);
engine.dijSampling.thinningFactor = 1;
% a core beyond the thinned region keeps every voxel
engine.dijSampling.latCutOff = 1000;
dij = engine.calcDoseInfluence(ct, cst, stf);
engine.enableDijSampling = false;
dijFull = engine.calcDoseInfluence(ct, cst, stf);
assertEqual(nnz(dij.physicalDose{1}), nnz(dijFull.physicalDose{1}));
engine.enableDijSampling = true;
engine.dijSampling.thinningFactor = 0.5;
assertExceptionThrown(@() engine.calcDoseInfluence(ct, cst, stf));

function test_thinningWithScenarios
% the weights of the thinned voxels follow the voxels of each scenario
[ct, cst, pln, stf] = helper_waterField(60, 20);
ct.numOfCtScen = 2;
ct.cubeHU{2} = ct.cubeHU{1} - 200;
for i = 1:2
    cst{i, 4}{2} = cst{i, 4}{1};
end
cst{1, 4}{2} = cst{1, 4}{1}(1:2:end);
pln.multScen = matRad_NominalScenario(ct);
dij = matRad_calcDoseInfluence(ct, cst, stf, pln);
pln.propDoseCalc.enableDijSampling = false;
dijFull = matRad_calcDoseInfluence(ct, cst, stf, pln);
for s = 1:2
    assertElementsAlmostEqual(full(sum(dij.physicalDose{s}(:))), full(sum(dijFull.physicalDose{s}(:))), 'relative', 1e-2);
end
