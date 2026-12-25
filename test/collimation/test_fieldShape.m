function test_suite = test_fieldShape
% The output should always be test_suite, and the function name the same as
% your file name

% To collect all tests defined below, this is needed in newer Matlab
% versions. test_functions will collect function handles to below test
% functions
test_functions = localfunctions();

% This will initialize the test suite, i.e., take the functions from
% test_functions, check if they contain "test", convert them into a MOxUnit
% Test Case, and add them to the test-runner
initTestSuite;

function ray = helper_ray(angle)
% two segments of an MLC, the first one with a jaw
mlc = @(positions) struct('type', 'mlc', 'leafBoundaries', [-20 0 20], 'leafPositions', positions);
jaws = struct('type', 'jaws', 'orientation', 'X', 'positions', [-10 30]);
ray.shapes = struct('weight', {2, 1}, 'collimatorAngle', angle, 'devices', {{mlc([-20 20; -20 10]), jaws}, {mlc([-5 5; 0 0])}});

function test_netShapeSumsSegments
ray = helper_ray(0);
coords = matRad_FieldShape.getPixelCenters(matRad_FieldShape.getHalfExtent(ray), 0.5);
assertEqual(max(coords) + 0.25, 20);
[map, isConvolved, includesFluence] = matRad_FieldShape.getNetShape(ray, coords);
assertFalse(isConvolved);
assertFalse(includesFluence);
[x, z] = meshgrid(coords, coords);
expected = 2 * ((z < 0 & x > -10 & x < 20) | (z > 0 & x > -10 & x < 10)) + (z < 0 & abs(x) < 5);
assertElementsAlmostEqual(map, double(expected), 'absolute', 1e-12);

function test_collimatorAngle
% IEC 61217: seen from the source, a positive angle turns the devices
% counterclockwise, from +x towards +z
coords = matRad_FieldShape.getPixelCenters(40, 0.5);
ray.shapes = struct('weight', 1, 'collimatorAngle', 90, 'devices', {{struct('type', 'mlc', 'leafBoundaries', [-5 5], 'leafPositions', [0 30])}});
map = matRad_FieldShape.getNetShape(ray, coords);
[x, z] = meshgrid(coords, coords);
assertElementsAlmostEqual(map, double(abs(x) < 5 & z > 0 & z < 30), 'absolute', 1e-6);
assertElementsAlmostEqual(matRad_FieldShape.getHalfExtent(ray), 30, 'absolute', 1e-10);

% the area does not depend on the angle
area = @(angle) sum(sum(matRad_FieldShape.getNetShape(helper_ray(angle), coords))) * 0.25;
assertElementsAlmostEqual(area(30), area(0), 'relative', 2e-3);

function test_penumbraPerDevice
% each device gets its own penumbra
ray.shapes = struct('weight', 1, 'devices', {{struct('type', 'mlc', 'leafBoundaries', [-100 100], 'leafPositions', [-100 10]), ...
                                              struct('type', 'jaws', 'orientation', 'X', 'positions', [-10 100])}});
coords = matRad_FieldShape.getPixelCenters(20, 0.1);
fwhm = @(device, angle) (1 + isa(device, 'matRad_BeamLimitingDeviceJaws')) * [3 3];
[map, isConvolved] = matRad_FieldShape.getNetShape(ray, coords, [], fwhm);
assertTrue(isConvolved);
profile = map(200, :);
sigma = 3 / sqrt(8 * log(2));
assertElementsAlmostEqual(interp1(coords, profile, 10 + sigma), 0.5 * erfc(1 / sqrt(2)), 'absolute', 1e-3);
assertElementsAlmostEqual(interp1(coords, profile, -10 - 2 * sigma), 0.5 * erfc(1 / sqrt(2)), 'absolute', 1e-3);

function test_netMapFlags
ray = struct('shape', ones(20), 'shapeResolution', 1);
coords = matRad_FieldShape.getPixelCenters(20, 0.5);
[map, isConvolved] = matRad_FieldShape.getNetShape(ray, coords);
assertFalse(isConvolved);
[x, z] = meshgrid(coords, coords);
assertElementsAlmostEqual(map, double(abs(x) < 10 & abs(z) < 10), 'absolute', 1e-12);

[blurred, isConvolved] = matRad_FieldShape.getNetShape(ray, coords, [4 4]);
assertTrue(isConvolved);
assertElementsAlmostEqual(blurred, matRad_FieldShape.blurMap(map, 0.5, [4 4]), 'absolute', 1e-12);

% a convolved map is not convolved again
ray = struct('shape', blurred, 'shapeResolution', 0.5, 'shapeIsConvolved', true, 'shapeIncludesPrimaryFluence', true);
[again, isConvolved, includesFluence] = matRad_FieldShape.getNetShape(ray, coords, [4 4]);
assertTrue(isConvolved);
assertTrue(includesFluence);
assertElementsAlmostEqual(again, blurred, 'absolute', 1e-12);

function test_reduceToNetShape
ray = helper_ray(0);
netRay = matRad_FieldShape.reduceToNetShape(ray, 0.5);
assertFalse(isfield(netRay, 'shapes'));
coords = matRad_FieldShape.getPixelCenters(25, 0.5);
assertElementsAlmostEqual(matRad_FieldShape.getNetShape(netRay, coords), matRad_FieldShape.getNetShape(ray, coords), 'absolute', 1e-12);

function test_invalidShapesError
ray = helper_ray(0);
ray.shape = ones(4);
assertExceptionThrown(@() matRad_FieldShape.hasDevices(ray), 'matRad:Error');
assertExceptionThrown(@() matRad_FieldShape.hasDevices(struct('weight', 1)), 'matRad:Error');
assertExceptionThrown(@() matRad_FieldShape.getHalfExtent(struct('shape', ones(4))), 'matRad:Error');
ray = struct('shapes', struct('weight', 1, 'devices', {{struct('type', 'jaws', 'positions', [-10 10])}}));
assertExceptionThrown(@() matRad_FieldShape.getHalfExtent(ray), 'matRad:Error');
stf = struct('bixelWidth', {'field', 5});
assertExceptionThrown(@() matRad_FieldShape.isFieldBased(stf), 'matRad:Error');

function test_movingLeavesHaveStartAndStop
p = load('photons_testData.mat');
pln = p.pln;
pln.propSeq.sequencer = 'siochi';
sequencing = matRad_sequencing(p.resultGUI, p.stf, pln);
apertureInfo = sequencing.sequencing.apertureInfo;
shape = apertureInfo.beam(1).shape(1);
apertureInfo.beam(1).shape = shape;
shape.leftLeafPosInitial = shape.leftLeafPos;
shape.rightLeafPosInitial = shape.rightLeafPos;
shape.leftLeafPosFinal = shape.leftLeafPos + 10;
shape.rightLeafPosFinal = shape.rightLeafPos + 10;
static = matRad_FieldShape.fromApertures(p.stf, apertureInfo);
apertureInfo.beam(1).shape = shape;
moving = matRad_FieldShape.fromApertures(p.stf, apertureInfo);
isOpen = shape.rightLeafPos > shape.leftLeafPos;
staticPositions = static(1).ray.shapes.devices{1}.leafPositions;
% the leaves stop at their position at the gantry angle, then move
assertEqual(numel(moving(1).ray.shapes), 2);
assertElementsAlmostEqual(sum([moving(1).ray.shapes.weight]), static(1).ray.shapes.weight, 'relative', 1e-12);
assertFalse(isfield(moving(1).ray.shapes(1).devices{1}, 'leafPositionsFinal'));
assertElementsAlmostEqual(moving(1).ray.shapes(2).devices{1}.leafPositionsFinal(isOpen, :), staticPositions(isOpen, :) + 10, 'absolute', 1e-10);

% constant speed needs a single segment
apertureInfo.beam(1).shape.leftLeafPos = shape.leftLeafPos + 5;
apertureInfo.beam(1).shape.rightLeafPos = shape.rightLeafPos + 5;
moving = matRad_FieldShape.fromApertures(p.stf, apertureInfo);
assertEqual(numel(moving(1).ray.shapes), 1);
device = moving(1).ray.shapes.devices{1};
assertElementsAlmostEqual(device.leafPositions(isOpen, :), staticPositions(isOpen, :), 'absolute', 1e-10);
assertElementsAlmostEqual(device.leafPositionsFinal(isOpen, :), staticPositions(isOpen, :) + 10, 'absolute', 1e-10);

function test_upgradeOldStf
% net map and MLC segments of matRad 3.2 with pln.propStf.collimation
collimation = struct('convResolution', 0.5, 'fieldWidth', 20, 'leafWidth', 5);
stf = struct('bixelWidth', 'field', 'ray', struct('shape', ones(40), 'weight', 1));
upgraded = matRad_FieldShape.upgradeStf(stf, collimation);
assertEqual(upgraded.ray.shapeResolution, 0.5);
assertEqual(upgraded.ray.shape, stf.ray.shape);
assertExceptionThrown(@() matRad_FieldShape.upgradeStf(stf, []), 'matRad:Error');
% an up to date stf is not changed
again = matRad_FieldShape.upgradeStf(upgraded, []);
assertEqual(again.ray, upgraded.ray);

shapes = struct('leftLeafPos', [-5; NaN], 'rightLeafPos', [5; NaN], 'leafPairCenterPos', [-2.5; 2.5], 'weight', 3);
stf = struct('bixelWidth', 'field', 'ray', struct('shape', ones(40), 'shapes', shapes, 'weight', [1 1], 'collimation', collimation));
upgraded = matRad_FieldShape.upgradeStf(stf, []);
assertFalse(isfield(upgraded.ray, 'shape'));
assertFalse(isfield(upgraded.ray, 'collimation'));
assertEqual(upgraded.totalNumOfBixels, 1);
device = upgraded.ray.shapes.devices{1};
assertEqual(device.leafBoundaries, [-5 0 5]);
assertEqual(device.leafPositions, [-5 5; 0 0]);

function test_deviceDistanceOfOtherMachine
machine = matRad_loadMachine(struct('radiationMode', 'photons', 'machine', 'Generic'));
stf = struct('bixelWidth', 'field', 'ray', helper_ray(0));
fieldWidth = matRad_FieldShape.validateStf(stf, machine);
assertEqual(fieldWidth, 40);
validate = @() matRad_FieldShape.validateStf(stf, machine);
assertFalse(helper_logContains(helper_captureLog(validate), 'warning', 'another treatment head'));
stf.ray.shapes(1).devices{1}.sourceDeviceDistance = 700;
validate = @() matRad_FieldShape.validateStf(stf, machine);
assertTrue(helper_logContains(helper_captureLog(validate), 'warning', 'another treatment head'));

function test_severalMovingDevicesAreSampled
mlc = struct('type', 'mlc', 'orientation', 'X', 'leafBoundaries', [-20 0 20], 'leafPositions', [-10 0; -10 0], 'leafPositionsFinal', [0 10; 0 10]);
jaws = struct('type', 'jaws', 'orientation', 'X', 'positions', [-10 0], 'positionsFinal', [0 10]);
ray.shapes = struct('weight', 2, 'collimatorAngle', 0, 'devices', {{mlc, jaws}});
coords = matRad_FieldShape.getPixelCenters(20, 0.5);
map = matRad_FieldShape.getNetShape(ray, coords);
% both move together, so they transmit what one of them does
ray.shapes.devices = {mlc};
assertElementsAlmostEqual(map, matRad_FieldShape.getNetShape(ray, coords), 'absolute', 0.11);
assertElementsAlmostEqual(sum(map(:)) * 0.25, 2 * 10 * 40, 'relative', 1e-6);
