function test_suite = test_beamLimitingDevices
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

function mlc = helper_mlc()
% leaves of different widths: 10, 5, 5 and 10 mm
mlc = struct('type', 'mlc', 'orientation', 'X', 'leafBoundaries', [-15 -5 0 5 15], 'leafPositions', [-10 5; -20 20; 0 0; -5 12]);

function coords = helper_coords()
coords = matRad_FieldShape.getPixelCenters(40, 0.5);

function test_create
device = matRad_BeamLimitingDevice.create(helper_mlc());
assertTrue(isa(device, 'matRad_BeamLimitingDeviceMLC'));
assertTrue(isa(matRad_BeamLimitingDevice.create(device), 'matRad_BeamLimitingDeviceMLC'));
jaws = matRad_BeamLimitingDevice.create(struct('type', 'jaws', 'orientation', 'y', 'positions', [-10 20]));
assertTrue(isa(jaws, 'matRad_BeamLimitingDeviceJaws'));
assertEqual(jaws.orientation, 'Y');

% struct and object describe the same device
s = struct(device);
assertEqual(s.type, 'mlc');
assertEqual(struct(matRad_BeamLimitingDevice.create(s)), s);

function test_invalidDevicesError
create = @(varargin) matRad_BeamLimitingDevice.create(struct(varargin{:}));
assertExceptionThrown(@() create('type', 'wedge'), 'matRad:Error');
assertExceptionThrown(@() create('orientation', 'X'), 'matRad:Error');
assertExceptionThrown(@() create('type', 'jaws', 'positions', [10 -10]), 'matRad:Error');
assertExceptionThrown(@() create('type', 'jaws', 'positions', [-10 10], 'leakage', 2), 'matRad:Error');
assertExceptionThrown(@() create('type', 'jaws', 'positions', [-10 10], 'orientation', 'Z'), 'matRad:Error');
assertExceptionThrown(@() create('type', 'mlc', 'leafBoundaries', [0 5 5], 'leafPositions', [0 1; 0 1]), 'matRad:Error');
assertExceptionThrown(@() create('type', 'mlc', 'leafBoundaries', [0 5 10], 'leafPositions', [0 1]), 'matRad:Error');

function test_mlcTransmission
coords = helper_coords();
device = matRad_BeamLimitingDevice.create(helper_mlc());
map = device.getTransmission(coords, coords);
[x, y] = meshgrid(coords, coords);
expected = (y > -15 & y < -5 & x > -10 & x < 5) | (y > -5 & y < 0 & abs(x) < 20) | (y > 5 & y < 15 & x > -5 & x < 12);
assertElementsAlmostEqual(map, double(expected), 'absolute', 1e-12);
assertEqual(device.getOpening(), [-20 20; -15 15]);

% leaves along y swap the axes
device.orientation = 'Y';
assertElementsAlmostEqual(device.getTransmission(coords, coords), double(expected'), 'absolute', 1e-12);
assertEqual(device.getOpening(), [-15 15; -20 20]);

function test_partialPixelsKeepTheArea
coords = helper_coords();
device = matRad_BeamLimitingDevice.create(struct('type', 'mlc', 'leafBoundaries', [-3.2 4.1], 'leafPositions', [-7.33 2.18]));
map = device.getTransmission(coords, coords);
assertElementsAlmostEqual(sum(map(:)) * 0.25, 7.3 * 9.51, 'relative', 1e-10);
map = device.getTransmission(coords, coords, [4 3]);
assertElementsAlmostEqual(sum(map(:)) * 0.25, 7.3 * 9.51, 'relative', 1e-6);

function test_blurIsAGaussian
% the analytic edges equal the convolution with a Gaussian
coords = matRad_FieldShape.getPixelCenters(40, 0.1);
device = matRad_BeamLimitingDevice.create(struct('type', 'mlc', 'leafBoundaries', [-10 0 10], 'leafPositions', [-10 5; -5 15]));
blurred = device.getTransmission(coords, coords, [5 3]);
convolved = matRad_FieldShape.blurMap(device.getTransmission(coords, coords), 0.1, [5 3]);
assertElementsAlmostEqual(blurred, convolved, 'absolute', 1e-3);

function test_leakage
coords = helper_coords();
jaws = matRad_BeamLimitingDevice.create(struct('type', 'jaws', 'orientation', 'Y', 'positions', [-10 20], 'leakage', 0.02));
map = jaws.getTransmission(coords, coords);
assertElementsAlmostEqual(map(coords > -10 & coords < 20, :), ones(60, numel(coords)), 'absolute', 1e-12);
assertElementsAlmostEqual(map(coords > 20, :), 0.02 * ones(sum(coords > 20), numel(coords)), 'absolute', 1e-12);

function test_movingDevicesAverageTheTransmission
coords = helper_coords();
mlc = helper_mlc();
mlc.leafPositionsFinal = [-15 20; -20 20; 0 10; 5 5];
jaws = struct('type', 'jaws', 'orientation', 'Y', 'positions', [-10 0], 'positionsFinal', [-5 20]);
n = 2000;
for input = {mlc, jaws}
    device = matRad_BeamLimitingDevice.create(input{1});
    assertTrue(device.isMoving());
    for fwhm = [0 4]
        expected = 0;
        for k = 1:n
            static = device.getStaticDevice((k - 0.5) / n);
            expected = expected + static.getTransmission(coords, coords, fwhm * [1 1]) / n;
        end
        assertFalse(static.isMoving());
        assertElementsAlmostEqual(device.getTransmission(coords, coords, fwhm * [1 1]), expected, 'absolute', 1e-3);
    end
end

% the opening holds the whole motion
device = matRad_BeamLimitingDevice.create(mlc);
assertEqual(device.getOpening(), [-20 20; -15 15]);
device = matRad_BeamLimitingDevice.create(jaws);
assertEqual(device.getOpening(), [-Inf Inf; -10 20]);

mlc.leafPositionsFinal = [0 1];
assertExceptionThrown(@() matRad_BeamLimitingDevice.create(mlc), 'matRad:Error');
jaws.positionsFinal = [5 -5];
assertExceptionThrown(@() matRad_BeamLimitingDevice.create(jaws), 'matRad:Error');
