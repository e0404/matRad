function test_suite = test_assignPropertiesFromStruct
% The output should always be test_suite, and the function name the same as
% your file name

% To collect all tests defined below, this is needed in newer Matlab
% versions. test_functions will collect function handles to below test
% functions
test_functions = localfunctions();

% This will run the test suite
initTestSuite;

function obj = helper_object()
% a handle object with a validating set method (plane) and a struct
% property (offAxisSoftening)
obj = matRad_FluenceSpectrumHistogram(struct('energy', [1 2], 'fluence', [1 1]));

function test_assignValidProperties
obj = helper_object();
matRad_assignPropertiesFromStruct(obj, struct('plane', 'target', 'title', 'test'));
assertEqual(obj.plane, 'target');
assertEqual(obj.title, 'test');

function test_invalidAssignmentWarnsByDefault
obj = helper_object();
logEntries = helper_captureLog(@() matRad_assignPropertiesFromStruct(obj, struct('plane', 'isocenter', 'title', 'test')));
assertTrue(helper_logContains(logEntries, 'WARNING', 'plane'));
assertEqual(obj.plane, 'unspecified');
assertEqual(obj.title, 'test');
% constants cannot be assigned either
logEntries = helper_captureLog(@() matRad_assignPropertiesFromStruct(obj, struct('shortName', 'x')));
assertTrue(helper_logContains(logEntries, 'WARNING', 'shortName'));
assertEqual(obj.shortName, 'histogram');

function test_invalidAssignmentThrows
obj = helper_object();
assertExceptionThrown(@() matRad_assignPropertiesFromStruct(obj, struct('plane', 'isocenter'), 'throwOnError', true));
assertEqual(obj.plane, 'unspecified');
assertExceptionThrown(@() matRad_assignPropertiesFromStruct(obj, struct('shortName', 'x'), 'throwOnError', true));
assertExceptionThrown(@() matRad_assignPropertiesFromStruct(obj, struct('plane', 'isocenter'), true, '', 'throwOnError', true));
assertExceptionThrown(@() matRad_assignPropertiesFromStruct(obj, struct('plane', 'isocenter'), true, 'msg', 'throwOnError', true));
assertExceptionThrown(@() matRad_assignPropertiesFromStruct(obj, struct('plane', 'isocenter'), true, 'throwOnError', true));

function test_unknownFieldWarns
% an unknown field is not an invalid assignment and only warns, also with
% throwOnError
obj = helper_object();
logEntries = helper_captureLog(@() matRad_assignPropertiesFromStruct(obj, struct('noSuchProperty', 1), 'throwOnError', true));
assertTrue(helper_logContains(logEntries, 'WARNING', 'noSuchProperty'));

function test_positionalArguments
% the positional arguments keep working without the name-value parameter
obj = helper_object();
obj.offAxisSoftening = struct('type', 'hvl');
matRad_assignPropertiesFromStruct(obj, struct('offAxisSoftening', struct('type', 'none', 'exponent', 0.5)), false);
assertEqual(obj.offAxisSoftening.type, 'hvl');
assertEqual(obj.offAxisSoftening.exponent, 0.5);
logEntries = helper_captureLog(@() matRad_assignPropertiesFromStruct(obj, struct('title', 1), true, 'Changed'));
assertTrue(helper_logContains(logEntries, 'WARNING', 'Changed'));
assertEqual(obj.title, 1);

function test_invalidInput
obj = helper_object();
assertExceptionThrown(@() matRad_assignPropertiesFromStruct(obj, 1));
assertExceptionThrown(@() matRad_assignPropertiesFromStruct(obj, struct(), 'noSuchOption', true));
