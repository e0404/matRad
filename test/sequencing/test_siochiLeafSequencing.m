function test_suite = test_siochiLeafSequencing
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

function [resultGUI, stf, dij, pln] = helper_getTestData()
p = load('photons_testData.mat');
pln = p.pln;
pln.propSeq.sequencer = 'siochi';
resultGUI = p.resultGUI;
stf = p.stf;
dij = p.dij;

function test_run_sequencing_basic
[resultGUI, stf, dij, pln] = helper_getTestData();
fn_old = fieldnames(resultGUI);

numOfLevels = [1, 10];

for levels = numOfLevels
    resultGUI_sequenced = matRad_sequencing(resultGUI, stf, pln);

    fn_new = fieldnames(resultGUI_sequenced);
    for i = 1:numel(fn_old)
        assertTrue(any(strcmp(fn_old{i}, fn_new)));
        assertElementsAlmostEqual(resultGUI.(fn_old{i}), resultGUI_sequenced.(fn_old{i}));
    end

    % Basic additions to resultGUI
    assertTrue(isstruct(resultGUI_sequenced.sequencing.apertureInfo));
    assertTrue(isstruct(resultGUI_sequenced.sequencing));

    % Sequencing Struct
    seq = resultGUI_sequenced.sequencing;
    assertTrue(isstruct(seq.beam));
    assertTrue(numel(seq.beam) == numel(stf));
    for i = 1:size(seq.beam, 2)
        assertTrue(isscalar(seq.beam(i).numOfShapes));
        assertTrue(isnumeric(seq.beam(i).shapes));
        assertEqual(size(seq.beam(i).shapes, 3), seq.beam(i).numOfShapes);
        assertTrue(isvector(seq.beam(i).shapesWeight));
        assertTrue(isvector(seq.beam(i).bixelIx));
        assertTrue(ismatrix(seq.beam(i).fluence));
        assertEqual(size(seq.beam(i).fluence, 1), size(seq.beam(i).shapes, 1));
        assertEqual(size(seq.beam(i).fluence, 2), size(seq.beam(i).shapes, 2));
    end

    % ApertureInfo Struct
    apInfo = resultGUI_sequenced.sequencing.apertureInfo;
    assertTrue(isscalar(apInfo.bixelWidth));
    assertTrue(isscalar(apInfo.numOfMLCLeafPairs));
    assertTrue(isscalar(apInfo.totalNumOfBixels));
    assertTrue(isscalar(apInfo.totalNumOfShapes));
    assertTrue(isscalar(apInfo.totalNumOfLeafPairs));
    assertTrue(isvector(apInfo.apertureVector));
    assertTrue(ismatrix(apInfo.mappingMx));
    assertTrue(ismatrix(apInfo.limMx));
    assertTrue(isstruct(apInfo.beam));
    assertTrue(numel(apInfo.beam) == numel(stf));
end

function test_deprecated_argument_order
% The pln/dij argument order was swapped; the previous order
% matRad_sequencing(resultGUI, stf, dij, pln) must still produce the same
% result (with a deprecation warning).
[resultGUI, stf, dij, pln] = helper_getTestData();

resultGUI_new = matRad_sequencing(resultGUI, stf, pln, dij);
resultGUI_old = matRad_sequencing(resultGUI, stf, dij, pln); % deprecated order

assertEqual(fieldnames(resultGUI_new), fieldnames(resultGUI_old));
assertElementsAlmostEqual(resultGUI_new.w, resultGUI_old.w);
assertElementsAlmostEqual(resultGUI_new.physicalDose, resultGUI_old.physicalDose);

function test_warns_for_uniform_primary_fluence_dij
% A dij without the primary fluence has no machine weights to sequence
[resultGUI, stf, dij, pln] = helper_getTestData();

dij.primaryFluence = 'weighted';
logEntries = helper_captureLog(@() matRad_sequencing(resultGUI, stf, pln, dij));
assertFalse(helper_logContains(logEntries, 'WARNING', 'uniform primary fluence'));

dij.primaryFluence = 'uniform';
[logEntries, resultGUI_sequenced] = helper_captureLog(@() matRad_sequencing(resultGUI, stf, pln, dij));
assertTrue(helper_logContains(logEntries, 'WARNING', 'uniform primary fluence'));
assertTrue(isstruct(resultGUI_sequenced.sequencing));
