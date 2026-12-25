function test_suite = test_apertureConversion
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

function [pln, stf, sequencing] = helper_getSequencedData()
p = load('photons_testData.mat');
pln = p.pln;
pln.propSeq.sequencer = 'siochi';
resultGUI = matRad_sequencing(p.resultGUI, p.stf, pln);
stf = p.stf;
sequencing = resultGUI.sequencing;

function test_aperture2collimation_setsFieldShapes
[pln, stf, sequencing] = helper_getSequencedData();

[plnOut, stfOut] = matRad_aperture2collimation(pln, stf, sequencing, sequencing.apertureInfo);

% pln is switched to field shapes without the deprecated collimation struct
assertEqual(plnOut.propStf.bixelWidth, 'field');
assertFalse(isfield(plnOut.propStf, 'collimation'));

% stf now carries shapes instead of beamlets, one field ray per beam
assertEqual(numel(stfOut), numel(stf));
for i = 1:numel(stfOut)
    assertEqual(stfOut(i).numOfRays, 1);
    assertTrue(isfield(stfOut(i).ray, 'shapes'));
    assertEqual(numel(stfOut(i).ray.shapes), sequencing.beam(i).numOfShapes);
    assertFalse(isfield(stfOut(i).ray, 'shape'));
    assertEqual([stfOut(i).ray.shapes.weight], [sequencing.apertureInfo.beam(i).shape.weight]);
    % the net map holds the sequenced fluence at the bixel positions
    apertures = sequencing.apertureInfo.beam(i);
    coords = matRad_FieldShape.getPixelCenters(matRad_FieldShape.getHalfExtent(stfOut(i).ray), 0.5);
    map = matRad_FieldShape.getNetShape(stfOut(i).ray, coords);
    area = 0;
    for k = 1:numel(apertures.shape)
        leafOpenings = max(apertures.shape(k).rightLeafPos - apertures.shape(k).leftLeafPos, 0);
        area = area + apertures.shape(k).weight * sum(leafOpenings(isfinite(leafOpenings))) * sequencing.apertureInfo.bixelWidth;
    end
    assertElementsAlmostEqual(sum(map(:)) * 0.5^2, area, 'relative', 1e-6);
    assertTrue(isfield(stfOut(i).ray, 'rayPos') && isfield(stfOut(i).ray, 'targetPoint'));
end

function test_aperture2collimation_missingApertureInfoErrors
[pln, stf, sequencing] = helper_getSequencedData();
sequencing = rmfield(sequencing, 'apertureInfo');

% without apertureInfo in the struct and no 4th argument the call must error
assertExceptionThrown(@() matRad_aperture2collimation(pln, stf, sequencing), 'matRad:Error');
