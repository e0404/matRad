function test_suite = test_gui_viewingWidget
%The output should always be test_suite, and the function name the same as
%your file name

%% Header
% The header is required to be in this format for automatic test collection
% by MOxUnit

%To collect all tests defined below, this is needed in newer Matlab
%versions. test_functions will collect function handles to below test
%functions
test_functions=localfunctions(); 

% This will initialize the test suite, i.e., take the functions from
% test_functions, check if they contain "test", convert them into a MOxUnit
% Test Case, and add them to the test-runner
initTestSuite;

%% Custom Tests
% Tests use assert*-like Functions to check outputs etc:
% assertTrue(a) - a is true
% assertFalse(a) - a is false
% assertEqual(a,b) - a and be are equal (isequal)
% assertElementsAlmostEqual(a,b) - numerical test for all vector / matrix elements. Has Additional arguments for absolute / relative tolerance 
% assertVectorsAlmostEqual(a,b) - numerical test using vector norm
% assertExceptionThrown(f,id) - test if exception of id is thrown. Take care of Octave issues with exception id (or don't provide id)
% Check MOxUnit for more information or look at other tests

function test_viewingWidget_constructor
    % Test the constructor of matRad_ViewingWidget class
    h = matRad_ViewingWidget();
    assertTrue(isa(h, 'matRad_ViewingWidget'));
    assertTrue(isa(h, 'matRad_Widget'));
    delete(h);

    p = uipanel();
    h = matRad_ViewingWidget(p);
    assertTrue(isa(h, 'matRad_ViewingWidget'));
    assertTrue(isa(h, 'matRad_Widget'));
    delete(h);
    close(get(p,'Parent'));

function test_viewingWidget_constructWithTG119
    evalin('base','load TG119.mat');
    h = matRad_ViewingWidget();
    try
        assertTrue(isa(h, 'matRad_ViewingWidget'));
        assertTrue(isa(h, 'matRad_Widget'));
    catch ME
        evalin('base','clear ct cst pln');
        rethrow(ME);
    end
    evalin('base','clear ct cst pln');
    delete(h);

function test_ViewingWidget_constructWithPhotonPln
    evalin('base','load photons_testData.mat');
    h = matRad_ViewingWidget();
    try
        assertTrue(isa(h, 'matRad_ViewingWidget'));
        assertTrue(isa(h, 'matRad_Widget'));
    catch ME
        evalin('base','clear ct cst pln stf dij resultGUI');
        delete(h);
        rethrow(ME);
    end
    evalin('base','clear ct cst pln stf dij resultGUI');
    delete(h);

function test_ViewingWidget_constructWithProtonPln
    evalin('base','load protons_testData.mat');
    h = matRad_ViewingWidget();
    try
        assertTrue(isa(h, 'matRad_ViewingWidget'));
        assertTrue(isa(h, 'matRad_Widget'));
    catch ME
        evalin('base','clear ct cst pln stf dij resultGUI');
        delete(h);
        rethrow(ME);
    end
    evalin('base','clear ct cst pln stf dij resultGUI');
    delete(h);

function test_ViewingWidget_constructWithCarbonPln
    evalin('base','load carbon_testData.mat');
    h = matRad_ViewingWidget();
    try
        assertTrue(isa(h, 'matRad_ViewingWidget'));
        assertTrue(isa(h, 'matRad_Widget'));
    catch ME
        evalin('base','clear ct cst pln stf dij resultGUI');
        delete(h);
        rethrow(ME);
    end
    evalin('base','clear ct cst pln stf dij resultGUI');
    delete(h);

function test_ViewingWidget_constructWithHeliumPln
    evalin('base','load helium_testData.mat');
    h = matRad_ViewingWidget();
    try
        assertTrue(isa(h, 'matRad_ViewingWidget'));
        assertTrue(isa(h, 'matRad_Widget'));
    catch ME
        evalin('base','clear ct cst pln stf dij resultGUI');
        delete(h);
        rethrow(ME);
    end
    evalin('base','clear ct cst pln stf dij resultGUI');
    delete(h);

function test_viewingWidgetBrachyPlanOverlay
evalin('base', 'load brachy_testData.mat');
cleanBase = onCleanup(@() evalin('base', 'clear ct cst pln stf dij resultGUI'));
h = matRad_ViewingWidget();
cleanWidget = onCleanup(@() delete(h));

ct = evalin('base', 'ct');
cst = evalin('base', 'cst');

% no isocenter: recentering uses the target center
assertFalse(h.plotIsoCenter);
assertEqual(h.vIsoCenter, h.getTargetCenterIndex(ct, cst));

% needles / seeds in an axial slice containing seeds
stf = evalin('base', 'stf');
seedVox = matRad_world2cubeIndex([stf.seedPoints.x(1) stf.seedPoints.y(1) stf.seedPoints.z(1)], ct);
h.plane = 3;
h.slice = seedVox(3);
h.plotPlan = true;
h.UpdatePlot();
seeds = findobj(h.handles.axesFig, 'Type', 'line', 'Marker', '.');
assertFalse(isempty(seeds));

function test_viewingWidgetBrachyProfileNote
evalin('base', 'load brachy_testData.mat');
cleanBase = onCleanup(@() evalin('base', 'clear ct cst pln stf dij resultGUI'));
h = matRad_ViewingWidget();
cleanWidget = onCleanup(@() delete(h));

h.typeOfPlot = 2;
h.UpdatePlot();
texts = findall(h.handles.axesFig, 'Type', 'text');
isNote = arrayfun(@(t) any(~cellfun(@isempty, strfind(cellstr(get(t, 'String')), 'not available for brachytherapy'))), texts);
assertEqual(sum(isNote), 1);

function test_viewingWidgetBrachyWithoutPln
% ct and cst only: still recenters on the target
load brachy_testData.mat ct cst;
assignin('base', 'ct', ct);
assignin('base', 'cst', cst);
cleanBase = onCleanup(@() evalin('base', 'clear ct cst'));
h = matRad_ViewingWidget();
cleanWidget = onCleanup(@() delete(h));

assertFalse(h.plotIsoCenter);
assertEqual(h.vIsoCenter, h.getTargetCenterIndex(ct, cst));

function test_viewingWidgetBrachyHelpers
h = matRad_ViewingWidget();
cleanWidget = onCleanup(@() delete(h));

brachyPln.radiationMode = 'brachy';
photonPln.radiationMode = 'photons';
photonPln.propStf.isoCenter = [0 0 0];

assertTrue(h.isBrachyPln(brachyPln));
assertFalse(h.isBrachyPln(photonPln));
assertFalse(h.isBrachyPln([]));
assertTrue(h.plnHasIsoCenter(photonPln));
assertFalse(h.plnHasIsoCenter(brachyPln));
assertFalse(h.plnHasIsoCenter([]));

h.typeOfPlot = 1;
assertEqual(h.getProfileMode(true, true), 'none');
h.typeOfPlot = 2;
assertEqual(h.getProfileMode(false, false), 'none');
assertEqual(h.getProfileMode(true, true), 'brachy');
assertEqual(h.getProfileMode(false, true), 'beam');

function test_viewingWidgetTargetCenterFallback
% without a target, the cube center is used
load brachy_testData.mat ct cst;
cst(:, 3) = {'OAR'};
h = matRad_ViewingWidget();
cleanWidget = onCleanup(@() delete(h));
assertEqual(h.getTargetCenterIndex(ct, cst), round(ct.cubeDim ./ 2));

function test_viewingWidgetPhotonPlanOverlay
% external beam plans show the projected gantry angles
evalin('base', 'load photons_testData.mat');
cleanBase = onCleanup(@() evalin('base', 'clear ct cst pln stf dij resultGUI'));
h = matRad_ViewingWidget();
cleanWidget = onCleanup(@() delete(h));
nBefore = numel(findall(h.handles.axesFig, 'Type', 'line'));
h.plotPlan = true;
h.UpdatePlot();
assertTrue(numel(findall(h.handles.axesFig, 'Type', 'line')) > nBefore);

%TODO: Test Buttons / visibility depending on data