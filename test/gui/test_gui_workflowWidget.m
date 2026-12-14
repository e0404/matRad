function test_suite = test_gui_workflowWidget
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

function test_workflowWidget_basicConstruct
    h = matRad_WorkflowWidget();
    assertTrue(isa(h,'matRad_Widget'));
    delete(h);

    p = uipanel();
    h = matRad_WorkflowWidget(p);
    assertTrue(isa(h,'matRad_Widget'));
    delete(h);
    close(get(p,'Parent'));

function test_workflowWidget_constructWithData
    
    evalin('base','load TG119.mat');
    h = matRad_WorkflowWidget();
    try
        assertTrue(isa(h, 'matRad_WorkflowWidget'));
        assertTrue(isa(h, 'matRad_Widget'));
    catch ME
        evalin('base','clear ct cst pln');
        rethrow(ME);
    end
    evalin('base','clear ct cst pln');
    delete(h);    

function test_workflowWidgetRecalcBrachy
evalin('base', 'load brachy_testData.mat');
cleanBase = onCleanup(@() evalin('base', 'clear ct cst pln stf dij resultGUI'));
resultGUI = evalin('base', 'resultGUI');
refDose = resultGUI.physicalDose;
resultGUI.physicalDose = zeros(size(refDose));
assignin('base', 'resultGUI', resultGUI);

h = matRad_WorkflowWidget();
cleanWidget = onCleanup(@() delete(h));
cb = get(h.handles.pushbutton_recalc, 'Callback');
cb(h.handles.pushbutton_recalc, []);

resultGUI = evalin('base', 'resultGUI');
assertElementsAlmostEqual(resultGUI.physicalDose, refDose, 'relative', 1e-6);

function test_workflowWidgetRecalcPhotons
% the isocenter of the pln is transferred to the stf before recalculation
evalin('base', 'load photons_testData.mat');
cleanBase = onCleanup(@() evalin('base', 'clear ct cst pln stf dij resultGUI'));
% one isocenter per beam, as the plan widget sets it up
evalin('base', 'pln.propStf.isoCenter = repmat(pln.propStf.isoCenter(1, :), numel(pln.propStf.gantryAngles), 1);');
resultGUI = evalin('base', 'resultGUI');
refDose = resultGUI.physicalDose;
resultGUI.physicalDose = zeros(size(refDose));
assignin('base', 'resultGUI', resultGUI);

h = matRad_WorkflowWidget();
cleanWidget = onCleanup(@() delete(h));
cb = get(h.handles.pushbutton_recalc, 'Callback');
cb(h.handles.pushbutton_recalc, []);

resultGUI = evalin('base', 'resultGUI');
assertTrue(any(resultGUI.physicalDose(:) > 0));

%TODO: Test Buttons / visibility depending on data
