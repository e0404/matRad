function test_suite = test_gui_exportDicomWidget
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

function test_exportDicomWidget_constructor
    % Test the constructor of matRad_exportDicomWidget class
    h = matRad_exportDicomWidget();
    assertTrue(isa(h, 'matRad_exportDicomWidget'));
    assertTrue(isa(h, 'matRad_Widget'));
    delete(h);

    p = uipanel();
    h = matRad_exportDicomWidget(p);
    assertTrue(isa(h, 'matRad_exportDicomWidget'));
    assertTrue(isa(h, 'matRad_Widget'));
    delete(h);
    close(get(p,'Parent'));

function test_exportDicomWidget_constructWithData
    evalin('base','load TG119.mat');
    h = matRad_exportDicomWidget();
    try
        assertTrue(isa(h, 'matRad_exportDicomWidget'));
        assertTrue(isa(h, 'matRad_Widget'));
    catch ME
        evalin('base','clear ct cst pln');
        delete(h);
        rethrow(ME);
    end
    delete(h);
    evalin('base','clear ct cst pln');

function test_exportDicomWidgetRtPlanLocked
[h, exportDir, cleanup] = helper_createWidgetWithPlan('dicomWidgetRTPlanLocked'); %#ok<ASGLU>

[isSelected, lockNote] = helper_rtPlanRow(h);
assertFalse(isSelected);
assertFalse(isempty(lockNote));

% selecting the RTPlan while locked does not export it
helper_selectAll(h);
h.btn_export_Callback([], []);
assertFalse(isempty(dir(fullfile(exportDir, '*.dcm'))));
assertTrue(isempty(dir(fullfile(exportDir, 'RTPlan.dcm'))));

function test_exportDicomWidgetRtPlanUnlocked
matRad_cfg = MatRad_Config.instance();
if matRad_cfg.isOctave
    moxunit_throw_test_skipped_exception('RTPlan export is not supported in Octave');
end
unlock = helper_setAllowDicomRtPlanExport(true); %#ok<NASGU>
[h, exportDir, cleanup] = helper_createWidgetWithPlan('dicomWidgetRTPlanUnlocked'); %#ok<ASGLU>

[isSelected, lockNote] = helper_rtPlanRow(h);
assertTrue(isSelected);
assertTrue(isempty(lockNote));

h.btn_export_Callback([], []);
assertFalse(isempty(dir(fullfile(exportDir, 'RTPlan.dcm'))));

% the RTDoses reference the exported plan
planInfo = dicominfo(fullfile(exportDir, 'RTPlan.dcm'));
doseFiles = dir(fullfile(exportDir, 'RTDose_*.dcm'));
assertFalse(isempty(doseFiles));
doseInfo = dicominfo(fullfile(doseFiles(1).folder, doseFiles(1).name));
assertEqual(doseInfo.ReferencedRTPlanSequence.Item_1.ReferencedSOPInstanceUID, planInfo.SOPInstanceUID);

function test_exportDicomWidgetRtDoseEncoding
matRad_cfg = MatRad_Config.instance();
if matRad_cfg.isOctave
    moxunit_throw_test_skipped_exception('RTDose export is not supported in Octave');
end
[h, exportDir, cleanup] = helper_createWidgetWithPlan('dicomWidgetRTDoseEncoding'); %#ok<ASGLU>
evalin('base', 'resultGUI.LET = resultGUI.physicalDose;');

% legacy encoding by default, coded encoding when unchecked
checkbox = h.handles.checkbox_rtDoseLegacyEncoding;
assertEqual(get(checkbox, 'Value'), 1);
assertEqual(get(checkbox, 'Enable'), 'on');
set(checkbox, 'Value', 0);
h.btn_export_Callback([], []);

letFile = dir(fullfile(exportDir, 'RTDose_*_LET.dcm'));
assertEqual(numel(letFile), 1);
info = dicominfo(fullfile(letFile.folder, letFile.name));
assertEqual(info.DoseType, 'CODED');
assertEqual(info.DoseUnits, 'CODED');

function [h, exportDir, cleanup] = helper_createWidgetWithPlan(folderName)
testData = load('protons_testData.mat');
for var = {'ct', 'cst', 'pln', 'stf', 'resultGUI'}
    assignin('base', var{1}, testData.(var{1}));
end
h = matRad_exportDicomWidget();
exportDir = helper_temporaryFolder(folderName);
set(h.handles.edit_dir_export, 'String', exportDir);
cleanup = onCleanup(@() helper_cleanupWidget(h));

function helper_cleanupWidget(h)
evalin('base', 'clear ct cst pln stf resultGUI');
if isvalid(h)
    delete(h);
end

function [isSelected, lockNote] = helper_rtPlanRow(h)
tableData = get(h.handles.uitable_variables, 'Data');
rowIx = find(strcmp(tableData(:, 2), h.rtPlanLabel));
assertEqual(numel(rowIx), 1);
doseRowIx = find(strcmp(tableData(:, 2), 'resultGUI'));
assertTrue(rowIx < doseRowIx); % the RTPlan is exported before the RTDoses, which reference it
isSelected = tableData{rowIx, 1};
lockNote = get(h.handles.label_rtPlanLock, 'String');

function helper_selectAll(h)
tableData = get(h.handles.uitable_variables, 'Data');
tableData(:, 1) = {true};
set(h.handles.uitable_variables, 'Data', tableData);

%TODO: Test Buttons / visibility depending on data
