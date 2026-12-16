function test_suite = test_gui_PlanWidget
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

function test_PlanWidget_constructor
    % Test the constructor of matRad_PlanWidget class
    h = matRad_PlanWidget();
    assertTrue(isa(h, 'matRad_PlanWidget'));
    assertTrue(isa(h, 'matRad_Widget'));
    delete(h);

    p = uipanel();
    h = matRad_PlanWidget(p);
    assertTrue(isa(h, 'matRad_PlanWidget'));
    assertTrue(isa(h, 'matRad_Widget'));
    delete(h);
    close(get(p,'Parent'));

function test_PlanWidget_constructWithTG119
    evalin('base','load TG119.mat');
    h = matRad_PlanWidget();
    try
        assertTrue(isa(h, 'matRad_PlanWidget'));
        assertTrue(isa(h, 'matRad_Widget'));
    catch ME
        evalin('base','clear ct cst pln');
        delete(h);
        rethrow(ME);
    end
    evalin('base','clear ct cst pln');
    delete(h);

function test_PlanWidget_constructWithPhotonPln
    evalin('base','load photons_testData.mat');
    h = matRad_PlanWidget();
    try
        assertTrue(isa(h, 'matRad_PlanWidget'));
        assertTrue(isa(h, 'matRad_Widget'));
    catch ME
        evalin('base','clear ct cst pln stf dij resultGUI');
        delete(h);
        rethrow(ME);
    end
    evalin('base','clear ct cst pln stf dij resultGUI');
    delete(h);

function test_PlanWidget_constructWithProtonPln
    evalin('base','load protons_testData.mat');
    h = matRad_PlanWidget();
    try
        assertTrue(isa(h, 'matRad_PlanWidget'));
        assertTrue(isa(h, 'matRad_Widget'));
    catch ME
        evalin('base','clear ct cst pln stf dij resultGUI');
        delete(h);
        rethrow(ME);
    end
    evalin('base','clear ct cst pln stf dij resultGUI');
    delete(h);

function test_PlanWidget_constructWithCarbonPln
    evalin('base','load carbon_testData.mat');
    h = matRad_PlanWidget();
    try
        assertTrue(isa(h, 'matRad_PlanWidget'));
        assertTrue(isa(h, 'matRad_Widget'));
    catch ME
        evalin('base','clear ct cst pln stf dij resultGUI');
        delete(h);
        rethrow(ME);
    end
    evalin('base','clear ct cst pln stf dij resultGUI');
    delete(h);

function test_PlanWidget_constructWithHeliumPln
    evalin('base','load helium_testData.mat');
    h = matRad_PlanWidget();
    try
        assertTrue(isa(h, 'matRad_PlanWidget'));
        assertTrue(isa(h, 'matRad_Widget'));
    catch ME
        evalin('base','clear ct cst pln stf dij resultGUI');
        delete(h);
        rethrow(ME);
    end
    evalin('base','clear ct cst pln stf dij resultGUI');
    delete(h);

function test_PlanWidget_multiisocenter
    evalin('base','load protons_testData.mat');
    
    %Modify to have multiple isocenters
    pln = evalin('base','pln');
    pln.propStf.isoCenter(2,:) = [0 0 0];
    iso = pln.propStf.isoCenter;
    assignin('base','pln',pln);

    h = matRad_PlanWidget();

    % check correct value in isocenter edit field
    str = get(h.handles.editIsoCenter,'String');
    assertEqual(str,'multiple isoCenter'); 

    %Now force an update by changing a value and executing the callback
    set(h.handles.editBixelWidth,'String','1');
    cb = get(h.handles.editBixelWidth,'Callback');
    cb(h.handles.editBixelWidth,[]);
    
    str = get(h.handles.editIsoCenter,'String');
    assertEqual(str,'multiple isoCenter'); 
    pln = evalin('base','pln');        
    assertEqual(pln.propStf.isoCenter,iso);

    evalin('base','clear ct cst pln stf dij resultGUI');
    delete(h);

function test_PlanWidget_tissuetable
    evalin('base','load carbon_testData.mat');
    
    %Modify to have multiple isocenters
    h = matRad_PlanWidget();

    cb = get(h.handles.btnSetTissue,'Callback');
    cb(h.handles.btnSetTissue,[]);

    figHandles = get(0,'Children');
    assertTrue(strcmp(get(figHandles,'Name'),'Set Tissue Parameters'));
    
    close(figHandles);
    delete(h);

function test_PlanWidget_plnWithoutPropStf
    % regression: a minimal photon pln without propStf must load and update
    evalin('base','load photons_testData.mat');
    pln = evalin('base','pln');
    minimalPln = struct('radiationMode', pln.radiationMode, 'machine', pln.machine, ...
                        'numOfFractions', pln.numOfFractions);
    assignin('base','pln',minimalPln);

    h = [];
    try
        h = matRad_PlanWidget();
        assertTrue(isa(h, 'matRad_PlanWidget'));

        % force a workspace update through a callback
        set(h.handles.editBixelWidth,'String','5');
        helper_runCallback(h.handles.editBixelWidth);

        pln = evalin('base','pln');
        assertTrue(isfield(pln, 'propStf'));
        assertEqual(pln.propStf.bixelWidth, 5);
    catch ME
        evalin('base','clear ct cst pln stf dij resultGUI');
        delete(h);
        rethrow(ME);
    end
    evalin('base','clear ct cst pln stf dij resultGUI');
    delete(h);



function helper_runCallback(hObject)
cb = get(hObject, 'Callback');
cb(hObject, []);

function helper_switchRadMode(h, radMode)
% select the modality and run the update the matRadGUI would trigger
% through the workspaceChanged event
modes = get(h.handles.popupRadMode, 'String');
set(h.handles.popupRadMode, 'Value', find(strcmp(modes, radMode)));
helper_runCallback(h.handles.popupRadMode);
h.update();

function test_planWidgetBrachyLayout
evalin('base', 'load brachy_testData.mat');
cleanBase = onCleanup(@() evalin('base', 'clear ct cst pln stf dij resultGUI'));
h = matRad_PlanWidget();
cleanWidget = onCleanup(@() delete(h));

% geometry fields are reused for the needle geometry
assertEqual(get(h.handles.txtBixelWidth, 'String'), 'template grid in [mm]');
assertEqual(get(h.handles.txtGantryAngle, 'String'), 'seed distance in [mm]');
assertEqual(get(h.handles.txtCouchAngle, 'String'), '# seeds per needle');
assertEqual(get(h.handles.editBixelWidth, 'String'), '5');
assertEqual(get(h.handles.editGantryAngle, 'String'), '5');
assertEqual(get(h.handles.editCouchAngle, 'String'), '3');

% no isocenter, physical dose only, no sequencing / DAO
assertEqual(get(h.handles.editIsoCenter, 'String'), '-');
assertEqual(get(h.handles.editIsoCenter, 'Enable'), 'off');
assertEqual(get(h.handles.checkIsoCenter, 'Enable'), 'off');
quantities = get(h.handles.popMenuQuantityOpt, 'String');
assertEqual(quantities{get(h.handles.popMenuQuantityOpt, 'Value')}, 'physicalDose');
assertEqual(get(h.handles.popMenuQuantityOpt, 'Enable'), 'off');
assertEqual(get(h.handles.popMenuMultScen, 'Enable'), 'off');
assertEqual(get(h.handles.btnRunSequencing, 'Enable'), 'off');
assertEqual(get(h.handles.btnRunDAO, 'Enable'), 'off');
assertEqual(get(h.handles.radiobutton3Dconf, 'Enable'), 'off');

function test_planWidgetBrachyEditNeedleGeometry
evalin('base', 'load brachy_testData.mat');
cleanBase = onCleanup(@() evalin('base', 'clear ct cst pln stf dij resultGUI'));
h = matRad_PlanWidget();
cleanWidget = onCleanup(@() delete(h));

set(h.handles.editGantryAngle, 'String', '8');
helper_runCallback(h.handles.editGantryAngle);
set(h.handles.editCouchAngle, 'String', '4');
helper_runCallback(h.handles.editCouchAngle);

pln = evalin('base', 'pln');
assertEqual(pln.radiationMode, 'brachy');
assertEqual(pln.propStf.needle.seedDistance, 8);
assertEqual(pln.propStf.needle.seedsNo, 4);
assertEqual(pln.propStf.template.type, 'checkerboard');
assertFalse(isfield(pln.propStf, 'gantryAngles'));
assertFalse(isfield(pln.propStf, 'couchAngles'));
assertFalse(isfield(pln.propStf, 'isoCenter'));
assertEqual(pln.propOpt.quantityOpt, 'physicalDose');
assertFalse(pln.propOpt.conf3D);

function test_planWidgetBrachyDefaultTemplate
% a pln without template type gets the checkerboard template
evalin('base', 'load brachy_testData.mat');
evalin('base', 'pln.propStf = rmfield(pln.propStf, ''template'');');
cleanBase = onCleanup(@() evalin('base', 'clear ct cst pln stf dij resultGUI'));
h = matRad_PlanWidget();
cleanWidget = onCleanup(@() delete(h));

helper_runCallback(h.handles.editBixelWidth);
pln = evalin('base', 'pln');
assertEqual(pln.propStf.template.type, 'checkerboard');

function test_planWidgetSwitchBrachyAndPhotons
evalin('base', 'load brachy_testData.mat');
cleanBase = onCleanup(@() evalin('base', 'clear ct cst pln stf dij resultGUI'));
h = matRad_PlanWidget();
cleanWidget = onCleanup(@() delete(h));
matRad_cfg = MatRad_Config.instance();

% brachy -> photons: beam geometry is restored
helper_switchRadMode(h, 'photons');

assertEqual(get(h.handles.txtBixelWidth, 'String'), 'bixel width in [mm]');
assertEqual(get(h.handles.editBixelWidth, 'String'), num2str(matRad_cfg.defaults.propStf.bixelWidth));
assertEqual(get(h.handles.editGantryAngle, 'String'), '0');
assertEqual(get(h.handles.editCouchAngle, 'String'), '0');
assertEqual(get(h.handles.editFraction, 'String'), '30');
assertEqual(get(h.handles.checkIsoCenter, 'Enable'), 'on');
pln = evalin('base', 'pln');
assertEqual(pln.radiationMode, 'photons');
assertFalse(isfield(pln.propStf, 'needle'));
assertFalse(isfield(pln.propStf, 'template'));
assertEqual(pln.propStf.gantryAngles, 0);

% photons -> brachy: needle geometry defaults
brachyDefaults = matRad_StfGeneratorBrachy();
helper_switchRadMode(h, 'brachy');

assertEqual(get(h.handles.txtBixelWidth, 'String'), 'template grid in [mm]');
assertEqual(get(h.handles.editBixelWidth, 'String'), num2str(brachyDefaults.bixelWidth));
assertEqual(get(h.handles.editGantryAngle, 'String'), num2str(brachyDefaults.needle.seedDistance));
assertEqual(get(h.handles.editCouchAngle, 'String'), num2str(brachyDefaults.needle.seedsNo));
assertEqual(get(h.handles.editFraction, 'String'), '1');
pln = evalin('base', 'pln');
assertEqual(pln.radiationMode, 'brachy');
assertEqual(pln.propStf.needle.seedDistance, brachyDefaults.needle.seedDistance);
assertFalse(isfield(pln.propStf, 'gantryAngles'));

function test_planWidgetMatchCouchAngles
% couch angles are filled with zeros / truncated to the number of gantry angles
evalin('base', 'load photons_testData.mat');
cleanBase = onCleanup(@() evalin('base', 'clear ct cst pln stf dij resultGUI'));
h = matRad_PlanWidget();
cleanWidget = onCleanup(@() delete(h));

set(h.handles.editCouchAngle, 'String', '10');
set(h.handles.editGantryAngle, 'String', '0 90 180');
helper_runCallback(h.handles.editGantryAngle);
pln = evalin('base', 'pln');
assertEqual(pln.propStf.gantryAngles, [0 90 180]);
assertEqual(pln.propStf.couchAngles, [10 0 0]);
assertEqual(size(pln.propStf.isoCenter), [3 3]);

set(h.handles.editCouchAngle, 'String', '10 20 30 40');
helper_runCallback(h.handles.editCouchAngle);
pln = evalin('base', 'pln');
assertEqual(pln.propStf.couchAngles, [10 20 30]);

function test_planWidgetHeliumEnablesAfterBrachy
% helium offers the same options as the other particles, whatever was active before
evalin('base', 'load brachy_testData.mat');
cleanBase = onCleanup(@() evalin('base', 'clear ct cst pln stf dij resultGUI'));
h = matRad_PlanWidget();
cleanWidget = onCleanup(@() delete(h));

helper_switchRadMode(h, 'helium');
assertEqual(get(h.handles.popMenuBioModel, 'Enable'), 'on');
assertEqual(get(h.handles.popMenuQuantityOpt, 'Enable'), 'on');
assertEqual(get(h.handles.popMenuMultScen, 'Enable'), 'on');
assertEqual(get(h.handles.radiobutton3Dconf, 'Enable'), 'on');
assertEqual(get(h.handles.btnRunSequencing, 'Enable'), 'off');
assertEqual(get(h.handles.btnRunDAO, 'Enable'), 'off');

function test_planWidgetVHEENoSequencingAnd3Dconf
% photon settings for sequencing / DAO / 3D conformal must not carry over to VHEE
evalin('base', 'load photons_testData.mat');
evalin('base', 'pln.propOpt.conf3D = true;');
cleanBase = onCleanup(@() evalin('base', 'clear ct cst pln stf dij resultGUI'));
h = matRad_PlanWidget();
cleanWidget = onCleanup(@() delete(h));
assertEqual(double(get(h.handles.radiobutton3Dconf, 'Value')), 1);
set(h.handles.btnRunSequencing, 'Value', 1);
set(h.handles.btnRunDAO, 'Value', 1);

helper_switchRadMode(h, 'VHEE');
pln = evalin('base', 'pln');
assertEqual(pln.radiationMode, 'VHEE');
assertFalse(pln.propOpt.conf3D);
assertEqual(double(get(h.handles.radiobutton3Dconf, 'Value')), 0);
locked = {'btnRunSequencing', 'btnRunDAO', 'radiobutton3Dconf'};
for i = 1:numel(locked)
    assertEqual(get(h.handles.(locked{i}), 'Enable'), 'off');
end
assertEqual(get(h.handles.popUpMenuSequencer, 'Enable'), 'off');
assertEqual(get(h.handles.editSequencingLevel, 'Enable'), 'off');
assertEqual(get(h.handles.popMenuBioModel, 'Enable'), 'off');
assertEqual(get(h.handles.popMenuQuantityOpt, 'Enable'), 'on');
assertEqual(get(h.handles.popMenuMultScen, 'Enable'), 'on');

% back to photons: everything is available again and the sequencing / DAO
% selection is kept, also after visiting a particle modality
helper_switchRadMode(h, 'protons');
assertEqual(get(h.handles.btnRunDAO, 'Enable'), 'off');
assertEqual(get(h.handles.editSequencingLevel, 'Enable'), 'off');
helper_switchRadMode(h, 'photons');
assertEqual(double(get(h.handles.btnRunSequencing, 'Value')), 1);
assertEqual(double(get(h.handles.btnRunDAO, 'Value')), 1);
assertEqual(get(h.handles.editSequencingLevel, 'Enable'), 'on');
for i = 1:numel(locked)
    assertEqual(get(h.handles.(locked{i}), 'Enable'), 'on');
end

% TODO: Test Buttons

function test_planWidgetIsoCenterAfterBrachyPln
% regression: an external beam plan without isocenter loaded after a
% brachytherapy plan must not keep the locked '-' isocenter field
evalin('base', 'load brachy_testData.mat');
cleanBase = onCleanup(@() evalin('base', 'clear ct cst pln stf dij resultGUI'));
h = matRad_PlanWidget();
cleanWidget = onCleanup(@() delete(h));
assertEqual(get(h.handles.editIsoCenter, 'String'), '-');

photons = load('photons_testData.mat', 'pln');
pln = photons.pln;
pln.propStf = rmfield(pln.propStf, 'isoCenter');
assignin('base', 'pln', pln);
h.update();

assertFalse(strcmp(get(h.handles.editIsoCenter, 'String'), '-'));
assertFalse(any(isnan(str2num(get(h.handles.editIsoCenter, 'String'))))); %#ok<ST2NM>
assertEqual(get(h.handles.checkIsoCenter, 'Enable'), 'on');
assertEqual(double(get(h.handles.checkIsoCenter, 'Value')), 1);
