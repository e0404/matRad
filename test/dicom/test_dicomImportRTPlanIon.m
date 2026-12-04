function test_suite = test_dicomImportRTPlanIon
% Tests for the import of particle RTPlans exported by matRad_DicomExporter
% and the conversion of their meterset weights

test_functions = localfunctions(); %#ok<NASGU>

initTestSuite;

function test_convertIonMetersetNP
numParticles = matRad_DicomImporter.convertIonMetersetToParticles(single([1e6; 2e6]), 100, 'NP', []);
assertEqual(numParticles, [1e6; 2e6]);

function test_convertIonMetersetMU
machine = helper_muMachine();
assertTrue(matRad_DicomImporter.machineHasNumParticlesPerMU(machine));
numParticles = matRad_DicomImporter.convertIonMetersetToParticles([1; 2], 150, 'MU', machine);
assertElementsAlmostEqual(numParticles, [2e6; 4e6]);

function test_convertIonMetersetMURequiresMachineData
machine = struct('data', struct('energy', {100, 200}));
assertFalse(matRad_DicomImporter.machineHasNumParticlesPerMU(machine));
assertFalse(matRad_DicomImporter.machineHasNumParticlesPerMU([]));
assertExceptionThrown(@() matRad_DicomImporter.convertIonMetersetToParticles(1, 150, 'MU', machine));

function test_roundTripProtons
helper_skipOnOctave();
testData = load('protons_testData.mat');
w = rand(size(testData.resultGUI.w)) + 0.1;
[expected, imported] = helper_roundTrip(testData, w, 'NP', 'dicomRoundTripProtons');
assertElementsAlmostEqual(imported, expected, 'relative', 1e-5);

function test_roundTripCarbonRangeShifter
helper_skipOnOctave();
testData = load('carbon_testData.mat');
for k = 1:numel(testData.stf(1).ray(1).energy)
    testData.stf(1).ray(1).rangeShifter(k) = struct('ID', 3, 'eqThickness', 20, 'sourceRashiDistance', testData.stf(1).SAD - 500);
end
w = rand(size(testData.resultGUI.w)) + 0.1;
[expected, imported] = helper_roundTrip(testData, w, 'NP', 'dicomRoundTripCarbon');
assertElementsAlmostEqual(imported, expected, 'relative', 1e-5);

function test_roundTripMUWithMachineData
helper_skipOnOctave();
restoreUserFolders = helper_addMUMachine(); %#ok<NASGU>
testData = load('protons_testData.mat');
testData.pln.machine = 'MUTest';
machine = matRad_loadMachine(testData.pln);
testData.stf = matRad_addMUdataFromMachine(machine, testData.stf(1));
w = rand(testData.stf.totalNumOfBixels, 1) + 0.1;

[expected, imported, info] = helper_roundTrip(testData, w, 'MU', 'dicomRoundTripMU');
assertEqual(strtrim(info.IonBeamSequence.Item_1.PrimaryDosimeterUnit), 'MU');
assertElementsAlmostEqual(imported, expected, 'relative', 1e-5);

function test_exportMUUsesMachineCalibration
% without numParticlesPerMU in the stf (e.g. imported plans), the MU calibration of the machine is used
helper_skipOnOctave();
restoreUserFolders = helper_addMUMachine(); %#ok<NASGU>
testData = load('protons_testData.mat');
testData.pln.machine = 'MUTest';
if isfield(testData.stf, 'ray') && isfield(testData.stf(1).ray, 'numParticlesPerMU')
    for i = 1:numel(testData.stf)
        testData.stf(i).ray = rmfield(testData.stf(i).ray, 'numParticlesPerMU');
    end
end
w = rand(size(testData.resultGUI.w)) + 0.1;

[expected, imported, info] = helper_roundTrip(testData, w, 'MU', 'dicomRoundTripMUMachineCalibration');
assertElementsAlmostEqual(imported, expected, 'relative', 1e-5);

machine = matRad_loadMachine(testData.pln);
energies = [testData.stf(1).ray.energy];
numParticlesPerMU = arrayfun(@(e) matRad_DicomImporter.getNumParticlesPerMU(e, machine), energies);
beamW = w(1:testData.stf(1).totalNumOfBixels);
assertElementsAlmostEqual(info.IonBeamSequence.Item_1.FinalCumulativeMetersetWeight, ...
                          sum(beamW(:)' * 1e6 ./ numParticlesPerMU), 'relative', 1e-5);

function test_roundTripMUWithoutMachineDataImportsAsNP
helper_skipOnOctave();
testData = load('protons_testData.mat');
w = rand(size(testData.resultGUI.w)) + 0.1;
[logEntries, expected, imported] = helper_captureLog(@() helper_roundTrip(testData, w, 'MU', 'dicomRoundTripMUasNP'));
assertTrue(helper_logContains(logEntries, 'warning', 'Importing the meterset weights as number of particles'));

% the generic machine has 1e6 particles per MU, the MU are read as particles
expected(:, end) = expected(:, end) / 1e6;
assertElementsAlmostEqual(imported, expected, 'relative', 1e-5);

% Helper functions
function helper_skipOnOctave()
matRad_cfg = MatRad_Config.instance();
if matRad_cfg.isOctave
    moxunit_throw_test_skipped_exception('RTPlan export is not supported in Octave');
end

function machine = helper_muMachine()
% two energies with 1e6 and 3e6 particles per MU
machine = struct('data', struct('energy', {100, 200}, 'MUdata', {struct('numParticlesPerMU', 1e6), struct('numParticlesPerMU', 3e6)}));

function restoreUserFolders = helper_addMUMachine()
% Adds a temporary user folder with a proton machine providing an energy
% dependent number of particles per MU
matRad_cfg = MatRad_Config.instance();
oldUserFolders = matRad_cfg.userfolders;
tmpFolder = helper_temporaryFolder('matRad_test_dicomMUMachine');
mkdir(fullfile(tmpFolder, 'machines'));

machine = matRad_loadMachine(struct('radiationMode', 'protons', 'machine', 'Generic'));
machine.meta.name = 'MUTest';
for i = 1:numel(machine.data)
    machine.data(i).MUdata = struct('minMU', 0, 'maxMU', Inf, 'numParticlesPerMU', 1e6 * (1 + machine.data(i).energy / 100));
end
save(fullfile(tmpFolder, 'machines', 'protons_MUTest.mat'), 'machine');

matRad_cfg.userfolders = [oldUserFolders(:)' {tmpFolder}];
restoreUserFolders = onCleanup(@() helper_restoreUserFolders(oldUserFolders));

function helper_restoreUserFolders(userFolders)
matRad_cfg = MatRad_Config.instance();
matRad_cfg.userfolders = userFolders;

function [expected, imported, info] = helper_roundTrip(testData, w, dosimeterUnit, folderName)
% exports the plan with weights w and imports it again. Returns sorted
% tables [x z energy focusIx WET sourceRashiDistance weight] of all bixels
cleanup = helper_setAllowDicomRtPlanExport(true); %#ok<NASGU>
resultGUI = testData.resultGUI;
resultGUI.w = w;

h = matRad_DicomExporter(testData.ct, testData.cst, testData.pln, testData.stf, resultGUI);
h.dicomDir = helper_temporaryFolder(folderName);
h.rtPlanIonDosimeterUnit = dosimeterUnit;
h.matRad_exportDicom();
info = dicominfo(fullfile(h.dicomDir, [h.rtPlanFilePrefix '.dcm']), 'UseDictionaryVR', true);

importer = matRad_DicomImporter(h.dicomDir);
importer.matRad_importDicom();
assertEqual(importer.pln.radiationMode, testData.pln.radiationMode);
assertEqual(numel(importer.stf), numel(testData.stf));

expected = helper_bixelTable(testData.stf, w);
imported = helper_bixelTable(importer.stf, []);
for i = 1:numel(testData.stf)
    assertElementsAlmostEqual(importer.stf(i).gantryAngle, testData.stf(i).gantryAngle);
    assertElementsAlmostEqual(importer.stf(i).couchAngle, testData.stf(i).couchAngle);
    assertElementsAlmostEqual(importer.stf(i).isoCenter, testData.stf(i).isoCenter);
end

function bixels = helper_bixelTable(stf, w)
% sorted table [x z energy focusIx WET sourceRashiDistance weight] of all
% bixels, the weights are taken from w if given, otherwise from the stf
bixels = zeros(0, 7);
for i = 1:numel(stf)
    for j = 1:stf(i).numOfRays
        ray = stf(i).ray(j);
        numOfBixels = numel(ray.energy);
        raShi = [[ray.rangeShifter.eqThickness]', [ray.rangeShifter.sourceRashiDistance]'];
        raShi(raShi(:, 1) == 0, 2) = 0; % distance is irrelevant without range shifter
        if isempty(w)
            weights = ray.weight(:);
        else
            weights = zeros(numOfBixels, 1);
        end
        bixels = [bixels; repmat(ray.rayPos_bev([1 3]), numOfBixels, 1), ray.energy(:), ray.focusIx(:), raShi, weights]; %#ok<AGROW>
    end
end
if ~isempty(w)
    bixels(:, 7) = w(:);
end
bixels = sortrows(bixels);
