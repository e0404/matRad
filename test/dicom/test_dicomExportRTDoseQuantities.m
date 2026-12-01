function test_suite = test_dicomExportRTDoseQuantities
% Tests the RTDose encoding of cubes that are not a dose in Gy (LET, RBE, LQ model quantities):
% legacy encoding as EFFECTIVE dose in GY with the quantity in the Dose Comment (default) and coded
% Dose Units / Dose Type, including the import of both

test_functions = localfunctions(); %#ok<NASGU>

initTestSuite;

function test_rtDoseLegacyEncodingIsDefault
h = matRad_DicomExporter();
assertTrue(h.rtDoseLegacyEncoding);

function test_rtDoseLegacyEncoding
helper_skipOnOctave();
exportDir = helper_exportQuantities(true, 'dicomRtDoseLegacy');

info = helper_readDose(exportDir, 'physicalDose');
assertEqual(info.DoseType, 'PHYSICAL');
assertEqual(info.DoseUnits, 'GY');
assertEqual(info.DoseComment, 'physicalDose [Gy]: physical dose');

info = helper_readDose(exportDir, 'LET');
assertEqual(info.DoseType, 'EFFECTIVE');
assertEqual(info.DoseUnits, 'GY');
assertEqual(info.DoseComment, 'LET [keV/um]: dose-averaged LET');
assertFalse(isfield(info, 'DoseUnitCodeSequence'));
assertFalse(isfield(info, 'RTDoseInterpretedTypeCodeSequence'));

info = helper_readDose(exportDir, 'RBE');
assertEqual(info.DoseType, 'EFFECTIVE');
assertEqual(info.DoseUnits, 'GY');
assertTrue(strncmp(info.DoseComment, 'RBE [1]', 7));

function test_rtDoseCodedEncoding
helper_skipOnOctave();
dictionaryBefore = dicomdict('get');
exportDir = helper_exportQuantities(false, 'dicomRtDoseCoded');
assertEqual(dicomdict('get'), dictionaryBefore);

info = helper_readDose(exportDir, 'physicalDose');
assertEqual(info.DoseType, 'PHYSICAL');
assertEqual(info.DoseUnits, 'GY');
helper_assertCode(info.DoseUnitCodeSequence, 'Gy', 'UCUM');
assertFalse(isfield(info, 'RTDoseInterpretedTypeCodeSequence'));

info = helper_readDose(exportDir, 'LET');
assertEqual(info.DoseType, 'CODED');
assertEqual(info.DoseUnits, 'CODED');
helper_assertCode(info.DoseUnitCodeSequence, 'keV/um', 'UCUM');
helper_assertCode(info.RTDoseInterpretedTypeCodeSequence, 'D018499', 'MSH');
helper_assertCode(info.RTDoseIntentCodeSequence, '131404', 'DCM');

info = helper_readDose(exportDir, 'RBE');
helper_assertCode(info.DoseUnitCodeSequence, '1', 'UCUM');
helper_assertCode(info.RTDoseInterpretedTypeCodeSequence, 'D012062', 'MSH');

info = helper_readDose(exportDir, 'alpha');
helper_assertCode(info.DoseUnitCodeSequence, '/Gy', 'UCUM');
helper_assertCode(info.RTDoseInterpretedTypeCodeSequence, 'alpha', '99MATRAD');
assertEqual(info.CodingSchemeIdentificationSequence.Item_1.CodingSchemeDesignator, '99MATRAD');

function test_rtDoseRoundTripLegacyEncoding
helper_skipOnOctave();
[exportDir, resultGUI] = helper_exportQuantities(true, 'dicomRtDoseLegacyRoundTrip');
helper_assertImportedQuantities(exportDir, resultGUI);

function test_rtDoseRoundTripCodedEncoding
helper_skipOnOctave();
[exportDir, resultGUI] = helper_exportQuantities(false, 'dicomRtDoseCodedRoundTrip');
helper_assertImportedQuantities(exportDir, resultGUI);

function test_rtDoseImportWithoutDoseComment
% an RTDose without Dose Comment is named by its own Dose Type, not by the comment of the file before
helper_skipOnOctave();
testData = load('protons_testData.mat');
resultGUI = struct('LET', 2 * rand(testData.ct.cubeDim), 'physicalDose', rand(testData.ct.cubeDim));
h = matRad_DicomExporter(testData.ct, testData.cst, testData.pln, testData.stf, resultGUI);
h.dicomDir = helper_temporaryFolder('dicomRtDoseWithoutComment');
h.matRad_exportDicom();

doseFile = dir(fullfile(h.dicomDir, 'RTDose_2_physicalDose.dcm'));
doseFile = fullfile(doseFile.folder, doseFile.name);
info = dicominfo(doseFile, 'UseDictionaryVR', true);
doseCube = dicomread(doseFile);
dicomwrite(doseCube, doseFile, rmfield(info, 'DoseComment'), 'CreateMode', 'copy');

importer = matRad_DicomImporter(h.dicomDir);
importer.matRad_importDicom();
assertTrue(isfield(importer.resultGUI, 'LET'));
assertTrue(isfield(importer.resultGUI, 'physicalDose'));
assertFalse(isfield(importer.resultGUI, 'LET_1'));

function test_extendDicomDictionaryFromReadOnlyDictionary
% the dictionary of a Matlab installation may be read-only (e.g. on CI runners)
helper_skipOnOctave();
dictionaryBefore = dicomdict('get');
restoreDictionary = onCleanup(@() dicomdict('set', dictionaryBefore));

readOnlyDictionary = fullfile(helper_temporaryFolder('dicomReadOnlyDictionary'), 'dicom-dict.txt');
copyfile(dictionaryBefore, readOnlyDictionary, 'f');
fileattrib(readOnlyDictionary, '-w');
makeWritable = onCleanup(@() fileattrib(readOnlyDictionary, '+w'));
dicomdict('set', readOnlyDictionary);

dictionaryCleanup = matRad_DicomExporter.extendDicomDictionary(); %#ok<NASGU>
assertEqual(dicomlookup('3004', '0024'), 'RTDoseIntentCodeSequence');
clear dictionaryCleanup;
assertEqual(dicomdict('get'), readOnlyDictionary);

% Helper functions
function helper_skipOnOctave()
matRad_cfg = MatRad_Config.instance();
if matRad_cfg.isOctave
    moxunit_throw_test_skipped_exception('RTDose export is not supported in Octave');
end

function [exportDir, resultGUI] = helper_exportQuantities(legacyEncoding, folderName)
testData = load('protons_testData.mat');
names = {'physicalDose', 'RBExDose', 'LET', 'RBE', 'alpha', 'beta', 'effect', 'BED', 'physicalDose_beam1', 'LET_beam1'};
resultGUI = struct();
for i = 1:numel(names)
    resultGUI.(names{i}) = i * rand(testData.ct.cubeDim);
end
h = matRad_DicomExporter(testData.ct, testData.cst, testData.pln, testData.stf, resultGUI);
h.rtDoseLegacyEncoding = legacyEncoding;
h.dicomDir = helper_temporaryFolder(folderName);
h.matRad_exportDicom();
exportDir = h.dicomDir;

function info = helper_readDose(exportDir, doseName)
doseFile = dir(fullfile(exportDir, ['RTDose_*_' doseName '.dcm']));
assertEqual(numel(doseFile), 1);
dictionaryCleanup = matRad_DicomExporter.extendDicomDictionary(); %#ok<NASGU>
info = dicominfo(fullfile(doseFile.folder, doseFile.name), 'UseDictionaryVR', true);

function helper_assertCode(codeSequence, codeValue, codingScheme)
assertEqual(codeSequence.Item_1.CodeValue, codeValue);
assertEqual(codeSequence.Item_1.CodingSchemeDesignator, codingScheme);

function helper_assertImportedQuantities(exportDir, resultGUI)
importer = matRad_DicomImporter(exportDir);
importer.matRad_importDicom();
names = fieldnames(resultGUI);
for i = 1:numel(names)
    assertTrue(isfield(importer.resultGUI, names{i}), sprintf('''%s'' not imported', names{i}));
    expected = resultGUI.(names{i});
    tolerance = 2 * max(expected(:)) / double(intmax('uint16')); % uint16 quantization
    assertElementsAlmostEqual(importer.resultGUI.(names{i}), expected, 'absolute', tolerance);
end
assertFalse(isfield(importer.resultGUI, 'unknownQuantity'));
