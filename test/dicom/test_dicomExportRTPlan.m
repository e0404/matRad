function test_suite = test_dicomExportRTPlan
% Tests for the DICOM RTPlan export of matRad_DicomExporter

test_functions = localfunctions(); %#ok<NASGU>

initTestSuite;

function test_rtPlanExportLockedByDefault
matRad_cfg = MatRad_Config.instance();
assertFalse(matRad_cfg.allowDicomRtPlanExport);

testData = load('protons_testData.mat');
h = matRad_DicomExporter(testData.ct, testData.cst, testData.pln, testData.stf, testData.resultGUI);
h.dicomDir = helper_temporaryFolder('dicomRTPlanLocked');
assertFalse(h.enableRtPlanExport);

% the full export skips the plan, the direct call raises the safeguard error
h.matRad_exportDicom();
assertTrue(isempty(dir(fullfile(h.dicomDir, [h.rtPlanFilePrefix '.dcm']))));
assertExceptionThrown(@() h.matRad_exportDicomRTPlan());

function test_rtPlanExportEnabledByConfig
cleanup = helper_setAllowDicomRtPlanExport(true); %#ok<NASGU>
testData = load('protons_testData.mat');
h = matRad_DicomExporter(testData.ct, testData.cst, testData.pln, testData.stf, testData.resultGUI);
assertTrue(h.enableRtPlanExport);

function test_rtPlanExportProtons
helper_checkIonPlanExport('protons', 'PROTON');

function test_rtPlanExportCarbon
info = helper_checkIonPlanExport('carbon', 'ION');
assertEqual(double(info.IonBeamSequence.Item_1.RadiationMassNumber), 12);
assertEqual(double(info.IonBeamSequence.Item_1.RadiationAtomicNumber), 6);

function test_rtPlanExportHelium
info = helper_checkIonPlanExport('helium', 'ION');
assertEqual(double(info.IonBeamSequence.Item_1.RadiationMassNumber), 4);
assertEqual(double(info.IonBeamSequence.Item_1.RadiationAtomicNumber), 2);

function test_rtPlanExportIonsMU
helper_skipOnOctave();
cleanup = helper_setAllowDicomRtPlanExport(true); %#ok<NASGU>
testData = load('protons_testData.mat');
w = rand(size(testData.resultGUI.w));

info = helper_exportRtPlan(testData, w, 'dicomRTPlanMU', 'MU');

beamSeq = info.IonBeamSequence.Item_1;
assertEqual(strtrim(beamSeq.PrimaryDosimeterUnit), 'MU');
numParticlesPerMU = 1e6; % test data machine
assertElementsAlmostEqual(beamSeq.FinalCumulativeMetersetWeight, ...
                          sum(w(1:testData.stf(1).totalNumOfBixels)) * 1e6 / numParticlesPerMU, 'relative', 1e-5);

function test_rtPlanReexportOfImportedPlan
% a re-exported imported plan gets new identifiers, which the RTDoses reference, and is unapproved
helper_skipOnOctave();
cleanup = helper_setAllowDicomRtPlanExport(true); %#ok<NASGU>
testData = load('protons_testData.mat');
h = matRad_DicomExporter(testData.ct, testData.cst, testData.pln, testData.stf, testData.resultGUI);
h.dicomDir = helper_temporaryFolder('dicomRTPlanImportedOriginal');
h.rtPlanLabel = 'importedLabel';
h.matRad_exportDicom();
originalPlan = helper_readRtPlan(h);

importer = matRad_DicomImporter(h.dicomDir);
importer.matRad_importDicom();
assertTrue(isfield(importer.pln.DicomInfo, 'Meta'));

reexport = matRad_DicomExporter(importer.ct, importer.cst, importer.pln, importer.stf, importer.resultGUI);
reexport.dicomDir = helper_temporaryFolder('dicomRTPlanImportedReexport');
reexport.matRad_exportDicom();
planInfo = helper_readRtPlan(reexport);

assertFalse(strcmp(planInfo.SOPInstanceUID, originalPlan.SOPInstanceUID));
assertEqual(planInfo.FrameOfReferenceUID, reexport.FrameOfReferenceUID);
assertEqual(strtrim(planInfo.ApprovalStatus), 'UNAPPROVED');
assertEqual(strtrim(planInfo.RTPlanLabel), 'importedLabel');
helper_checkRtDoseReferences(reexport, planInfo);

function test_rtPlanExportIonsOmitsZeroWeightSpots
helper_skipOnOctave();
cleanup = helper_setAllowDicomRtPlanExport(true); %#ok<NASGU>
testData = load('carbon_testData.mat');
w = testData.resultGUI.w;
w(1:2:end) = 0;

info = helper_exportRtPlan(testData, w, 'dicomRTPlanZeroWeights', 'NP');

beamNames = fieldnames(info.IonBeamSequence);
numOfSpots = 0;
for i = 1:numel(beamNames)
    [spots, ~] = helper_collectExportedSpots(info.IonBeamSequence.(beamNames{i}));
    numOfSpots = numOfSpots + size(spots, 1);
    assertTrue(all(spots(:, 4) > 0));
end
assertEqual(numOfSpots, nnz(w));

function test_rtPlanExportIonsRangeShifter
helper_skipOnOctave();
cleanup = helper_setAllowDicomRtPlanExport(true); %#ok<NASGU>
testData = load('protons_testData.mat');
sad = testData.stf(1).SAD;
for k = 1:numel(testData.stf(1).ray(1).energy)
    testData.stf(1).ray(1).rangeShifter(k) = struct('ID', 3, 'eqThickness', 20, 'sourceRashiDistance', sad - 500);
end

info = helper_exportRtPlan(testData, testData.resultGUI.w, 'dicomRTPlanRangeShifter', 'NP');

beamSeq = info.IonBeamSequence.Item_1;
assertEqual(double(beamSeq.NumberOfRangeShifters), 1);
assertEqual(double(beamSeq.RangeShifterSequence.Item_1.RangeShifterNumber), 3);

ctrlNames = fieldnames(beamSeq.IonControlPointSequence);
numOfIn = 0;
for j = 1:numel(ctrlNames)
    ctrlPoint = beamSeq.IonControlPointSequence.(ctrlNames{j});
    if ~isfield(ctrlPoint, 'RangeShifterSettingsSequence')
        continue
    end
    setting = ctrlPoint.RangeShifterSettingsSequence.Item_1;
    if strcmp(strtrim(setting.RangeShifterSetting), 'IN')
        numOfIn = numOfIn + 1;
        assertEqual(double(ctrlPoint.NumberOfScanSpotPositions), 1);
        assertElementsAlmostEqual(double(setting.RangeShifterWaterEquivalentThickness), 20);
        assertElementsAlmostEqual(double(setting.IsocenterToRangeShifterDistance), 500);
    end
end
assertEqual(numOfIn, numel(testData.stf(1).ray(1).energy));

% Beams without range shifter do not write any
assertEqual(double(info.IonBeamSequence.Item_2.NumberOfRangeShifters), 0);

function test_rtPlanExportPhotons
helper_skipOnOctave();
cleanup = helper_setAllowDicomRtPlanExport(true); %#ok<NASGU>
testData = load('photons_testData.mat');
resultGUI = matRad_sequencing(testData.resultGUI, testData.stf, testData.pln, testData.dij);

h = matRad_DicomExporter(testData.ct, testData.cst, testData.pln, testData.stf, resultGUI);
h.dicomDir = helper_temporaryFolder('dicomRTPlanPhotons');
h.matRad_exportDicom();

info = helper_readRtPlan(h);
assertEqual(info.SOPClassUID, matRad_DicomExporter.rtPlanClassUID);
helper_checkRtDoseReferences(h, info);
assertTrue(isfield(info, 'BeamSequence'));
assertFalse(isfield(info, 'IonBeamSequence'));
beamNames = fieldnames(info.BeamSequence);
assertEqual(numel(beamNames), numel(testData.stf));
for i = 1:numel(beamNames)
    beamSeq = info.BeamSequence.(beamNames{i});
    numOfShapes = resultGUI.apertureInfo.beam(i).numOfShapes;
    assertEqual(double(beamSeq.NumberOfControlPoints), 2 * numOfShapes);
    assertEqual(numel(fieldnames(beamSeq.ControlPointSequence)), 2 * numOfShapes);
    assertElementsAlmostEqual(beamSeq.ControlPointSequence.Item_1.GantryAngle, testData.stf(i).gantryAngle);
    assertElementsAlmostEqual(beamSeq.FinalCumulativeMetersetWeight, ...
                              sum([resultGUI.apertureInfo.beam(i).shape.weight]), 'relative', 1e-5);
    assertElementsAlmostEqual(info.FractionGroupSequence.Item_1.ReferencedBeamSequence.(beamNames{i}).BeamMeterset, ...
                              beamSeq.FinalCumulativeMetersetWeight, 'relative', 1e-5);
end

function test_rtPlanPhotonsRoundTrip
% the imported field shapes are the exported apertures
helper_skipOnOctave();
cleanup = helper_setAllowDicomRtPlanExport(true); %#ok<NASGU>
testData = load('photons_testData.mat');
resultGUI = matRad_sequencing(testData.resultGUI, testData.stf, testData.pln, testData.dij);
h = matRad_DicomExporter(testData.ct, testData.cst, testData.pln, testData.stf, resultGUI);
h.dicomDir = helper_temporaryFolder('dicomRTPlanPhotonsRoundTrip');
h.matRad_exportDicom();

importer = matRad_DicomImporter(h.dicomDir);
importer.matRad_importDicom();
assertEqual(importer.pln.propStf.bixelWidth, 'field');
assertFalse(isfield(importer.pln.propStf, 'collimation'));
expected = matRad_FieldShape.fromApertures(testData.stf, resultGUI);
assertEqual(numel(importer.stf), numel(expected));
coords = matRad_FieldShape.getPixelCenters(80, 0.5);
for i = 1:numel(expected)
    ix = find([importer.stf.gantryAngle] == expected(i).gantryAngle & [importer.stf.couchAngle] == expected(i).couchAngle);
    assertEqual(numel(ix), 1);
    assertElementsAlmostEqual(matRad_FieldShape.getNetShape(importer.stf(ix).ray, coords), ...
                              matRad_FieldShape.getNetShape(expected(i).ray, coords), 'absolute', 1e-3);
end

% collimator angles, and isocenters of beams that are not sorted by angle
segments = importer.photonSegments;
[segments.collimatorAngle] = deal(30);
[segments([segments.beamIndex] == 1).gantryAngle] = deal(90);
[segments([segments.beamIndex] == 2).gantryAngle] = deal(45);
importer.photonSegments = segments;
importer.pln.propStf.isoCenter = [1 2 3; 4 5 6];
importer.matRad_importDicomSteeringPhotons();
assertEqual([importer.stf.gantryAngle], [45 90]);
assertEqual(vertcat(importer.stf.isoCenter), [4 5 6; 1 2 3]);
assertEqual(importer.pln.propStf.isoCenter, [4 5 6; 1 2 3]);
assertEqual(unique([importer.stf(1).ray.shapes.collimatorAngle]), 30);
assertFalse(isfield(importer.stf, 'arc'));

% the control point intervals of an arc are one beam each, also if two arcs
% share the gantry angle
segments = segments([1 1 1]);
[segments.gantryAngle] = deal(5, 359, 5);
[segments.gantryAngleBorders] = deal([2 8], [356 362], [8 2]);
importer.photonSegments = segments;
importer.matRad_importDicomSteeringPhotons();
assertEqual([importer.stf.gantryAngle], [5 5 359]);
borders = arrayfun(@(s) s.arc.doseAngleBorders, importer.stf, 'UniformOutput', false);
assertEqual(vertcat(borders{:}), [2 8; 8 2; 356 362]);

function test_rtPlanExportPhotonsAsymmetricFieldMLC
% Leaf pairs must be placed at their position along IEC Y (= z in beam's
% eye view), also if the field is not symmetric around the isocenter
helper_skipOnOctave();
cleanup = helper_setAllowDicomRtPlanExport(true); %#ok<NASGU>
testData = load('photons_testData.mat');
stf = testData.stf;
w = testData.resultGUI.w;

% remove the most superior row of rays of the first beam
rayPos = reshape([stf(1).ray.rayPos_bev], 3, [])';
isRemoved = rayPos(:, 3) == max(rayPos(:, 3));
stf(1).ray(isRemoved) = [];
stf(1).numOfRays = numel(stf(1).ray);
stf(1).numOfBixelsPerRay = ones(1, stf(1).numOfRays);
stf(1).totalNumOfBixels = stf(1).numOfRays;
w([isRemoved; false(numel(w) - numel(isRemoved), 1)]) = [];
rayPos = rayPos(~isRemoved, :);
assertTrue(abs(max(rayPos(:, 3)) + min(rayPos(:, 3))) > 0);

resultGUI = testData.resultGUI;
resultGUI.w = w;
resultGUI = matRad_sequencing(resultGUI, stf, testData.pln);

h = matRad_DicomExporter(testData.ct, testData.cst, testData.pln, stf, resultGUI);
h.dicomDir = helper_temporaryFolder('dicomRTPlanPhotonsMLC');
h.matRad_exportDicom();
info = helper_readRtPlan(h);

beamSeq = info.BeamSequence.Item_1;
boundaries = double(beamSeq.BeamLimitingDeviceSequence.Item_1.LeafPositionBoundaries(:));
numOfPairs = double(beamSeq.BeamLimitingDeviceSequence.Item_1.NumberOfLeafJawPairs);
assertEqual(numel(boundaries), numOfPairs + 1);
assertTrue(all(diff(boundaries) > 0));
pairCenters = (boundaries(1:end - 1) + boundaries(2:end)) / 2;

bixelWidth = stf(1).bixelWidth;
apertures = resultGUI.apertureInfo.beam(1);
ctrlNames = fieldnames(beamSeq.ControlPointSequence);
for iShape = 1:apertures.numOfShapes
    positions = double(beamSeq.ControlPointSequence.(ctrlNames{2 * iShape - 1}).BeamLimitingDevicePositionSequence.Item_1.LeafJawPositions(:));
    % the leaves do not move while the shape is delivered
    finalPositions = double(beamSeq.ControlPointSequence.(ctrlNames{2 * iShape}).BeamLimitingDevicePositionSequence.Item_1.LeafJawPositions(:));
    assertEqual(positions, finalPositions);
    leftLeafPos = positions(1:numOfPairs);
    rightLeafPos = positions(numOfPairs + 1:end);

    % open leaf pairs lie within the field
    isOpen = rightLeafPos > leftLeafPos;
    assertTrue(any(isOpen));
    assertTrue(all(pairCenters(isOpen) >= min(rayPos(:, 3)) - bixelWidth / 2));
    assertTrue(all(pairCenters(isOpen) <= max(rayPos(:, 3)) + bixelWidth / 2));

    % and carry the leaf positions of the aperture row at their position
    shape = apertures.shape(iShape);
    rowPos = min(apertures.leafPairPos) + (0:numel(shape.leftLeafPos) - 1)' * bixelWidth;
    for iRow = 1:numel(rowPos)
        [~, pairIx] = min(abs(pairCenters - rowPos(iRow)));
        assertElementsAlmostEqual(leftLeafPos(pairIx), shape.leftLeafPos(iRow), 'absolute', 1e-4);
        assertElementsAlmostEqual(rightLeafPos(pairIx), shape.rightLeafPos(iRow), 'absolute', 1e-4);
    end
end

function test_rtPlanExportPhotonsRequiresSequencing
helper_skipOnOctave();
cleanup = helper_setAllowDicomRtPlanExport(true); %#ok<NASGU>
testData = load('photons_testData.mat');
h = matRad_DicomExporter(testData.ct, testData.cst, testData.pln, testData.stf, testData.resultGUI);
h.dicomDir = helper_temporaryFolder('dicomRTPlanPhotonsUnsequenced');
assertExceptionThrown(@() h.matRad_exportDicomRTPlan());

% Helper functions
function helper_skipOnOctave()
matRad_cfg = MatRad_Config.instance();
if matRad_cfg.isOctave
    moxunit_throw_test_skipped_exception('RTPlan export is not supported in Octave');
end

function info = helper_readRtPlan(h)
fileName = fullfile(h.dicomDir, [h.rtPlanFilePrefix '.dcm']);
assertTrue(isfile(fileName));
info = dicominfo(fileName, 'UseDictionaryVR', true);
assertEqual(strtrim(info.Modality), 'RTPLAN');

function [info, h] = helper_exportRtPlan(testData, w, folderName, dosimeterUnit)
resultGUI = testData.resultGUI;
resultGUI.w = w;
h = matRad_DicomExporter(testData.ct, testData.cst, testData.pln, testData.stf, resultGUI);
h.dicomDir = helper_temporaryFolder(folderName);
h.rtPlanIonDosimeterUnit = dosimeterUnit;
h.matRad_exportDicom();
info = helper_readRtPlan(h);

function [spots, layerEnergies] = helper_collectExportedSpots(beamSeq)
% returns [x y energy weight] of all spots with positive weight and the
% energies of all control points carrying weights
ctrlNames = fieldnames(beamSeq.IonControlPointSequence);
spots = zeros(0, 4);
layerEnergies = [];
for j = 1:numel(ctrlNames)
    ctrlPoint = beamSeq.IonControlPointSequence.(ctrlNames{j});
    assertEqual(double(ctrlPoint.ControlPointIndex), j - 1);
    weights = double(ctrlPoint.ScanSpotMetersetWeights(:));
    if ~any(weights)
        continue
    end
    positions = reshape(double(ctrlPoint.ScanSpotPositionMap), 2, [])';
    energy = double(ctrlPoint.NominalBeamEnergy);
    spots = [spots; positions, energy * ones(numel(weights), 1), weights]; %#ok<AGROW>
    layerEnergies(end + 1) = energy; %#ok<AGROW>
end

function info = helper_checkIonPlanExport(radiationMode, dicomRadiationType)
helper_skipOnOctave();
cleanup = helper_setAllowDicomRtPlanExport(true); %#ok<NASGU>
testData = load([radiationMode '_testData.mat']);
stf = testData.stf;
w = rand(size(testData.resultGUI.w)) + 0.1;

[info, h] = helper_exportRtPlan(testData, w, ['dicomRTPlan_' radiationMode], 'NP');

assertEqual(info.SOPClassUID, matRad_DicomExporter.rtIonPlanClassUID);
assertTrue(isfield(info, 'PositionReferenceIndicator'));
helper_checkRtDoseReferences(h, info);
assertTrue(isfield(info, 'IonBeamSequence'));
assertFalse(isfield(info, 'BeamSequence'));
assertEqual(double(info.FractionGroupSequence.Item_1.NumberOfFractionsPlanned), testData.pln.numOfFractions);
assertTrue(isfield(info, 'ReferencedStructureSetSequence'));

beamNames = fieldnames(info.IonBeamSequence);
assertEqual(numel(beamNames), numel(stf));

bixelOffset = 0;
for i = 1:numel(stf)
    beamSeq = info.IonBeamSequence.(beamNames{i});
    assertEqual(strtrim(beamSeq.RadiationType), dicomRadiationType);
    assertEqual(strtrim(beamSeq.ScanMode), 'MODULATED');
    assertEqual(strtrim(beamSeq.PrimaryDosimeterUnit), 'NP');

    firstCtrlPoint = beamSeq.IonControlPointSequence.Item_1;
    assertElementsAlmostEqual(firstCtrlPoint.GantryAngle, stf(i).gantryAngle);
    assertElementsAlmostEqual(firstCtrlPoint.PatientSupportAngle, stf(i).couchAngle);
    assertElementsAlmostEqual(firstCtrlPoint.IsocenterPosition(:), stf(i).isoCenter(:));

    % expected spots from stf and weights: [x y energy weight]
    beamW = w(bixelOffset + (1:stf(i).totalNumOfBixels));
    bixelOffset = bixelOffset + stf(i).totalNumOfBixels;
    expectedSpots = zeros(0, 4);
    for j = 1:stf(i).numOfRays
        ray = stf(i).ray(j);
        numOfEnergies = numel(ray.energy);
        expectedSpots = [expectedSpots; repmat(ray.rayPos_bev([1 3]), numOfEnergies, 1), ray.energy(:), zeros(numOfEnergies, 1)]; %#ok<AGROW>
    end
    expectedSpots(:, 4) = beamW * 1e6;

    [spots, layerEnergies] = helper_collectExportedSpots(beamSeq);
    assertEqual(size(spots, 1), stf(i).totalNumOfBixels);
    assertElementsAlmostEqual(sortrows(spots), sortrows(expectedSpots), 'relative', 1e-5);

    % layers with descending energy, two control points per layer
    assertTrue(issorted(fliplr(layerEnergies)));
    assertEqual(double(beamSeq.NumberOfControlPoints), 2 * numel(layerEnergies));

    % meterset bookkeeping
    assertElementsAlmostEqual(beamSeq.FinalCumulativeMetersetWeight, sum(beamW) * 1e6, 'relative', 1e-5);
    lastCtrlPoint = beamSeq.IonControlPointSequence.(sprintf('Item_%d', beamSeq.NumberOfControlPoints));
    assertElementsAlmostEqual(lastCtrlPoint.CumulativeMetersetWeight, beamSeq.FinalCumulativeMetersetWeight, 'relative', 1e-5);
    assertElementsAlmostEqual(info.FractionGroupSequence.Item_1.ReferencedBeamSequence.(beamNames{i}).BeamMeterset, ...
                              beamSeq.FinalCumulativeMetersetWeight, 'relative', 1e-5);
end

function helper_checkRtDoseReferences(h, planInfo)
% the RTDoses reference the plan's SOP class, the fraction group and, for
% beam doses, the beam
doseFiles = dir(fullfile(h.dicomDir, [h.rtDoseFilePrefix '*.dcm']));
assertFalse(isempty(doseFiles));
for i = 1:numel(doseFiles)
    doseInfo = dicominfo(fullfile(doseFiles(i).folder, doseFiles(i).name), 'UseDictionaryVR', true);
    refPlan = doseInfo.ReferencedRTPlanSequence.Item_1;
    assertEqual(refPlan.ReferencedSOPClassUID, planInfo.SOPClassUID);
    assertEqual(refPlan.ReferencedSOPInstanceUID, planInfo.SOPInstanceUID);
    assertEqual(double(refPlan.ReferencedFractionGroupSequence.Item_1.ReferencedFractionGroupNumber), 1);
    beamToken = regexp(doseFiles(i).name, '_beam(\d+)', 'tokens', 'once');
    if ~isempty(beamToken)
        assertEqual(strtrim(doseInfo.DoseSummationType), 'BEAM_SESSION');
        assertEqual(double(refPlan.ReferencedFractionGroupSequence.Item_1.ReferencedBeamSequence.Item_1.ReferencedBeamNumber), ...
                    str2double(beamToken{1}));
    end
end
