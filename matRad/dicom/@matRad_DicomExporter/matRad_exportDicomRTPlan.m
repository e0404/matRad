function obj = matRad_exportDicomRTPlan(obj)
% matRad_exportDicomRTPlan exports the treatment plan as DICOM RTPlan.
% Function of matRad_DicomExporter. The beam sequence is written by a
% dedicated function per radiation modality:
%
% - photons: ``BeamSequence`` from the sequenced apertures in
%   ``resultGUI.apertureInfo`` (step & shoot IMRT, no VMAT).
% - protons, helium, carbon, oxygen: pencil beam scanning
%   ``IonBeamSequence`` from the stf and the bixel weights ``resultGUI.w``.
%   Spots are grouped into energy layers (by energy, spot size and range
%   shifter), ordered by descending energy and written as pairs of control
%   points. Spots with zero weight are omitted. The meterset is written in
%   number of particles (``NP``, ``w * 1e6``) or, if the exporter's
%   ``rtPlanIonDosimeterUnit`` is ``'MU'``, in matRad's monitor units
%   (``w * 1e6 / numParticlesPerMU``).
%
% Exported RTPlans MUST NOT be used clinically. The export is therefore
% locked by default and needs to be unlocked explicitly with
% ``MatRad_Config.instance().allowDicomRtPlanExport = true``.
%
% call:
%   dcmExpObj.matRad_exportDicomRTPlan()
%
% input:
%   obj:    matRad_DicomExporter instance with ct, pln, stf and resultGUI
%
% output:
%   obj:    matRad_DicomExporter instance with rtPlanMeta and
%           rtPlanExportStatus set
%
% References
%   - DICOM PS3.3, C.8.8.14 RT Beams Module & C.8.8.25 RT Ion Beams Module
%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Copyright 2015-2026 the matRad development team.
%
% This file is part of the matRad project. It is subject to the license
% terms in the LICENSE file found in the top-level directory of this
% distribution and at https://github.com/e0404/matRad/LICENSE.md. No part
% of the matRad project, including this file, may be copied, modified,
% propagated, or distributed except according to the terms contained in the
% LICENSE file.
%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

matRad_cfg = MatRad_Config.instance();

% Safeguard
if ~matRad_cfg.allowDicomRtPlanExport
    matRad_cfg.dispError(['You are trying to run the RTPlan DICOM export, which is locked by default! This safeguard makes sure that the ' ...
                          'export is not used unconsciously and that you are aware that exported RTPlans MUST NOT be used clinically. ' ...
                          'If you want to use it (at your own responsibility), unlock it with ' ...
                          'MatRad_Config.instance().allowDicomRtPlanExport = true.']);
end

if matRad_cfg.isOctave
    matRad_cfg.dispWarning('RTPlan export currently not supported by matRad running in Octave using the dicom package! Skipping...');
    return
end

if isempty(obj.pln) || isempty(obj.stf) || isempty(obj.resultGUI)
    matRad_cfg.dispError('RTPlan export requires pln, stf and resultGUI!');
end

matRad_cfg.dispInfo('Exporting RTPlan...\n');

% matRad's gantry & couch angles and the beam's eye view coordinates
% correspond to IEC 61217 for a head first supine patient only
if ~strcmpi(obj.PatientPosition, 'HFS')
    matRad_cfg.dispWarning(['Patient position is ''%s'', but matRad''s beam geometry corresponds to IEC 61217 gantry and patient ' ...
                            'support angles only for head first supine (HFS) patients. The exported beam geometry will be wrong!'], ...
                           obj.PatientPosition);
end

meta = matRad_createRtPlanMeta(obj);

% Reference to the RTStruct
if isstruct(obj.rtssMeta) && isfield(obj.rtssMeta, 'SOPInstanceUID')
    meta.ReferencedStructureSetSequence.Item_1.ReferencedSOPClassUID = obj.rtStructClassUID;
    meta.ReferencedStructureSetSequence.Item_1.ReferencedSOPInstanceUID = obj.rtssMeta.SOPInstanceUID;
else
    matRad_cfg.dispWarning('No exported RTStruct found, RTPlan will not reference a structure set!');
end

% ToleranceTableSequence - Optional, we do not write this

% Fraction Group Sequence
numOfBeams = numel(obj.stf);
meta.FractionGroupSequence.Item_1.FractionGroupNumber = 1;
meta.FractionGroupSequence.Item_1.NumberOfFractionsPlanned = obj.pln.numOfFractions;
meta.FractionGroupSequence.Item_1.NumberOfBeams = numOfBeams;
meta.FractionGroupSequence.Item_1.NumberOfBrachyApplicationSetups = 0;

% References to RTDoses exported before the plan. matRad_exportDicom exports the plan first, since
% RTDoses exported before can not reference the plan (Matlab assigns its SOP Instance UID on writing)
if ~isempty(obj.rtDoseMetas)
    matRad_cfg.dispWarning(['The RTDoses were exported before the RTPlan and do not reference it. ' ...
                            'Export the RTPlan first (as matRad_exportDicom does) to reference it from the RTDoses.']);
end
refDoseSeq = struct();
for i = 1:numel(obj.rtDoseMetas)
    currItemStr = sprintf('Item_%d', i);
    refDoseSeq.(currItemStr).ReferencedSOPInstanceUID = obj.rtDoseMetas(i).SOPInstanceUID;
    refDoseSeq.(currItemStr).ReferencedSOPClassUID = obj.rtDoseMetas(i).SOPClassUID;
end

if ~isempty(fieldnames(refDoseSeq))
    meta.ReferencedDoseSequence = refDoseSeq;
    meta.FractionGroupSequence.Item_1.ReferencedDoseSequence = refDoseSeq;
end

% Beam Sequence, written by the modality specific functions
switch obj.pln.radiationMode
    case 'photons'
        [meta.BeamSequence, beamMetersets] = matRad_createPhotonBeamSequence(obj);
    case {'protons', 'helium', 'carbon', 'oxygen'}
        [meta.IonBeamSequence, beamMetersets] = matRad_createIonBeamSequence(obj);
    otherwise
        matRad_cfg.dispError('RTPlan export is not supported for radiation mode ''%s''!', obj.pln.radiationMode);
end

% Patient Setup and references to the beams
for iBeam = 1:numOfBeams
    currBeamItemStr = sprintf('Item_%d', iBeam);
    meta.PatientSetupSequence.(currBeamItemStr) = struct('PatientPosition', obj.PatientPosition, ...
                                                         'PatientSetupNumber', iBeam, ...
                                                         'SetupTechniqueDescription', '');

    refBeamSeqItem = struct();
    refBeamSeqItem.BeamMeterset = beamMetersets(iBeam);
    refBeamSeqItem.ReferencedBeamNumber = iBeam;
    meta.FractionGroupSequence.Item_1.ReferencedBeamSequence.(currBeamItemStr) = refBeamSeqItem;
end

% write dicom file
fileName = fullfile(obj.dicomDir, [obj.rtPlanFilePrefix '.dcm']);
obj.rtPlanExportStatus = dicomwrite([], fileName, meta, 'CreateMode', 'copy');

% Matlab generates the SOP Instance UID when writing, get the one of the written plan for the
% references of the RTDoses
writtenInfo = dicominfo(fileName);
meta.SOPInstanceUID = writtenInfo.SOPInstanceUID;
meta.MediaStorageSOPInstanceUID = writtenInfo.MediaStorageSOPInstanceUID;
obj.rtPlanMeta = meta;

end

function meta = matRad_createRtPlanMeta(obj)
% matRad_createRtPlanMeta creates the general (non beam specific) RTPlan
% meta information. For an imported plan, its other information (e.g.
% plan label and name) is kept, but the plan is identified, dated and
% unapproved like a new matRad plan, so that the exported RTDoses and the
% other exported objects reference it consistently

meta = matRad_createNewRtPlanMeta(obj);

if isfield(obj.pln, 'DicomInfo') && isfield(obj.pln.DicomInfo, 'Meta')
    importedMeta = obj.pln.DicomInfo.Meta;
    % remove all sequences that are written from the current plan
    planSequences = {'BeamSequence', 'IonBeamSequence', 'FractionGroupSequence', 'PatientSetupSequence', ...
                     'ReferencedDoseSequence', 'ReferencedStructureSetSequence'};
    importedMeta = rmfield(importedMeta, planSequences(isfield(importedMeta, planSequences)));

    keepImported = {'RTPlanLabel', 'RTPlanName'};
    keepImported = keepImported(isfield(importedMeta, keepImported));
    newFields = setdiff(fieldnames(meta), keepImported);
    for i = 1:numel(newFields)
        importedMeta.(newFields{i}) = meta.(newFields{i});
    end
    meta = importedMeta;
end

end

function meta = matRad_createNewRtPlanMeta(obj)
% matRad_createNewRtPlanMeta creates the general RTPlan meta information
% of a plan exported by matRad

meta = struct();

% Class UID
meta.MediaStorageSOPClassUID = obj.getRtPlanClassUID();
meta.SOPClassUID             = obj.getRtPlanClassUID();
meta.FrameOfReferenceUID     = obj.FrameOfReferenceUID;
meta.PositionReferenceIndicator = '';

% Identifiers for this object (Matlab replaces the SOP Instance UID when writing)
meta.SOPInstanceUID             = dicomuid;
meta.MediaStorageSOPInstanceUID = meta.SOPInstanceUID;
meta.SeriesInstanceUID          = dicomuid;
meta.SeriesNumber               = 1;
meta.InstanceNumber             = 1;

currDate = now;
currDateStr = datestr(currDate, 'yyyymmdd');
currTimeStr = datestr(currDate, 'HHMMSS');
meta.InstanceCreationDate = currDateStr;
meta.InstanceCreationTime = currTimeStr;

% ID/Information about the Study
meta.StudyInstanceUID = obj.StudyInstanceUID;
meta.StudyID = obj.StudyID;
meta.StudyDate = obj.StudyDate;
meta.StudyTime = obj.StudyTime;

% Remaining Meta Data
meta.Modality = 'RTPLAN';
meta.Manufacturer = 'matRad';
meta.ManufacturerModelName = 'matRad DicomExport';
meta.SoftwareVersions = matRad_version();
meta.ReferringPhysicianName = obj.dicomName();
meta.OperatorsName = obj.OperatorsName;
meta.StationName = '';
meta.AccessionNumber = '';

meta.PatientName = obj.PatientName;
meta.PatientID = obj.PatientID;
meta.PatientBirthDate = obj.PatientBirthDate;
meta.PatientSex = obj.PatientSex;

meta.ApprovalStatus = 'UNAPPROVED';

meta.RTPlanLabel = obj.rtPlanLabel;
meta.RTPlanName  = obj.rtPlanName;
meta.RTPlanDate = currDateStr;
meta.RTPlanTime = currTimeStr;
meta.RTPlanGeometry = 'PATIENT';

end

function ctrlPoint = matRad_addInitialControlPointGeometry(ctrlPoint, beam)
% matRad_addInitialControlPointGeometry adds the beam geometry required in
% the first control point of a (ion) beam

ctrlPoint.GantryAngle = beam.gantryAngle;
ctrlPoint.GantryRotationDirection = 'NONE';
ctrlPoint.BeamLimitingDeviceAngle = 0;
ctrlPoint.BeamLimitingDeviceRotationDirection = 'NONE';
ctrlPoint.PatientSupportAngle = beam.couchAngle;
ctrlPoint.PatientSupportRotationDirection = 'NONE';
ctrlPoint.TableTopPitchAngle = 0;
ctrlPoint.TableTopPitchRotationDirection = 'NONE';
ctrlPoint.TableTopRollAngle = 0;
ctrlPoint.TableTopRollRotationDirection = 'NONE';
ctrlPoint.IsocenterPosition = beam.isoCenter(:);

end

function [beamSeq, beamMetersets] = matRad_createPhotonBeamSequence(obj)
% matRad_createPhotonBeamSequence creates the BeamSequence of a sequenced
% (step & shoot) photon plan from resultGUI.apertureInfo
%
% The meterset is written as absolute values: the cumulative meterset
% weights are the summed shape weights, and the final cumulative meterset
% weight equals the beam meterset in the fraction group sequence.

matRad_cfg = MatRad_Config.instance();

if ~isfield(obj.resultGUI, 'apertureInfo')
    matRad_cfg.dispError('Photon RTPlan export requires sequenced apertures (resultGUI.apertureInfo)!');
end
apertureInfo = obj.resultGUI.apertureInfo;

% Source to collimator distance
if isfield(apertureInfo, 'SCD')
    scd = apertureInfo.SCD;
else
    machine = matRad_loadMachine(obj.pln);
    scd = machine.meta.SCD;
end

numOfBeams = numel(obj.stf);
beamSeq = struct();
beamMetersets = zeros(numOfBeams, 1);

for iBeam = 1:numOfBeams
    matRad_cfg.dispInfo('\tBeam %d: ', iBeam);
    currBeamApertures = apertureInfo.beam(iBeam);

    beamSeqItem = struct();
    beamSeqItem.TreatmentMachineName = obj.pln.machine;
    beamSeqItem.PrimaryDosimeterUnit = 'MU';
    beamSeqItem.SourceAxisDistance = obj.stf(iBeam).SAD;
    beamSeqItem.BeamNumber = iBeam;
    beamSeqItem.BeamName = sprintf('Beam %d', iBeam);
    beamSeqItem.BeamType = 'DYNAMIC';
    beamSeqItem.RadiationType = 'PHOTON';
    beamSeqItem.TreatmentDeliveryType = 'TREATMENT';
    beamSeqItem.NumberOfWedges = 0;
    beamSeqItem.NumberOfCompensators = 0;
    beamSeqItem.NumberOfBoli = 0;
    beamSeqItem.NumberOfBlocks = 0;
    beamSeqItem.ReferencedPatientSetupNumber = iBeam;

    % Basic information about the collimator (no jaws for now). The leaf
    % pair boundaries ascend along IEC BEAM LIMITING DEVICE Y, which is z
    % in matRad's beam's eye view (collimator angle 0)
    if isfield(apertureInfo, 'leafBoundaries')
        leafBoundaries = apertureInfo.leafBoundaries(:)';
    else
        % TODO: this information should be added by the sequencers. Until
        % then, leaf pairs of bixel width with the central leaf pair
        % centered on the isocenter
        if iBeam == 1
            matRad_cfg.dispInfo('Leaf boundaries not specified in aperture info, assuming leaf width = bixel width!\n');
        end
        leafBoundaries = ((1:apertureInfo.numOfMLCLeafPairs + 1) - currBeamApertures.centralLeafPair - 0.5) * apertureInfo.bixelWidth;
    end
    leafPairIx = matRad_getDicomLeafPairIndices(currBeamApertures, apertureInfo.bixelWidth, leafBoundaries);

    beamSeqItem.BeamLimitingDeviceSequence.Item_1.RTBeamLimitingDeviceType = 'MLCX';
    beamSeqItem.BeamLimitingDeviceSequence.Item_1.NumberOfLeafJawPairs = numel(leafBoundaries) - 1;
    beamSeqItem.BeamLimitingDeviceSequence.Item_1.LeafPositionBoundaries = leafBoundaries;
    beamSeqItem.BeamLimitingDeviceSequence.Item_1.SourceToBeamLimitingDeviceDistance = scd;

    % Energy, currently can only be constant
    energy = unique([obj.stf(iBeam).ray.energy]);
    if numel(energy) > 1
        matRad_cfg.dispError('Multiple photon energies per beam are currently not supported!');
    end

    % IMRT shapes. Only step & shoot IMRT support, no VMAT. Each shape needs
    % a control point at its start and one at its end, since the leaves move
    % at constant speed between control points with different positions
    numOfShapes = currBeamApertures.numOfShapes;
    cumulativeMetersetWeight = 0;
    ctrlSeq = struct();
    for iShape = 1:numOfShapes
        currShape = currBeamApertures.shape(iShape);

        currCtrlSeqItem = struct();
        currCtrlSeqItem.ControlPointIndex = 2 * iShape - 2;
        if iShape == 1
            currCtrlSeqItem = matRad_addInitialControlPointGeometry(currCtrlSeqItem, obj.stf(iBeam));
            currCtrlSeqItem.TableTopEccentricAngle = 0;
            currCtrlSeqItem.TableTopEccentricRotationDirection = 'NONE';
        end
        currCtrlSeqItem.NominalBeamEnergy = energy;

        % closed leaf pairs (outside the field) meet at the central axis
        leftLeafPos = zeros(numel(leafBoundaries) - 1, 1);
        rightLeafPos = leftLeafPos;
        leftLeafPos(leafPairIx) = currShape.leftLeafPos;
        rightLeafPos(leafPairIx) = currShape.rightLeafPos;

        currCtrlSeqItem.BeamLimitingDevicePositionSequence.Item_1.RTBeamLimitingDeviceType = 'MLCX';
        currCtrlSeqItem.BeamLimitingDevicePositionSequence.Item_1.LeafJawPositions = [leftLeafPos; rightLeafPos];

        currCtrlSeqItem.CumulativeMetersetWeight = cumulativeMetersetWeight;
        ctrlSeq.(sprintf('Item_%d', 2 * iShape - 1)) = currCtrlSeqItem;

        cumulativeMetersetWeight = cumulativeMetersetWeight + currShape.weight;
        finalCtrlSeqItem = struct('ControlPointIndex', 2 * iShape - 1);
        finalCtrlSeqItem.BeamLimitingDevicePositionSequence = currCtrlSeqItem.BeamLimitingDevicePositionSequence;
        finalCtrlSeqItem.CumulativeMetersetWeight = cumulativeMetersetWeight;
        ctrlSeq.(sprintf('Item_%d', 2 * iShape)) = finalCtrlSeqItem;
    end

    beamSeqItem.NumberOfControlPoints = 2 * numOfShapes;
    beamSeqItem.ControlPointSequence = ctrlSeq;
    beamSeqItem.FinalCumulativeMetersetWeight = cumulativeMetersetWeight;

    beamSeq.(sprintf('Item_%d', iBeam)) = beamSeqItem;
    beamMetersets(iBeam) = cumulativeMetersetWeight;

    matRad_cfg.dispInfo('exported %d Control Points.\n', 2 * numOfShapes);
end

end

function leafPairIx = matRad_getDicomLeafPairIndices(beamApertures, bixelWidth, leafBoundaries)
% matRad_getDicomLeafPairIndices maps the leaf pairs of matRad's apertures
% to DICOM leaf pair indices
%
% The shapes store one leaf position per aperture row, ordered by
% ascending z in beam's eye view (rows start at the lowest leaf pair
% position). DICOM leaf pairs are ordered along ascending IEC BEAM
% LIMITING DEVICE Y (= z), given by the leaf position boundaries.

matRad_cfg = MatRad_Config.instance();

numOfRows = numel(beamApertures.shape(1).leftLeafPos);
rowPos = min(beamApertures.leafPairPos) + (0:numOfRows - 1)' * bixelWidth;

leafPairIx = zeros(numOfRows, 1);
for iRow = 1:numOfRows
    ix = find(leafBoundaries(1:end - 1) <= rowPos(iRow) & rowPos(iRow) < leafBoundaries(2:end), 1);
    if isempty(ix)
        matRad_cfg.dispError('Aperture row at %g mm lies outside of the MLC leaf position boundaries!', rowPos(iRow));
    end
    leafPairIx(iRow) = ix;
end

end

function [beamSeq, beamMetersets] = matRad_createIonBeamSequence(obj)
% matRad_createIonBeamSequence creates the IonBeamSequence of a pencil beam
% scanning particle plan from the stf and the bixel weights resultGUI.w

matRad_cfg = MatRad_Config.instance();

if ~isfield(obj.resultGUI, 'w')
    matRad_cfg.dispError('Particle RTPlan export requires the bixel weights resultGUI.w!');
end
w = obj.resultGUI.w(:);
if numel(w) ~= sum([obj.stf.totalNumOfBixels])
    matRad_cfg.dispError('Number of bixel weights (%d) does not match the stf (%d bixels)!', numel(w), sum([obj.stf.totalNumOfBixels]));
end

dosimeterUnit = upper(obj.rtPlanIonDosimeterUnit);
if ~any(strcmp(dosimeterUnit, {'NP', 'MU'}))
    matRad_cfg.dispError('Unknown dosimeter unit ''%s'' for the ion RTPlan export, use ''NP'' or ''MU''!', obj.rtPlanIonDosimeterUnit);
end

radiation = matRad_getIonRadiationType(obj.pln.radiationMode);

% The machine is needed to write the spot sizes
try
    machine = matRad_loadMachine(obj.pln);
catch
    machine = [];
end

numOfBeams = numel(obj.stf);
beamSeq = struct();
beamMetersets = zeros(numOfBeams, 1);
bixelOffset = 0;

for iBeam = 1:numOfBeams
    matRad_cfg.dispInfo('\tBeam %d: ', iBeam);
    beam = obj.stf(iBeam);

    beamW = w(bixelOffset + (1:beam.totalNumOfBixels));
    bixelOffset = bixelOffset + beam.totalNumOfBixels;

    spots = matRad_collectIonSpots(beam, beamW, machine, dosimeterUnit);
    if isempty(spots)
        matRad_cfg.dispError('Beam %d has no spots with positive weight and can not be exported!', iBeam);
    end
    if any(spots(:, 4) <= 0)
        matRad_cfg.dispWarning('Could not determine the spot size of beam %d from the machine, ScanningSpotSize is not exported!', iBeam);
    end

    beamSeqItem = struct();
    beamSeqItem.BeamNumber = iBeam;
    beamSeqItem.BeamName = sprintf('Beam %d', iBeam);
    beamSeqItem.BeamType = 'STATIC';
    beamSeqItem.RadiationType = radiation.type;
    if strcmp(radiation.type, 'ION')
        beamSeqItem.RadiationMassNumber = radiation.massNumber;
        beamSeqItem.RadiationAtomicNumber = radiation.atomicNumber;
        beamSeqItem.RadiationChargeState = radiation.atomicNumber;
    end
    beamSeqItem.ScanMode = 'MODULATED';
    beamSeqItem.TreatmentMachineName = obj.pln.machine;
    beamSeqItem.PrimaryDosimeterUnit = dosimeterUnit;
    beamSeqItem.VirtualSourceAxisDistances = matRad_getVirtualSourceAxisDistances(beam);
    beamSeqItem.TreatmentDeliveryType = 'TREATMENT';
    beamSeqItem.NumberOfWedges = 0;
    beamSeqItem.NumberOfCompensators = 0;
    beamSeqItem.NumberOfBoli = 0;
    beamSeqItem.NumberOfBlocks = 0;

    % Range shifters (ID 0 is no range shifter in matRad)
    rangeShifterIDs = unique(spots(spots(:, 5) > 0, 5));
    beamSeqItem.NumberOfRangeShifters = numel(rangeShifterIDs);
    for iRaShi = 1:numel(rangeShifterIDs)
        beamSeqItem.RangeShifterSequence.(sprintf('Item_%d', iRaShi)) = struct('RangeShifterNumber', rangeShifterIDs(iRaShi), ...
                                                                               'RangeShifterID', sprintf('RS%d', rangeShifterIDs(iRaShi)), ...
                                                                               'RangeShifterType', 'BINARY');
    end

    beamSeqItem.NumberOfLateralSpreadingDevices = 0;
    beamSeqItem.NumberOfRangeModulators = 0;
    beamSeqItem.PatientSupportType = 'TABLE';
    beamSeqItem.ReferencedPatientSetupNumber = iBeam;

    [ctrlSeq, numOfCtrlPoints, finalMeterset] = matRad_createIonControlPointSequence(beam, spots, rangeShifterIDs);

    beamSeqItem.NumberOfControlPoints = numOfCtrlPoints;
    beamSeqItem.IonControlPointSequence = ctrlSeq;
    beamSeqItem.FinalCumulativeMetersetWeight = finalMeterset;

    beamSeq.(sprintf('Item_%d', iBeam)) = beamSeqItem;
    beamMetersets(iBeam) = finalMeterset;

    matRad_cfg.dispInfo('exported %d spots in %d Control Points.\n', size(spots, 1), numOfCtrlPoints);
end

end

function radiation = matRad_getIonRadiationType(radiationMode)
% matRad_getIonRadiationType returns the DICOM radiation type and particle
% mass & atomic number of a matRad particle radiation mode

switch radiationMode
    case 'protons'
        radiation = struct('type', 'PROTON', 'massNumber', 1, 'atomicNumber', 1);
    case 'helium'
        radiation = struct('type', 'ION', 'massNumber', 4, 'atomicNumber', 2);
    case 'carbon'
        radiation = struct('type', 'ION', 'massNumber', 12, 'atomicNumber', 6);
    case 'oxygen'
        radiation = struct('type', 'ION', 'massNumber', 16, 'atomicNumber', 8);
    otherwise
        matRad_cfg = MatRad_Config.instance();
        matRad_cfg.dispError('Unknown particle radiation mode ''%s''!', radiationMode);
end

end

function vsad = matRad_getVirtualSourceAxisDistances(beam)
% matRad_getVirtualSourceAxisDistances returns the virtual source axis
% distances in x and y, which might be different for imported plans

if isfield(beam, 'SAD_x') && isfield(beam, 'SAD_y') && ~isempty(beam.SAD_x) && ~isempty(beam.SAD_y)
    vsad = [beam.SAD_x; beam.SAD_y];
else
    vsad = [beam.SAD; beam.SAD];
end

end

function spots = matRad_collectIonSpots(beam, w, machine, dosimeterUnit)
% matRad_collectIonSpots collects all spots of a beam with positive weight
%
% output:
%   spots:  [numOfSpots x 8] matrix with the columns
%           x, y (bev at isocenter), energy, spot size FWHM (0 if unknown),
%           range shifter ID, water equivalent thickness, isocenter to
%           range shifter distance, meterset weight

if ~isempty(machine) && isfield(machine.data, 'initFocus')
    machineEnergies = [machine.data.energy];
else
    machineEnergies = [];
end

spots = zeros(beam.totalNumOfBixels, 8);
ix = 0;
usedDefaultMU = false;
for iRay = 1:beam.numOfRays
    ray = beam.ray(iRay);
    for iBixel = 1:numel(ray.energy)
        ix = ix + 1;

        raShi = [0 0 0];
        if isfield(ray, 'rangeShifter') && numel(ray.rangeShifter) >= iBixel && ray.rangeShifter(iBixel).ID > 0
            raShi = [ray.rangeShifter(iBixel).ID, ray.rangeShifter(iBixel).eqThickness, ...
                     beam.SAD - ray.rangeShifter(iBixel).sourceRashiDistance];
        end

        numParticles = w(ix) * 1e6;
        if strcmp(dosimeterUnit, 'MU')
            [numParticlesPerMU, isDefault] = matRad_getNumParticlesPerMU(ray, iBixel, machine);
            usedDefaultMU = usedDefaultMU || isDefault;
            meterset = numParticles / numParticlesPerMU;
        else
            meterset = numParticles;
        end

        spots(ix, :) = [ray.rayPos_bev(1), ray.rayPos_bev(3), ray.energy(iBixel), ...
                        matRad_getIonSpotSize(ray, iBixel, machine, machineEnergies), raShi, meterset];
    end
end

spots = spots(spots(:, 8) > 0, :);

if usedDefaultMU
    matRad_cfg = MatRad_Config.instance();
    matRad_cfg.dispWarning(['Neither the stf nor the machine provide the number of particles per MU, ' ...
                            'the MU are exported with 1e6 particles per MU!']);
end

end

function [numParticlesPerMU, isDefault] = matRad_getNumParticlesPerMU(ray, iBixel, machine)
% matRad_getNumParticlesPerMU returns the number of particles per MU of a
% bixel: from the stf (set by the dose calculation), otherwise from the
% MU calibration of the machine (e.g. for imported plans), otherwise the
% default of 1e6

isDefault = false;
if isfield(ray, 'numParticlesPerMU') && numel(ray.numParticlesPerMU) >= iBixel
    numParticlesPerMU = ray.numParticlesPerMU(iBixel);
elseif matRad_DicomImporter.machineHasNumParticlesPerMU(machine)
    numParticlesPerMU = matRad_DicomImporter.getNumParticlesPerMU(ray.energy(iBixel), machine);
else
    numParticlesPerMU = 1e6;
    isDefault = true;
end

end

function fwhm = matRad_getIonSpotSize(ray, iBixel, machine, machineEnergies)
% matRad_getIonSpotSize returns the spot size (FWHM at isocenter) of a
% bixel, either stored in the stf (imported plans) or from the machine

fwhm = 0;
if isfield(ray, 'focusFWHM') && numel(ray.focusFWHM) >= iBixel
    fwhm = ray.focusFWHM(iBixel);
elseif ~isempty(machineEnergies) && isfield(ray, 'focusIx')
    energyIx = find(abs(machineEnergies - ray.energy(iBixel)) < 1e-4, 1);
    if ~isempty(energyIx)
        fwhm = machine.data(energyIx).initFocus.SisFWHMAtIso(ray.focusIx(iBixel));
    end
end

end

function [ctrlSeq, numOfCtrlPoints, cumulativeMeterset] = matRad_createIonControlPointSequence(beam, spots, rangeShifterIDs)
% matRad_createIonControlPointSequence groups the spots into energy layers
% (energy, spot size, range shifter) with descending energy, and writes
% two control points per layer: the first one carries the spot weights,
% the second one (zero weights) closes the layer with the cumulative
% meterset weight

[layers, ~, spotLayerIx] = unique(spots(:, 3:7), 'rows');
[~, layerOrder] = sort(layers(:, 1), 'descend');

ctrlSeq = struct();
cumulativeMeterset = 0;
numOfCtrlPoints = 0;

for iLayer = 1:numel(layerOrder)
    layer = layers(layerOrder(iLayer), :);
    layerSpots = spots(spotLayerIx == layerOrder(iLayer), :);

    % opening control point with the spot weights
    ctrlPoint = struct('ControlPointIndex', numOfCtrlPoints);
    if numOfCtrlPoints == 0
        ctrlPoint = matRad_addInitialControlPointGeometry(ctrlPoint, beam);
        ctrlPoint.GantryPitchAngle = 0;
        ctrlPoint.GantryPitchRotationDirection = 'NONE';
    end
    ctrlPoint = matRad_addIonLayerAttributes(ctrlPoint, layer, layerSpots(:, 1:2), cumulativeMeterset, layerSpots(:, 8));
    if ~isempty(rangeShifterIDs)
        ctrlPoint.RangeShifterSettingsSequence = matRad_createRangeShifterSettings(layer(3:5), rangeShifterIDs);
    end

    numOfCtrlPoints = numOfCtrlPoints + 1;
    ctrlSeq.(sprintf('Item_%d', numOfCtrlPoints)) = ctrlPoint;

    % closing control point of the layer
    cumulativeMeterset = cumulativeMeterset + sum(layerSpots(:, 8));
    ctrlPoint = struct('ControlPointIndex', numOfCtrlPoints);
    ctrlPoint = matRad_addIonLayerAttributes(ctrlPoint, layer, layerSpots(:, 1:2), cumulativeMeterset, zeros(size(layerSpots, 1), 1));

    numOfCtrlPoints = numOfCtrlPoints + 1;
    ctrlSeq.(sprintf('Item_%d', numOfCtrlPoints)) = ctrlPoint;
end

end

function ctrlPoint = matRad_addIonLayerAttributes(ctrlPoint, layer, spotPositions, cumulativeMeterset, spotWeights)
% matRad_addIonLayerAttributes adds energy, spot tune, spot positions and
% meterset weights of an energy layer to an ion control point

ctrlPoint.NominalBeamEnergy = layer(1);
ctrlPoint.CumulativeMetersetWeight = cumulativeMeterset;
if layer(2) > 0
    ctrlPoint.ScanSpotTuneID = sprintf('%g', layer(2));
    ctrlPoint.ScanningSpotSize = [layer(2); layer(2)];
else
    ctrlPoint.ScanSpotTuneID = 'matRad';
end
ctrlPoint.NumberOfScanSpotPositions = size(spotPositions, 1);
ctrlPoint.ScanSpotPositionMap = reshape(spotPositions', [], 1);
ctrlPoint.ScanSpotMetersetWeights = spotWeights;
ctrlPoint.NumberOfPaintings = 1;

end

function settingsSeq = matRad_createRangeShifterSettings(layerRaShi, rangeShifterIDs)
% matRad_createRangeShifterSettings writes the settings of all range
% shifters of the beam for a layer. The range shifter used in the layer
% (if any) comes first.
%
% input:
%   layerRaShi:         [ID, water equivalent thickness, isocenter to range
%                       shifter distance] of the layer, ID 0 if none
%   rangeShifterIDs:    IDs of all range shifters of the beam

isIn = rangeShifterIDs == layerRaShi(1);
orderedIDs = [rangeShifterIDs(isIn); rangeShifterIDs(~isIn)];

settingsSeq = struct();
for i = 1:numel(orderedIDs)
    setting = struct();
    setting.ReferencedRangeShifterNumber = orderedIDs(i);
    if orderedIDs(i) == layerRaShi(1)
        setting.RangeShifterSetting = 'IN';
        setting.IsocenterToRangeShifterDistance = layerRaShi(3);
        setting.RangeShifterWaterEquivalentThickness = layerRaShi(2);
    else
        setting.RangeShifterSetting = 'OUT';
        setting.IsocenterToRangeShifterDistance = 0;
        setting.RangeShifterWaterEquivalentThickness = 0;
    end
    settingsSeq.(sprintf('Item_%d', i)) = setting;
end

end
