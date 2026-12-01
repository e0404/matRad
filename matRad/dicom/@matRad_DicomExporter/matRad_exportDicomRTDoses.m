function obj = matRad_exportDicomRTDoses(obj)
% matRad function to exportt resultGUI to dicom RT dose. 
% Function of matRad_DicomExporter
% 
% call:
%   matRad_DicomExporter.matRad_exportDicomRTDoses()
%
% References
%   -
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
matRad_cfg.dispInfo('Exporting DICOM RTDose...\n');

if matRad_cfg.isOctave
    matRad_cfg.dispWarning('RTDose export currently not supported by matRad running in Octave using the dicom package! Skipping...');
    return;
end

%% CT check
ct = obj.ct;
ct = matRad_getWorldAxes(ct);


%% Meta data
storageClass = obj.rtDoseClassUID;
meta.MediaStorageSOPClassUID = storageClass;
meta.SOPClassUID = storageClass;
meta.FrameOfReferenceUID = obj.FrameOfReferenceUID;
%TransferSyntaxUID = '1.2.840.10008.1.2.1'; %Explicit VR little endian?
%meta.TransferSyntaxUID = TransferSyntaxUID;

meta.Modality = 'RTDOSE';
meta.Manufacturer = '';

%Reference
%ID of the CT
meta.StudyInstanceUID = obj.StudyInstanceUID;
meta.StudyID = obj.StudyID; 

%Dates & Times
currDate = now;
currDateStr = datestr(currDate,'yyyymmdd');
currTimeStr = datestr(currDate,'HHMMSS');
meta.InstanceCreationDate = currDateStr;
meta.InstanceCreationTime = currTimeStr;
meta.StudyDate = obj.StudyDate;
meta.StudyTime = obj.StudyTime;

meta.PositionReferenceIndicator = '';


%Remaining stuff
meta.AccessionNumber = '';
meta.StationName = '';
meta.OperatorsName = obj.OperatorsName;
meta.ReferringPhysicianName = obj.dicomName();

meta.PatientName = obj.PatientName;
meta.PatientID = obj.PatientID;
meta.PatientBirthDate = obj.PatientBirthDate;
meta.PatientSex = obj.PatientSex;

%This RTDose series
meta.SeriesInstanceUID = dicomuid;

%Now image meta
resolution = ct.resolution;
meta.PixelSpacing = [resolution.y; resolution.x];
meta.SliceThickness = num2str(resolution.z);

meta.ImagePositionPatient = [ct.x(1); ct.y(1); ct.z(1)];
meta.ImageOrientationPatient = [1;0;0;0;1;0];


% No rescale attributes, RTDose values are scaled with DoseGridScaling

% RTDose is stored as multiframe image, the frames are located by the
% GridFrameOffsetVector (3004,000C) the FrameIncrementPointer points to
meta.NumberOfFrames = ct.cubeDim(3);
meta.FrameIncrementPointer = uint16([hex2dec('3004') hex2dec('000C')]);
meta.GridFrameOffsetVector = transpose(ct.z - ct.z(1));

%Referenced Plan
%This does currently not work well due to how Matlab creates UIDs by
%itself, we can not know the reference before it is written by the 
%RTPlanExport, which itself needs the RTDose UIDs.
%However, we need to set the ReferencedRTPlanSequence, because it is a
%conditionally required field according to the DICOM standard
try
    rtPlanUID = obj.rtPlanMeta.SOPInstanceUID;   
catch
    obj.rtPlanMeta = struct();
    obj.rtPlanMeta.SOPInstanceUID = dicomuid;
    obj.rtPlanMeta.SOPClassUID = obj.getRtPlanClassUID();
    rtPlanUID = obj.rtPlanMeta.SOPInstanceUID;
end

meta.ReferencedRTPlanSequence.Item_1.ReferencedSOPClassUID = obj.getRtPlanClassUID();
meta.ReferencedRTPlanSequence.Item_1.ReferencedSOPInstanceUID = rtPlanUID;

doseFieldNames = cell(0);
fn = fieldnames(obj.resultGUI);
for i = 1:numel(fn)
    if numel(size(obj.resultGUI.(fn{i}))) == 3
        doseFieldNames{end+1} = fn{i};
    end
end

obj.rtDoseMetas = struct([]);
obj.rtDoseExportStatus = struct([]);

% The coded quantity attributes are not known to older dicom dictionaries
if ~obj.rtDoseLegacyEncoding
    dictionaryCleanup = matRad_DicomExporter.extendDicomDictionary(); %#ok<NASGU> restores the dictionary when done
end

for i = 1:numel(doseFieldNames)
    doseName = doseFieldNames{i};

    quantity = matRad_getRtDoseQuantity(doseName);
    if isempty(quantity)
        matRad_cfg.dispInfo('Dose Cube ''%s'' of unknown type for DICOM. Not exported!\n',doseName);
        continue;
    end

    % Now check if we export a single beam. Both summation types require a
    % reference to the fraction group (and beam) of the plan
    refPlanSeq = meta.ReferencedRTPlanSequence;
    refPlanSeq.Item_1.ReferencedFractionGroupSequence.Item_1.ReferencedFractionGroupNumber = 1;
    beamToken = regexp(doseName, '_beam(\d+)', 'tokens', 'once');
    if ~isempty(beamToken)
        %We export a single beam fraction
        deliveryType = 'BEAM_SESSION';
        refPlanSeq.Item_1.ReferencedFractionGroupSequence.Item_1.ReferencedBeamSequence.Item_1.ReferencedBeamNumber = str2double(beamToken{1});
    else
        deliveryType = 'FRACTION';
    end

    
    doseCube = zeros(ct.cubeDim(1),ct.cubeDim(2),1,ct.cubeDim(3));
    doseCube(:,:,1,:) = obj.resultGUI.(doseFieldNames{i});
    
    minDose = min(doseCube(:));
    maxDose = max(doseCube(:));
    
    if minDose < 0
        matRad_cfg.dispInfo('Dose Cube ''%s'' has negative values. Not exported!\n',doseName);
        continue;
    end
    
    doseCubeFac = maxDose / double(uint16(Inf));   
    doseCube = uint16(doseCube ./ doseCubeFac);
         
    metaCube = meta;
    metaCube.ReferencedRTPlanSequence = refPlanSeq;
    metaCube.DoseSummationType = deliveryType;
    metaCube = matRad_setRtDoseQuantity(metaCube, quantity, doseName, obj.rtDoseLegacyEncoding);
       
    %ID of the RTDose
    metaCube.SeriesInstanceUID = dicomuid;    
    metaCube.SeriesNumber = i;
    metaCube.InstanceNumber = 1;
    metaCube.DoseGridScaling = doseCubeFac;
    
    metaCube.SOPInstanceUID = dicomuid;
    metaCube.MediaStorageSOPInstanceUID = metaCube.SOPInstanceUID;
    
    fileName = [obj.rtDoseFilePrefix num2str(i) '_' doseName '.dcm'];    
    fileName = fullfile(obj.dicomDir,fileName);

    if matRad_cfg.isOctave
        dicomwrite(doseCube,fileName,metaCube);
    else
        if obj.rtDoseLegacyEncoding
            writeOptions = {};
        else
            % Explicit VR, so readers that do not know the coded attributes can still parse them
            writeOptions = {'TransferSyntax', '1.2.840.10008.1.2.1'};
        end
        status = dicomwrite(doseCube,fileName,metaCube,'CreateMode','copy',writeOptions{:});
        if ~isempty(status)
            obj.rtDoseExportStatus = obj.addStruct2StructArray(obj.rtDoseExportStatus,status,i);
        end
    end

    %We need to get the info of the file just written because of Matlab's
    %hardcoded way of generating InstanceUIDs during writing
    tmpInfo = dicominfo(fileName);
    metaCube.SOPInstanceUID              = tmpInfo.SOPInstanceUID;
    metaCube.MediaStorageSOPInstanceUID  = tmpInfo.MediaStorageSOPInstanceUID;   
    
    
    obj.rtDoseMetas = obj.addStruct2StructArray(obj.rtDoseMetas,metaCube);
    
    obj.rtDoseNames{i} = doseFieldNames{i};
    
    % Show progress
    if matRad_cfg.logLevel > 2
        matRad_progress(i,numel(doseFieldNames));
    end

end

end

function quantity = matRad_getRtDoseQuantity(doseName)
% Returns the DICOM description of a resultGUI cube from its name prefix (empty if unknown).
% Dose quantities have a dose type, other quantities a code for the coded dose type
% (DICOM CID 9587, or matRad's private coding scheme). Units are UCUM (CID 9586).

% prefix, dose type, unit, unit meaning, type code value, coding scheme, type code meaning, description
% (order matters, longer prefixes first)
quantities = {
              'physicalDose', 'PHYSICAL', 'Gy', 'Gray', '', '', '', 'physical dose'
              'RBExDose', 'EFFECTIVE', 'Gy', 'Gray', '', '', '', 'RBE-weighted dose'
              'BED', 'EFFECTIVE', 'Gy', 'Gray', '', '', '', 'biologically effective dose'
              'LET', '', 'keV/um', 'Kiloelectronvolt/micrometer', 'D018499', 'MSH', 'Linear Energy Transfer', 'dose-averaged LET'
              'RBE', '', '1', 'no units', 'D012062', 'MSH', 'Relative Biological Effectiveness', 'relative biological effectiveness'
              'alphaDoseCube', '', '1', 'no units', 'alphaDose', '99MATRAD', 'LQ model alpha x dose', 'LQ model alpha x dose'
              'alpha', '', '/Gy', 'per Gray', 'alpha', '99MATRAD', 'LQ model alpha', 'LQ model alpha'
              'SqrtBetaDoseCube', '', '1', 'no units', 'sqrtBetaDose', '99MATRAD', 'LQ model sqrt(beta) x dose', 'LQ model sqrt(beta) x dose'
              'beta', '', '/Gy2', 'per square Gray', 'beta', '99MATRAD', 'LQ model beta', 'LQ model beta'
              'effect', '', '1', 'no units', 'effect', '99MATRAD', 'LQ model biological effect', 'LQ model biological effect'
             };

quantity = [];
ix = find(cellfun(@(prefix) strncmp(doseName, prefix, numel(prefix)), quantities(:, 1)), 1);
if isempty(ix)
    return;
end

quantity = cell2struct(quantities(ix, :)', {'prefix', 'doseType', 'unit', 'unitMeaning', 'typeCode', 'typeScheme', 'typeMeaning', 'description'});
end

function meta = matRad_setRtDoseQuantity(meta, quantity, doseName, legacyEncoding)
% Writes Dose Type, Dose Units and Dose Comment. The comment starts with the matRad name of the
% cube (read by matRad's importer) followed by unit and description, e.g. 'LET [keV/um]: dose-averaged LET'

comment = sprintf('%s [%s]: %s', doseName, quantity.unit, quantity.description);
meta.DoseComment = comment(1:min(end, 64)); % LO

isDose = ~isempty(quantity.doseType);

if legacyEncoding
    % Quantities other than dose are flagged as effective dose, the comment tells what they are
    meta.DoseUnits = 'GY';
    if isDose
        meta.DoseType = quantity.doseType;
    else
        meta.DoseType = 'EFFECTIVE';
    end
    return;
end

meta.DoseUnitCodeSequence.Item_1 = matRad_codeItem(quantity.unit, 'UCUM', quantity.unitMeaning);
if strcmp(quantity.unit, 'Gy')
    meta.DoseUnits = 'GY';
else
    meta.DoseUnits = 'CODED';
end

if isDose
    meta.DoseType = quantity.doseType;
else
    meta.DoseType = 'CODED';
    meta.RTDoseInterpretedTypeCodeSequence.Item_1 = matRad_codeItem(quantity.typeCode, quantity.typeScheme, quantity.typeMeaning);
    meta.RTDoseIntentCodeSequence.Item_1 = matRad_codeItem('131404', 'DCM', 'For evaluation');
end

if strcmp(quantity.typeScheme, '99MATRAD')
    meta.CodingSchemeIdentificationSequence.Item_1 = struct('CodingSchemeDesignator', '99MATRAD', ...
                                                            'CodingSchemeName', 'matRad local codes', ...
                                                            'CodingSchemeResponsibleOrganization', 'matRad development team');
end
end

function item = matRad_codeItem(value, scheme, meaning)
item = struct('CodeValue', value, 'CodingSchemeDesignator', scheme, 'CodeMeaning', meaning);
end
