classdef matRad_DicomExporter < handle
    % matRad_DicomExporter matRad class to handle a dicom export.
    %
    %
    % Example on how to use the matRad_DicomExport class
    %
    % dcmExpObj          = matRad_DicomExporter;   % create instance of matRad_DicomExporter
    % dcmExpObj.dicomDir = 'pathAsString';         % set the output path for the Dicom export
    % dcmExp.matRad_exportDicom();                 % run the export
    %
    %
    % References
    %   -
    %
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %
    % Copyright 2020-2026 the matRad development team.
    % 
    % This file is part of the matRad project. It is subject to the license 
    % terms in the LICENSE file found in the top-level directory of this 
    % distribution and at https://github.com/e0404/matRad/LICENSE.md. No part 
    % of the matRad project, including this file, may be copied, modified, 
    % propagated, or distributed except according to the terms contained in the 
    % LICENSE file.
    %
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    properties
       
        %output folder
        dicomDir = ['.' filesep];
        
        %which scenario to export (no 4D data supported for now)
        exportScenario = 1;
        
        % matRad structures to export
        ct = [];
        cst = [];
        stf = [];
        pln = [];
        resultGUI = [];
        
        % Study & Patient Dicom Information
        PatientID
        PatientName
        PatientPosition
        PatientBirthDate = '';
        PatientSex = '';
        StudyID
        StudyDate
        StudyTime
        StudyInstanceUID
        FrameOfReferenceUID
        
        %Operator
        OperatorsName
        
        % ct
        ctFilePrefix = 'ct_slice_';
        ctMeta
        ctSliceMetas
        ctExportStatus
        
        % rtstruct
        rtssFileName = 'RTStruct';
        rtssMeta
        rtssExportStatus
        
        % RTdose
        rtDoseFilePrefix = 'RTDose_';
        rtDoseNames
        rtDoseMetas
        rtDoseExportStatus
        % Encoding of cubes that are not a dose in Gy (LET, RBE, LQ model quantities).
        % true (default): legacy encoding as EFFECTIVE dose in GY, the actual quantity and unit are
        % given in the Dose Comment. false: coded encoding (Dose Units / Dose Type CODED with code
        % sequences), which is a recent addition to the standard and not yet widely supported
        rtDoseLegacyEncoding = true;

        %RTPlan
        rtPlanFilePrefix = 'RTPlan'
        rtPlanMeta
        rtPlanExportStatus
        rtPlanLabel = 'matRadPlan';
        rtPlanName = 'matRadPlan'
        rtPlanIonDosimeterUnit = 'NP' % Primary dosimeter unit of particle plans: 'NP' (number of particles) or 'MU'

        % some dictionaries
        externalContourDict = {'EXTERNAL','BODY','PATIENT'}; %Names to identify external contours
        targetPtvDict = {'PTV','MARGIN'};
        targetCtvDict = {'CTV'};
        targetGtvDict = {'GTV','TUMOR'};
        
        % include the RTPlan in matRad_exportDicom. Defaults to
        % MatRad_Config.allowDicomRtPlanExport, which needs to be true
        % for the RTPlan export to work at all
        enableRtPlanExport = false;
    end

    properties (Constant)
        rtPlanClassUID = '1.2.840.10008.5.1.4.1.1.481.5';
        rtIonPlanClassUID = '1.2.840.10008.5.1.4.1.1.481.8'
        rtStructClassUID = '1.2.840.10008.5.1.4.1.1.481.3';
        rtDoseClassUID = '1.2.840.10008.5.1.4.1.1.481.2';
        ctClassUID = '1.2.840.10008.5.1.4.1.1.2';
    end
    
    methods
        function obj = matRad_DicomExporter(ct,cst,pln,stf,resultGUI)
            %matRad_DicomExporter Construct an instance of this class
            %   Can be called with the structures. If no argument is given,
            %   all structures will be read from the base workspace
            
            matRad_cfg = MatRad_Config.instance();  
            
            env = matRad_getEnvironment();
            if strcmp(env,'OCTAVE')
                %Octave needs the DICOM package
                try
                    pkg load dicom;
                catch
                    matRad_cfg.dispError('The DICOM export requires the octave-forge package "dicom"!\n');
                end
            end
            
            if nargin == 0
                try
                    obj.ct = evalin('base','ct');
                catch
                    matRad_cfg.dispInfo('matRad_DicomExporter: No CT found in workspace.\n');
                end
                try
                    obj.cst = evalin('base','cst');
                catch
                    matRad_cfg.dispInfo('matRad_DicomExporter: No cst found in workspace.\n');
                end
                try
                    obj.pln = evalin('base','pln');
                catch
                    matRad_cfg.dispDebug('matRad_DicomExporter: No pln found in workspace.\n');
                end
                try
                    obj.stf = evalin('base','stf');
                catch
                    matRad_cfg.dispDebug('matRad_DicomExporter: No stf found in workspace.\n');
                end
                try
                    obj.resultGUI = evalin('base','resultGUI');
                catch
                end
            else
                if exist('ct','var')
                    obj.ct = ct;
                end
                if exist('cst','var')
                    obj.cst = cst;
                end
                if exist('pln','var')
                    obj.pln = pln;
                end
                if exist('stf','var')
                    obj.stf = stf;
                end
                if exist('resultGUI','var')
                    obj.resultGUI = resultGUI;
                end
            end

            obj.enableRtPlanExport = matRad_cfg.allowDicomRtPlanExport;

            obj = obj.generateDefaultDicomData();
        end
        
        function obj = generateDefaultDicomData(obj)
            % generateDefaultDicomData Fill Patient & Study dicom info
                        
            date    = now;
            dateStr = datestr(date,'yyyymmdd');
            timeStr = datestr(date,'HHMMSS');
            
            obj.PatientID = ['matRad_default_patient_' dateStr];
            obj.PatientName = obj.dicomName();
            obj.OperatorsName = obj.dicomName();
            
            obj.StudyID = ['matRad_' dateStr];
            obj.StudyDate = dateStr;
            obj.StudyTime = timeStr;
            obj.StudyInstanceUID = dicomuid;
            
            % coordinates
            if isfield(obj.ct,'dicomMeta') && isfield(obj.ct.dicomMeta,'FrameOfReferenceUID')
                obj.FrameOfReferenceUID = obj.ct.dicomMeta.FrameOfReferenceUID;
            else
                obj.FrameOfReferenceUID = dicomuid;
            end
            
            if isfield(obj.ct,'dicomInfo') && isfield(obj.ct.dicomInfo,'PatientPosition')
               obj.PatientPosition = obj.ct.dicomInfo.PatientPosition;
            else
               obj.PatientPosition = 'HFS'; %matRad default coordinate system
            end
        end
        
        obj = matRad_exportDicom(obj)
        
        obj = matRad_exportDicomCt(obj)
        
        obj = matRad_exportDicomRTStruct(obj)

        obj = matRad_exportDicomRTDoses(obj)
        
        obj = matRad_exportDicomRTPlan(obj)

        function classUID = getRtPlanClassUID(obj)
            % getRtPlanClassUID SOP class UID of the RTPlan: RT Ion Plan
            % for particle plans, RT Plan otherwise
            if isstruct(obj.pln) && isfield(obj.pln, 'radiationMode') && ...
                    any(strcmp(obj.pln.radiationMode, {'protons', 'helium', 'carbon', 'oxygen'}))
                classUID = obj.rtIonPlanClassUID;
            else
                classUID = obj.rtPlanClassUID;
            end
        end

    end
    
    methods (Static)
        function cleanupObj = extendDicomDictionary()
            % extendDicomDictionary Temporarily adds the coded RT Dose attributes to the dicom dictionary
            %   Older dicom dictionaries (e.g. Matlab R2022b) do not know the coded Dose Units / Dose
            %   Type sequences, so they can neither be written nor read. If they are missing, a copy
            %   of the current dictionary extended by them is activated. The previous dictionary is
            %   restored when the returned object is deleted (it is empty if nothing was changed).
            %
            % call
            %   cleanupObj = matRad_DicomExporter.extendDicomDictionary()

            entries = {'(3004,0020)', 'SQ', 'DoseUnitCodeSequence'
                       '(3004,0021)', 'SQ', 'RTDoseInterpretedTypeCodeSequence'
                       '(3004,0022)', 'SQ', 'RTDoseInterpretedTypeCodeModifierSequence'
                       '(3004,0024)', 'SQ', 'RTDoseIntentCodeSequence'};

            isKnown = cellfun(@(tag) ~isempty(dicomlookup(tag(2:5), tag(7:10))), entries(:, 1));
            entries = entries(~isKnown, :);

            cleanupObj = [];
            if isempty(entries)
                return;
            end

            previousDictionary = dicomdict('get');
            extendedDictionary = [tempname '.txt'];

            % Write a new file instead of copying, a copy would keep the (read-only) permissions of
            % the dictionary in the Matlab installation
            fid = fopen(extendedDictionary, 'w');
            if fid < 0
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('Could not create the extended dicom dictionary ''%s''!', extendedDictionary);
            end
            fwrite(fid, fileread(previousDictionary), 'char');
            fprintf(fid, '\n');
            for i = 1:size(entries, 1)
                fprintf(fid, '%s\t%s\t%s\t1\n', entries{i, :});
            end
            fclose(fid);

            dicomdict('set', extendedDictionary);
            cleanupObj = onCleanup(@() matRad_DicomExporter.restoreDicomDictionary(previousDictionary, extendedDictionary));
        end

        function sarray = addStruct2StructArray(sarray,s,i)
            %addStruct2StructArray Helper function to assign structs
            %   When assigning structs to a struct array, there is usually
            %   an error. This method works around this error by assigning
            %   a struct s to the structure array sarray field by field at
            %   position i.
            %
            %call
            %   sarray = matRad_DicomExporter.matRad_exportDicomRTStruct(sarray,s,i)
            %
            %Input:
            %   sarray: structure array to add struct s to
            %   s:      struct to add to sarray
            %   i:      optional index. if not given, s is appended
            
            if nargin < 3
                i = numel(sarray)+1;
            end
            fnames = fieldnames(s);
            sarray(i).(fnames{1}) = s.(fnames{1});
            if length(fnames) > 1
                for k = 2:length(fnames)
                    sarray(i).(fnames{k}) = s.(fnames{k});
                end
            end
        end
                
        function meta = assignDefaultMetaValue(meta,fn,default,displayBool)
            %assignDefaultMetaValue Helper function to default meta values
            %   When meta information is already given, it may not be
            %   overwritten by a default value. This function automatically
            %   checks for a value and optionally prints to console
            %
            %call
            %   meta = matRad_DicomExporter.assignDefaultMetaValue(meta,fn,default,displayBool)
            %
            %Input:
            %   meta:           structure with dicom meta information
            %   fn:             meta fieldname
            %   default:        default value to assign
            %   displayBool:    optional request for console output.
            %
            %Output:
            %   meta:           meta struct with default value or value
            %                   that was already there before
            
            if nargin < 4
                displayBool = true;
            end
            
            if ~isfield(meta,fn)
                meta.(fn) = default;
                
                if isnumeric(default)
                    default = num2str(default);
                elseif isstruct(default)
                    default = '';
                end
                
                if displayBool
                    matRad_cfg = MatRad_Config.instance();
                    matRad_cfg.dispInfo('No value set for ''%s'', using default value ''%s''\n',fn,default);
                end
            end
        end
        
        function name = dicomName(family,given,middle,prefix,suffix)
            if nargin < 5
                suffix = '';
            end
            if nargin < 4
                prefix = '';
            end
            if nargin < 3
                middle = '';
            end
            if nargin < 2
                given = '';
            end
            if nargin < 1
                family = '';
            end
            
            name.FamilyName = family;
            name.GivenName = given;
            name.MiddleName = middle;
            name.NamePrefix = prefix;
            name.NameSuffix = suffix;
            
            env = matRad_getEnvironment();
            if strcmp(env,'OCTAVE')
                name = strjoin(struct2cell(name));
            end

        end
    end

    methods (Static, Access = private)
        function restoreDicomDictionary(previousDictionary, extendedDictionary)
            % Restores the dicom dictionary replaced by extendDicomDictionary
            dicomdict('set', previousDictionary);
            delete(extendedDictionary);
        end
    end

    
end
