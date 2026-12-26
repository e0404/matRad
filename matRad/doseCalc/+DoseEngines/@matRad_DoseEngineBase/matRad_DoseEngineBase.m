classdef (Abstract) matRad_DoseEngineBase < handle
% matRad_DoseEngine: Interface for dose calculation
%   This base class provides the structure for the basic initialization 
%   functions and corresponding properties for e.g. particle and photon
%   based dose calc.
%   Implementations like particle, photon based dose calculation can be
%   found in the DoseEngine package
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
    
    % Implement these properties in a subclass
    properties (Constant, Abstract)
       shortName;               % short identifier by which matRad recognizes an engine
       name;                    % user readable name for dose engine
       possibleRadiationModes;  % radiation modes the engine is meant to process
       %supportedQuantities;    % supported (influence) quantities. Does not include quantities that can be derived post-calculation.       
    end    
    
    % Public properties
    properties
        doseGrid;                   % doseGrid to use (struct with at least doseGrid.resolution.x/y/z set)        
        multScen;                   % scenario model to use
        voxelSubIx;                 % selection of where to calculate / store dose, empty by default
        selectVoxelsInScenarios;    % which voxels to compute in robustness scenarios
        precision = 'double';       % floating point precision for the dij and computations.
        enableGPU = false;          % whether to use GPU arrays (experimental) for dose calculation (if supported by subclass implementation).
        %bioModel;                  % name of the biological model
        ignoreOutsideDensities       % Ignore densities outside of cst contours
        useGivenEqDensityCube;      % Use the given density cube ct.cube and omit conversion from cubeHU.
    end
    
    % Protected properties with public get access
    properties (SetAccess = protected, GetAccess = public)
        requiresEqDensityCube = false; % whether the engine computes on the rED/rSP cube ct.cube (given or converted from cubeHU in preprocessCT)

        machine;                % base data defined in machine file

        timers;                 % timers of dose calc

        numOfColumnsDij;        % number of columns in the dij struct
                                    
        voxWorldCoords;         % ct voxel coordinates in world
        voxWorldCoordsDoseGrid; % dose grid voxel coordinates in world 
        
        %offset; % offset adjustment for isocenter
        
        VctGrid; % voxel grid inside patient
        VdoseGrid;  % voxel dose grid    
        VctGridScenIx;  %logical subindexes of scenarios in ct grid
        VdoseGridScenIx; %logical subindexes of scenarios in dose grid

        VctGridMask; % voxel grid inside patient as logical mask
        VdoseGridMask;  % voxel dose grid inside patient as logical mask

        robustVoxelsOnGrid; %voxels to be computed in robustness scenarios
        
        bioModel = 'None';                   % Biological dose modeling class
        %bioProperties;
        
        cstDoseGrid;
    end
    
    % Fully protected properties
    properties (Access = protected)
        deprecatedCollimation = [] % pln.propStf.collimation, only used to convert field shapes of older versions
        lastProgressUpdate;
        calcDoseDirect = false; % switch for direct cube / dij calculation
        directWeights  = [];
    end
    
    properties (Constant)
        isDoseEngine = true;    % const boolean for checking inheritance
    end
    
    properties (SetAccess = private)
        hWaitbar;
    end
    
    methods      
        %Constructor  
        function this = matRad_DoseEngineBase(pln)
            this.setDefaults();
            if nargin == 1 && ~isempty(pln)
                this.assignPropertiesFromPln(pln);
            end
        end

        function delete(this)
            %Close Waitbar
            if any(ishandle(this.hWaitbar))
                delete(this.hWaitbar);
            end
        end

        function warnDeprecatedEngineProperty(this,oldProp,msg,newProp)
            matRad_cfg = MatRad_Config.instance();
            if nargin < 3 || isempty(msg)
                msg = '';
            end

            if nargin < 4
                dep2 = '';
            else
                dep2 = sprintf('Use Property ''%s'' instead!',newProp);
            end

            matRad_cfg.dispDeprecationWarning('Property ''%s'' of Dose Engine ''%s'' is deprecated! %s%s',oldProp,this.name,msg,dep2);
        end

        function assignPropertiesFromPln(this,pln,warnWhenPropertyChanged)
            matRad_cfg = MatRad_Config.instance();
            
            %Check radiation mode
            if ~isfield(pln,'radiationMode') || ~any(strcmp(pln.radiationMode,this.possibleRadiationModes))
                matRad_cfg.dispError('Invalid radiation mode for engine ''%s''!',this.name);
            end

            % Deprecated format of field shapes, needed to convert them
            if isfield(pln, 'propStf') && isfield(pln.propStf, 'collimation')
                this.deprecatedCollimation = pln.propStf.collimation;
            end

            %Set Scenario Model
            if isfield(pln,'multScen')
                this.multScen = pln.multScen;
            end
            
            if nargin < 3 || ~isscalar(warnWhenPropertyChanged) || ~islogical(warnWhenPropertyChanged)
                warnWhenPropertyChanged = false;
            end
            
            % Check older field name
            if isfield(pln, 'bioParam') && ~isfield(pln, 'bioModel')
                matRad_cfg.dispDeprecationWarning('Quantity pln.bioParam will be deprecated, use pln.bioModel instead');
                pln.bioModel = pln.bioParam;
            end

            % Check whether the set field is already a bioModel or a struct
            if ~isfield(pln, 'bioModel')
                this.bioModel = 'none';
            else
                this.bioModel = pln.bioModel;
            end
            
            %Overwrite default properties within the engine with the ones
            %given in the propDoseCalc struct
            if isfield(pln,'propDoseCalc') && isstruct(pln.propDoseCalc)
                plnStruct = pln.propDoseCalc; %get remaining fields
                if isfield(plnStruct, 'engine') && ~isempty(plnStruct.engine) && ~any(strcmpi(plnStruct.engine, this.shortName))
                    matRad_cfg.dispWarning('Inconsistent dose engines given! pln asks for ''%s'', but you are using ''%s''!', ...
                                           strjoin(cellstr(plnStruct.engine), ', '), this.shortName);
                end
                if isfield(plnStruct,'engine')
                    plnStruct = rmfield(plnStruct, 'engine'); % engine field is no longer needed and would throw an exception
                end
            else
                plnStruct = struct();
            end
            
            %Set up warning message
            if warnWhenPropertyChanged
                warningMsg = 'Property in Dose Engine overwritten from pln.propDoseCalc';
            else
                warningMsg = '';
            end

            matRad_assignPropertiesFromStruct(this,plnStruct,true,warningMsg);
        end
    
        function assignBioModelPropertiesFromPln(this, plnModel, warnWhenPropertyChanged)
            
            %Set up warning message
            if warnWhenPropertyChanged
                warningMsg = 'Property in Biological Model overwritten from pln.bioModel';
            else
                warningMsg = '';
            end

            matRad_assignPropertiesFromStruct(this,plnModel,true,warningMsg);
        end
        
        function resultGUI = calcDoseForward(this,ct,cst,stf,w)
            matRad_cfg = MatRad_Config.instance();
            if nargin < 5 && ~all(arrayfun(@(s) isfield(s.ray, 'weight'), stf))
                matRad_cfg.dispError('No weight vector available. Please provide w or add info to stf')
            end

            stf = matRad_FieldShape.upgradeStf(stf, this.deprecatedCollimation);

            % field shapes contain the weights of their segments
            useGivenWeights = nargin == 5;
            if useGivenWeights && sum([stf.totalNumOfBixels]) ~= numel(w)
                if ~matRad_FieldShape.isFieldBased(stf)
                    matRad_cfg.dispError('weighting does not match steering information');
                end
                matRad_cfg.dispWarning('Ignoring the %d given weights, the plan has %d field shapes that contain their weights.', ...
                                       numel(w), sum([stf.totalNumOfBixels]));
                useGivenWeights = false;
            end

            % copy bixel weight vector into stf struct
            if useGivenWeights
                counter = 0;
                for i = 1:size(stf,2)
                    for j = 1:stf(i).numOfRays
                        for k = 1:stf(i).numOfBixelsPerRay(j)
                            counter = counter + 1;
                            stf(i).ray(j).weight(k) = w(counter);
                        end
                    end
                end
            else % weights need to be in stf!
                w = NaN*ones(sum([stf.totalNumOfBixels]),1);
                counter = 0;
                for i = 1:size(stf,2)
                    for j = 1:stf(i).numOfRays
                        for k = 1:stf(i).numOfBixelsPerRay(j)
                            counter = counter + 1;
                            w(counter) = stf(i).ray(j).weight(k);
                        end
                    end
                end
            end            
            
            %Set direct dose calculation and compute "dij"
            this.directWeights = w;
            this.calcDoseDirect = true;
            ct = this.preprocessCT(ct,cst,stf);
            dij = this.calcDose(ct,cst,stf);
            dij = this.finalizeDose(dij);

            % calculate cubes; use uniform weights here, weighting with actual fluence 
            % already performed in dij construction
            
            resultGUI = [];

            if ~isa(this.multScen,'matRad_ScenarioModel')
                this.multScen = matRad_ScenarioModel.create(this.multScen,struct('numOfCtScen',ct.numOfCtScen));
            end
           
            for i = 1:this.multScen.totNumScen
                scenSubIx = this.multScen.linearMask(i,:);
                resultGUItmp = matRad_calcCubes(ones(dij.numOfBeams,1),dij,this.multScen.sub2scenIx(scenSubIx(1),scenSubIx(2),scenSubIx(3)));
                if i == 1
                    resultGUI = resultGUItmp;
                end
                if isvector(this.multScen.scenMask) &&  this.multScen.numOfCtScen>1%ctScen
                    resultGUI.phaseDose{i} = resultGUItmp.physicalDose;
                    for beamIx = 1:dij.numOfBeams
                        resultGUI.(['phaseDose_beam', num2str(beamIx)]){i} = resultGUItmp.(['physicalDose_beam', num2str(beamIx)]);
                    end
                    if isfield(resultGUItmp, 'alphaDoseCube') && isfield(resultGUItmp, 'SqrtBetaDoseCube')
                        resultGUI.phaseAlphaDose{i}    = resultGUItmp.alpha .* resultGUItmp.physicalDose;
                        resultGUI.phaseSqrtBetaDose{i} = sqrt(resultGUItmp.beta) .* resultGUItmp.physicalDose;
                        resultGUI.phaseRBExDose{i} = resultGUItmp.RBExDose;
                        for beamIx = 1:dij.numOfBeams
                            resultGUI.(['phaseAlphaDose_beam', num2str(beamIx)]){i} = resultGUItmp.(['alpha_beam', num2str(beamIx)]).*resultGUItmp.(['physicalDose_beam', num2str(beamIx)]);
                            resultGUI.(['phaseSqrtBetaDose_beam', num2str(beamIx)]){i} = sqrt(resultGUItmp.(['beta_beam', num2str(beamIx)])).*resultGUItmp.(['physicalDose_beam', num2str(beamIx)]);
                            resultGUI.(['phaseRBExDose_beam', num2str(beamIx)]){i} = resultGUItmp.(['RBExDose_beam', num2str(beamIx)]);
                        end
                    elseif isfield(resultGUItmp,'RBExDose')
                        resultGUI.phaseRBExDose{i} = resultGUItmp.RBExDose;
                        for beamIx = 1:dij.numOfBeams
                          resultGUI.(['phaseRBExDose_beam', num2str(beamIx)]){i} = resultGUItmp.(['RBExDose_beam', num2str(beamIx)]);
                        end
                    end
                else
                    if this.multScen.totNumScen > 1
                        resultGUI = matRad_appendResultGUI(resultGUI,resultGUItmp,false,sprintf('scen%d',i));
                    end
                end
            end
            
            if isfield(dij,'w')
                resultGUI.w  = dij.w;
            else
                resultGUI.w = w;
            end

            if isfield(dij,'MU')
                resultGUI.MU = dij.MU;
            end

            resultGUI = orderfields(resultGUI);
        end

        function dij = calcDoseInfluence(this,ct,cst,stf)
            this.calcDoseDirect = false;
            stf = matRad_FieldShape.upgradeStf(stf, this.deprecatedCollimation);
            ct = this.preprocessCT(ct,cst,stf);
            dij = this.calcDose(ct,cst,stf);
            dij = this.finalizeDose(dij);
        end
        function setDefaults(this)
            % future code for property validation on creation here
            matRad_cfg = MatRad_Config.instance();
            %Assign default parameters from MatRad_Config
            this.multScen                   = 'nomScen';
            this.doseGrid                   = matRad_cfg.defaults.propDoseCalc.doseGrid;
            this.selectVoxelsInScenarios    = matRad_cfg.defaults.propDoseCalc.selectVoxelsInScenarios;
            this.ignoreOutsideDensities       = matRad_cfg.defaults.propDoseCalc.ignoreOutsideDensities;
            this.useGivenEqDensityCube      = matRad_cfg.defaults.propDoseCalc.useGivenEqDensityCube;
        end
    
        function ct = preprocessCT(this,ct,cst,stf)
            matRad_cfg = MatRad_Config.instance();
            % check consistent with stf
            if isfield(stf(1),'props') && this.ignoreOutsideDensities ~= stf(1).props.ignoreOutsideDensities
                matRad_cfg.dispWarning('The parameter ignoreOutsideDensities is inconsistent between stf generation and dose calculation')
            end
            if isfield(stf(1),'props') && this.useGivenEqDensityCube ~= stf(1).props.useGivenEqDensityCube
                matRad_cfg.dispWarning('The parameter useGivenEqDensityCube is inconsistent between stf generation and dose calculation')
            end

            useGivenCube = this.requiresEqDensityCube && this.useGivenEqDensityCube;
            if useGivenCube && ~isfield(ct,'cube')
                matRad_cfg.dispWarning('HU Conversion requested to be omitted but no ct.cube exists! Will override and do the conversion anyway!');
                useGivenCube = false;
            end

            if this.ignoreOutsideDensities
                % ignore densities outside of contours
                V = [cst{:,4}];
                V = unique(vertcat(V{:}));
                eraseCtDensMask = true(prod(ct.cubeDim), 1);
                eraseCtDensMask(V) = false;
                for i = 1:ct.numOfCtScen
                    ct.cubeHU{i}(eraseCtDensMask) = -1000;
                    if useGivenCube
                        % the given cube is not re-converted from cubeHU below, so mask it directly
                        ct.cube{i}(eraseCtDensMask) = 0;
                    end
                end
            end

            % only engines computing on the rED/rSP cube need ct.cube; others work on cubeHU directly
            if this.requiresEqDensityCube
                if useGivenCube
                    matRad_cfg.dispInfo('Omitting HU to rED/rSP conversion and using existing ct.cube!\n');
                else
                    ct = matRad_calcWaterEqD(ct, stf(1).radiationMode); % Maybe we can avoid duplicating the CT here?
                end
            end
        end
    end
    
    methods(Access  =  protected)
        
        % method for setting and preparing the inition parameters for the 
        % dose calculation.
        % Should be called at the beginning of calcDose method.
        % Can be expanded or changed by overwriting this method and calling
        % the superclass method inside of it
        dij = initDoseCalc(this,ct,cst,stf)   
        
        % method for finalizing the dose calculation (e.g. postprocessing
        % on dij or files
        function dij = finalizeDose(this,dij)

            matRad_cfg = MatRad_Config.instance();

            dijStoragePrecision = matRad_underlyingTypeCompat(dij.physicalDose{1});
            if this.calcDoseDirect
                matRad_cfg.dispInfo('Dose stored in ''%s'' precision\n', dijStoragePrecision);
            else
                matRad_cfg.dispInfo('Dose influence stored in ''%s'' precision\n', dijStoragePrecision);
            end

            %Close Waitbar
            if any(ishandle(this.hWaitbar))
                delete(this.hWaitbar);
            end

            this.timers.full = toc(this.timers.full);

            matRad_cfg.dispInfo('Dose calculation finished in %g seconds!\n',this.timers.full);
        end

    
        function progressUpdate(this,pos,total,linereset)
            % This function updates the progress of the dose calculation process.
            % It can handle both absolute and relative progress updates.
            % If only one argument is provided, it assumes a relative progress
            % update from 0 to 1000. If two arguments are provided, it uses the
            % actual values to calculate the progress percentage.
            if nargin < 4
                linereset = false;
            end

            % Default total value handling
            if nargin < 3
                pos = pos*1000; % Assume pos is a relative progress if total is not provided
                total=1000; % Set default total value
            end
            
            % Throttle progress updates to not overload the UI or log
            % Only update if the last update was more than 0.1 seconds ago
            % This prevents excessive updates that could slow down the calculation
            if pos ~= total && toc(this.lastProgressUpdate) < 1e-1
                return; % Skip the update if it's too soon
            end
            
            % Get the global configuration instance
            matRad_cfg = MatRad_Config.instance();
            
            % Log progress if the log level is high enough
            % This allows for detailed tracking of the calculation progress in logs
            if matRad_cfg.logLevel > 2
                matRad_progress(pos,total,linereset); % Log the progress
            end
            
            % Update the waitbar with the current progress if it exists
            % This provides a visual feedback of the calculation progress to the user
            if any(ishandle(this.hWaitbar))
                waitbar(pos/total,this.hWaitbar); % Update the waitbar
            end
            
            % Reset the timer for the next progress update
            this.lastProgressUpdate = tic;
        end
    
        function allows = allowsSinglePrecisionSparseDij(~)
            matRad_cfg = MatRad_Config.instance();
            %single precision sparse is not supported in Octave or Matlab
            %older than R2025a.
            allows = matRad_cfg.isMatlab & str2double(matRad_cfg.envVersion) >= 25; 
        end
    end
    
    % Should be abstract methods but in order to satisfy the compatibility
    % with OCTAVE we can't use abstract methods. If OCTAVE at some point 
    % in the far future implements this feature this should be abstract again.
    methods (Access = protected) %(Abstract)                
        % the actual calculation method which returns the final dij struct.
        % Needs to be implemented in non abstract subclasses. 
        % (Internal logic is often split into multiple methods in order to make the whole calculation more modular)
        function dij = calcDose(this,ct,cst,stf)
            throw(MException('MATLAB:class:AbstractMember','Abstract function calcDose of your DoseEngine needs to be implemented!'));
        end
    end 
    
    methods(Static)
        [nameList, classList, handleList] = getAvailableEngines(pln,optionalPath)         

        function [available,msg] = isAvailable(pln,machine)   
        % return a boolean if the engine is is available for the given pln
        % struct. Needs to be implemented in non abstract subclasses
        %
        % input:
        %   pln:        matRad pln struct
        %   machine:    optional machine to avoid loading the machine from
        %               disk (makes sense to use if machine already loaded)
        %
        % output:
        %   available:  boolean value to check if the dose engine is 
        %               available for the given pln/machine
        %   msg:        msg to elaborate on availability. If not available,
        %               a msg string indicates an error during the check
        %               if available, indicates a warning that not all
        %               information was present in the machine file and
        %               approximations need to be made
            matRad_cfg = MatRad_Config.instance();
            matRad_cfg.dispError('This is an Abstract Base class! Function needs to be called for instantiable subclasses!');
        end
        
        % static factory method to create/get correct dose engine from pln
        engine = getEngineFromPln(pln);

        % Machine Loader
        % Currently just uses the matRad function that asks for pln
        function machine = loadMachine(radiationMode,machineName)
            machine = matRad_loadMachine(struct('radiationMode',radiationMode,'machine',machineName));
        end
        
        %Used to check against a machine file if a specific quantity can be
        %computed. Needs to be overridden in subclasses if additional
        %quantities are available.
        function q = providedQuantities(machine)
            %A dose engine will, by definition, return dose
            q{1} = 'physicalDose';
        end
    end
end
