classdef matRad_PhotonPencilBeamSVDEngine < DoseEngines.matRad_PencilBeamEngineAbstract
    % matRad_PhotonPencilBeamSVDEngine: Pencil-beam dose calculation with
    % singular value decomposed kernels
    %
    %
    % References
    %   [1] http://www.ncbi.nlm.nih.gov/pubmed/8497215

    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %
    % Copyright 2022-2026 the matRad development team.
    %
    % This file is part of the matRad project. It is subject to the license
    % terms in the LICENSE file found in the top-level directory of this
    % distribution and at https://github.com/e0404/matRad/LICENSE.md. No part
    % of the matRad project, including this file, may be copied, modified,
    % propagated, or distributed except according to the terms contained in the
    % LICENSE file.
    %
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    properties (Constant)
        possibleRadiationModes = {'photons'}; %constant which represent available radiation modes
        name = 'SVD Pencil Beam';
        shortName = 'SVDPB';

        %supportedQuantities = {'physicalDose'};

        % Define function_Di for beamlet calculation. Constant for use in
        % static computations
        %func_Di = @(x,m,beta) beta/(beta-m) * (exp(-m*x) - exp(-beta*x));
        %func_DiVec = @(x,m,betas) betas./(betas-m) .* (exp(-m*x) - exp(-betas.*x));
    end

    properties (SetAccess = public, GetAccess = public)
        % How the machine's primary fluence enters bixel-based dose
        % (influence matrix) calculation:
        %   'weighted'  (default): the kernel is convolved once per beam
        %               with a uniform bixel, and each bixel's dose is
        %               scaled by the mean primary fluence across its
        %               aperture. This gets the bixel's total fluence
        %               right, but not the fluence gradient across it.
        %   'uniform':  every bixel has a uniform unit fluence. The bixel
        %               weights are then not machine weights: accounting
        %               for the primary fluence (e.g. before sequencing) is
        %               left to the user.
        %   'convolved': the primary fluence across each bixel's aperture
        %               is convolved with the kernel, which recomputes the
        %               kernel interpolators for every ray (slower).
        % Field-based dose calculation always convolves the primary
        % fluence.
        bixelPrimaryFluence;
        kernelCutOff;                   %cut off in [mm] of kernel values
        randomSeed = 0;                 %for bixel sampling
        intConvResolution = 0.5;        %resolution for kernel convolution [mm]

        enableDijSampling = true;
        dijSampling;                    %struct with lateral dij sampling parameters
        ignoreInvalidValues = false;    %ignore negative, infinite or NaN values in bixel calculation
    end

    properties (Constant)
        validBixelPrimaryFluence = {'uniform','weighted','convolved'}; %valid values of bixelPrimaryFluence
    end

    properties (Dependent, Hidden)
        % Deprecated, use bixelPrimaryFluence. true corresponds to
        % 'convolved', false to 'uniform'.
        useCustomPrimaryPhotonFluence;
    end

    %Calculation variables
    properties (SetAccess = protected,GetAccess = public)
        isFieldBasedDoseCalc;           %Will be set
        penumbraFWHM;                   %will be obtained from machine
        fieldWidth;                     %Will be obtained during calculation

        %Kernel Grid for convolution
        kernelConvSize;                 %size of the convolution kernel
        kernelX;                        %meshgrid in X
        kernelZ;                        %meshgrid in Z
        kernelMxs;                      %cell array of kernel matrices

        gaussFilter;                    %two-dimensional gaussian filter to model penumbra
        gaussConvSize;                  %size of the gaussian convolution kernel

        convMx_X;                       %convolution meshgrid in X
        convMx_Z;                       %convolution meshgrid in Z

        F_X;                            %fluence meshgrid in X
        F_Z;                            %fluence meshgrid in Z

        Fpre;                           %precomputed fluence if uniform fluence used for calculation
        interpKernelCache;              %Kernel interpolators (cached if precomputation per beam possible)

        collimation;                    %collimation structure from dicom import
    end


    methods

        function this = matRad_PhotonPencilBeamSVDEngine(pln)
            % Constructor
            %
            % call:
            %   engine = DoseEngines.matRad_PhotonPencilBeamSVDEngine(pln)
            %
            % input:
            %   ct:                         matRad ct struct
            %   stf:                        matRad steering information struct
            %   pln:                        matRad plan meta information struct
            %   cst:                        matRad cst struct

            if nargin < 1
                pln = [];
            end

            % create this from superclass
            this = this@DoseEngines.matRad_PencilBeamEngineAbstract(pln);

            %TODO: engines should not rely on reading properties from "propStf", we need to find another way to handle those two fields in the future.
            if nargin > 0 && isfield(pln,'propStf')
                if isfield(pln.propStf,'bixelWidth')
                    % 0 if field calc is bixel based, 1 if dose calc is field based
                    % num2str is only used to prevent failure of strcmp when bixelWidth
                    % contains a number and not a string
                    this.isFieldBasedDoseCalc = strcmp(num2str(pln.propStf.bixelWidth),'field');
                end

                %Potentially stored collimation information
                if isfield(pln.propStf,'collimation')
                    this.collimation = pln.propStf.collimation;
                end
            end
        end

        function setDefaults(this)
            setDefaults@DoseEngines.matRad_PencilBeamEngineAbstract(this);

            %Assign defaults from Config
            matRad_cfg = MatRad_Config.instance();
            this.bixelPrimaryFluence            = matRad_cfg.defaults.propDoseCalc.bixelPrimaryFluence;
            this.kernelCutOff                   = matRad_cfg.defaults.propDoseCalc.kernelCutOff;

            %dij sampling defaults
            this.dijSampling.relDoseThreshold = 0.01;
            this.dijSampling.latCutOff        = 20;
            this.dijSampling.type             = 'radius';
            this.dijSampling.deltaRadDepth    = 5;
        end

        function assignPropertiesFromPln(this,pln,warnWhenPropertyChanged)
            % Translates the deprecated useCustomPrimaryPhotonFluence in
            % pln.propDoseCalc to bixelPrimaryFluence before assigning the
            % properties. A bixelPrimaryFluence given at the same time
            % takes precedence.
            if nargin < 3
                warnWhenPropertyChanged = false;
            end

            if isfield(pln,'propDoseCalc') && isstruct(pln.propDoseCalc) && isfield(pln.propDoseCalc,'useCustomPrimaryPhotonFluence')
                legacy = pln.propDoseCalc.useCustomPrimaryPhotonFluence;
                pln.propDoseCalc = rmfield(pln.propDoseCalc,'useCustomPrimaryPhotonFluence');
                this.warnDeprecatedFluenceSwitch();
                if ~isfield(pln.propDoseCalc,'bixelPrimaryFluence')
                    pln.propDoseCalc.bixelPrimaryFluence = this.legacyFluenceSwitchToMode(legacy);
                end
            end

            assignPropertiesFromPln@DoseEngines.matRad_PencilBeamEngineAbstract(this,pln,warnWhenPropertyChanged);
        end

        function value = get.useCustomPrimaryPhotonFluence(this)
            value = strcmp(this.bixelPrimaryFluence,'convolved');
        end

        function set.useCustomPrimaryPhotonFluence(this,value)
            this.warnDeprecatedFluenceSwitch();
            this.bixelPrimaryFluence = this.legacyFluenceSwitchToMode(value);
        end
    end

    methods (Access = private)
        function warnDeprecatedFluenceSwitch(this)
            this.warnDeprecatedEngineProperty('useCustomPrimaryPhotonFluence', ...
                'true corresponds to bixelPrimaryFluence = ''convolved'', false to ''uniform''. ', ...
                'bixelPrimaryFluence');
        end

        function mode = legacyFluenceSwitchToMode(~,value)
            if value
                mode = 'convolved';
            else
                mode = 'uniform';
            end
        end
    end

    methods (Access = protected)

        function dij = initDoseCalc(this,ct,cst,stf)
            %% Assign parameters
            matRad_cfg = MatRad_Config.instance();

            % 0 if field calc is bixel based, 1 if dose calc is field based
            % num2str is only used to prevent failure of strcmp when bixelWidth
            % contains a number and not a string
            this.isFieldBasedDoseCalc = any(arrayfun(@(s) strcmp(num2str(s.bixelWidth),'field'),stf));

            if ~ischar(this.bixelPrimaryFluence) || ~any(strcmp(this.bixelPrimaryFluence,this.validBixelPrimaryFluence))
                matRad_cfg.dispError('Invalid bixelPrimaryFluence ''%s''! Use one of: ''%s''.', ...
                    num2str(this.bixelPrimaryFluence), strjoin(this.validBixelPrimaryFluence,''', '''));
            end

            %% Call Superclass init
            dij = initDoseCalc@DoseEngines.matRad_PencilBeamEngineAbstract(this,ct,cst,stf);

            % Record how the primary fluence entered the columns of the
            % dij. Field shapes always carry the primary fluence. With
            % 'uniform', the bixel weights are not machine weights.
            if this.isFieldBasedDoseCalc
                dij.primaryFluence = 'convolved';
            else
                dij.primaryFluence = this.bixelPrimaryFluence;
            end

            %% Validate some properties and machine file version
            %Check machine file version
            if ~isfield(this.machine, 'version')
                this.machine.version = 1;
            end

            % Kernels in matRad's original machine files were hardcoded to
            % 0.5 mm spacing, which was included in the normalization for
            % later convolution. Thus the units were not correctly given as
            % 1/mm^2, but 1/(0.5^2 mm^2) --> factor 4
            if this.machine.version < 2
                kernelFn = fieldnames(this.machine.data.kernel);
                nKernels = sum(strncmp('kernel',kernelFn,6));
                for i = 1:numel(this.machine.data.kernel)
                    for k = 1:nKernels
                        %Correct kernel normalization to 1/mm^2
                        this.machine.data.kernel(i).(sprintf('kernel%d',k)) = 4*this.machine.data.kernel(i).(sprintf('kernel%d',k));
                    end
                end
            end

            % gaussian filter to model penumbra from (measured) machine output / see
            % diploma thesis siggel 4.1.2 -> https://github.com/e0404/matRad/wiki/Dose-influence-matrix-calculation
            if isfield(this.machine.data,'penumbraFWHMatIso') %should only happen for version 1 machine files
                this.penumbraFWHM = this.machine.data.penumbraFWHMatIso;
            else
                this.penumbraFWHM = 5;
                matRad_cfg.dispWarning('photon machine file does not contain measured penumbra width in machine.data.penumbraFWHMatIso. Assuming %f mm.',this.penumbraFWHM);
            end

            %Correct kernel cut off to base data limits if needed
            if this.kernelCutOff > this.machine.data.kernelPos(end)
                matRad_cfg.dispWarning('Kernel Cut-Off ''%f mm'' larger than machine data range of ''%f mm''. Using ''%f mm''!',this.kernelCutOff,this.machine.data.kernelPos(end),this.machine.data.kernelPos(end));
                this.kernelCutOff = this.machine.data.kernelPos(end);
            end

            if this.kernelCutOff < this.geometricLateralCutOff
                matRad_cfg.dispWarning('Kernel Cut-Off ''%f mm'' cannot be smaller than geometric lateral cutoff ''%f mm''. Using ''%f mm''!',this.kernelCutOff,this.geometricLateralCutOff,this.geometricLateralCutOff);
                this.kernelCutOff = this.geometricLateralCutOff;
            end

            % TODO: calculate and add weightToMU for the generic photon
            % machine. Typical calibration: 100 cGy/100 MU in a 10x10 cm^2
            % field, 100 cm SSD, depth of dose maximum for the given beam
            % quality.
            if isfield(this.machine.data,'weightToMU')
                dij.weightToMU = this.machine.data.weightToMU;
            else
                dij.weightToMU = 100;
                matRad_cfg.dispWarning('photon machine file does not contain weight to MU scaling factor. Assuming %.1f.',dij.weightToMU);
            end


            %Original kernels in the first machine files of matRad were
            %scaled by a factor of 4 since the convolution grid of 0.5 mm
            %was hardcoded

            %% kernel convolution
            % set up convolution grid
            if this.isFieldBasedDoseCalc
                % get data from DICOM import
                this.intConvResolution = this.collimation.convResolution; %overwrite default value from dicom
                this.fieldWidth = this.collimation.fieldWidth;
            else
                if numel(unique([stf.bixelWidth])) > 1
                    matRad_cfg.dispError('Different bixelWidths pear beam are not supported!');
                end

                this.fieldWidth = unique([stf.bixelWidth]);
            end

            minKernelSpacing = min(diff(this.machine.data.kernelPos));
            if this.intConvResolution > minKernelSpacing
                matRad_cfg.dispWarning('Chosen kernel convolution resolution of %f mm is larger than minimum kernel spacing of %f mm. This can strongly affect absolute dosimetry.',this.intConvResolution,minKernelSpacing);
            end

            % calculate field size and distances
            fieldLimit = cast(ceil(this.fieldWidth/(2*this.intConvResolution)),this.precision);
            if this.isFieldBasedDoseCalc
                % Field shapes hold 2*fieldLimit pixels per dimension,
                % covering [-fieldLimit, fieldLimit)*intConvResolution
                nPixels = 2 * fieldLimit;
            else
                nPixels = floor(this.fieldWidth / this.intConvResolution);
            end
            % One point per fluence pixel at the pixel center, symmetric around the ray
            fieldGrid = cast(((0:nPixels - 1) - (nPixels - 1) / 2) * this.intConvResolution, this.precision);
            [this.F_X,this.F_Z] = meshgrid(fieldGrid);

            sigmaGauss = this.penumbraFWHM / sqrt(8*log(2)); % [mm]
            % use 5 times sigma as the limits for the gaussian convolution
            gaussLimit = cast(ceil(5*sigmaGauss/this.intConvResolution),this.precision);
            % The filter and kernel grids are symmetric around 0. With
            % 2*gaussLimit+1 and 2*kernelLimit+1 points, the convolution
            % sizes below still hold the full linear convolution
            [gaussFilterX,gaussFilterZ] = meshgrid((-gaussLimit:gaussLimit)*this.intConvResolution);
            %Scaling with intconvResolution^2 for correct convolution integral
            %in mm units
            this.gaussFilter =  this.intConvResolution^2 / (2*pi*sigmaGauss^2) * exp(-(gaussFilterX.^2+gaussFilterZ.^2)/(2*sigmaGauss^2) );
            this.gaussConvSize = 2*(fieldLimit + gaussLimit);

            % get kernel size and distances

            kernelLimit = cast(ceil(this.kernelCutOff/this.intConvResolution),this.precision);
            [this.kernelX, this.kernelZ] = meshgrid((-kernelLimit:kernelLimit)*this.intConvResolution);

            % precalculate convolved kernel size and distances
            kernelConvLimit = fieldLimit + gaussLimit + kernelLimit;
            % The FFT convolution places the first fluence pixel at
            % -fieldLimit*intConvResolution; shift the grid by the actual
            % position of the first pixel
            fieldGridShift = fieldGrid(1) + fieldLimit*this.intConvResolution;
            [this.convMx_X, this.convMx_Z] = meshgrid((-kernelConvLimit:kernelConvLimit-1)*this.intConvResolution + fieldGridShift);
            % calculate also the total size and distance as we need this during convolution extensively
            this.kernelConvSize = 2*kernelConvLimit;

            % define an effective lateral cutoff where dose will be calculated. note
            % that storage within the influence matrix may be subject to sampling
            this.effectiveLateralCutOff = this.geometricLateralCutOff + this.fieldWidth/sqrt(2);


            % Check if we can precompute fluence and precompute kernel
            % convolution if we use a uniform fluence per bixel (also for
            % 'weighted', which scales the uniform bixel afterwards)
            if ~this.isFieldBasedDoseCalc
                % Create fluence matrix
                this.Fpre = ones(floor(this.fieldWidth/this.intConvResolution),this.precision);

                if ~this.convolvePerRay()
                    % gaussian convolution of field to model penumbra
                    this.Fpre = real(ifft2(fft2(this.Fpre,this.gaussConvSize,this.gaussConvSize).*fft2(this.gaussFilter,this.gaussConvSize,this.gaussConvSize)));
                end
            end

            %% Initialize randomization
            [env, ~] = matRad_getEnvironment();

            switch env
                case 'MATLAB'
                    rng(this.randomSeed); %Initializes Mersenne Twister with seed 0
                case 'OCTAVE'
                    rand('state',this.randomSeed); %Initializes Mersenne Twister with state 0 (does not give similar random numbers as in Matlab)
                otherwise
                    rand('seed',this.randomSeed); %Fallback
                    matRad_cfg.dispWarning('Environment %s not recognized!',env);
            end

        end

        function currBeam = initBeam(this,currBeam,ct,cst,stf,i)
            % Method for initializing the beams for analytical pencil beam
            % dose calculation
            %
            % call:
            %   this.initBeam(ct,stf,dij,i)
            %
            % input:
            %   ct:                         matRad ct struct
            %   stf:                        matRad steering information struct
            %   dij:                        matRad dij struct
            %   i:                          index of beam
            %
            % output:
            %   dij:                        updated dij struct

            currBeam = initBeam@DoseEngines.matRad_PencilBeamEngineAbstract(this,currBeam,ct,cst,stf,i);

            matRad_cfg = MatRad_Config.instance();

            % get index of central ray or closest to the central ray
            [~,center] = min(sum(reshape([currBeam.ray.rayPos_bev],3,[]).^2));

            % get correct kernel for given SSD at central ray (nearest neighbor approximation)
            [~,currSSDix] = min(abs([this.machine.data.kernel.SSD]-currBeam.ray(center).SSD));
            % Display console message.
            matRad_cfg.dispInfo('\tSSD = %g mm ...\n',this.machine.data.kernel(currSSDix).SSD);

            %Hardcoded for now
            useKernels = {'kernel1','kernel2','kernel3'};

            kernelPos = this.machine.data.kernelPos;

            for k = 1:length(useKernels)
                kernel = this.machine.data.kernel(currSSDix).(useKernels{k});
                %Kernel has units 1/mm^2, needs to be scaled with the
                %convolution resolution to obtain correct normalization
                this.kernelMxs{k} = this.intConvResolution^2 * interp1(kernelPos,kernel,sqrt(this.kernelX.^2+this.kernelZ.^2),'linear',0);
            end

            % convolution here if the bixel fluence is not convolved per
            % ray and no field based dose calc
            if ~isempty(this.Fpre) && ~this.convolvePerRay()

                % Display console message.
                matRad_cfg.dispInfo('\tUniform bixel fluence (bixelPrimaryFluence = ''%s'') -> pre-compute kernel convolution...\n',this.bixelPrimaryFluence);

                % Get kernel interpolators
                this.interpKernelCache = this.getKernelInterpolators(this.Fpre);
            end
        end

        function [bixel] = computeBixel(this,currRay,k)
            % matRad photon dose calculation for an individual bixel
            %
            % call:
            %   bixel = this.computeBixel(currRay,k)

            bixel = struct();

            if this.calcDoseDirect
                bixel.weight = currRay.weight;
            end

            if isfield(this.tmpMatrixContainers,'physicalDose')
                bixel.physicalDose = this.calcSingleBixel(currRay.SAD,...
                    this.machine.data.m,...
                    this.machine.data.betas,...
                    currRay.interpKernels,...
                    currRay.radDepths,...
                    currRay.geoDepths,...
                    currRay.isoLatDists(:,1),...
                    currRay.isoLatDists(:,2),...
                    this.ignoreInvalidValues);

                % 'weighted' primary fluence: scale the uniform bixel by the
                % mean primary fluence across its aperture
                if isfield(currRay,'primaryFluenceWeight')
                    bixel.physicalDose = bixel.physicalDose * currRay.primaryFluenceWeight;
                end

                % sample dose only for bixel based dose calculation
                if this.enableDijSampling && ~this.isFieldBasedDoseCalc
                    [bixel.ix,bixel.physicalDose] = this.sampleDij(currRay.ix,bixel.physicalDose,currRay.radDepths,currRay.radialDist_sq,currRay.bixelWidth);
                else
                    bixel.ix = currRay.ix;
                end
            else
                bixel.ix = [];
            end
        end

        function interpKernels = getKernelInterpolators(this,Fx)

            matRad_cfg = MatRad_Config.instance();

            nKernels = length(this.kernelMxs);
            interpKernels = cell(1,nKernels);

            for ik = 1:nKernels
                % 2D convolution of Fluence and Kernels in fourier domain
                convMx = real( ifft2(fft2(Fx,this.kernelConvSize,this.kernelConvSize).* fft2(this.kernelMxs{ik},this.kernelConvSize,this.kernelConvSize)));

                % Creates an interpolant for kernes from vectors position X and Z
                if matRad_cfg.isMatlab
                    interpKernels{ik} = griddedInterpolant(this.convMx_X',this.convMx_Z',convMx','linear','none');
                elseif matRad_cfg.isOctave
                    %For some reason the use of interpn here is much faster
                    %than using interp2 in Octave
                    interpKernels{ik} = @(x,y) interpn(this.convMx_X(1,:),this.convMx_Z(:,1),convMx',x,y,'linear',NaN);
                end
            end
        end

        function [ixNew,bixelDoseNew] =  sampleDij(this,ix,bixelDose,radDepthV,rad_distancesSq,bixelWidth)
            % matRad dij sampling function
            % This function samples.
            %
            % call:
            %   [ixNew,bixelDoseNew] =
            %   this.sampleDij(ix,bixelDose,radDepthV,rad_distancesSq,sType,Param)
            %
            % input:
            %   ix:               indices of voxels where we want to compute dose influence data
            %   bixelDose:        dose at specified locations as linear vector
            %   radDepthV:        radiological depth vector
            %   rad_distancesSq:  squared radial distance to the central ray
            %   bixelWidth:       bixelWidth as set in pln (optional)
            %
            % output:
            %   ixNew:            reduced indices of voxels where we want to compute dose influence data
            %   bixelDoseNew      reduced dose at specified locations as linear vector
            %
            % References
            %   [1] http://dx.doi.org/10.1118/1.1469633
            %
            % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %
            % Copyright 2016 the matRad development team.
            %
            % This file is part of the matRad project. It is subject to the license
            % terms in the LICENSE file found in the top-level directory of this
            % distribution and at https://github.com/e0404/matRad/LICENSE.md. No part
            % of the matRad project, including this file, may be copied, modified,
            % propagated, or distributed except according to the terms contained in the
            % LICENSE file.
            %
            % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

            relDoseThreshold           = this.dijSampling.relDoseThreshold;
            LatCutOff                  = this.dijSampling.latCutOff;
            Type                       = this.dijSampling.type;
            deltaRadDepth              = this.dijSampling.deltaRadDepth;

            % if the input index vector is of type logical convert it to linear indices
            if islogical(ix)
                ix = find(ix);
            end

            %Increase sample cut-off by bixel width if given
            if nargin == 6 && ~isempty(bixelWidth)
                LatCutOff = LatCutOff + bixelWidth/sqrt(2); %use half of the bixel width diagonal as max. field size radius for sampling
            end

            %% remember dose values inside the inner core
            switch  Type
                case 'radius'
                    ixCore      = rad_distancesSq < LatCutOff^2;                 % get voxels indices having a smaller radial distance than r0
                case 'dose'
                    ixCore      = bixelDose > relDoseThreshold * max(bixelDose); % get voxels indices having a greater dose than the thresholdDose
                otherwise
                    matRad_cfg = MatRad_Config.instance();
                    matRad_cfg.dispError('Dij Sampling mode ''%s'' not known!',Type);
            end

            bixelDoseCore = bixelDose(ixCore);                         % save dose values that are not affected by sampling

            if all(ixCore)
                %% all bixels are in the core
                %exit function with core dose only
                ixNew = ix;
                bixelDoseNew = bixelDoseCore;
            else
                logIxTail           = ~ixCore;                                   % get voxels indices beyond r0
                linIxTail           = find(logIxTail);                           % convert logical index to linear index
                numTail             = numel(linIxTail);
                bixelDoseTail       = bixelDose(linIxTail);                      % dose values that are going to be reduced by sampling
                ixTail              = ix(linIxTail);                             % indices that are going to be reduced by sampling

                %% sample for each radiological depth the lateral halo dose
                radDepthTail        = (radDepthV(linIxTail));                    % get radiological depth in the tail

                % cluster radiological dephts to reduce computations
                B_r                 = int32(ceil(radDepthTail));                 % cluster radiological depths;
                maxRadDepth         = double(max(B_r));
                numClusterEdges     = max(2,floor(maxRadDepth/deltaRadDepth));
                C                   = int32(linspace(0,maxRadDepth,numClusterEdges));  % coarse clustering of rad depths
                C(end)              = C(end) + 1;                                % upper edges are exclusive, keep the deepest voxels

                ixNew               = zeros(numTail,1);                          % initialize new index vector
                bixelDoseNew        = zeros(numTail,1);                          % initialize new dose vector
                linIx               = int32(1:1:numTail)';
                IxCnt               = 1;

                %% loop over clustered radiological depths
                for i = 1:numel(C)-1
                    ixTmp              = linIx(B_r >= C(i) & B_r < C(i+1));      % extracting sub indices
                    if isempty(ixTmp)
                        continue
                    end
                    subDose            = bixelDoseTail(ixTmp);                   % get tail dose in current cluster
                    subIx              = ixTail(ixTmp);                          % get indices in current cluster
                    thresholdDose      = max(subDose);
                    r                  = rand(numel(subDose),1);                 % get random samples
                    ixSamp             = r<=(subDose/thresholdDose);
                    NumSamples         = sum(ixSamp);

                    ixNew(IxCnt:IxCnt+NumSamples-1,1)        = subIx(ixSamp);    % save new indices
                    bixelDoseNew(IxCnt:IxCnt+NumSamples-1,1) = thresholdDose;    % set the dose
                    IxCnt = IxCnt + NumSamples;
                end


                % cut new vectors and add inner core values
                ixNew        = [ix(ixCore);    ixNew(1:IxCnt-1)];
                bixelDoseNew = [bixelDoseCore; bixelDoseNew(1:IxCnt-1)];
            end

        end

        function [ray] = initRay(this,currBeam,j)

            ray = initRay@DoseEngines.matRad_PencilBeamEngineAbstract(this,currBeam,j);

            % convolution here if primary fluence convolved per ray OR field based dose calc
            if this.convolvePerRay()

                % overwrite field opening if necessary
                if this.isFieldBasedDoseCalc
                    F = ray.shape;
                    if ~isequal(size(F), size(this.F_X))
                        matRad_cfg = MatRad_Config.instance();
                        matRad_cfg.dispError(['Field shape of beam %d has %d x %d pixels, but collimation.fieldWidth = %g mm ' ...
                                              'at convResolution = %g mm requires %d x %d.'], ...
                                             currBeam.beamIndex, size(F, 1), size(F, 2), this.fieldWidth, ...
                                             this.intConvResolution, size(this.F_X, 1), size(this.F_X, 2));
                    end
                else
                    F = this.Fpre;
                end

                % apply the primary fluence to the field
                Fx = F .* this.getRayPrimaryFluence(ray);

                % convolve with the gaussian
                Fx = real( ifft2(fft2(Fx,this.gaussConvSize,this.gaussConvSize).* fft2(this.gaussFilter,this.gaussConvSize,this.gaussConvSize)) );

                % Get kernel interpolators
                ray.interpKernels = this.getKernelInterpolators(Fx);

            else
                ray.interpKernels = this.interpKernelCache;

                if strcmp(this.bixelPrimaryFluence,'weighted')
                    % The mean over the bixel aperture keeps the bixel's
                    % total fluence equal to the one of 'convolved'
                    Psi = this.getRayPrimaryFluence(ray);
                    ray.primaryFluenceWeight = mean(Psi(:));
                end
            end
        end

        function convolve = convolvePerRay(this)
            % Whether the fluence is convolved with the kernel for each ray
            % (field based dose calculation or bixelPrimaryFluence =
            % 'convolved') instead of once per beam
            convolve = this.isFieldBasedDoseCalc || strcmp(this.bixelPrimaryFluence,'convolved');
        end

        function Psi = getRayPrimaryFluence(this,ray)
            % Primary fluence of the machine on the fluence grid of a ray.
            % F_X/F_Z are lateral offsets from the ray in the beam's eye
            % view, so the distance to the central axis follows from the
            % ray position in the beam's eye view
            primaryFluence = this.machine.data.primaryFluence;
            r   = sqrt( (this.F_X + ray.rayPos_bev(1)).^2 + (this.F_Z + ray.rayPos_bev(3)).^2 );
            Psi = interp1(primaryFluence(:,1)',primaryFluence(:,2)',r,'linear',0);
        end
    end

    methods (Static)

        function [available,msg] = isAvailable(pln,machine)
            % see superclass for information

            msg = [];
            available = false;

            if nargin < 2
                machine = matRad_loadMachine(pln);
            end

            %checkBasic
            try
                checkBasic = isfield(machine,'meta') && isfield(machine,'data');

                %check modality
                checkModality = any(strcmp(DoseEngines.matRad_PhotonPencilBeamSVDEngine.possibleRadiationModes, machine.meta.radiationMode));

                preCheck = checkBasic && checkModality;

                if ~preCheck
                    return;
                end
            catch
                msg = 'Your machine file is invalid and does not contain the basic field (meta/data/radiationMode)!';
                return;
            end


            %Basic check for information (does not check data integrity & subfields etc.)
            checkData = all(isfield(machine.data,{'betas','energy','m','primaryFluence','kernel','kernelPos'}));
            checkMeta = all(isfield(machine.meta,{'SAD','SCD'}));

            if checkData && checkMeta
                available = true;
            else
                available = false;
                return;
            end

            %Now check for optional fields that would be guessed otherwise
            checkOptional = isfield(machine.data,'penumbraFWHMatIso');
            if checkOptional
                msg = 'No penumbra given, generic value will be used!';
            end
        end

        function bixelDose = calcSingleBixel(SAD,m,betas,interpKernels,...
                radDepths,geoDists,isoLatDistsX,isoLatDistsZ,ignoreInvalidValues)
            % matRad photon dose calculation for an individual bixel
            %   This is defined as a static function so it can also be
            %   called individually for certain applications without having
            %   a fully defined dose engine
            %
            % call:
            %   dose = this.calcPhotonDoseBixel(SAD,m,betas,Interp_kernel1,...
            %                  Interp_kernel2,Interp_kernel3,radDepths,geoDists,...
            %                  isoLatDistsX,isoLatDistsZ)
            %
            % input:
            %   SAD:                source to axis distance
            %   m:                  absorption in water (part of the dose calc base
            %                       data)
            %   betas:              beta parameters for the parameterization of the
            %                       three depth dose components
            %   interpKernels:      kernel interpolators for dose calculation
            %   radDepths:          radiological depths
            %   geoDists:           geometrical distance from virtual photon source
            %   isoLatDistsX:       lateral distance in X direction in BEV from central
            %                       ray at iso center plane
            %   isoLatDistsZ:       lateral distance in Z direction in BEV from central
            %                       ray at iso center plane
            %
            % output:
            %   dose:               photon dose at specified locations as linear vector
            %
            % References
            %   [1] http://www.ncbi.nlm.nih.gov/pubmed/8497215
            %

            if nargin < 9
                ignoreInvalidValues = false;
            end

            % Compute depth dose components according to [1, eq. 17]
            doseComponent = betas./(betas-m) .* (exp(-m*radDepths) - exp(-betas.*radDepths));

            % Multiply with lateral 2D-convolved kernels using
            % grid interpolation at lateral distances (summands in [1, eq.
            % 19] w/o inv sq corr)
            for ik = 1:length(interpKernels)
                doseComponent(:,ik) = doseComponent(:,ik) .* interpKernels{ik}(isoLatDistsX,isoLatDistsZ);
            end

            % now add everything together (eq 19 w/o inv sq corr -> see below)
            bixelDose = sum(doseComponent,2);

            % inverse square correction
            bixelDose = bixelDose .* ((SAD)./geoDists(:)).^2;

            % check if we have valid dose values and adjust numerical instabilities
            % from fft convolution
            bixelDose(bixelDose < 0 & bixelDose > -1e-14) = 0;
            if ~ignoreInvalidValues && any(isnan(bixelDose) | bixelDose<0)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError([ ...
                    'Invalid numerical values in photon dose calculation.\n' ...
                    'Check your kernel or set ignoreInvalidValues to true.']);
            end
        end

    end

end
