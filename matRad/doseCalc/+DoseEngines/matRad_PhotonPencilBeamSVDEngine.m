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
        bixelPrimaryFluence             % primary fluence of bixels: 'weighted' (mean over each bixel), 'uniform' (ignored) or 'convolved' (slow)
        kernelCutOff;                   %cut off in [mm] of kernel values
        randomSeed = 0;                 %for bixel sampling
        intConvResolution = 0.5;        %resolution for kernel convolution [mm]

        enableDijSampling = true;
        dijSampling;                    %struct with lateral dij sampling parameters
        ignoreInvalidValues = false;    %ignore negative, infinite or NaN values in bixel calculation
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

        bixelLateralCutOff              % lateral distance [mm] around the rays of the current beam within which the dose of a bixel is calculated
        thinningFactor = 1              % inverse fraction of the voxels calculated beyond thinningDistance (1: all)
        thinningDistance                % lateral distance [mm] around a ray at which the thinning starts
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
            end
        end

        function setDefaults(this)
            setDefaults@DoseEngines.matRad_PencilBeamEngineAbstract(this);

            %Assign defaults from Config
            matRad_cfg = MatRad_Config.instance();
            this.bixelPrimaryFluence            = matRad_cfg.defaults.propDoseCalc.bixelPrimaryFluence;
            if isfield(matRad_cfg.defaults.propDoseCalc, 'useCustomPrimaryPhotonFluence')
                this.useCustomPrimaryPhotonFluence = matRad_cfg.defaults.propDoseCalc.useCustomPrimaryPhotonFluence;
            end
            this.kernelCutOff                   = matRad_cfg.defaults.propDoseCalc.kernelCutOff;

            %dij sampling defaults
            this.dijSampling.relDoseThreshold = 0.01;
            this.dijSampling.latCutOff        = 20;
            this.dijSampling.type             = 'radius';
            this.dijSampling.deltaRadDepth    = 5;
            % beyond thinningCutOff [mm], the dose of a bixel is only calculated
            % in 1 / thinningFactor of the voxels
            this.dijSampling.thinningFactor   = 4;
            this.dijSampling.thinningCutOff   = 50;
        end
    end

    methods (Access = protected)

        function dij = initDoseCalc(this,ct,cst,stf)
            %% Assign parameters
            matRad_cfg = MatRad_Config.instance();

            % 0 if field calc is bixel based, 1 if dose calc is field based
            this.isFieldBasedDoseCalc = matRad_FieldShape.isFieldBased(stf);

            %% Call Superclass init
            dij = initDoseCalc@DoseEngines.matRad_PencilBeamEngineAbstract(this,ct,cst,stf);
            dij.primaryFluence = this.bixelPrimaryFluence;
            if this.isFieldBasedDoseCalc
                dij.primaryFluence = 'convolved';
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
                this.fieldWidth = matRad_FieldShape.validateStf(stf, this.machine);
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
            if this.isFieldBasedDoseCalc
                % All beams share the grid of the largest field shape
                fieldGrid = cast(matRad_FieldShape.getPixelCenters(this.fieldWidth / 2, this.intConvResolution), this.precision);
                fieldLimit = cast(numel(fieldGrid) / 2, this.precision);
            else
                fieldLimit = cast(ceil(this.fieldWidth / (2 * this.intConvResolution)), this.precision);
                nPixels = floor(this.fieldWidth / this.intConvResolution);
                % One point per fluence pixel at the pixel center, symmetric around the ray
                fieldGrid = cast(((0:nPixels - 1) - (nPixels - 1) / 2) * this.intConvResolution, this.precision);
            end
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
            if ~this.isFieldBasedDoseCalc
                % the dose of a bixel reaches farthest along its diagonal (see
                % initBixelCutOff), the grid has to cover this distance along x and z
                diagonalLimit = ceil((this.kernelCutOff + this.fieldWidth / sqrt(2)) / this.intConvResolution) + 1;
                kernelConvLimit = max(kernelConvLimit, cast(diagonalLimit, this.precision));
            end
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

            % bixels may reach farther within this region, see initBixelCutOff
            this.bixelLateralCutOff = this.effectiveLateralCutOff;
            if ~(this.dosimetricLateralCutOff >= 0 && this.dosimetricLateralCutOff <= 1)
                matRad_cfg.dispError('dosimetricLateralCutOff must be between 0 and 1!');
            end

            % Check if we can precompute fluence and precompute kernel
            % convolution if we use a uniform fluence
            if ~this.isFieldBasedDoseCalc
                % Create fluence matrix
                this.Fpre = ones(floor(this.fieldWidth/this.intConvResolution),this.precision);

                if ~strcmp(this.bixelPrimaryFluence, 'convolved')
                    % gaussian convolution of field to model penumbra
                    this.Fpre = this.convolvePenumbra(this.Fpre);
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
                this.kernelMxs{k} = this.getKernelMatrix(kernelPos, kernel, this.kernelX, this.kernelZ, this.intConvResolution);
            end

            % convolution here if no custom primary fluence and no field based dose calc
            if ~isempty(this.Fpre) && ~strcmp(this.bixelPrimaryFluence, 'convolved') && ~this.isFieldBasedDoseCalc

                % Display console message.
                matRad_cfg.dispInfo('\tSame fluence for all bixels -> pre-compute kernel convolution...\n');

                % Get kernel interpolators
                this.interpKernelCache = this.getKernelInterpolators(this.Fpre);
            end

            if ~this.isFieldBasedDoseCalc
                this.initBixelCutOff(currBeam);
            end
            this.initThinning();
            if this.thinningFactor > 1
                % every ray keeps one random group of the voxels far from it
                currBeam.voxelDirections = currBeam.bevCoords ./ sqrt(sum(currBeam.bevCoords.^2, 2));
                currBeam.thinningGroup = randi(this.thinningFactor, size(currBeam.bevCoords, 1), 1);
            end

            % combine the field shape of each ray (usually one) to a single
            % convolved fluence, so that the ray only has to interpolate
            if this.isFieldBasedDoseCalc
                currBeam.fieldInterpKernels = cell(1, numel(currBeam.ray));
                for j = 1:numel(currBeam.ray)
                    Fx = this.getFieldFluence(currBeam.ray(j));
                    currBeam.fieldInterpKernels{j} = this.getKernelInterpolators(Fx);
                end
            end
        end

        function fluence = getFieldFluence(this, ray)
            % Net fluence of the field shape of a ray with the primary fluence
            % and the penumbra of the kernel data, unless the shape already
            % contains them
            [fluence, isConvolved, includesPrimaryFluence] = matRad_FieldShape.getNetShape(ray, double(this.F_X(1, :)));
            fluence = cast(fluence, this.precision);
            if ~includesPrimaryFluence
                fluence = this.applyPrimaryFluence(fluence, ray);
            end
            if isConvolved
                % same position in the array as after convolvePenumbra
                margin = (size(this.gaussFilter, 1) - 1) / 2;
                padded = zeros(this.gaussConvSize, this.precision);
                padded(margin + (1:size(fluence, 1)), margin + (1:size(fluence, 2))) = fluence;
                fluence = padded;
            else
                fluence = this.convolvePenumbra(fluence);
            end
        end

        function fluence = applyPrimaryFluence(this, opening, ray)
            % Multiplies the fluence around a ray with the primary fluence
            primaryFluence = this.machine.data.primaryFluence;
            % F_X/F_Z are lateral offsets from the ray in the beam's
            % eye view, so the distance to the central axis follows
            % from the ray position in the beam's eye view
            r = sqrt((this.F_X + ray.rayPos_bev(1)).^2 + (this.F_Z + ray.rayPos_bev(3)).^2);
            psi = interp1(primaryFluence(:, 1)', primaryFluence(:, 2)', r, 'linear', 0);
            fluence = opening .* psi;
        end

        function fluence = convolvePenumbra(this, fluence)
            % Convolves a fluence with the Gaussian penumbra of the kernels
            fluence = real(ifft2(fft2(fluence, this.gaussConvSize, this.gaussConvSize) .* fft2(this.gaussFilter, this.gaussConvSize, this.gaussConvSize)));
        end

        function [bixel] = computeBixel(this,currRay,k)
            % matRad photon dose calculation for an individual bixel
            %
            % call:
            %   bixel = this.computeBixel(currRay,k)

            bixel = struct();

            if this.calcDoseDirect
                bixel.weight = currRay.weight(k);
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

                if isfield(currRay, 'primaryFluenceWeight')
                    bixel.physicalDose = bixel.physicalDose * currRay.primaryFluenceWeight;
                end

                if isfield(currRay, 'thinningWeight')
                    bixel.physicalDose = bixel.physicalDose .* currRay.thinningWeight;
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

            if nargin < 6
                bixelWidth = [];
            end

            [ixNew, bixelDoseNew] = matRad_sampleDij(ix, bixelDose, radDepthV, rad_distancesSq, this.dijSampling, bixelWidth);
        end

        function initBixelCutOff(this, currBeam)
            % Sets the lateral reach of the bixels of a beam. The wider the
            % beam, the more of its dose is scatter from distant bixels. The
            % reach is therefore the smallest one with which all bixels
            % together, equally weighted, still give the fraction
            % dosimetricLateralCutOff of their dose in the middle of the beam.
            % Towards the edges, the dose is lower and a larger fraction of it
            % comes from the far side of the beam and is lost
            maxDistance = double(this.kernelCutOff + this.fieldWidth / sqrt(2)); % range of the kernels from the corners of the bixel
            if this.dosimetricLateralCutOff == 1
                scatterReach = maxDistance;
            elseif this.dosimetricLateralCutOff == 0
                scatterReach = 0;
            else
                interpKernels = this.interpKernelCache;
                if strcmp(this.bixelPrimaryFluence, 'convolved')
                    interpKernels = this.getKernelInterpolators(this.convolvePenumbra(this.Fpre));
                end

                % lateral dose profile of a bixel, at a depth where scatter matters
                scatterDepth = 200; % [mm]
                m = this.machine.data.m;
                betas = this.machine.data.betas;
                depthDose = betas ./ (betas - m) .* (exp(-m * scatterDepth) - exp(-betas * scatterDepth));
                distance = (0:floor(maxDistance))';
                profile = zeros(size(distance));
                for ik = 1:numel(interpKernels)
                    profile = profile + double(depthDose(ik) * interpKernels{ik}(distance, zeros(size(distance))));
                end

                rayPos = double(reshape([currBeam.ray.rayPos_bev], 3, [])');
                centralDistance = sqrt(sum((rayPos - mean(rayPos, 1)).^2, 2));
                centralRays = find(centralDistance <= max(20, min(centralDistance) + 1e-3))'; % [mm]
                scatterReach = 0;
                for j = centralRays
                    distanceIx = ceil(sqrt((rayPos(:, 1) - rayPos(j, 1)).^2 + (rayPos(:, 3) - rayPos(j, 3)).^2)) + 1;
                    numBixels = accumarray(distanceIx(distanceIx <= numel(distance)), 1, size(distance));
                    dose = cumsum(numBixels .* profile);
                    scatterReach = max(scatterReach, distance(find(dose >= this.dosimetricLateralCutOff * dose(end), 1)));
                end
                scatterReach = min(scatterReach + this.fieldWidth / sqrt(2), maxDistance);
            end
            this.bixelLateralCutOff = max(this.effectiveLateralCutOff, scatterReach);

            matRad_cfg = MatRad_Config.instance();
            matRad_cfg.dispInfo('\tLateral reach of the bixels: %.0f mm\n', this.bixelLateralCutOff);
        end

        function initThinning(this)
            % Sets up the thinning of the voxels far from a ray. It is part of
            % the dij sampling, but takes place before the dose calculation
            this.thinningFactor = 1;
            if ~this.enableDijSampling || this.isFieldBasedDoseCalc || ~isfield(this.dijSampling, 'thinningFactor')
                return
            end

            factor = this.dijSampling.thinningFactor;
            if ~(isnumeric(factor) && isscalar(factor) && isfinite(factor) && factor >= 1 && factor == round(factor))
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('dijSampling.thinningFactor must be a positive integer!');
            end

            % never thin out the core of the sampling
            cutOff = this.dijSampling.latCutOff;
            if isfield(this.dijSampling, 'thinningCutOff')
                cutOff = max(cutOff, this.dijSampling.thinningCutOff);
            end
            this.thinningDistance = cutOff + this.fieldWidth / sqrt(2);
            if this.thinningDistance < this.bixelLateralCutOff
                this.thinningFactor = double(factor);
            end
        end

        function lateralRayCutOff = getLateralDistanceFromDoseCutOffOnRay(this, ~)
            lateralRayCutOff = this.bixelLateralCutOff;
        end

        function ray = getRayGeometryFromBeam(this, ray, currBeam)
            % Thins out the voxels far from the ray before their geometry and
            % dose are calculated. The kept voxels get a higher weight, so the
            % expected dose does not change
            if this.thinningFactor == 1
                ray = getRayGeometryFromBeam@DoseEngines.matRad_PencilBeamEngineAbstract(this, ray, currBeam);
                return
            end

            % voxels within a cone around the ray, i.e. within the lateral
            % distance scaled from the isocenter plane to the voxel
            rayDirection = reshape(ray.targetPoint_bev - ray.sourcePoint_bev, 3, 1);
            rayDirection = cast(rayDirection / norm(rayDirection), this.precision);
            cosAngle = currBeam.voxelDirections * rayDirection;
            isNear = cosAngle >= cos(atan(this.thinningDistance / ray.SAD));
            % the superclass applies the exact cut-off, the tolerance covers rounding
            isReached = cosAngle >= cos(atan(this.bixelLateralCutOff / ray.SAD)) - 1e-5;
            isKept = isNear | (isReached & currBeam.thinningGroup == randi(this.thinningFactor));

            currBeam.validCoordsAll = currBeam.validCoordsAll & isKept;
            currBeam.validCoords = cellfun(@(valid) valid & isKept, currBeam.validCoords, 'UniformOutput', false);
            ray = getRayGeometryFromBeam@DoseEngines.matRad_PencilBeamEngineAbstract(this, ray, currBeam);

            weight = cast([this.thinningFactor; 1], this.precision);
            ray.thinningWeight = cellfun(@(valid) weight(isNear(valid) + 1), ray.validCoords, 'UniformOutput', false);
        end

        function scenRay = extractSingleScenarioRay(this, ray, scenIdx)
            scenRay = extractSingleScenarioRay@DoseEngines.matRad_PencilBeamEngineAbstract(this, ray, scenIdx);
            if isfield(scenRay, 'thinningWeight')
                ctScen = this.multScen.linearMask(this.multScen.scenNum(scenIdx), 1);
                scenRay.thinningWeight = scenRay.thinningWeight{ctScen};
            end
        end

        function [ray] = initRay(this,currBeam,j)

            ray = initRay@DoseEngines.matRad_PencilBeamEngineAbstract(this,currBeam,j);

            if this.isFieldBasedDoseCalc
                % convolved for the whole beam in initBeam
                ray.interpKernels = currBeam.fieldInterpKernels{j};
            elseif strcmp(this.bixelPrimaryFluence, 'convolved')
                % the primary fluence differs between the bixels
                Fx = this.convolvePenumbra(this.applyPrimaryFluence(this.Fpre, ray));
                ray.interpKernels = this.getKernelInterpolators(Fx);
            else
                ray.interpKernels = this.interpKernelCache;
                if strcmp(this.bixelPrimaryFluence, 'weighted')
                    % the mean keeps the total fluence of the bixel
                    fluence = this.applyPrimaryFluence(ones(size(this.F_X), this.precision), ray);
                    ray.primaryFluenceWeight = mean(fluence(:));
                end
            end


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


        function kernelMx = getKernelMatrix(kernelPos, kernel, kernelX, kernelZ, convResolution)
            % Kernel sampled on the convolution grid, normalized for the
            % convolution integral (dimensionless)
            %
            % call:
            %   kernelMx = DoseEngines.matRad_PhotonPencilBeamSVDEngine.getKernelMatrix(kernelPos,kernel,kernelX,kernelZ,convResolution)
            %
            % input:
            %   kernelPos:      radial positions of the tabulated kernel [mm]
            %   kernel:         tabulated kernel [1/mm^2]
            %   kernelX:        lateral X positions of the convolution grid [mm]
            %   kernelZ:        lateral Z positions of the convolution grid [mm]
            %   convResolution: resolution of the convolution grid [mm]
            %
            % output:
            %   kernelMx:       kernel matrix on the convolution grid
            %
            % The kernel [1/mm^2] is scaled with convResolution^2 [mm^2]
            % for the convolution integral. If the kernel is tabulated from
            % r = 0, its first entry is not a density but the kernel
            % integrated over the central disc of radius kernelPos(2),
            % divided by kernelPos(2)^2 (the convention of the kernel fit,
            % which lumps the disc into one pixel of the tabulation grid).
            % This weight is put on the central pixel whatever the
            % convolution resolution, and the kernel is zero elsewhere in
            % the disc. On a grid with the tabulation spacing, this equals
            % sampling the kernel directly.

            r = sqrt(kernelX.^2 + kernelZ.^2);
            kernelMx = convResolution^2 * interp1(kernelPos, kernel, r, 'linear', 0);

            if numel(kernelPos) > 1 && kernelPos(1) == 0
                discRadius = kernelPos(2);
                [~, centerIx] = min(r(:));
                kernelMx(r < discRadius) = 0;
                kernelMx(centerIx) = discRadius^2 * kernel(1);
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
            tolerance = max(1e-14, 10 * eps(matRad_underlyingTypeCompat(bixelDose)));
            bixelDose(bixelDose < 0 & bixelDose > -tolerance) = 0;
            if ~ignoreInvalidValues && any(isnan(bixelDose) | bixelDose<0)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError([ ...
                    'Invalid numerical values in photon dose calculation.\n' ...
                    'Check your kernel or set ignoreInvalidValues to true.']);
            end
        end

    end

    %% deprecated properties
    properties (Dependent)
        useCustomPrimaryPhotonFluence % deprecated property, replaced with bixelPrimaryFluence
    end

    methods

        function set.bixelPrimaryFluence(this, value)
            if ~(ischar(value) && any(strcmp(value, {'uniform', 'weighted', 'convolved'})))
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('bixelPrimaryFluence must be ''uniform'', ''weighted'' or ''convolved''.');
            end
            this.bixelPrimaryFluence = value;
        end

        function set.useCustomPrimaryPhotonFluence(this, value)
            this.warnDeprecatedEngineProperty('useCustomPrimaryPhotonFluence', '', 'bixelPrimaryFluence');
            if value
                this.bixelPrimaryFluence = 'convolved';
            else
                this.bixelPrimaryFluence = 'uniform';
            end
        end

        function value = get.useCustomPrimaryPhotonFluence(this)
            this.warnDeprecatedEngineProperty('useCustomPrimaryPhotonFluence', '', 'bixelPrimaryFluence');
            value = strcmp(this.bixelPrimaryFluence, 'convolved');
        end

    end
end
