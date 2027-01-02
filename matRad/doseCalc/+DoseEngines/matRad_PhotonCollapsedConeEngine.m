classdef matRad_PhotonCollapsedConeEngine < DoseEngines.matRad_PencilBeamEngineAbstract
    % matRad_PhotonCollapsedConeEngine: photon dose calculation with
    %   collapsed cone convolution/superposition of a polyenergetic energy
    %   deposition kernel (Ahnesjo 1989)
    %
    %   For each bixel the TERMA is computed on the dose grid voxels returned
    %   by the ray tracer and transported with a set of collapsed cones whose
    %   polar axis is tilted along the beam axis or the bixel's ray. The transport is performed
    %   by the mex file matRad_collapsedConeMex or, if it is not compiled, by
    %   the MATLAB implementation matRad_collapsedConeTransport. The absolute
    %   dose is normalized to the analytical SVD pencil beam depth dose of the
    %   machine at a reference depth in water.
    %
    %   Configurable properties (pln.propDoseCalc):
    %
    %   - kernelSettings: struct with the kernel and cone settings (fields that are not given keep their default):
    %       database                database of monoenergetic energy deposition kernels (file or struct, default:
    %                               water kernels computed with EGSnrc/EDKnrc), see matRad_getCollapsedConeKernel
    %       numPolarAngles          number of polar cone bins (at most 48, a divisor of 48 if they are uniform). Default: 12
    %       polarBins               'energy' (bins of similar energy, narrow forward) or 'uniform' (same width). Default: 'energy'
    %       numAzimuthalAngles      number of azimuthal cones per polar bin. Default: 8
    %       numScatterExponentials  number of exponential terms of the scatter kernel (1 or 2). Default: 1
    %       scatterFitRadius        largest radius [mm] included in the fit of the scatter kernel. Default: 200
    %       tilt                    polar axis of the cones, 'beam' (beam axis, same transport lattice for all bixels
    %                               of a beam) or 'ray' (ray of each bixel, which causes lattice aliasing in the summed
    %                               dose). Default: 'beam'
    %   - scatterCutOff: lateral margin [mm] of the transport sub-volume around the TERMA of each bixel; dose is stored
    %     within max(geometricLateralCutOff, scatterCutOff) around each ray
    %   - normalizationDepth: depth [mm] of the absolute dose normalization
    %   - sourceModel: virtual source model of the beam (see matRad_VirtualSourceModel.select): a model type of
    %     supportedSourceModels, a model struct or object. Default: empty, i.e. the Tacke model of the machine
    %     (machine.data.sourceModels.tacke), inferred from the pencil beam data if the machine has none
    %   - energySpectrum: photon energy spectrum, see matRad_FluenceSpectrum.create (spectrum object, struct with a type
    %     and its parameters, struct with energy [MeV] and fluence, or EGSnrc spectrum file). Default: empty, i.e. the
    %     spectrum of the source model
    %   - useMex: use the compiled transport if available
    %   - numThreads: number of OpenMP threads of the mex file (0 = default)
    %   - hardeningCorrection: attenuation and hardening of the beam with depth: 'spectrum' (TERMA of the energy
    %     spectrum, separately for the primary and scatter part of the kernel), 'fit' (effective attenuation
    %     mu0 / (1 + beta d), with mu0 and beta fitted so that the broad field depth dose matches the pencil beam data of
    %     the machine) or 'none' (constant attenuation coefficient machine.data.m of the pencil beam data).
    %     Default: 'spectrum'
    %   - beamForward: forward dose with a single transport of the weighted TERMA of all bixels of a beam (only with
    %     kernelSettings.tilt 'beam'); without the cut-offs this equals the dose influence matrix times the weights
    %   - enableDijSampling: enable the lateral dij sampling
    %   - dijSampling: sampling parameters, see matRad_sampleDij
    %
    %   The beam is taken from the virtual source model: the TERMA follows
    %   its fluence in the isocenter plane (blurred by the focal spot) and
    %   its spectrum at the off-axis angle and depth of each voxel; each bixel
    %   edge is blurred by the focal spot projected through the MLC leaf
    %   stack (machine.meta.headGeometry.mlc, else the collimator at
    %   machine.meta.SCD), combined with the blur of the leaf shape
    %   (machine.meta.headGeometry.mlcEdgeBlurFWHM, see
    %   matRad_VirtualSourceModel.getBeamletEdgeFWHM), and the kernel uses
    %   the reference spectrum. The electron
    %   contamination and the output correction of a model are not applied
    %   (a dose influence matrix has no field size for the output
    %   correction). A Tacke model inferred from a machine without source
    %   model reproduces the primary fluence and penumbra of the pencil beam
    %   data, without off-axis softening.
    %
    %   Beams with field shapes instead of bixels (matRad_FieldShape) are
    %   calculated with a single net fluence map per beam. Segments with
    %   devices get the penumbra of each device
    %   (matRad_VirtualSourceModel.getDeviceEdgeFWHM), a net map gets the one
    %   of the bixel edges unless it is already convolved.
    %
    %   The polyenergetic kernel is built from the kernel database and the
    %   reference spectrum of the source model (TERMA weighted; the average over
    %   the reference field, see matRad_FluenceSpectrum.getReferenceSpectrum)
    %   and fitted per polar bin, with the smallest fitted radius at half the
    %   smallest dose grid voxel size. The fit is cached by
    %   matRad_getCollapsedConeKernel.
    %
    %   With the hardening correction 'spectrum' the primary and the scatter
    %   part of the kernel are convolved with their own TERMA (Hoban 1995,
    %   matRad_calcCollapsedConeTerma): the energy spectrum gets harder with
    %   depth and softer off axis, which changes the fraction of the energy in
    %   the primary part. The pencil beam data then only set the absolute dose
    %   at the normalization depth. With 'fit' and 'none' both parts share one
    %   TERMA, scaled off axis with getTermaSofteningFactor of the source model.
    %
    %   Limitations: the shape of both kernel parts is the one of the
    %   reference spectrum everywhere, and the kernel is computed in water
    %   and scaled with the relative electron density. For range uncertainty
    %   scenarios, the radiological depth scaling is applied to the TERMA
    %   calculation, whereas the kernel transport uses the unscaled relative
    %   electron density cube.
    %
    % References
    %   [1] Ahnesjo, Med. Phys. 16, 577 (1989)
    %   [2] Bortfeld, Schlegel, Rhein, Med. Phys. 20, 311 (1993)
    %   [3] Hoban, Med. Phys. 22, 2035 (1995)
    %
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %
    % Copyright 2026 the matRad development team.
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
        possibleRadiationModes = {'photons'} % radiation modes the engine can process
        name = 'Collapsed Cone Convolution' % user readable name of the engine
        shortName = 'CCC' % identifier used in pln.propDoseCalc.engine
        supportedSourceModels = {'tacke'} % virtual source model types the engine can use, in the order of preference
    end

    properties (SetAccess = public, GetAccess = public)
        kernelSettings % struct with the kernel and cone settings, see the class description and defaultKernelSettings
        scatterCutOff = 150 % lateral margin [mm] of the transport sub-volume around the TERMA of each bixel
        normalizationDepth = 100 % depth [mm] of the absolute dose normalization to the machine depth dose
        sourceModel = [] % virtual source model (type, struct or object), empty: the first supported model of the machine
        energySpectrum = [] % photon energy spectrum (see matRad_FluenceSpectrum.create), empty: the spectrum of the source model
        useMex = true % use the compiled transport matRad_collapsedConeMex if available
        numThreads = 0 % number of OpenMP threads of the mex file, 0 uses the OpenMP default
        enableDijSampling = true % enable the lateral sampling of the dose influence matrix
        dijSampling % struct with the dij sampling parameters, see matRad_sampleDij
        randomSeed = 0 % seed of the random numbers used for the dij sampling
        ignoreInvalidValues = false % do not raise an error for NaN, infinite or negative doses
        hardeningCorrection = 'spectrum' % attenuation and hardening of the TERMA: 'spectrum', 'fit' or 'none', see the class description
        beamForward = true % forward dose with one transport per beam (kernelSettings.tilt 'beam' only)
    end

    properties (Constant, Access = protected)
        fluenceProfileSpacing = 1 % spacing [mm] of the fluence profile in the isocenter plane
        termaRadiusSpacing = 5 % spacing [mm] of the radii in the isocenter plane of the TERMA table
        termaDepths = 0:10:1500 % radiological depths [mm] of the TERMA table, held constant beyond
        fieldMapResolution = 0.25 % pixel size [mm] of the fluence map of field shapes
    end

    properties (SetAccess = protected, GetAccess = public)
        kernel % fitted kernel (polar bins, A, a, B, b) used for the transport
        kernelSpectrumInfo % TERMA weighting of the energy spectrum used to build the kernel
        spectrumModel % photon fluence spectrum object (matRad_FluenceSpectrum) of the dose calculation
        normalizationFactor % absolute dose normalization factor
        activeSourceModel % virtual source model object (matRad_VirtualSourceModel) of the dose calculation
        penumbraFWHM % geometric penumbra FWHM [mm] of the bixel edges at the isocenter, [x z] in beam's eye view
        isFieldBasedDoseCalc = false % true if the beams have field shapes instead of bixels
        fluenceProfile % relative primary photon fluence [r, value] in the isocenter plane, r [mm]
        termaTable % TERMA per fluence: struct with radius [mm] in the isocenter plane, depth [mm] and terma (radii x depths x kernel parts)
        mexAvailable = false % true if the compiled transport is used
        densityCubes % relative electron density cubes on the dose grid, one per CT scenario
        localDirections % cone directions in the local frame with the polar axis along z
        directionWeights % kernel weights and attenuation coefficients per component and direction
        hardeningMu0 % surface attenuation coefficient [1/mm] of the effective TERMA attenuation ('fit' and 'none')
        hardeningBeta % hardening coefficient [1/mm] of the effective TERMA attenuation ('fit' and 'none')
    end

    methods

        function this = matRad_PhotonCollapsedConeEngine(pln)
            % Constructor
            %
            % call:
            %   engine = DoseEngines.matRad_PhotonCollapsedConeEngine(pln)
            %
            % input:
            %   pln:    matRad plan meta information struct

            if nargin < 1
                pln = [];
            end

            this = this@DoseEngines.matRad_PencilBeamEngineAbstract(pln);
        end

        function setDefaults(this)
            % Sets the default properties of the engine
            setDefaults@DoseEngines.matRad_PencilBeamEngineAbstract(this);

            this.kernelSettings = this.defaultKernelSettings();

            this.dijSampling.relDoseThreshold = 0.01;
            this.dijSampling.latCutOff = 20;
            this.dijSampling.type = 'radius';
            this.dijSampling.deltaRadDepth = 5;
        end

        function terma = termaPerFluence(this, radius, radDepths)
            % TERMA per fluence [1/mm] at the radii [mm] in the isocenter
            % plane (one for all depths or one per depth) and the
            % radiological depths [mm], one column per kernel part. The
            % logarithm is interpolated, since the TERMA is nearly exponential
            table = this.termaTable;
            depths = min(max(double(radDepths(:)), table.depth(1)), table.depth(end));
            radius = min(double(radius(:)), table.radius(end)) .* ones(size(depths));
            terma = zeros(numel(depths), size(table.terma, 3));
            for part = 1:size(table.terma, 3)
                terma(:, part) = exp(interp2(table.depth, table.radius, log(max(table.terma(:, :, part), realmin)), depths, radius, 'linear'));
            end
        end

    end

    methods (Access = protected)

        function dij = initDoseCalc(this, ct, cst, stf)
            % Initializes kernel, cone directions, density cubes, mex
            % availability and the absolute dose normalization
            matRad_cfg = MatRad_Config.instance();

            this.isFieldBasedDoseCalc = matRad_FieldShape.isFieldBased(stf);
            if ~this.isFieldBasedDoseCalc
                fieldWidth = unique([stf.bixelWidth]);
                if numel(fieldWidth) > 1
                    matRad_cfg.dispError('Different bixel widths per beam are not supported!');
                end
            end

            dij = initDoseCalc@DoseEngines.matRad_PencilBeamEngineAbstract(this, ct, cst, stf);
            dij.primaryFluence = 'convolved';

            if this.isFieldBasedDoseCalc
                fieldWidth = matRad_FieldShape.validateStf(stf, this.machine);
            end

            this.initSourceModel();

            this.validateKernelSettings();

            if this.scatterCutOff < 50
                matRad_cfg.dispWarning('Scatter cut-off of %g mm is small and truncates the scatter dose.', this.scatterCutOff);
            end

            this.effectiveLateralCutOff = max(this.geometricLateralCutOff, this.scatterCutOff) + fieldWidth / sqrt(2);

            this.initKernel(dij.doseGrid);
            [this.localDirections, this.directionWeights] = this.getConeDirections(this.kernel, this.kernelSettings.numAzimuthalAngles);

            this.densityCubes = cell(1, numel(this.cubeWED));
            for s = 1:numel(this.cubeWED)
                rho = matRad_interp3(dij.ctGrid.x, dij.ctGrid.y, dij.ctGrid.z, cast(this.cubeWED{s}, this.precision), ...
                                     dij.doseGrid.x, dij.doseGrid.y', dij.doseGrid.z, 'linear', 'nearest');
                rho(~isfinite(rho) | rho < 0) = 0;
                this.densityCubes{s} = cast(reshape(rho, dij.doseGrid.dimensions), this.precision);
            end
            if this.multScen.totNumRangeScen > 1
                matRad_cfg.dispInfo(['Collapsed cone engine: range scenarios scale the radiological depth ' ...
                                     'for TERMA calculation, while kernel transport uses unscaled densities.\n']);
            end
            this.mexAvailable = this.useMex && exist('matRad_collapsedConeMex', 'file') == 3;
            if this.useMex && ~this.mexAvailable
                matRad_cfg.dispWarning(['matRad_collapsedConeMex is not compiled, using the slower MATLAB implementation. ' ...
                                        'Run matRad_compileCollapsedConeMex to compile it.']);
            end

            dz = min([dij.doseGrid.resolution.x dij.doseGrid.resolution.y dij.doseGrid.resolution.z]);
            this.initTermaTable(dz);
            ddSvd = this.calcAnalyticalDepthDose(this.machine, this.normalizationDepth);
            ddCcc = this.calcBroadFieldDepthDose(this.kernel, @(depths) this.termaPerFluence(0, depths), this.normalizationDepth, dz);
            this.normalizationFactor = ddSvd / ddCcc;
            matRad_cfg.dispInfo('Collapsed cone normalization factor %g at %g mm depth.\n', this.normalizationFactor, this.normalizationDepth);

            if matRad_cfg.isOctave
                rand('state', this.randomSeed); %#ok<RAND>
            else
                rng(this.randomSeed);
            end
        end

        function initSourceModel(this)
            % Selects the virtual source model and derives the penumbra and
            % the fluence profile in the isocenter plane from it
            matRad_cfg = MatRad_Config.instance();
            [this.activeSourceModel, msg] = matRad_VirtualSourceModel.select(this.machine, this.sourceModel, this.supportedSourceModels, this.name);
            model = this.activeSourceModel;
            if ~isempty(model.inferredProperties)
                matRad_cfg.dispWarning('%s', msg);
            elseif ~isempty(msg)
                matRad_cfg.dispInfo('%s\n', msg);
            end
            SAD = this.machine.meta.SAD;
            this.penumbraFWHM = model.getBeamletEdgeFWHM(this.machine, SAD);
            this.fluenceProfile = model.getFluenceProfile(SAD, this.fluenceProfileSpacing);
        end

        function initTermaTable(this, dz)
            % Tabulates the TERMA per fluence over the radius in the
            % isocenter plane and the radiological depth, for the primary and
            % scatter part of the kernel or for both together
            matRad_cfg = MatRad_Config.instance();
            options = {'spectrum', 'fit', 'none'};
            if ~ischar(this.hardeningCorrection) || ~any(strcmp(this.hardeningCorrection, options))
                matRad_cfg.dispError('hardeningCorrection must be one of ''%s''.', strjoin(options, ''', '''));
            end
            radius = 0:this.termaRadiusSpacing:this.fluenceProfile(end, 1) + this.termaRadiusSpacing;
            depth = this.termaDepths;
            model = this.activeSourceModel;
            hasOffAxisSpectrum = model.hasSpectrum();
            if ~hasOffAxisSpectrum
                % the given spectrum is enough for the central axis
                matRad_cfg.dispInfo('The source model has no photon spectrum, the TERMA is calculated without off-axis softening.\n');
            end
            angles = matRad_FluenceSpectrum.offAxisAngleFromIsoDistance(radius, this.machine.meta.SAD);

            if strcmp(this.hardeningCorrection, 'spectrum')
                this.hardeningMu0 = [];
                this.hardeningBeta = [];
                info = this.kernelSpectrumInfo;
                spectrum = this.spectrumModel.getBinnedSpectrum(0);
                centralAxis = matRad_calcCollapsedConeTerma(spectrum, depth, info) * sum(spectrum.fluence) / sum(spectrum.fluence .* spectrum.energy);
                % relative to the energy fractions of the kernel parts, which are part of the transport
                kernelFraction = [sum(this.kernel.A(:)), sum(this.kernel.B(:))];
                terma = repmat(reshape(centralAxis ./ max(kernelFraction, eps), 1, [], 2), numel(radius), 1);
                if hasOffAxisSpectrum
                    spectrum = model.getBinnedSpectrum(0);
                    modelAxis = matRad_calcCollapsedConeTerma(spectrum, depth, info);
                    for i = 1:numel(radius)
                        offAxis = matRad_calcCollapsedConeTerma(model.getBinnedSpectrum(angles(i), spectrum.energyEdges), depth, info);
                        terma(i, :, :) = terma(i, :, :) .* reshape(offAxis ./ max(modelAxis, realmin), 1, [], 2);
                    end
                end
            else
                this.hardeningMu0 = this.machine.data.m;
                this.hardeningBeta = 0;
                if strcmp(this.hardeningCorrection, 'fit')
                    [this.hardeningMu0, this.hardeningBeta] = this.fitHardening(this.kernel, this.machine, dz, this.normalizationDepth);
                end
                matRad_cfg.dispInfo('Collapsed cone effective attenuation mu0 = %g 1/mm, beta = %g 1/mm.\n', this.hardeningMu0, this.hardeningBeta);
                terma = repmat(this.termaDepthFactor(this.hardeningMu0, this.hardeningBeta, depth), numel(radius), 1);
                if hasOffAxisSpectrum
                    terma = terma .* model.getTermaSofteningFactor(angles, depth);
                end
            end
            this.termaTable = struct('radius', radius(:), 'depth', depth(:), 'terma', terma);
        end

        function validateKernelSettings(this)
            % Completes kernelSettings with the defaults (e.g. after a partial
            % assignment from pln.propDoseCalc.kernelSettings), warns about
            % unknown fields and checks the settings used by the engine itself;
            % the fit settings are checked by matRad_fitCollapsedConeKernel
            matRad_cfg = MatRad_Config.instance();
            defaults = this.defaultKernelSettings();
            if ~isstruct(this.kernelSettings) || ~isscalar(this.kernelSettings)
                matRad_cfg.dispError('kernelSettings must be a struct.');
            end
            unknown = setdiff(fieldnames(this.kernelSettings), fieldnames(defaults));
            if ~isempty(unknown)
                matRad_cfg.dispWarning('Ignoring unknown kernelSettings fields: %s.', strjoin(unknown', ', '));
                this.kernelSettings = rmfield(this.kernelSettings, unknown);
            end
            names = fieldnames(defaults);
            for i = 1:numel(names)
                if ~isfield(this.kernelSettings, names{i}) || isempty(this.kernelSettings.(names{i}))
                    this.kernelSettings.(names{i}) = defaults.(names{i});
                end
            end

            settings = this.kernelSettings;
            if ~ischar(settings.tilt) || ~any(strcmp(settings.tilt, {'beam', 'ray'}))
                matRad_cfg.dispError('kernelSettings.tilt must be ''beam'' or ''ray''.');
            end
            n = settings.numAzimuthalAngles;
            if ~(isscalar(n) && n >= 1 && n == fix(n))
                matRad_cfg.dispError('kernelSettings.numAzimuthalAngles must be a positive integer.');
            end
        end

        function initKernel(this, doseGrid)
            % Builds the polyenergetic kernel from the kernel database and the
            % energy spectrum, with the smallest fitted radius at half the
            % smallest voxel size of the dose grid
            matRad_cfg = MatRad_Config.instance();

            spectrumSource = this.energySpectrum;
            if isempty(spectrumSource)
                spectrumSource = this.activeSourceModel.getSpectrum();
            end
            [this.spectrumModel, msg] = this.getEnergySpectrum(spectrumSource, this.machine);
            if isempty(this.spectrumModel)
                matRad_cfg.dispError('%s', msg);
            elseif strcmp(this.spectrumModel.component, 'primary')
                matRad_cfg.dispWarning('%s', msg);
            elseif ~isempty(msg)
                matRad_cfg.dispInfo('%s\n', msg);
            end
            spectrum = this.spectrumModel.getReferenceSpectrum();

            settings = this.kernelSettings;
            fitSettings = struct('numPolarAngles', settings.numPolarAngles, ...
                                 'polarBins', settings.polarBins, ...
                                 'minRadius', 0.5 * min([doseGrid.resolution.x doseGrid.resolution.y doseGrid.resolution.z]), ...
                                 'numScatterExponentials', settings.numScatterExponentials, ...
                                 'scatterFitRadius', settings.scatterFitRadius);
            [this.kernel, this.kernelSpectrumInfo] = matRad_getCollapsedConeKernel(settings.database, spectrum, fitSettings);

            info = this.kernelSpectrumInfo;
            if info.termaBelowRange > 0.01 || info.termaAboveRange > 0.01
                matRad_cfg.dispWarning(['%.1f %% / %.1f %% of the TERMA of the energy spectrum lie below / above the energy range ' ...
                                        'of the kernel database (%g to %g MeV) and use the kernel of the closest energy.'], ...
                                       100 * info.termaBelowRange, 100 * info.termaAboveRange, ...
                                       info.kernelEnergies(1), info.kernelEnergies(end));
            end
        end

        function currBeam = initBeam(this, dij, ct, cst, stf, i)
            % Initializes the beam geometry and combines the field shape of
            % each ray (usually one) to a single convolved fluence map
            currBeam = initBeam@DoseEngines.matRad_PencilBeamEngineAbstract(this, dij, ct, cst, stf, i);
            if this.isFieldBasedDoseCalc
                currBeam.fieldMaps = arrayfun(@(ray) this.getFieldMap(ray), currBeam.ray);
            end
        end

        function fieldMap = getFieldMap(this, ray)
            % Net fluence map of the field shape of a ray with the penumbra
            % of the machine, unless the shape is already convolved: struct
            % with coords (pixel centers [mm] along x and z in the isocenter
            % plane), map and includesPrimaryFluence
            SAD = this.machine.meta.SAD;
            deviceFWHM = @(device, angle) this.activeSourceModel.getDeviceEdgeFWHM(this.machine, device, SAD, angle);
            % margin for the tails of the penumbra
            margin = 2 * max(this.penumbraFWHM);
            if matRad_FieldShape.hasDevices(ray)
                jaws = {'X', 'Y'};
                for a = 1:2
                    device = matRad_BeamLimitingDeviceJaws(struct('orientation', jaws{a}, 'positions', [0 0]));
                    margin = max(margin, 2 * max(deviceFWHM(device, 0)));
                end
            end
            fieldMap.coords = matRad_FieldShape.getPixelCenters(matRad_FieldShape.getHalfExtent(ray) + margin, this.fieldMapResolution);
            [fieldMap.map, ~, fieldMap.includesPrimaryFluence] = ...
                matRad_FieldShape.getNetShape(ray, fieldMap.coords, this.penumbraFWHM, deviceFWHM);
        end

        function ray = initRay(this, currBeam, j)
            % Initializes the ray geometry and the tilted cone directions in
            % dose grid array axes
            ray = initRay@DoseEngines.matRad_PencilBeamEngineAbstract(this, currBeam, j);
            if this.isFieldBasedDoseCalc
                ray.fieldMap = currBeam.fieldMaps(j);
            end

            rotT = double(currBeam.rotMat_system_T);
            if strcmp(this.kernelSettings.tilt, 'beam')
                rayDirWorld = [0 1 0] * rotT';
            else
                rayDirWorld = (double(ray.targetPoint_bev) - double(ray.sourcePoint_bev)) * rotT';
            end
            lateralWorld = [1 0 0] * rotT';
            ray.cccDirections = this.tiltDirections(this.localDirections, rayDirWorld, lateralWorld);
        end

        function scenRay = extractSingleScenarioRay(this, ray, scenIdx)
            % Extracts the ray of a single scenario and stores the CT
            % scenario index
            scenRay = extractSingleScenarioRay@DoseEngines.matRad_PencilBeamEngineAbstract(this, ray, scenIdx);
            scenRay.ctScen = this.multScen.linearMask(this.multScen.scenNum(scenIdx), 1);
        end

        function bixel = computeBixel(this, currRay, k)
            % Computes the collapsed cone dose of an individual bixel
            %
            % call:
            %   bixel = this.computeBixel(currRay, k)

            bixel = struct();

            if this.calcDoseDirect
                bixel.weight = currRay.weight(k);
            end

            if ~isfield(this.tmpMatrixContainers, 'physicalDose')
                bixel.ix = [];
                return
            end

            dose = this.calcBixelDose(currRay);

            if this.enableDijSampling && ~this.calcDoseDirect && ~this.isFieldBasedDoseCalc
                [bixel.ix, bixel.physicalDose] = matRad_sampleDij(currRay.ix, dose, currRay.radDepths, ...
                                                                  currRay.radialDist_sq, this.dijSampling, currRay.bixelWidth);
            else
                bixel.ix = currRay.ix;
                bixel.physicalDose = dose;
            end
            bixel.physicalDose = cast(bixel.physicalDose, this.precision);
        end

        function dij = calcDose(this, ct, cst, stf)
            % Dose calculation. Forward calculations with the beam axis tilt
            % transport the weighted TERMA of all bixels of a beam at once,
            % all other calculations are performed bixel by bixel
            if ~(this.calcDoseDirect && this.beamForward && strcmp(this.kernelSettings.tilt, 'beam'))
                dij = calcDose@DoseEngines.matRad_PencilBeamEngineAbstract(this, ct, cst, stf);
                return
            end

            matRad_cfg = MatRad_Config.instance();
            dij = this.initDoseCalc(ct, cst, stf);
            ct = matRad_getWorldAxes(ct);
            for shiftScen = 1:this.multScen.totNumShiftScen
                ixShiftScen = find(this.multScen.linearMask(:, 2) == shiftScen, 1);
                scenStf = stf;
                for k = 1:numel(scenStf)
                    scenStf(k).isoCenter = cast(scenStf(k).isoCenter + this.multScen.isoShift(ixShiftScen, :), this.precision);
                end
                if this.multScen.totNumShiftScen > 1
                    matRad_cfg.dispInfo('\tShift scenario %d of %d: \n', shiftScen, this.multScen.totNumShiftScen);
                end
                % the bixel weights are the same in every shift scenario
                bixelCounter = 0;
                for i = 1:dij.numOfBeams
                    currBeam = this.initBeam(dij, ct, cst, scenStf, i);
                    [dij, bixelCounter] = this.calcBeamForward(dij, currBeam, shiftScen, bixelCounter);
                end
            end
        end

        function [dij, bixelCounter] = calcBeamForward(this, dij, currBeam, shiftScen, bixelCounter)
            % Accumulates the weighted TERMA of all bixels of a beam per
            % scenario and transports it once
            numVox = dij.doseGrid.numOfVoxels;
            scenIdx = [];
            acc = struct('terma', {}, 'mask', {}, 'boxLo', {}, 'boxHi', {}, 'ctScen', {});
            dirs = [];
            for j = 1:currBeam.numOfRays
                currRay = this.initRay(currBeam, j);
                dirs = currRay.cccDirections;
                for ctScen = 1:this.multScen.numOfCtScen
                    for rangeShiftScen = 1:this.multScen.totNumRangeScen
                        fullScenIdx = this.multScen.sub2scenIx(ctScen, shiftScen, rangeShiftScen, 'position');
                        if ~this.multScen.scenMask(fullScenIdx)
                            continue
                        end
                        a = find(scenIdx == fullScenIdx, 1);
                        if isempty(a)
                            scenIdx(end + 1) = fullScenIdx; %#ok<AGROW>
                            a = numel(scenIdx);
                            acc(a).terma = zeros(numVox, size(this.termaTable.terma, 3), this.precision);
                            acc(a).mask = false(numVox, 1);
                            acc(a).boxLo = inf(1, 3);
                            acc(a).boxHi = -inf(1, 3);
                        end
                        scenRay = this.extractSingleScenarioRay(currRay, fullScenIdx);
                        acc(a).ctScen = scenRay.ctScen;
                        terma = this.rayTerma(scenRay);
                        acc(a).mask(scenRay.ix) = true;
                        for k = 1:currRay.numOfBixels
                            acc(a).terma(scenRay.ix, :) = acc(a).terma(scenRay.ix, :) + scenRay.weight(k) * terma;
                        end
                        if any(terma(:) > 0)
                            [lo, hi] = this.sourceBox(scenRay.ix, terma);
                            acc(a).boxLo = min(acc(a).boxLo, lo);
                            acc(a).boxHi = max(acc(a).boxHi, hi);
                        end
                    end
                end
                for k = 1:currRay.numOfBixels
                    bixelCounter = bixelCounter + 1;
                    dij.w(bixelCounter, 1) = currRay.weight(k);
                end
                this.progressUpdate(bixelCounter, dij.totalNumOfBixels);
            end

            dij.beamNum(currBeam.beamIndex) = currBeam.beamIndex;
            dij.rayNum(currBeam.beamIndex) = currBeam.beamIndex;
            dij.bixelNum(currBeam.beamIndex) = currBeam.beamIndex;
            for a = 1:numel(scenIdx)
                if ~isfinite(acc(a).boxLo(1))
                    continue
                end
                sourceIx = find(any(acc(a).terma ~= 0, 2));
                outIx = find(acc(a).mask);
                dose = this.transportOnBox(sourceIx, acc(a).terma(sourceIx, :), acc(a).boxLo, acc(a).boxHi, ...
                                           acc(a).ctScen, dirs, outIx);
                dij.physicalDose{scenIdx(a)}(outIx, currBeam.beamIndex) = dij.physicalDose{scenIdx(a)}(outIx, currBeam.beamIndex) + ...
                    cast(dose, this.precision);
            end
        end

        function dose = calcBixelDose(this, currRay)
            % Computes TERMA, transports it on the sub-volume around the
            % bixel and returns the dose on the ray voxels
            terma = this.rayTerma(currRay);
            if ~any(terma(:) > 0)
                dose = zeros(numel(currRay.ix), 1, this.precision);
                return
            end
            [boxLo, boxHi] = this.sourceBox(currRay.ix, terma);
            dose = this.transportOnBox(currRay.ix, terma, boxLo, boxHi, currRay.ctScen, currRay.cccDirections, currRay.ix);
        end

        function terma = rayTerma(this, currRay)
            % TERMA of a bixel or a field shape on the voxels of its ray, one
            % column per kernel part (see initTermaTable)
            x = double(currRay.isoLatDists(:, 1));
            z = double(currRay.isoLatDists(:, 2));
            includesPrimaryFluence = false;
            if this.isFieldBasedDoseCalc
                map = currRay.fieldMap;
                fluence = interp2(map.coords, map.coords, map.map, x, z, 'linear', 0);
                includesPrimaryFluence = map.includesPrimaryFluence;
            else
                fluence = this.bixelFluence(this.penumbraFWHM / sqrt(8 * log(2)), currRay.bixelWidth, [x z]);
            end

            % only the voxels within the bixel or field and its penumbra
            inField = find(fluence > 0);
            radius = sqrt((currRay.rayPos_bev(1) + x(inField)).^2 + (currRay.rayPos_bev(3) + z(inField)).^2);
            fluence = fluence(inField) .* (currRay.SAD ./ double(currRay.geoDepths(inField))).^2;
            if ~includesPrimaryFluence
                fluence = fluence .* interp1(this.fluenceProfile(:, 1), this.fluenceProfile(:, 2), radius, 'linear', 0);
            end
            values = bsxfun(@times, fluence, this.termaPerFluence(radius, currRay.radDepths(inField)));
            values(~isfinite(values)) = 0;
            terma = zeros(numel(x), size(values, 2), this.precision);
            terma(inField, :) = values;
        end

        function [boxLo, boxHi] = sourceBox(this, ix, terma)
            % Sub-volume (array subscripts) extending scatterCutOff around
            % the voxels with relevant TERMA
            terma = sum(terma, 2);
            dims = this.doseGridDimensions();
            res = [this.doseGrid.resolution.y this.doseGrid.resolution.x this.doseGrid.resolution.z];
            isSource = terma > 1e-6 * max(terma);
            [i1, i2, i3] = ind2sub(dims, ix(isSource));
            sub = [i1(:) i2(:) i3(:)];
            margin = ceil(this.scatterCutOff ./ res);
            boxLo = max(min(sub, [], 1) - margin, 1);
            boxHi = min(max(sub, [], 1) + margin, dims);
        end

        function dose = transportOnBox(this, sourceIx, terma, boxLo, boxHi, ctScen, dirs, outIx)
            % Transports the TERMA given on sourceIx within the sub-volume
            % [boxLo, boxHi] and returns the normalized dose on outIx
            rho = this.densityCubes{ctScen};
            dims = size(rho);
            res = [this.doseGrid.resolution.y this.doseGrid.resolution.x this.doseGrid.resolution.z];
            boxDims = boxHi - boxLo + 1;

            [inSource, sourceLocal] = this.boxIndices(sourceIx, dims, boxLo, boxHi);
            % one TERMA shared by all components of the kernel or one per component
            part = 1;
            if size(terma, 2) > 1
                part = [ones(1, size(this.kernel.A, 1)), 2 * ones(1, size(this.kernel.B, 1))];
            end
            termaBox = zeros([boxDims numel(part)], 'like', terma);
            for c = 1:numel(part)
                termaBox(sourceLocal + (c - 1) * prod(boxDims)) = terma(inSource, part(c));
            end
            rhoBox = rho(boxLo(1):boxHi(1), boxLo(2):boxHi(2), boxLo(3):boxHi(3));

            doseBox = this.transport(termaBox, rhoBox, res, dirs, this.directionWeights, boxLo - 1);

            [isOutInBox, outLocal] = this.boxIndices(outIx, dims, boxLo, boxHi);
            dose = zeros(numel(outIx), 1, 'like', doseBox);
            dose(isOutInBox) = this.normalizationFactor * doseBox(outLocal);

            if ~this.ignoreInvalidValues && any(~isfinite(dose) | dose < 0)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('Invalid numerical values in collapsed cone dose calculation.');
            end
        end

        function dims = doseGridDimensions(this)
            % Dimensions of the dose grid
            dims = size(this.densityCubes{1});
            dims(end + 1:3) = 1;
        end

        function dose = transport(this, terma, rho, voxelSize, dirs, w, origin)
            % Dispatches the transport to the mex file or the MATLAB
            % implementation
            if this.mexAvailable
                dose = matRad_collapsedConeMex(terma, rho, voxelSize, dirs, w.weights, w.att, origin, this.numThreads);
            else
                dose = matRad_collapsedConeTransport(terma, rho, voxelSize, dirs, w.weights, w.att, origin);
            end
        end

    end

    methods (Static)

        function [available, msg] = isAvailable(pln, machine)
            % see superclass for information

            msg = [];
            available = false;

            if nargin < 2
                machine = matRad_loadMachine(pln);
            end

            try
                checkBasic = isfield(machine, 'meta') && isfield(machine, 'data');
                checkModality = any(strcmp(DoseEngines.matRad_PhotonCollapsedConeEngine.possibleRadiationModes, machine.meta.radiationMode));
                if ~(checkBasic && checkModality)
                    return
                end
            catch
                msg = 'Your machine file is invalid and does not contain the basic field (meta/data/radiationMode)!';
                return
            end

            checkData = all(isfield(machine.data, {'betas', 'm', 'kernel', 'kernelPos'}));
            checkMeta = all(isfield(machine.meta, {'SAD', 'SCD'}));
            if ~(checkData && checkMeta)
                return
            end

            kernelDatabase = DoseEngines.matRad_PhotonCollapsedConeEngine.defaultKernelDatabase();
            energySpectrum = [];
            sourceModel = [];
            if isstruct(pln) && isfield(pln, 'propDoseCalc')
                sourceModel = matRad_getFieldOrDefault(pln.propDoseCalc, 'sourceModel', []);
                if isfield(pln.propDoseCalc, 'kernelSettings') && isfield(pln.propDoseCalc.kernelSettings, 'database') && ...
                        ~isempty(pln.propDoseCalc.kernelSettings.database)
                    kernelDatabase = pln.propDoseCalc.kernelSettings.database;
                end
                if isfield(pln.propDoseCalc, 'energySpectrum')
                    energySpectrum = pln.propDoseCalc.energySpectrum;
                end
            end
            if ischar(kernelDatabase) && exist(kernelDatabase, 'file') ~= 2
                msg = sprintf('Collapsed cone kernel database %s not found!', kernelDatabase);
                return
            end
            try
                [model, modelMsg] = matRad_VirtualSourceModel.select(machine, sourceModel, ...
                                                                     DoseEngines.matRad_PhotonCollapsedConeEngine.supportedSourceModels, ...
                                                                     DoseEngines.matRad_PhotonCollapsedConeEngine.name);
                if isempty(energySpectrum)
                    energySpectrum = model.getSpectrum();
                end
                [spectrum, spectrumMsg] = DoseEngines.matRad_PhotonCollapsedConeEngine.getEnergySpectrum(energySpectrum, machine);
            catch err
                spectrum = [];
                spectrumMsg = sprintf('Invalid photon source model or energy spectrum: %s', err.message);
            end
            if isempty(spectrum)
                msg = spectrumMsg;
                return
            end

            available = true;

            msgs = {};
            if ~isempty(modelMsg)
                msgs{end + 1} = modelMsg;
            end
            if ~isempty(spectrumMsg)
                msgs{end + 1} = spectrumMsg;
            end
            if exist('matRad_collapsedConeMex', 'file') ~= 3
                msgs{end + 1} = 'matRad_collapsedConeMex not compiled, the slower MATLAB implementation will be used!';
            end
            if ~isempty(msgs)
                msg = strjoin(msgs, ' ');
            end
        end

        function [inBox, localIx] = boxIndices(ix, dims, boxLo, boxHi)
            % Selects the linear grid indices ix inside the sub-volume
            % [boxLo, boxHi] and returns their linear indices in it
            [i1, i2, i3] = ind2sub(dims, ix(:));
            sub = [i1 i2 i3];
            inBox = all(sub >= repmat(boxLo, size(sub, 1), 1) & sub <= repmat(boxHi, size(sub, 1), 1), 2);
            local = sub(inBox, :) - repmat(boxLo - 1, nnz(inBox), 1);
            localIx = sub2ind(boxHi - boxLo + 1, local(:, 1), local(:, 2), local(:, 3));
        end

        function settings = defaultKernelSettings()
            % Returns the default kernel and cone settings (kernelSettings)
            settings = struct('database', DoseEngines.matRad_PhotonCollapsedConeEngine.defaultKernelDatabase(), ...
                              'numPolarAngles', 12, ...
                              'polarBins', 'energy', ...
                              'numAzimuthalAngles', 8, ...
                              'numScatterExponentials', 1, ...
                              'scatterFitRadius', 200, ...
                              'tilt', 'beam');
        end

        function fileName = defaultKernelDatabase()
            % Returns the path of the default database of monoenergetic
            % energy deposition kernels in water
            matRad_cfg = MatRad_Config.instance();
            fileName = fullfile(matRad_cfg.matRadSrcRoot, 'doseCalc', 'collapsedCone', 'matRad_collapsedConeKernelDatabase_water.mat');
        end

        function [spectrum, msg] = getEnergySpectrum(energySpectrum, machine)
            % Returns the photon spectrum object (matRad_FluenceSpectrum) of
            % the given spectrum (see matRad_FluenceSpectrum.create) or else
            % of the spectrum 'total' of the machine (see
            % matRad_FluenceSpectrum.fromMachine: machine.data.spectra.total,
            % machine.data.energySpectrum or the generic Ali-Rogers spectrum
            % of the nominal energy machine.data.energy). Only photon spectra
            % are accepted, defined in any plane (e.g. 'preCollimator' or
            % 'phantomSurface'). The engine has a single photon source, so
            % the spectrum should hold all photons (component 'total'); a
            % 'primary' spectrum is used with a message, since it lacks the
            % softer head scatter, 'extraFocal' and 'contamination' spectra
            % are rejected. An empty spectrum comes with the reason in msg.
            if ~isempty(energySpectrum)
                if ischar(energySpectrum) && exist(energySpectrum, 'file') ~= 2
                    spectrum = [];
                    msg = sprintf('Energy spectrum file %s not found!', energySpectrum);
                    return
                end
                spectrum = matRad_FluenceSpectrum.create(energySpectrum);
                msg = '';
            else
                [spectrum, msg] = matRad_FluenceSpectrum.fromMachine(machine, 'total');
            end
            if isempty(spectrum)
                msg = strtrim(sprintf('No photon energy spectrum given in machine.data.spectra.total or pln.propDoseCalc.energySpectrum! %s', msg));
                return
            end
            if ~strcmp(spectrum.particle, 'photon')
                msg = sprintf('The collapsed cone engine needs a photon spectrum, not a %s spectrum!', spectrum.particle);
                spectrum = [];
            elseif any(strcmp(spectrum.component, {'extraFocal', 'contamination'}))
                msg = sprintf(['The collapsed cone engine needs the spectrum of all photons (component ''total''), not of the ' ...
                               'component ''%s'' only!'], spectrum.component);
                spectrum = [];
            elseif strcmp(spectrum.component, 'primary')
                msg = strtrim(sprintf(['%s The energy spectrum holds the primary photons only (component ''primary''): without the softer ' ...
                                       'head scatter the kernel is slightly too hard.'], msg));
            end
        end

        function [dirs, weights] = getConeDirections(kernel, numAzimuthalAngles)
            % Returns the cone directions in the local frame (polar axis
            % along z) and the weights and attenuation coefficients of all
            % kernel components per direction (components x directions)
            [theta, phi] = ndgrid(kernel.polarAngles, ((1:numAzimuthalAngles) - 0.5) * 360 / numAzimuthalAngles);
            dirs = [sind(theta(:))' .* cosd(phi(:))'; sind(theta(:))' .* sind(phi(:))'; cosd(theta(:))'];
            weights.weights = repmat([kernel.A; kernel.B], 1, numAzimuthalAngles) / numAzimuthalAngles;
            weights.att = repmat([kernel.a; kernel.b], 1, numAzimuthalAngles);
        end

        function dirs = tiltDirections(localDirs, axisWorld, lateralWorld)
            % Rotates local cone directions so that the polar axis is along
            % axisWorld and converts them to dose grid array axes (y, x, z)
            u = axisWorld(:) / norm(axisWorld);
            e1 = lateralWorld(:) - dot(lateralWorld(:), u) * u;
            e1 = e1 / norm(e1);
            e2 = cross(u, e1);
            dirsWorld = [e1 e2 u] * localDirs;
            dirs = dirsWorld([2 1 3], :);
        end

        function fluence = bixelFluence(sigma, bixelWidth, isoLatDists)
            % Relative fluence of a bixel in the isocenter plane, without the
            % primary fluence profile
            %
            % call:
            %   fluence = bixelFluence(sigma, bixelWidth, isoLatDists)
            %
            % input:
            %   sigma:          penumbra sigma at the isocenter [mm], scalar or
            %                   [x z] in beam's eye view
            %   bixelWidth:     bixel width at the isocenter [mm]
            %   isoLatDists:    lateral distances to the ray at the
            %                   isocenter plane (x, z) [mm]
            sigma = sigma .* [1 1];
            edge = @(u, s) 0.5 * (erf((u + bixelWidth / 2) / (sqrt(2) * s)) - erf((u - bixelWidth / 2) / (sqrt(2) * s)));
            fluence = edge(isoLatDists(:, 1), sigma(1)) .* edge(isoLatDists(:, 2), sigma(2));
        end

        function dd = calcAnalyticalDepthDose(machine, depths, convResolution)
            % Analytical broad field central axis depth dose of the SVD
            % pencil beam machine data (without inverse square), using the
            % kernels of the SSD closest to the SAD. The kernels are
            % integrated on the same discrete grid as in the SVD pencil beam
            % engine, which resolves their central peaks.
            if nargin < 3
                convResolution = 0.5;
            end
            [~, ssdIx] = min(abs([machine.data.kernel.SSD] - machine.meta.SAD));
            kernelPos = machine.data.kernelPos(:);
            limit = ceil(kernelPos(end) / convResolution);
            [x, z] = meshgrid((-limit:limit - 1) * convResolution);
            r = sqrt(x(:).^2 + z(:).^2);
            scale = convResolution^2;
            if ~isfield(machine, 'version') || machine.version < 2
                scale = 4 * scale;
            end
            betas = machine.data.betas;
            m = machine.data.m;
            dd = zeros(size(depths));
            for i = 1:numel(betas)
                k = machine.data.kernel(ssdIx).(sprintf('kernel%d', i));
                kernelIntegral = scale * sum(interp1(kernelPos, k(:), r, 'linear', 0));
                dd = dd + kernelIntegral * betas(i) / (betas(i) - m) * (exp(-m * depths) - exp(-betas(i) * depths));
            end
        end

        function factor = termaDepthFactor(mu, beta, depths)
            % TERMA per unit primary fluence in water as a function of the
            % radiological depth for the attenuation mu / (1 + beta d)
            if beta > 0
                factor = mu ./ (1 + beta * depths) .* (1 + beta * depths).^(-mu / beta);
            else
                factor = mu * exp(-mu * depths);
            end
        end

        function [mu0, beta] = fitHardening(kernel, machine, dz, refDepth)
            % Fits mu0 and beta of the effective attenuation
            % mu0 / (1 + beta d) so that the collapsed cone broad field depth
            % dose matches the analytical SVD pencil beam depth dose of the
            % machine between 10 and 300 mm (normalized at refDepth)
            depths = (10:dz:300)';
            reference = DoseEngines.matRad_PhotonCollapsedConeEngine.calcAnalyticalDepthDose(machine, [depths; refDepth]);
            reference = reference / reference(end);
            m = machine.data.m;
            cost = @(mu, b) DoseEngines.matRad_PhotonCollapsedConeEngine.hardeningCost(kernel, mu, b, [depths; refDepth], dz, reference);
            betaGrid = [0 logspace(-5, -2, 16)];
            costGrid = zeros(size(betaGrid));
            for i = 1:numel(betaGrid)
                [~, costGrid(i)] = DoseEngines.matRad_PhotonCollapsedConeEngine.fitHardeningMu0(cost, m, betaGrid(i));
            end
            [~, iBest] = min(costGrid);
            lo = betaGrid(max(iBest - 1, 1));
            hi = betaGrid(min(iBest + 1, numel(betaGrid)));
            beta = fminbnd(@(b) DoseEngines.matRad_PhotonCollapsedConeEngine.fitHardeningMu0Cost(cost, m, b), lo, hi, optimset('TolX', 1e-7, 'Display', 'off'));
            mu0 = DoseEngines.matRad_PhotonCollapsedConeEngine.fitHardeningMu0(cost, m, beta);
        end

        function [mu0, c] = fitHardeningMu0(cost, m, beta)
            % Optimal mu0 for a given hardening coefficient
            [logMu, c] = fminbnd(@(l) cost(m * exp(l), beta), log(0.5), log(2), optimset('TolX', 1e-8, 'Display', 'off'));
            mu0 = m * exp(logMu);
        end

        function c = fitHardeningMu0Cost(cost, m, beta)
            % Cost of the optimal mu0 for a given hardening coefficient
            [~, c] = DoseEngines.matRad_PhotonCollapsedConeEngine.fitHardeningMu0(cost, m, beta);
        end

        function cost = hardeningCost(kernel, mu, beta, depths, dz, reference)
            % Relative squared deviation of the normalized broad field
            % depth dose from the reference (last depth = normalization)
            terma = @(z) DoseEngines.matRad_PhotonCollapsedConeEngine.termaDepthFactor(mu, beta, z);
            dd = DoseEngines.matRad_PhotonCollapsedConeEngine.calcBroadFieldDepthDose(kernel, terma, depths, dz);
            dd = dd / dd(end);
            cost = sum(((dd(1:end - 1) - reference(1:end - 1)) ./ reference(1:end - 1)).^2);
        end

        function dd = calcBroadFieldDepthDose(kernel, termaFunction, depths, dz)
            % Collapsed cone broad field central axis depth dose in water
            % (without inverse square), computed with the recursion of the
            % transport on a one dimensional depth grid. termaFunction
            % returns the TERMA for a column of depths [mm], with one column
            % or two for the primary and scatter part of the kernel
            numVox = ceil((max(depths) + 300) / dz);
            z = ((1:numVox) - 0.5) * dz;
            terma = termaFunction(z(:));
            if size(terma, 2) > 1
                terma = terma(:, [ones(1, size(kernel.A, 1)), 2 * ones(1, size(kernel.B, 1))]);
            end
            dirs = [cosd(kernel.polarAngles); sind(kernel.polarAngles); zeros(1, kernel.numPolarAngles)];
            weights = [kernel.A; kernel.B];
            att = [kernel.a; kernel.b];
            steps = dz ./ abs(dirs(1, :));
            dose = zeros(numVox, 1);
            for forward = [true false]
                sel = (dirs(1, :) > 0) == forward;
                if ~any(sel)
                    continue
                end
                w = weights(:, sel);
                x = att(:, sel) .* repmat(steps(sel), size(att, 1), 1);
                oneMinusE = -expm1(-x);
                g = oneMinusE ./ x;
                flow = zeros(size(w));
                if forward
                    order = 1:numVox;
                else
                    order = numVox:-1:1;
                end
                for i = order
                    source = bsxfun(@times, terma(i, :)', w);
                    dose(i) = dose(i) + sum(sum(flow .* g + source .* (1 - g)));
                    flow = flow .* (1 - oneMinusE) + source .* oneMinusE;
                end
            end
            dd = interp1(z, dose, depths, 'linear');
        end

    end
end
