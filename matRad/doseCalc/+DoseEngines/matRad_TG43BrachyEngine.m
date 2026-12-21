classdef matRad_TG43BrachyEngine < DoseEngines.matRad_DoseEngineBase
    % Engine for dose calculation based on the revised AAPM protocol for
    % brachytherapy Dose Calculations
    %
    %
    % for more information see superclass
    % DoseEngines.matRad_DoseEngineBase
    %
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %
    % Copyright 2024-2026 the matRad development team.
    %
    % This file is part of the matRad project. It is subject to the license
    % terms in the LICENSE file found in the top-level directory of this
    % distribution and at https://github.com/e0404/matRad/LICENSE.md. No part
    % of the matRad project, including this file, may be copied, modified,
    % propagated, or distributed except according to the terms contained in the
    % LICENSE file.
    %
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    properties (Constant)
        possibleRadiationModes = {'brachy'}
        name = 'TG43'
        shortName = 'TG43'

        % TG-43 reference point (r0,theta0), fixed by the formalism: the dose-rate
        % constant, g(r) and F(r,theta) in the base data are normalized to it
        referenceRadius = 1         % r0 in cm
        referencePolarAngle = 90    % theta0 in degree
    end

    properties
        DistanceCutoff
        TG43approximation
    end

    methods

        function this = matRad_TG43BrachyEngine(pln)
            if nargin < 1
                pln = [];
            end

            % call superclass constructor
            this = this@DoseEngines.matRad_DoseEngineBase(pln);
        end

        function setDefaults(this)
            setDefaults@DoseEngines.matRad_DoseEngineBase(this);

            this.DistanceCutoff = 130;
            this.TG43approximation = '2D';
        end

    end

    methods (Access = protected)

        function dij = initDoseCalc(this, ct, cst, stf)

            for i = 1:numel(stf)
                stf(i).numOfRays = stf(i).numOfNeedles;
            end

            dij = initDoseCalc@DoseEngines.matRad_DoseEngineBase(this, ct, cst, stf);

            % dij meta information for brachy plan
            dij.numOfScenarios      = 1;
            dij.numOfBeams          = 1;
            dij.beamNum             = 1;
            dij.numOfNeedles        = stf.numOfNeedles;
            dij.numOfSeedsPerNeedle = stf.numOfSeedsPerNeedle;
            dij.totalNumOfSeeds     = dij.numOfNeedles * dij.numOfSeedsPerNeedle;
            dij.totalNumOfBixels    = dij.totalNumOfSeeds;
        end

        function dij = calcDose(this, ct, cst, stf)
            % Initialize dij
            dij = this.initDoseCalc(ct, cst, stf);

            matRad_cfg = MatRad_Config.instance();

            if ~any(strcmp(this.TG43approximation, {'1D', '2D'}))
                matRad_cfg.dispError('TG43 Approximation ''%s'' not known!', this.TG43approximation);
            end

            % dose grid axes; dose points are ordered as in meshgrid(x,y,z),
            % i.e. linear index over [numel(y) numel(x) numel(z)]
            gx = single(dij.doseGrid.x(:));
            gy = single(dij.doseGrid.y(:));
            gz = single(dij.doseGrid.z(:));
            gridDim = [numel(gy) numel(gx) numel(gz)];
            numOfDosePoints = prod(gridDim);

            seedX = single(stf.seedPoints.x);
            seedY = single(stf.seedPoints.y);
            seedZ = single(stf.seedPoints.z);
            numOfSeeds = numel(seedX);

            cutoff = single(this.DistanceCutoff);

            matRad_cfg.dispInfo('\t computing dose-rate for TG43-%s within %g mm of each seed... ', this.TG43approximation, this.DistanceCutoff);
            startTime = tic;

            % Only dose points inside a structure and within the distance
            % cutoff of a seed are evaluated and stored, one sparse column
            % per seed. This avoids
            % building the full (dose points x seeds) distance and dose
            % rate matrices.
            doseCols = cell(1, numOfSeeds);
            for s = 1:numOfSeeds
                % bounding box of the cutoff sphere on the dose grid
                ix = find(abs(gx - seedX(s)) <= cutoff);
                iy = find(abs(gy - seedY(s)) <= cutoff);
                iz = find(abs(gz - seedZ(s)) <= cutoff);

                if isempty(ix) || isempty(iy) || isempty(iz)
                    doseCols{s} = sparse(numOfDosePoints, 1);
                    continue
                end

                [IY, IX, IZ] = ndgrid(iy, ix, iz);

                % distance vectors from seed to dose point
                dist.x = gx(IX(:)) - seedX(s);
                dist.y = gy(IY(:)) - seedY(s);
                dist.z = gz(IZ(:)) - seedZ(s);
                dist.dist = sqrt(dist.x.^2 + dist.y.^2 + dist.z.^2);

                % keep dose points within the cutoff that belong to a
                % structure (VdoseGridMask, set up in initDoseCalc)
                linIx = IY(:) + (IX(:) - 1) * gridDim(1) + (IZ(:) - 1) * gridDim(1) * gridDim(2);
                inside = dist.dist <= cutoff & this.VdoseGridMask(linIx);
                dist.x = dist.x(inside);
                dist.y = dist.y(inside);
                dist.z = dist.z(inside);
                dist.dist = dist.dist(inside);
                linIx = linIx(inside);

                switch this.TG43approximation
                    case '1D'
                        doseRate = this.getDoseRate1D_poly(this.machine, dist.dist);
                    case '2D'
                        theta = this.getThetaMatrix(stf.templateNormal, dist);
                        doseRate = this.getDoseRate2D_poly(this.machine, dist.dist, theta);
                end

                doseCols{s} = sparse(double(linIx), 1, double(doseRate), numOfDosePoints, 1);

                this.progressUpdate(s, numOfSeeds);
            end

            dij.physicalDose = {[doseCols{:}]};
            clear doseCols;

            matRad_cfg.dispInfo('done in %f s!\n', toc(startTime));

            % update waitbar, delete waitbar
            matRad_cfg.dispInfo('Brachytherapy dose calculation finished in %f s!\n', toc(startTime));
            this.progressUpdate(1, 1);
        end

    end

    methods (Access = public)

        function resultGUI = calcDoseForward(this, ct, cst, stf, w)
            % Forward dose calculation for brachytherapy. The TG43 engine
            % always computes the (small) seed influence matrix, the dose
            % is then obtained by weighting it with the dwell times / seed
            % strengths. The base class implementation relies on rays,
            % which do not exist in a brachytherapy stf.
            matRad_cfg = MatRad_Config.instance();

            if nargin < 5 || isempty(w)
                matRad_cfg.dispError('Brachytherapy forward dose calculation requires a weight vector w!');
            end

            if sum([stf.totalNumOfBixels]) ~= numel(w)
                matRad_cfg.dispError('weighting does not match steering information');
            end

            dij = this.calcDoseInfluence(ct, cst, stf);

            resultGUI   = matRad_calcCubes(w(:), dij, 1);
            resultGUI.w = w(:);
            resultGUI   = orderfields(resultGUI);
        end

        function dij = setCalcDose(this, ct, cst, stf)
            dij = this.calcDose(ct, cst, stf);
        end

        function DoseRate = getDoseRate1D_poly(this, machine, r_mm)
            % Calculation of the dose rate from interpolated TG43 consensus data
            %   1D dose rate formalism from Rivard et al. (2004): AAPM TG-43 update,
            %   page 639, Eq. 11:
            %
            % call:
            %   DoseRate = matRad_TG43BrachyEngine.getDoseRate1D_poly(machine,r_mm)
            %
            % input:
            %   machine:    TG43 information about the used seeds
            %   r:          radial distance array, given in mm!
            %
            % output:
            %   DoseRate:   size(r) array of dose Rate in cGy/h
            %
            % comment on dimensions / units
            %   TG43 consensus data   cm, cGy, s
            %   matRad                mm, Gy, s
            %   output dimensions depend on the dimensions of air kerma strength
            %   Sk, normallyi in cGy*cm^2/h)

            matRad_cfg = MatRad_Config.instance();

            % validate/ complete input arguments
            if ~isfield(machine.data, 'AnisotropyFactorRadialDistance')
                matRad_cfg.dispError('machine is missing field "AnisotropyFactorRadialDistance"...you might be trying to apply the TG43 1D formalism for basedata measured for 2D formalism');
            end
            if ~isfield(machine.data, 'AnisotropyFactorValue')
                matRad_cfg.dispError('machine is missing field "AnisotropyFactorValue"');
            end
            if ~isfield(machine.data, 'lambda')
                matRad_cfg.dispError ...
                    ('machine is missing field "lambda" (dose constant in water)');
            end
            if  machine.data.lambda < 0
                matRad_cfg.dispError('negative doseRate');
            end
            if min(r_mm(:)) < 0
                matRad_cfg.dispError('r contains negative distances');
            end
            if ~isfield(machine.data, 'SourceStrengthImplanted')
                machine.data.SourceStrengthImplanted = 1;
            end

            % arguments used during function
            % r: radius (within this function all radii are given in cm)
            r = 0.1 * r_mm;

            % Sk: Air-kerma strength in  U...[1 U = 1 muGy*m^2/h) = 1 cGy*cm^2/h]
            Sk = machine.data.SourceStrengthImplanted;

            % lambda: Dose-rate constant in water (Lambda) in cGy/(h*U)
            lambda = machine.data.lambda;

            % L: length of line source in cm
            L = machine.data.ActiveSourceLength;

            % gLTab: Tabulated radial dose function \\ cell entry 1: radii; entry 2: values
            % radii in cm, values in units of g(r0)
            gLTab{1} = machine.data.RadialDoseDistance;
            gLTab{2} = machine.data.RadialDoseValue;

            % PhiAn: Tabulated anisotropy factor \\ cell entry 1: radii; entry 2: values
            % radii in cm, values unitless
            PhiAnTab{1} = machine.data.AnisotropyFactorRadialDistance;
            PhiAnTab{2} = machine.data.AnisotropyFactorValue;

            % capsule dimensions in cm, used to extrapolate PhiAn close to the source
            capsule = [];
            if all(isfield(machine.data, {'SourceDiameter', 'SourceLength'}))
                capsule = [machine.data.SourceDiameter / 2, machine.data.SourceLength / 2];
                % points inside the capsule are irrelevant, but the dose rate
                % diverges for r -> 0: use the value at the capsule surface
                r = max(r, capsule(1));
            end

            % 1D formalism
            % according to Rivard et al.: AAPM TG-43 update Eq. (11)
            gL = this.radialDoseFunction(r, gLTab);
            GL = this.geometryFunction(r, this.referencePolarAngle, L);
            GL0 = this.geometryFunction(this.referenceRadius, this.referencePolarAngle, L);
            PhiAn = this.anisotropyFactor1D(r, PhiAnTab, L, capsule);

            DoseRate = Sk * lambda * GL ./ GL0 .* gL .* PhiAn;

        end

        function DoseRate = getDoseRate2D_poly(this, machine, r_mm, theta)
            % Calculation of the dose rate from interpolated TG43 consensus data
            %   2D dose rate formalism from Rivard et al. (2004): AAPM TG-43 update,
            %   page 637, eq. 1
            %
            % call:
            %   DoseRate = matRad_TG43BrachyEngine.getDoseRate2D_poly(machine,r_mm)
            %
            % input:
            %   machine:    TG43 information about the used seeds
            %   r:          radial distance array, given in mm!
            %   theta:      polar angle in degree
            %
            % output:
            %   DoseRate:   size(r) array of dose Rate in cGy/h
            %
            % comment on dimensions / units
            %   TG43 consensus data   cm, cGy, s
            %   matRad                mm, Gy, s
            %   output dimensions depend on the dimensions of air kerma strength
            %   Sk, normallyi in cGy*cm^2/h)

            matRad_cfg = MatRad_Config.instance();

            % validate/ complete input arguments
            if ~isfield(machine.data, 'AnisotropyRadialDistances')
                matRad_cfg.dispError('machine is missing field "AnisotropyRadialDistances"...you might be trying to apply the TG43 2D formalism for basedata measured for 1D formalism');
            end
            if ~isfield(machine.data, 'AnisotropyPolarAngles')
                matRad_cfg.dispError('machine is missing field "AnisotropyPolarAngles"');
            end
            if ~isfield(machine.data, 'AnisotropyFunctionValue')
                matRad_cfg.dispError('machine is missing field "AnisotropyFunctionValue"');
            end
            if ~isfield(machine.data, 'lambda')
                matRad_cfg.dispError('machine is missing field "lambda" (dose constant in water)');
            end
            if  machine.data.lambda < 0
                matRad_cfg.dispError('negative doseRate');
            end
            if ~isfield(machine.data, 'AnisotropyRadialDistances')
                matRad_cfg.dispError('machine is missing field "AnisotropyRadialDistances"');
            end
            if ~isfield(machine.data, 'AnisotropyPolarAngles')
                matRad_cfg.dispError('machine is missing field "AnisotropyPolarAngles"');
            end
            if ~isfield(machine.data, 'AnisotropyFunctionValue')
                matRad_cfg.dispError('machine is missing field "AnisotropyFunctionValue"');
            end
            if min(r_mm(:)) < 0
                matRad_cfg.dispError('r contains negative distances');
            end
            if ~isfield(machine.data, 'ActiveSourceLength')
                matRad_cfg.dispError('machine is missing field "ActiveSourceLength", defining the source length');
            end
            if ~isfield(machine.data, 'SourceStrengthImplanted')
                machine.data.SourceStrengthImplanted = 1;
            end

            % arguments used during function
            % r: radius (within this function all radii are given in cm)
            r = 0.1 * r_mm;

            % Sk: Air-kerma strength in U...[1 U = 1 muGy*m^2/h) = 1 cGy*cm^2/h]
            Sk = machine.data.SourceStrengthImplanted;

            % lambda: Dose-rate constant in water (Lambda) in cGy/(h*U)
            lambda = machine.data.lambda;

            % L: length of line source in cm
            L = machine.data.ActiveSourceLength;

            % gLTab: Tabulated radial dose function \\ cell entry 1: radii; entry 2: values
            % radii in cm, values in units of g(r0)
            gLTab{1} = machine.data.RadialDoseDistance;
            gLTab{2} = machine.data.RadialDoseValue;

            % FTab: Tabulated 2D anisotropy function
            % \\ cell entry 1: radii; entry 2: angles; entry 3: values
            % radii in cm, angles in degree, values unitless
            FTab{1} = machine.data.AnisotropyRadialDistances;
            FTab{2} = machine.data.AnisotropyPolarAngles;
            FTab{3} = reshape(machine.data.AnisotropyFunctionValue, [numel(FTab{2}), numel(FTab{1})]);

            % points inside the capsule are irrelevant, but the dose rate
            % diverges at the source: use the value at the capsule surface
            if all(isfield(machine.data, {'SourceDiameter', 'SourceLength'}))
                capsule = [machine.data.SourceDiameter / 2, machine.data.SourceLength / 2];
                [r, theta] = this.moveToCapsuleSurface(r, theta, capsule);
            end

            % 2D formalism
            % according to Rivard et al.: AAPM TG-43 update p. 637 eq. (1)
            % call interpolate functions and calculate formalism
            gL = this.radialDoseFunction(r, gLTab);
            GL = this.geometryFunction(r, theta, L);
            GL0 = this.geometryFunction(this.referenceRadius, this.referencePolarAngle, L);
            if isfield(machine.data, 'AnisotropyPolynomial')
                % the polynomial is only valid within the tabulated distances,
                % use the nearest tabulated distance beyond
                rF = min(max(r, FTab{1}(1)), FTab{1}(end));
                F = machine.data.AnisotropyPolynomial(rF, theta);
            else
                F = DoseEngines.matRad_TG43BrachyEngine.anisotropyFunction2DInterp(r, theta, FTab);   % uses the Interp2 function for estimation of Anisotropy function ( Gamma(1mm,1%) pass rate 99.5%)
                %    F = matRad_TG43BrachyEngine.anisotropyFunction2D(r,theta,FTab);   % uses the 5th order polynomial for estimation of Anisotropy function
            end
            DoseRate = Sk * lambda * GL ./ GL0 .* gL .* F;
        end

        function [ThetaMatrix, ThetaVector] = getThetaMatrix(this, templateNormal, DistanceMatrix)
            % getThetaMatrix gets (seed x dosepoint) matrix of relative polar angles
            %
            % call:
            %   [ThetaMatrix,ThetaVector] = matRad_TG43BrachyEngine.getThetaMatrix(templateNormal,...
            %       DistanceMatrix)
            %
            %   normally called within matRad_TG43BrachyEngine.getBrachyDose
            %   !!getDistanceMatrix needs to be called first!!
            %
            % input:
            %   DistanceMatrix:     [dosePoint x seedPoint] struct with fields 'x','y',
            %                       'z' and total distance 'dist'
            %   templateNormal:     normal vector of template (its assumed that this is
            %                       the dir all seeds point to)
            %
            % output:
            %   angle matrix:       rows: index of dosepoint
            %                       columns: index of deedpoint
            %                       entry: polar angles betreen seedpoints and
            %                       dosepoint in degrees
            %   angle vector:       column vector of angle matrix entries
            %
            % comment:
            %   The shape of the Theta matrix will be consistent with the shape of
            %   input fields.

            DistanceMatrix.dist(DistanceMatrix.dist == 0) = 1; % Avoid dividing by zero

            ThetaMatrix = acosd((templateNormal(1) * DistanceMatrix.x + templateNormal(2) * DistanceMatrix.y + templateNormal(3) * DistanceMatrix.z) ./ DistanceMatrix.dist);
            if nargout == 2
                ThetaVector = reshape(ThetaMatrix, [], 1);
            end
        end

    end

    methods (Static)

        function [available, msg] = isAvailable(pln, machine)
            % see superclass for information
            %
            % The machine needs the TG43 consensus data of the radial dose
            % function and the anisotropy data of the 1D (anisotropy factor)
            % or the 2D (anisotropy function) formalism.

            msg = [];
            available = false;

            if nargin < 2
                machine = matRad_loadMachine(pln);
            end

            % check basic fields and modality
            try
                checkBasic = isfield(machine, 'meta') && isfield(machine, 'data');
                checkModality = any(strcmp(DoseEngines.matRad_TG43BrachyEngine.possibleRadiationModes, machine.meta.radiationMode));
                if ~(checkBasic && checkModality)
                    return
                end
            catch
                msg = 'Your machine file is invalid and does not contain the basic field (meta/data/radiationMode)!';
                return
            end

            % basic check for information (does not check data integrity & subfields etc.)
            checkRadial = all(isfield(machine.data, {'lambda', 'RadialDoseDistance', 'RadialDoseValue', 'ActiveSourceLength'}));
            check1D = all(isfield(machine.data, {'AnisotropyFactorRadialDistance', 'AnisotropyFactorValue'}));
            check2D = all(isfield(machine.data, {'AnisotropyRadialDistances', 'AnisotropyPolarAngles', 'AnisotropyFunctionValue'}));

            available = checkRadial && (check1D || check2D);
            if ~available
                msg = 'Your machine file does not contain the TG43 radial dose and anisotropy data!';
            end
        end

        function PhiAn = anisotropyFactor1D(r, PhiAnTab, L, capsule)
            %   1D anisotropy function (anisotropy factor) from tabulated data
            %   according to Rivard et al. 2007: Supplement to the 2004 update of
            %   the AAPM Task Group No. 43 Report, Sec. III.B:
            %   log-linear interpolation between adjacent data points, nearest
            %   neighbor for large distances and, for small distances,
            %   extrapolation with the solid angle average of the line source
            %   geometry function (Eq. (2), see comment).
            %   Normally called within matRad_TG43BrachyEngine.getDoseRate(...)
            %
            % call:
            %   PhiAn = matRad_TG43BrachyEngine.anisotropyFactor1D(r,PhiAnTab,L)
            %   PhiAn = matRad_TG43BrachyEngine.anisotropyFactor1D(r,PhiAnTab,L,capsule)
            %
            % input:
            %   r:          array of radial distances in cm!
            %   PhiAnTab:   tabulated consensus data of PhiAn according to the
            %               following cell structure:
            %               PhiAnTab{1} = AnisotropyFactorRadialDistance
            %               PhiAnTab{2} = AnisotropyFactorValue
            %   L:          length of the line source in cm
            %   capsule:    (optional) [radius, half length] of the source capsule
            %               in cm. If given, polar angles inside the capsule do not
            %               contribute to the extrapolation
            %
            % output:
            %   PhiAn:      array of the same shape as r containing the
            %               interpolated and extrapolated values
            %
            % comment:
            %   Eq. (2) is misprinted in the 2007 report, with G_L(r,theta0) in the
            %   integrals. The form used here, the integral of G_L(r,theta) over the
            %   solid angle relative to G_L(r,theta0), is the one given in the
            %   erratum (Rivard et al. 2010, Med. Phys. 37(5), p. 2396) and
            %   reproduces the values in Tables II and XII of the report.
            if nargin < 4
                capsule = [];
            end

            rTab = PhiAnTab{1}(:);
            valueTab = PhiAnTab{2}(:);
            rmin = rTab(1);
            rmax = rTab(end);

            PhiAn = zeros(size(r));
            ix = r >= rmin & r <= rmax;
            PhiAn(ix) = exp(interp1(rTab, log(valueTab), double(r(ix)), 'linear'));
            PhiAn(r > rmax) = valueTab(end);

            ix = r < rmin;
            if any(ix(:))
                relIntG = @(x) DoseEngines.matRad_TG43BrachyEngine.relativeSolidAngleIntegral(x, L, capsule);
                PhiAn(ix) = valueTab(1) .* relIntG(double(r(ix))) ./ relIntG(rmin);
            end
        end

        function relIntG = relativeSolidAngleIntegral(r, L, capsule)
            %   integral of the line source geometry function G_L(r,theta) over the
            %   solid angle, divided by 4*pi and by its value G_L(r,90 deg) on the
            %   transverse plane. Polar angles inside the capsule count as zero, the
            %   normalization remains the full solid angle 4*pi
            %
            % call:
            %   relIntG = matRad_TG43BrachyEngine.relativeSolidAngleIntegral(r,L,capsule)
            %
            % input:
            %   r:          array of radial distances in cm
            %   L:          length of the line source in cm
            %   capsule:    [radius, half length] of the source capsule in cm or
            %               empty. Closer than the corners of the capsule, only
            %               polar angles outside of the capsule contribute
            %
            % output:
            %   relIntG:    array of the same shape as r

            % the report tabulates no data below 1 mm, where hardly any polar
            % angles outside the capsule remain
            r = max(r, 0.1);

            % polar angles inside the capsule (cylinder), which is symmetric to
            % the transverse plane: those between thetaCap and thetaSide. Closer
            % than half the capsule length, the capsule covers all angles up to
            % thetaSide. Beyond its corners, no angle is inside
            thetaCap = zeros(size(r));
            thetaSide = zeros(size(r));
            if ~isempty(capsule)
                ix = r < sqrt(capsule(1)^2 + capsule(2)^2);
                thetaSide(ix) = asin(min(capsule(1) ./ r(ix), 1));
                thetaCap(ix) = acos(min(capsule(2) ./ r(ix), 1));
            end

            relIntG = DoseEngines.matRad_TG43BrachyEngine.integrateGeometryFunction(r, L, zeros(size(r)), thetaCap) + ...
                DoseEngines.matRad_TG43BrachyEngine.integrateGeometryFunction(r, L, thetaSide, pi / 2 * ones(size(r)));
            relIntG = relIntG ./ DoseEngines.matRad_TG43BrachyEngine.geometryFunction(r, 90, L);
        end

        function intG = integrateGeometryFunction(r, L, thetaStart, thetaEnd)
            %   integral of G_L(r,theta) * sin(theta) over the polar angle with
            %   the midpoint rule in steps of at most 0.1 deg
            %
            % call:
            %   intG = matRad_TG43BrachyEngine.integrateGeometryFunction(r,L,thetaStart,thetaEnd)
            %
            % input:
            %   r:          array of radial distances in cm
            %   L:          length of the line source in cm
            %   thetaStart: array of the same shape as r with the lower limits of
            %               the polar angle in rad (between 0 and pi/2)
            %   thetaEnd:   array of the same shape as r with the upper limits
            %
            % output:
            %   intG:       array of the same shape as r
            numOfSteps = 900;
            dTheta = (thetaEnd - thetaStart) ./ numOfSteps;
            intG = zeros(size(r));
            for i = 1:numOfSteps
                theta = thetaStart + (i - 0.5) .* dTheta;
                GL = DoseEngines.matRad_TG43BrachyEngine.geometryFunction(r, theta * 180 / pi, L);
                intG = intG + GL .* sin(theta) .* dTheta;
            end
            % the geometry function may diverge at the limits of an empty interval
            intG(thetaEnd <= thetaStart) = 0;
        end

        function F = anisotropyFunction2D(r, theta, FTab)
            %  anisotropy function interpolates tabulated
            %   data using fifth order polynomial and approximates small and large
            %   distances according to Rivard et al.: AAPM TG-43 update Eq. (C1).
            %   Normally called within matRad_TG43BrachyEngine.getDoseRate(...)
            %
            %   This function requires the multiPolyRegress code : https://de.mathworks.com/matlabcentral/fileexchange/34918-multivariate-polynomial-regression
            %
            % call:
            %   F = matRad_TG43BrachyEngine.anisotropyFunction2D(r,theta,FTab)
            %
            % input:
            %   r:      array of radial distances in cm
            %   theta:   array of azimuthal angles in degrees
            %   FTab:   tabulated consensus data of F according to the
            %           following cell structure:
            %           FTab{1} = AnisotropyRadialDistances
            %           FTab{2} = AnisotropyPolarAngles
            %           FTab{3} = AnisotropyFunctionValue
            %
            % output:
            %   F:      array of the same shape as r and theta containing the
            %           interpolated and extrapolated values

            % prepare data for multivariate polynomial fit:
            [DataRGrid, DataThetGrid] = meshgrid(FTab{1}, FTab{2});
            Data(:, 1) = reshape(DataRGrid, [], 1);
            Data(:, 2) = reshape(DataThetGrid, [], 1);
            Value     = reshape(FTab{3}, [], 1);
            p = MultiPolyRegress(Data, Value, 5);

            % evaluate for input values
            F = p.PolynomialExpression(r, theta);

            % extrapolate for large and small values of r by taking the
            % interpolation of the maximal tabulated value at this angle
            % theta should be tabulated from 0 to 180 degrees
            rmin = FTab{1}(1);
            rmax = FTab{1}(end);

            IndLarge = r > rmax;
            IndSmall = r < rmin;
            F(IndLarge) = p.PolynomialExpression(rmax, theta(IndLarge));
            F(IndSmall) = p.PolynomialExpression(rmin, theta(IndSmall));
        end

        function GL = geometryFunction(r, theta, L)
            %  calculates 2D geometry function
            %   according to Rivard et al.: AAPM TG-43, p 638 update Eq. (4)
            %   Normally called within matRad_TG43BrachyEngine.getDoseRate(...)
            %
            % call:
            %   GL = matRad_TG43BrachyEngine.geometryFunction(r,theta,L)
            %
            % input:
            %   r:              array of radial distances in cm!
            %   theta:           array of azimuthal angles in degrees
            %   Length:         length of radiation source in cm
            %
            % output:
            %   GL(r,theta):    geometry function output

            % calculate solution
            if theta == 90
                beta = 2 * atan(L ./ 2 ./ r);
                GL = beta ./ (L .* r);
            else
                GL = DoseEngines.matRad_TG43BrachyEngine.calcBeta(r, theta, L) ./ (L .* r .* sind(theta));
                GL(theta == 0) = 1 ./ (r(theta == 0).^2 - L^2 / 4);
                GL(theta == 180) = 1 ./ (r(theta == 180).^2 - L^2 / 4);
                GL(GL < 0) = 0;
            end
        end

        function beta = calcBeta(r, theta, L)
            % calculate beta (see Rivard et al.: AAPM TG-43, p 637, Fig 1)
            % calculates beta from r[cm], theta [deg] and L[cm]
            % array inputs are allowed for theta

            % angle between the lines to both ends of the source. atan2 gives the
            % correct angle also for beta > 90 deg, i.e. for r < L/2
            beta = atan2(L .* r .* sind(theta), r.^2 - L^2 / 4);
        end

        function [r, theta] = moveToCapsuleSurface(r, theta, capsule)
            %   moves points inside the source capsule perpendicular to the source
            %   axis onto the capsule surface
            %
            % call:
            %   [r,theta] = matRad_TG43BrachyEngine.moveToCapsuleSurface(r,theta,capsule)
            %
            % input:
            %   r:          array of radial distances in cm
            %   theta:      array of polar angles in degree
            %   capsule:    [radius, half length] of the source capsule in cm
            %
            % output:
            %   r, theta:   coordinates with the points inside the capsule moved,
            %               expanded to their common shape

            % expand scalars, otherwise moving one point changes all others
            r = r + zeros(size(theta));
            theta = theta + zeros(size(r));

            z = r .* cosd(theta);
            ix = r .* sind(theta) < capsule(1) & abs(z) < capsule(2);
            r(ix) = sqrt(capsule(1)^2 + z(ix).^2);
            theta(ix) = atan2(capsule(1), z(ix)) * 180 / pi;
        end

        function gL = radialDoseFunction(r, gLTab)
            %   radial dose function from tabulated data according to
            %   Rivard et al. 2007: Supplement to the 2004 update of the AAPM Task
            %   Group No. 43 Report, Sec. III.C:
            %   log-linear interpolation between adjacent data points (Eq. (3)),
            %   nearest neighbor for small distances and, for large distances,
            %   exponential extrapolation of the last two data points (Eq. (4)).
            %   Normally called within matRad_TG43BrachyEngine.getDoseRate(...)
            %
            % call:
            %   gL = matRad_TG43BrachyEngine.radialDoseFunction(r,gLTab)
            %
            % input:
            %   r:      array of radial distances in cm!
            %   gLTab:  tabulated consensus data of gL according to the
            %           following cell structure:
            %           gLTab{1} = RadialDoseDistance
            %           gLTab{2} = RadialDoseValue
            %
            % output:
            %   gL:     array of the same shape as r containing the interpolated
            %           and extrapolated values
            rTab = gLTab{1}(:);
            logTab = log(gLTab{2}(:));

            gL = zeros(size(r));
            ix = r >= rTab(1) & r <= rTab(end);
            gL(ix) = exp(interp1(rTab, logTab, double(r(ix)), 'linear'));
            gL(r < rTab(1)) = gLTab{2}(1);

            ix = r > rTab(end);
            slope = (logTab(end) - logTab(end - 1)) / (rTab(end) - rTab(end - 1));
            gL(ix) = exp(logTab(end) + slope .* (double(r(ix)) - rTab(end)));
        end

        function F = anisotropyFunction2DInterp(r, theta, FTab)
            %   2D anisotropy function from tabulated data according to
            %   Rivard et al. 2007: Supplement to the 2004 update of the AAPM Task
            %   Group No. 43 Report, Sec. III.A: bilinear interpolation and
            %   nearest neighbor outside of the tabulated distances.
            %   Tables up to 90 deg at most are mirrored at the transverse plane.
            %   Normally called within matRad_TG43BrachyEngine.getDoseRate(...)
            %
            % call:
            %   F = matRad_TG43BrachyEngine.anisotropyFunction2DInterp(r,theta,FTab)
            %
            % input:
            %   r:      array of radial distances in cm
            %   theta:   array of polar angles in degree
            %   FTab:   tabulated consensus data of F according to the
            %           following cell structure:
            %           FTab{1} = AnisotropyRadialDistances
            %           FTab{2} = AnisotropyPolarAngles
            %           FTab{3} = AnisotropyFunctionValue
            %
            % output:
            %   F:      array of the same shape as r and theta containing the
            %           interpolated and extrapolated values
            rTab = FTab{1}(:)';
            thetTab = FTab{2}(:);
            valueTab = FTab{3};

            if thetTab(end) <= 90
                % the source is symmetric to the transverse plane, where the
                % anisotropy function is normalized to 1
                theta = min(theta, 180 - theta);
                if thetTab(end) < 90
                    thetTab(end + 1) = 90;
                    valueTab(end + 1, :) = 1;
                end
            end

            r = min(max(r, rTab(1)), rTab(end));
            theta = min(max(theta, thetTab(1)), thetTab(end));
            F = interp2(rTab, thetTab, valueTab, r, theta, 'linear');
        end

    end

end
