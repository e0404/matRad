classdef (Abstract) matRad_OptimizationQuantity < handle
    % matRad_OptimizationQuantity Superclass for quantities used in optimization.
    % Results are cached per scenario and recomputed only when w changes.
    %
    % Subclasses declare the constant properties quantityName and
    % requiredSubquantities, the names of all quantities they can be computed
    % from. A quantity whose computation depends on the content of the dij
    % overrides selectSubquantities to choose the subquantities it needs for a
    % given dij (e.g. RBExDose: the effect for a dij of an LQ model, the physical
    % dose for a constant RBE). matRad_BackProjection instantiates the
    % subquantities, shared between all quantities, and stores them in
    % subQuantities; use getSubResult to evaluate them.
    %
    % Subclasses should also declare the constant property
    % fractionExponent p: a value of the quantity given for the whole treatment
    % (the parameter of an objective / constraint that sets this quantity
    % explicitly) is divided by numOfFractions^p to obtain the value optimized
    % for a single fraction, i.e. p = 1 for quantities that add up over the
    % fractions like the dose, p = 0 for quantities that do not depend on the
    % number of fractions like the dose-averaged LET. Without fractionExponent,
    % such a prescription cannot be used with more than one fraction.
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

    properties (Abstract, Constant)
        quantityName            % identifier used in cst objectives / constraints
        requiredSubquantities   % cell array of all quantityNames this quantity can depend on, see getRequiredSubquantities
    end

    properties
        subQuantities = struct()   % quantityName -> instance
    end

    properties (SetAccess = protected)
        dCache = {}
        wCache = []
    end

    methods

        function d = getResult(this, dij, w, scen)
            if ~isequal(this.wCache, w)
                this.dCache = {};
                this.wCache = w;
            end
            if scen > numel(this.dCache) || isempty(this.dCache{scen})
                this.dCache{scen} = this.computeQuantity(dij, w, scen);
            end
            d = this.dCache{scen};
        end

        function names = getRequiredSubquantities(this, dij)
            % names of the quantities this quantity is computed from. With a
            % dij only the ones needed for that dij (selectSubquantities),
            % without (or with an empty) dij all of requiredSubquantities.
            % call: names = getRequiredSubquantities([dij])
            if nargin < 2 || isempty(dij)
                names = this.requiredSubquantities;
            else
                names = this.selectSubquantities(dij);
            end
        end

        function tf = isEvaluatedPerCtScenario(~)
            % true if the quantity has one value per CT scenario (e.g.
            % accumulated over the setup / range error scenarios) and is
            % therefore only evaluated on the nominal scenario of each CT
            % scenario, false if it is evaluated on every scenario
            tf = false;
        end

        function tf = isAccumulatedOverCtScenarios(~, ~)
            % call: tf = isAccumulatedOverCtScenarios(dij)
            % true if a quantity evaluated per CT scenario has a single
            % value accumulated over all CT scenarios in this dij, which is
            % then only evaluated once
            tf = false;
        end

        function exponent = getFractionExponent(this)
            % fractionExponent of the quantity, empty if the (user-defined)
            % quantity does not declare this constant property
            exponent = [];
            if matRad_ispropCompat(this, 'fractionExponent')
                exponent = this.fractionExponent;
            end
        end

        function optiFunc = fractionatePrescription(this, optiFunc, numOfFractions)
            % rescales the dose parameters of an objective / constraint,
            % given as values of this quantity for the whole treatment, to a
            % single fraction: value / numOfFractions^fractionExponent
            % call: optiFunc = fractionatePrescription(optiFunc, numOfFractions)
            if numOfFractions == 1
                return
            end
            exponent = this.getFractionExponent();
            if isempty(exponent)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError(['The optimization quantity ''%s'' (%s) does not declare how its values scale with the number ' ...
                                      'of fractions (constant property fractionExponent), so a prescription of this quantity cannot ' ...
                                      'be used with %d fractions!'], this.quantityName, class(this), numOfFractions);
            end
            if exponent ~= 0
                optiFunc = optiFunc.setDoseParameters(optiFunc.getDoseParameters() / numOfFractions^exponent);
            end
        end

        function reset(this)
            this.dCache = {};
            this.wCache = [];
        end

        function dij = prepareDij(~, dij, ~, ~)
            % Adds required fields to dij before optimization.
            % call: dij = prepareDij(dij, cst[, pln])
        end

        % Should be abstract. Number of values computeQuantity returns.
        function n = getResultSize(this, dij)
            matRad_cfg = MatRad_Config.instance();
            matRad_cfg.dispError('getResultSize not implemented for %s!', class(this));
        end

        % Should be abstract. Octave can't parse abstract methods.
        function d = computeQuantity(this, dij, w, scen) %#ok<STOUT,INUSD>
            matRad_cfg = MatRad_Config.instance();
            matRad_cfg.dispError('computeQuantity not implemented for %s!', class(this));
        end

        % fGrad: voxel gradient (nVox x k). Returns gradient wrt w (nBixel x k).
        function wGrad = projectGradient(this, dij, fGrad, w, scen)
            matRad_cfg = MatRad_Config.instance();
            matRad_cfg.dispError('projectGradient not implemented for %s!', class(this));
        end

    end

    methods (Access = protected)

        function names = selectSubquantities(this, ~)
            % subset of requiredSubquantities needed to compute the quantity
            % from the given dij. All of them by default.
            % call: names = selectSubquantities(dij)
            names = this.requiredSubquantities;
        end

        function quantity = getSubQuantity(this, name)
            % instance of a subquantity, with a clear error if it was not
            % instantiated (e.g. for a dij with different content)
            if ~isfield(this.subQuantities, name)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError(['The quantity ''%s'' needs its subquantity ''%s'' for this dij, which was not instantiated! ' ...
                                      'Instantiate the quantities with the dij used for the optimization ' ...
                                      '(matRad_BackProjection.instantiateQuantities(cst, dij)).'], this.quantityName, name);
            end
            quantity = this.subQuantities.(name);
        end

        function d = getSubResult(this, name, dij, w, scen)
            % (cached) result of a subquantity. An empty result, i.e. a
            % scenario without influence data in the dij, is an error
            d = this.getSubQuantity(name).getResult(dij, w, scen);
            if isempty(d)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError(['The quantity ''%s'' cannot be computed in scenario %d: its subquantity ''%s'' has no result ' ...
                                      '(empty scenario in dij)!'], this.quantityName, scen, name);
            end
        end

    end

    methods (Static, Access = protected)

        function factor = getScaleFactor(dij)
            % weight scaling dij.scaleFactor (DAO preconditioner), 1 if not set
            factor = 1;
            if isfield(dij, 'scaleFactor')
                factor = dij.scaleFactor;
            end
        end

        function ctScen = getCtScenario(dij, scen)
            [ctScen, ~, ~] = ind2sub(size(dij.physicalDose), scen);
        end

        function fGrad = scaleVoxelGradient(fGrad, voxelFactor)
            % multiplies every column of the voxel gradient fGrad (nVox x k,
            % full or sparse) with voxelFactor (nVox x 1 or scalar). Octave
            % does not broadcast sparse .* vector, hence the diagonal product
            if isscalar(voxelFactor)
                fGrad = voxelFactor * fGrad;
            elseif issparse(fGrad)
                numOfVoxels = numel(voxelFactor);
                fGrad = spdiags(voxelFactor(:), 0, numOfVoxels, numOfVoxels) * fGrad;
            else
                fGrad = bsxfun(@times, fGrad, voxelFactor(:));
            end
        end

    end

    methods (Static)

        function optiFunc = setBiologicalDosePrescriptions(optiFunc, ~, ~)
            % converts the dose parameters of an objective / constraint from
            % a (photon equivalent) dose per fraction to this quantity, using
            % the tissue parameters alphaX / betaX of its structure. Applied
            % once during the setup of the optimization to objectives /
            % constraints without explicit quantity, see
            % matRad_BackProjection.prepareCst. Identity by default.
            % call: optiFunc = setBiologicalDosePrescriptions(optiFunc, alphaX, betaX)
        end

        function classList = getAvailableQuantities()
            matRad_cfg = MatRad_Config.instance();

            folders = [{fileparts(mfilename('fullpath'))} matRad_cfg.userfolders];

            persistent metaQuantities lastFolders

            if ~matRad_cfg.isOctave && ~isempty(metaQuantities) && ~all(cellfun(@isvalid, metaQuantities))
                metaQuantities = [];
            end

            if isempty(metaQuantities) || ~isequal(lastFolders, folders)
                lastFolders = folders;
                metaQuantities = matRad_findSubclasses(meta.class.fromName(mfilename('class')), 'folders', folders, 'includeSubfolders', true);
            end

            classList = matRad_identifyClassesByConstantProperties(metaQuantities, 'quantityName');
        end

        function [quantityName, properties] = resolveQuantityName(quantityName)
            % replaces a deprecated quantity name by the name of the
            % quantity that took its place, with a deprecation warning.
            % properties holds the property values with which that quantity
            % reproduces the deprecated one (empty struct otherwise), i.e.
            % 'constantRBExDose' gives 'RBExDose' with calculationPath = 'constantRBE'
            % call: [quantityName, properties] = matRad_OptimizationQuantity.resolveQuantityName(quantityName)
            properties = struct();
            if isequal(quantityName, 'constantRBExDose')
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispDeprecationWarning(['The optimization quantity ''constantRBExDose'' is deprecated. Use ''RBExDose'', ' ...
                                                   'which applies the constant RBE in dij.RBE if the dij has no dose influence of an LQ model.\n']);
                quantityName = 'RBExDose';
                properties.calculationPath = 'constantRBE';
            end
        end

        function quantity = create(quantityName)
            % instance of the quantity with the given quantityName.
            % Deprecated names are accepted, see resolveQuantityName
            [quantityName, properties] = matRad_OptimizationQuantity.resolveQuantityName(quantityName);
            classList = matRad_OptimizationQuantity.getAvailableQuantities();
            ix = find(strcmp({classList.quantityName}, quantityName), 1);
            if isempty(ix)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('Optimization quantity ''%s'' not available!', quantityName);
            end
            quantity = classList(ix).handle();
            for name = fieldnames(properties)'
                quantity.(name{1}) = properties.(name{1});
            end
        end

    end
end
