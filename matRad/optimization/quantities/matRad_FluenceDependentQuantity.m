classdef (Abstract) matRad_FluenceDependentQuantity < matRad_OptimizationQuantity
    % matRad_FluenceDependentQuantity Superclass for optimization quantities
    % that are a function of the bixel weights (fluence) w and the dij.
    %
    % Subclasses implement computeQuantity(dij, w, scen), the value of the
    % quantity in a scenario, and projectGradient(dij, fGrad, w, scen), which
    % maps a gradient with respect to the quantity onto the gradient with
    % respect to w by the chain rule (through the subquantities, see
    % getSubResult). getResultSize gives the number of values computeQuantity
    % returns: matRad_DistributionQuantity (one value per voxel) and
    % matRad_ScalarQuantity (one value per structure) are the two kinds used
    % by matRad. prepareDij may add fields the quantity needs to the dij.
    %
    % Results are cached per scenario (getResult) and recomputed only when w
    % changes.
    %
    % The class corresponds to FluenceDependentQuantity in pyRadPlan, see
    % matRad_OptimizationQuantity for what all quantities have in common.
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

    properties (SetAccess = protected)
        dCache = {}   % results per scenario for the weights wCache
        wCache = []
    end

    methods

        function d = getResult(this, dij, w, scen)
            % (cached) value of the quantity in scenario scen
            % call: d = getResult(dij, w, scen)
            if ~isequal(this.wCache, w)
                this.dCache = {};
                this.wCache = w;
            end
            if scen > numel(this.dCache) || isempty(this.dCache{scen})
                this.dCache{scen} = this.computeQuantity(dij, w, scen);
            end
            d = this.dCache{scen};
        end

        function reset(this)
            this.dCache = {};
            this.wCache = [];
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

        function dij = prepareDij(~, dij, ~, ~)
            % Adds required fields to dij before optimization.
            % call: dij = prepareDij(dij, cst[, pln])
        end

        % Should be abstract. Number of values computeQuantity returns.
        function n = getResultSize(this, dij) %#ok<STOUT,INUSD>
            matRad_cfg = MatRad_Config.instance();
            matRad_cfg.dispError('getResultSize not implemented for %s!', class(this));
        end

        % Should be abstract. Octave can't parse abstract methods.
        function d = computeQuantity(this, dij, w, scen) %#ok<STOUT,INUSD>
            matRad_cfg = MatRad_Config.instance();
            matRad_cfg.dispError('computeQuantity not implemented for %s!', class(this));
        end

        % Should be abstract. fGrad: gradient wrt the quantity (number of
        % values x k). Returns the gradient wrt w (nBixel x k).
        function wGrad = projectGradient(this, dij, fGrad, w, scen) %#ok<STOUT,INUSD>
            matRad_cfg = MatRad_Config.instance();
            matRad_cfg.dispError('projectGradient not implemented for %s!', class(this));
        end

    end

    methods (Access = protected)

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
end
