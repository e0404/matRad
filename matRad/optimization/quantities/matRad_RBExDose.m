classdef matRad_RBExDose < matRad_DistributionQuantity
    % matRad_RBExDose RBE-weighted dose. The computation is chosen from the dij
    % (getCalculationPath):
    %
    %   - 'LQ': the dij holds the dose influence of an LQ model (dij.mAlphaDose
    %     and dij.mSqrtBetaDose). RBExDose is the photon dose with
    %     ax * RBExDose + bx * RBExDose^2 = effect, computed from the
    %     subquantity 'effect' as 2 * effect / (sqrt(ax^2 + 4 * bx * effect) + ax).
    %     This form of the solution is numerically stable for small bx and also
    %     holds for voxels with bx = 0 and ax > 0 (RBExDose = effect / ax).
    %     Voxels without tissue parameters (ax = bx = 0) have zero RBExDose.
    %   - 'constantRBE': otherwise, with a finite constant RBE in dij.RBE (scalar
    %     or one value per voxel), RBExDose = dij.RBE .* physicalDose with the
    %     subquantity 'physicalDose'.
    %   - a dij with neither is an error: there is no silent RBE of 1.
    %
    % The property calculationPath overrides the automatic choice ('auto'):
    % matRad_BackProjection.setBiologicalModel sets 'constantRBE' for plans with
    % a constant RBE model, also if the dij holds LQ dose influence, and the
    % deprecated quantity name 'constantRBExDose' does the same. With
    % 'constantRBE' set explicitly, a dij without dij.RBE gets the default RBE
    % of 1.1 in prepareDij. 'LQ' forces the LQ computation, where the effect
    % falls back to the physical dose and the tissue parameters ax / bx if the
    % dij has no LQ dose influence.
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
        quantityName = 'RBExDose'
        requiredSubquantities = {'effect', 'physicalDose'}  % 'effect' for the LQ path, 'physicalDose' for a constant RBE
        fractionExponent = 1  % dose
        defaultRBE = 1.1      % used by prepareDij for calculationPath = 'constantRBE' without dij.RBE
    end

    properties
        calculationPath = 'auto'  % 'auto' (chosen from the dij), 'constantRBE' or 'LQ'
    end

    methods

        function path = getCalculationPath(this, dij)
            % computation used for the given dij: 'LQ' or 'constantRBE'
            % call: path = getCalculationPath(dij)
            matRad_cfg = MatRad_Config.instance();
            switch this.calculationPath
                case {'constantRBE', 'LQ'}
                    path = this.calculationPath;
                case 'auto'
                    if all(isfield(dij, {'mAlphaDose', 'mSqrtBetaDose'}))
                        path = 'LQ';
                    elseif this.hasConstantRBE(dij)
                        path = 'constantRBE';
                    else
                        matRad_cfg.dispError(['The quantity ''RBExDose'' needs either the dose influence of an LQ model (dij.mAlphaDose and ' ...
                                              'dij.mSqrtBetaDose) or a finite constant RBE (dij.RBE), but the dij has neither! Recompute the ' ...
                                              'dose influence with a biological model or optimize the quantity ''physicalDose''.']);
                    end
                otherwise
                    matRad_cfg.dispError('Invalid calculationPath ''%s'' of the quantity ''RBExDose''. Use ''auto'', ''constantRBE'' or ''LQ''!', ...
                                         this.calculationPath);
            end
        end

        function RBExDose = computeQuantity(this, dij, w, scen)
            if strcmp(this.getCalculationPath(dij), 'constantRBE')
                RBExDose = this.getConstantRBE(dij) .* this.getSubResult('physicalDose', dij, w, scen);
                return
            end

            effect = this.getSubResult('effect', dij, w, scen);
            ctScen = this.getCtScenario(dij, scen);
            ax = dij.ax{ctScen};
            bx = dij.bx{ctScen};

            denominator = sqrt(max(ax.^2 + 4 * bx .* effect, 0)) + ax;
            ix = denominator > 0;

            RBExDose = zeros(dij.doseGrid.numOfVoxels, 1);
            RBExDose(ix) = 2 * effect(ix) ./ denominator(ix);
        end

        function wGrad = projectGradient(this, dij, fGrad, w, scen)
            if strcmp(this.getCalculationPath(dij), 'constantRBE')
                wGrad = this.getSubQuantity('physicalDose').projectGradient(dij, this.scaleVoxelGradient(fGrad, this.getConstantRBE(dij)), w, scen);
                return
            end

            RBExDose = this.getResult(dij, w, scen);
            ctScen = this.getCtScenario(dij, scen);

            % derivative of the effect wrt RBExDose, inverted where positive
            dEffect_dRBExDose = dij.ax{ctScen} + 2 * dij.bx{ctScen} .* RBExDose;
            ix = dEffect_dRBExDose > 0;

            dRBExDose_dEffect = zeros(dij.doseGrid.numOfVoxels, 1);
            dRBExDose_dEffect(ix) = 1 ./ dEffect_dRBExDose(ix);

            wGrad = this.getSubQuantity('effect').projectGradient(dij, this.scaleVoxelGradient(fGrad, dRBExDose_dEffect), w, scen);
        end

        function dij = prepareDij(this, dij, cst, ~)
            if strcmp(this.getCalculationPath(dij), 'LQ')
                dij = matRad_prepareBiologicalOptimizationDij(dij, cst);
            elseif ~this.hasConstantRBE(dij)
                % only reached with calculationPath = 'constantRBE' (dij of an
                % older version or the deprecated quantity 'constantRBExDose')
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispWarning('No finite constant RBE in dij.RBE, using the default RBE of %g!', this.defaultRBE);
                dij.RBE = this.defaultRBE;
            end
        end

    end

    methods (Access = protected)

        function names = selectSubquantities(this, dij)
            if strcmp(this.getCalculationPath(dij), 'LQ')
                names = {'effect'};
            else
                names = {'physicalDose'};
            end
        end

        function RBE = getConstantRBE(this, dij)
            if ~this.hasConstantRBE(dij)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The quantity ''RBExDose'' with a constant RBE needs a finite dij.RBE! prepareDij adds the default RBE.');
            end
            RBE = dij.RBE;
        end

    end

    methods (Static, Access = protected)

        function tf = hasConstantRBE(dij)
            % finite scalar or voxel-wise dij.RBE
            tf = isfield(dij, 'RBE') && isnumeric(dij.RBE) && ~isempty(dij.RBE) && all(isfinite(dij.RBE(:)));
        end

    end
end
