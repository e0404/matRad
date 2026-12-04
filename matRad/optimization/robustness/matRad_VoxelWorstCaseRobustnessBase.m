classdef (Abstract) matRad_VoxelWorstCaseRobustnessBase < matRad_RobustnessOperator
    % matRad_VoxelWorstCaseRobustnessBase Superclass of the voxel-wise worst
    % case operators (matRad_VoxelWorstCaseRobustness,
    % matRad_InvertedVoxelWorstCaseRobustness)
    %
    % The objective / constraint is evaluated on the voxel-wise minimum or
    % maximum of the quantity over the scenarios:
    %
    %   F = penalty * f(d~),  d~_i = min_s d_s,i or max_s d_s,i
    %
    % The reduction in target structures (cst{i,3} = 'TARGET') is
    % targetReduction ('min' or 'max'), the other one is used in all other
    % structures. Structures that are neither 'TARGET' nor 'OAR' (e.g.
    % 'EXTERNAL') are treated like organs at risk, with a warning. The
    % derivative with respect to the quantity of scenario s is
    % penalty * f'(d~) in the voxels where s is the (first) extremal scenario
    % and zero elsewhere.
    %
    % The scenarios must belong to a single CT scenario: the voxels would have
    % to be tracked between the CT scenarios, which is not implemented.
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
        targetReduction     % reduction over the scenarios in targets: 'min' or 'max'
    end

    properties (Access = protected)
        warnedVoiTypes = {} % structure types already warned about
    end

    methods

        function inputs = getInputs(this, backProjection, dij, cst, cstIndex, optiFunc)
            inputs = getInputs@matRad_RobustnessOperator(this, backProjection, dij, cst, cstIndex, optiFunc);
            if numel(unique(matRad_RobustnessOperator.getCtScenarios(dij, [inputs.scenario]))) > 1
                % voxels need to be tracked through the 4D CT, not yet
                % implemented
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('4D optimization with robustness ''%s'' is currently not supported!', this.shortName);
            end
        end

        function f = evaluate(this, entries, values)
            optiFunc = entries(1).optiFunc;
            f = optiFunc.penalty * optiFunc.computeDoseObjectiveFunction(this.reduce(entries(1), values{1}));
        end

        function grads = gradient(this, entries, values)
            optiFunc = entries(1).optiFunc;
            [dReduced, selectors] = this.reduce(entries(1), values{1});
            if any(isnan(dReduced))
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispWarning('%d NaN values in gradient.', nnz(isnan(dReduced)));
            end
            delta = optiFunc.penalty * optiFunc.computeDoseObjectiveGradient(dReduced);
            grads = {cellfun(@(selector) delta .* selector, selectors, 'UniformOutput', false)};
        end

        function [dReduced, selectors] = reduce(this, entry, values)
            % voxel-wise minimum / maximum over the scenarios, selectors{k}
            % marks the voxels in which scenario k is the extremal one
            dScen = [values{:}];
            if strcmp(this.getReduction(entry.voiType), 'min')
                [dReduced, ix] = min(dScen, [], 2);
            else
                [dReduced, ix] = max(dScen, [], 2);
            end
            selectors = arrayfun(@(k) double(ix == k), 1:numel(values), 'UniformOutput', false);
        end

        function tf = supportsConstraints(~)
            tf = true;
        end

    end

    methods (Access = protected)

        function reduction = getReduction(this, voiType)
            % 'min' or 'max' for a structure of type voiType
            if ~any(strcmp(voiType, {'TARGET', 'OAR'})) && ~any(strcmp(voiType, this.warnedVoiTypes))
                this.warnedVoiTypes{end + 1} = voiType;
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispWarning('Robustness ''%s'' treats structures of type ''%s'' like organs at risk.', this.shortName, voiType);
            end
            reduction = this.targetReduction;
            if ~strcmp(voiType, 'TARGET')
                reductions = {'min', 'max'};
                reduction = reductions{~strcmp(reductions, reduction)};
            end
        end

    end
end
