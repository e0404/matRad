classdef matRad_OptimizationProblem < handle
    % matRad_OptimizationProblem Main Class for fluence optimization problems
    % Describes a standard fluence optimization problem by providing the
    % implementation of the objective & constraint function/gradient wrappers
    % and managing the mapping and backprojection of the respective dose-
    % related quantity
    %
    % References
    %   [1] https://doi.org/10.1093/imanum/draa038
    %   [2] https://doi.org/10.1002/mp.14148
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
        BP
        quantityOpt = ''
        useMaxApprox = 'logsumexp'  % 'pnorm'; %'logsumexp'; %'none';
        p = 30  % Can be chosen larger (closer to maximum) or smaller (closer to mean). Only tested 20 >= p >= 1

        minimumW = NaN
        maximumW = NaN

        % Objectives acting on the fluence vector directly instead of on the
        % dose (see FluenceObjectives.matRad_FluenceObjective). They bypass
        % the backprojection, so their gradient is added to the weight
        % gradient without a chain rule.
        fluenceObjectives = {}
    end

    properties (SetAccess = protected)
        % robustness operator instances by shortName, created on first use
        % (see getRobustnessOperator)
        robustnessOperators = struct()
    end

    methods

        function obj = matRad_OptimizationProblem(backProjection)
            obj.BP = backProjection;
        end

        % Objective function declaration
        fVal = matRad_objectiveFunction(optiProb, w, dij, cst)

        % Objective gradient declaration
        fGrad = matRad_objectiveGradient(optiProb, w, dij, cst)

        % Constraint function declaration
        cVal = matRad_constraintFunctions(optiProb, w, dij, cst)

        % Constraint Jacobian declaration
        cJacob = matRad_constraintJacobian(optiProb, w, dij, cst)

        % Jacobian Structure
        jacobStruct = matRad_getJacobianStructure(optiProb, w, dij, cst)

        [cl, cu] = matRad_getConstraintBounds(optiProb, cst)

        function lb = lowerBounds(optiProb, w)
            minW = optiProb.minimumW;
            if isnan(minW)
                lb = zeros(size(w));
            elseif isscalar(minW)
                lb = minW * ones(size(w));
            elseif isvector(minW) && all(size(minW) == size(w))
                lb = minW;
            else
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('Minimum Bounds for Optimization Problem could not be set!');
            end
        end

        function ub = upperBounds(optiProb, w)
            maxW = optiProb.maximumW;
            if isnan(maxW)
                ub = Inf(size(w));
            elseif isscalar(maxW)
                ub = maxW * ones(size(w));
            elseif isvector(maxW) && all(size(maxW) == size(w))
                ub = maxW;
            else
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('Maximum Bounds for Optimization Problem could not be set!');
            end
        end

        function operator = getRobustnessOperator(optiProb, robustness)
            % instance of the robustness operator (matRad_RobustnessOperator)
            % for a robustness setting (shortName or alias). The instance is
            % created once per problem, its useMaxApprox and p are set from
            % the properties of the problem on every call.
            % call: operator = optiProb.getRobustnessOperator(robustness)
            if ischar(robustness) && isfield(optiProb.robustnessOperators, robustness)
                operator = optiProb.robustnessOperators.(robustness);
            else
                shortName = matRad_RobustnessOperator.resolveName(robustness);
                if ~isfield(optiProb.robustnessOperators, shortName)
                    optiProb.robustnessOperators.(shortName) = matRad_RobustnessOperator.create(shortName);
                end
                operator = optiProb.robustnessOperators.(shortName);
            end
            operator.useMaxApprox = optiProb.useMaxApprox;
            operator.p = optiProb.p;
        end

        function terms = getRobustTerms(optiProb, dij, cst, functionType)
            % robust terms of the dose objectives or of the dose constraints
            % in the cst: one term per function, or one term for all
            % objectives of a composite robustness operator (e.g. 'COWC'),
            % placed at the first of them. Only structures of type 'OAR',
            % 'TARGET' or 'EXTERNAL' with a contour are considered.
            %
            % call: terms = optiProb.getRobustTerms(dij, cst, functionType)
            %
            % input:
            %   dij:            dose influence struct
            %   cst:            matRad cst struct
            %   functionType:   'objective' or 'constraint'
            %
            % output:
            %   terms:  struct array with the fields operator (the
            %           matRad_RobustnessOperator) and entries (struct array
            %           with the fields optiFunc, voiType, cstIndex,
            %           isFirstOfStructure and inputs, see
            %           matRad_RobustnessOperator)
            matRad_cfg = MatRad_Config.instance();
            switch functionType
                case 'objective'
                    functionClass = 'DoseObjectives.matRad_DoseObjective';
                case 'constraint'
                    functionClass = 'DoseConstraints.matRad_DoseConstraint';
                otherwise
                    matRad_cfg.dispError('Unknown function type ''%s'', use ''objective'' or ''constraint''!', functionType);
            end

            terms = struct('operator', {}, 'entries', {});
            compositeTerms = struct(); % shortName -> index of the term
            for i = 1:size(cst, 1)
                if isempty(cst{i, 4}{1}) || ~any(strcmp(cst{i, 3}, {'OAR', 'TARGET', 'EXTERNAL'}))
                    continue
                end
                usedOperators = {};
                for j = 1:numel(cst{i, 6})
                    optiFunc = cst{i, 6}{j};
                    if ~isa(optiFunc, functionClass)
                        continue
                    end
                    operator = optiProb.getRobustnessOperator(optiFunc.robustness);
                    if strcmp(functionType, 'constraint') && ~operator.supportsConstraints()
                        matRad_cfg.dispError('Robustness setting ''%s'' is not supported for constraints!', operator.shortName);
                    end
                    entry = struct('optiFunc', {optiFunc}, 'voiType', cst{i, 3}, 'cstIndex', i, ...
                                   'isFirstOfStructure', ~any(strcmp(operator.shortName, usedOperators)), ...
                                   'inputs', {operator.getInputs(optiProb.BP, dij, cst, i, optiFunc)});
                    usedOperators{end + 1} = operator.shortName; %#ok<AGROW>

                    if strcmp(operator.scope, 'composite') && isfield(compositeTerms, operator.shortName)
                        ix = compositeTerms.(operator.shortName);
                        terms(ix).entries(end + 1) = entry;
                    else
                        terms(end + 1) = struct('operator', operator, 'entries', entry); %#ok<AGROW>
                        if strcmp(operator.scope, 'composite')
                            compositeTerms.(operator.shortName) = numel(terms);
                        end
                    end
                end
            end
        end

    end

    methods (Access = protected)

        function values = getRobustTermValues(~, d, term)
            % values{e}{k}: quantity values of input k of entry e of the
            % term, from the result d.(quantityName){scen} of the back
            % projection
            values = cell(1, numel(term.entries));
            for e = 1:numel(term.entries)
                inputs = term.entries(e).inputs;
                values{e} = cell(1, numel(inputs));
                for k = 1:numel(inputs)
                    values{e}{k} = d.(inputs(k).quantityName){inputs(k).scenario}(inputs(k).voxels);
                end
            end
        end

        function fGrad = addRobustTermGradient(optiProb, fGrad, dij, term, grads)
            % adds the derivatives grads{e}{k} of the term w.r.t. its
            % inputs to the gradient fGrad.(quantityName){scen}
            for e = 1:numel(term.entries)
                inputs = term.entries(e).inputs;
                for k = 1:numel(inputs)
                    name = inputs(k).quantityName;
                    if ~isfield(fGrad, name)
                        fGrad.(name) = optiProb.BP.getEmptyGradient(dij, name);
                    end
                    scen = inputs(k).scenario;
                    voxels = inputs(k).voxels;
                    fGrad.(name){scen}(voxels) = fGrad.(name){scen}(voxels) + grads{e}{k};
                end
            end
        end

        function [val, grad] = logSumExp(optiProb, fVals)
            % stable log-sum-exp approximation of the maximum, see
            % matRad_RobustnessOperator.smoothMax
            [val, grad] = matRad_RobustnessOperator.smoothMax(fVals, 'logsumexp', optiProb.p);
        end

        function [val, grad] = pNorm(optiProb, fVals, ~)
            % normalized p-norm approximation of the maximum with the
            % exponent p, see matRad_RobustnessOperator.smoothMax. The third
            % argument (number of values) is ignored, numel(fVals) is used.
            [val, grad] = matRad_RobustnessOperator.smoothMax(fVals, 'pnorm', optiProb.p);
        end

    end
end
