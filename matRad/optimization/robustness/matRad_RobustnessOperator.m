classdef (Abstract) matRad_RobustnessOperator < handle
    % matRad_RobustnessOperator Superclass of the robustness operators, which
    % combine the per-scenario values of the optimization quantities into a
    % robust objective or constraint.
    %
    % The robustness setting of a dose objective / constraint (its property
    % robustness, e.g. 'STOCH' or 'COWC') selects the operator with that
    % shortName. The operator owns the chain between the quantity values in
    % the scenarios and the robust objective value, including the derivatives
    % with respect to the quantity values in each scenario, so that the
    % optimization problem (matRad_OptimizationProblem) stays independent of
    % the robustness settings:
    %
    %   - getInputs describes which quantity values the operator reads for one
    %     objective / constraint: struct array with the fields quantityName,
    %     scenario (linear dij scenario index into the result of the quantity,
    %     matRad_BackProjection.GetResult), voxels (indices into that result)
    %     and weight (probability of the scenario, used by operators that
    %     weight the scenarios). By default the quantity the function is
    %     evaluated on, on all scenarios used for optimization, on the contour
    %     of the CT scenario of each scenario.
    %   - evaluate / gradient (to be implemented by the subclasses) compute the robust value of a term and its
    %     derivative with respect to the inputs. A term consists of entries,
    %     one per objective: struct array with the fields optiFunc (the
    %     objective), voiType (cst{i,3}), cstIndex (i), isFirstOfStructure
    %     (true for the first function with this operator in the structure)
    %     and inputs (from getInputs). values{e}{k} is the quantity vector of
    %     input k of entry e, grads{e}{k} the derivative of the term with
    %     respect to it. The penalties of the objectives are applied inside
    %     the operator.
    %   - reduce maps the inputs of a constraint to the single vector the
    %     constraint is evaluated on. Only operators that support constraints
    %     (supportsConstraints) implement it.
    %
    % The constant property scope tells whether one instance acts on one
    % objective ('objective') or on the sum of all objectives with this
    % robustness ('composite', e.g. the composite worst case), aliases lists
    % further accepted names (the names used in pyRadPlan). The properties
    % useMaxApprox and p configure the smooth approximation of the maximum
    % used by the worst case operators (see smoothMax), the optimization
    % problem sets them from its own properties before using an operator.
    %
    % Operators are found automatically (getAvailableOperators): a new
    % operator is a subclass with the constant properties shortName, aliases
    % and scope that implements evaluate and gradient. To be selectable in an
    % objective / constraint, its shortName must also be listed in the
    % availableRobustness of the objective / constraint classes.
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
        shortName   % robustness setting of the objectives / constraints, e.g. 'STOCH'
        aliases     % cell array of further accepted names (the pyRadPlan names)
        scope       % 'objective': acts on one function, 'composite': one term for all functions with this robustness
    end

    properties
        useMaxApprox = 'logsumexp'  % smooth maximum of the worst case operators: 'logsumexp', 'pnorm' or 'none' (exact maximum)
        p = 30                      % exponent of the 'pnorm' approximation
    end

    methods

        function inputs = getInputs(this, backProjection, dij, cst, cstIndex, optiFunc)
            % quantity values the operator reads for the objective /
            % constraint optiFunc of structure cstIndex: the evaluated
            % quantity of the function on the scenarios selected by the
            % operator (all used scenarios by default), each on the contour
            % of its CT scenario
            % call: inputs = getInputs(backProjection, dij, cst, cstIndex, optiFunc)
            %
            % output:
            %   inputs: struct array with the fields quantityName, scenario,
            %           voxels and weight, see the class description
            quantityName = backProjection.getEvaluatedQuantityName(optiFunc);
            positions = this.selectScenarios(backProjection);
            scenarios = reshape(backProjection.scenarios(positions), 1, []);
            weights = reshape(backProjection.scenarioProb(positions), 1, []);
            ctScenarios = matRad_RobustnessOperator.getCtScenarios(dij, scenarios);
            inputs = struct('quantityName', quantityName, 'scenario', num2cell(scenarios), ...
                            'voxels', reshape(cst{cstIndex, 4}(ctScenarios), 1, []), 'weight', num2cell(weights));
        end

        function [dReduced, selectors] = reduce(this, entry, values) %#ok<STOUT,INUSD>
            % vector a constraint is evaluated on, reduced from the values
            % of its inputs. selectors{k} is a scalar or a vector of the size
            % of values{k}: the derivative of the reduced vector with
            % respect to input k is selectors{k} .* (derivative with respect
            % to the reduced vector)
            % call: [dReduced, selectors] = reduce(entry, values)
            matRad_cfg = MatRad_Config.instance();
            matRad_cfg.dispError('Robustness setting ''%s'' is not supported for constraints!', this.shortName);
        end

        function tf = supportsConstraints(~)
            % true if the operator implements reduce and can be used with
            % constraints
            tf = false;
        end

    end

    % These should be abstract methods, but Octave cannot parse abstract
    % method declarations
    methods % (Abstract)

        function f = evaluate(this, entries, values) %#ok<STOUT,INUSD>
            % robust value of the term with the given entries and input
            % values, the penalties of the objectives included
            % call: f = evaluate(entries, values)
            matRad_cfg = MatRad_Config.instance();
            matRad_cfg.dispError('The robustness operator %s needs to implement evaluate!', class(this));
        end

        function grads = gradient(this, entries, values) %#ok<STOUT,INUSD>
            % derivatives grads{e}{k} of the term w.r.t. the input values
            % values{e}{k}
            % call: grads = gradient(entries, values)
            matRad_cfg = MatRad_Config.instance();
            matRad_cfg.dispError('The robustness operator %s needs to implement gradient!', class(this));
        end

    end

    methods (Access = protected)

        function positions = selectScenarios(~, backProjection)
            % positions within backProjection.scenarios of the scenarios the
            % operator evaluates. All used scenarios by default.
            positions = 1:numel(backProjection.scenarios);
        end

        function [val, grad] = maxApprox(this, fVals)
            % (smooth) maximum of fVals with the configured approximation
            [val, grad] = matRad_RobustnessOperator.smoothMax(fVals, this.useMaxApprox, this.p);
        end

        function fVals = penalizedValues(~, optiFunc, values)
            % penalty * objective value of the objective optiFunc for each
            % of the vectors in the cell array values (column vector)
            fVals = zeros(numel(values), 1);
            for k = 1:numel(values)
                fVals(k) = optiFunc.penalty * optiFunc.computeDoseObjectiveFunction(values{k});
            end
        end

        function grads = penalizedGradients(~, optiFunc, values, factors)
            % factors(k) * penalty * objective gradient of the objective
            % optiFunc for each of the vectors in the cell array values.
            % Without factors, all factors are 1.
            grads = cell(size(values));
            for k = 1:numel(values)
                grads{k} = optiFunc.penalty * optiFunc.computeDoseObjectiveGradient(values{k});
                if nargin > 3
                    grads{k} = factors(k) * grads{k};
                end
            end
        end

    end

    methods (Static)

        function classList = getAvailableOperators()
            % struct array of the available operators with the fields
            % shortName, aliases, scope, className and handle (constructor)
            % call: classList = matRad_RobustnessOperator.getAvailableOperators()
            matRad_cfg = MatRad_Config.instance();

            folders = [{fileparts(mfilename('fullpath'))} matRad_cfg.userfolders];

            persistent metaOperators lastFolders

            if ~matRad_cfg.isOctave && ~isempty(metaOperators) && ~all(cellfun(@isvalid, metaOperators))
                metaOperators = [];
            end

            if isempty(metaOperators) || ~isequal(lastFolders, folders)
                lastFolders = folders;
                metaOperators = matRad_findSubclasses(meta.class.fromName(mfilename('class')), 'folders', folders, 'includeSubfolders', true);
            end

            classList = matRad_identifyClassesByConstantProperties(metaOperators, 'shortName', 'defaults', {'none'}, ...
                                                                   'additionalPropertyNames', {'aliases', 'scope'});
        end

        function [shortName, isKnown] = resolveName(name)
            % shortName of the operator with the given shortName or alias.
            % Exact matches are preferred, otherwise the case is ignored. An
            % unknown name is an error, unless isKnown is requested.
            % call:
            %   shortName = matRad_RobustnessOperator.resolveName(name)
            %   [shortName, isKnown] = matRad_RobustnessOperator.resolveName(name)
            classList = matRad_RobustnessOperator.getAvailableOperators();
            shortName = '';
            if ischar(name)
                names = {classList.shortName};
                owners = 1:numel(classList);
                for i = 1:numel(classList)
                    names = [names reshape(classList(i).aliases, 1, [])]; %#ok<AGROW>
                    owners = [owners i * ones(1, numel(classList(i).aliases))]; %#ok<AGROW>
                end
                ix = find(strcmp(names, name), 1);
                if isempty(ix)
                    ix = find(strcmpi(names, strtrim(name)), 1);
                end
                if ~isempty(ix)
                    shortName = classList(owners(ix)).shortName;
                end
            end
            isKnown = ~isempty(shortName);
            if ~isKnown && nargout < 2
                matRad_cfg = MatRad_Config.instance();
                if ischar(name)
                    nameStr = name;
                else
                    nameStr = ['<' class(name) '>'];
                end
                matRad_cfg.dispError('Unknown robustness setting ''%s''! Available: %s', nameStr, strjoin({classList.shortName}, ', '));
            end
        end

        function operator = create(name)
            % instance of the operator with the given shortName or alias
            % call: operator = matRad_RobustnessOperator.create(name)
            shortName = matRad_RobustnessOperator.resolveName(name);
            classList = matRad_RobustnessOperator.getAvailableOperators();
            operator = classList(strcmp({classList.shortName}, shortName)).handle();
        end

        function [val, grad] = smoothMax(fVals, method, p)
            % (smooth) maximum of the values fVals and its gradient w.r.t.
            % fVals (same shape as fVals)
            %
            % call: [val, grad] = matRad_RobustnessOperator.smoothMax(fVals, method, p)
            %
            % input:
            %   fVals:  vector of values, e.g. objective values per scenario
            %   method: 'logsumexp': stable log-sum-exp [1]
            %           f_max + log(1 + sum_{s ~= max} exp(f_s - f_max))
            %           'pnorm': normalized p-norm [2]
            %           f_max (1/n)^(1/p) ||f / f_max||_p, the exact maximum
            %           if f_max <= 0
            %           'none': exact maximum, gradient 1 at the first maximum
            %           Unknown methods use the exact maximum with a warning.
            %   p:      exponent of the 'pnorm' approximation (default 30)
            %
            % References
            %   [1] https://doi.org/10.1093/imanum/draa038
            %   [2] https://doi.org/10.1002/mp.14148
            if nargin < 3
                p = 30;
            end
            [fMax, ixMax] = max(fVals(:));

            switch method
                case 'logsumexp'
                    tmp = exp(fVals - fMax);
                    isOther = true(size(fVals));
                    isOther(ixMax) = false;
                    expSum = sum(tmp(isOther));
                    val = fMax + log1p(expSum); % log1p(x) = accurate log(1+x)
                    grad = tmp ./ (1 + expSum);
                    return
                case 'pnorm'
                    if fMax > 0
                        n = numel(fVals);
                        tmp = fVals ./ fMax;
                        pNormVal = sum(tmp(:).^p)^(1 / p);
                        fac = (1 / n)^(1 / p);
                        val = fMax * fac * pNormVal;
                        grad = fac * (tmp ./ pNormVal).^(p - 1);
                        return
                    end
                case 'none'
                otherwise
                    matRad_cfg = MatRad_Config.instance();
                    matRad_cfg.dispWarning('Unknown maximum approximation ''%s'' desired. Using ''none'' instead.', method);
            end
            val = fMax;
            grad = zeros(size(fVals));
            grad(ixMax) = 1;
        end

        function ctScenarios = getCtScenarios(dij, scenarios)
            % CT scenario of each of the linear dij scenario indices
            % call: ctScenarios = matRad_RobustnessOperator.getCtScenarios(dij, scenarios)
            [ctScenarios, ~] = ind2sub(size(dij.physicalDose), scenarios);
        end

    end
end
