classdef matRad_BackProjection < handle
% matRad_BackProjection manages the optimization quantities found in the
% cst and the scenarios used during optimization
%
% prepareCst resolves the quantity and the prescription of every dose
% objective / constraint once, before the optimization:
%   - without quantity (automatic) the dose parameters are a dose
%     prescription for the whole treatment. They are divided by the number of
%     fractions and then converted to defaultQuantity with the alphaX / betaX
%     of the structure
%   - with an explicit quantity the dose parameters are values of that
%     quantity for the whole treatment. They are not converted and divided
%     by numOfFractions^p, with the fractionExponent p of the quantity
% The optimization problem evaluates the prepared functions as they are.
%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Copyright 2019-2026 the matRad development team.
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
        quantities = struct()           % quantityName -> instance, including subquantities
        optimizationQuantities = {}     % quantityNames used by objectives
        constraintQuantities = {}       % quantityNames used by constraints
        d                               % d.(quantityName){scen}
        wGrad                           % objective gradient wrt w, summed over scenarios
    end

    properties
        defaultQuantity = 'physicalDose' % used for objectives / constraints without quantity
        scenarios    = 1        %Scenario indices to evaluate (used for 4D & robust/stochastic optimization)
        scenarioProb = 1        %Probability associated with scenario (for stochastic optimization)
        nominalCtScenarios = 1; %nominal ct scenario (no shift, no range error) indices to evaluate (used for 4D & robust/stochastic optimization, when at least one cst structure does not have robustness)
    end

    methods
        function obj = matRad_BackProjection()
            obj.d = struct();
            obj.wGrad = [];
        end

        function [cst, prescriptions] = prepareCst(this, cst, numOfFractions)
            % Returns a copy of the cst for the optimization of a single
            % fraction: objectives / constraints are promoted to objects
            % (accepting the legacy struct formats) and the dose related
            % ones get their quantity and their dose parameters resolved,
            % see the class description. Functions that were already
            % prepared are not changed, the input cst is not modified.
            %
            % call:
            %   cst = prepareCst(cst, numOfFractions)
            %   [cst, prescriptions] = prepareCst(cst, numOfFractions)
            %
            % output:
            %   cst:            cst with resolved objectives / constraints
            %   prescriptions:  struct array with one element per dose
            %                   objective / constraint with the fields
            %                   cstIndex, functionIndex (cst{cstIndex,6}{functionIndex}),
            %                   quantity, isAutomatic, values (resolved dose
            %                   parameters) and dosePerFraction (dose
            %                   prescription per fraction of automatic
            %                   functions before the conversion to the
            %                   quantity, empty otherwise)

            % promotion to objects, without rescaling
            cst = matRad_fractionateCstFunctions(cst, 1);

            prescriptions = struct('cstIndex', {}, 'functionIndex', {}, 'quantity', {}, 'isAutomatic', {}, ...
                                   'values', {}, 'dosePerFraction', {});
            for i = 1:size(cst, 1)
                for j = 1:numel(cst{i, 6})
                    if isa(cst{i, 6}{j}, 'matRad_DoseOptimizationFunction')
                        [cst{i, 6}{j}, prescription] = this.resolvePrescription(cst{i, 6}{j}, cst{i, 5}, numOfFractions);
                        prescription.cstIndex = i;
                        prescription.functionIndex = j;
                        prescriptions(end + 1) = orderfields(prescription, prescriptions); %#ok<AGROW>
                    end
                end
            end
        end

        function instantiateQuantities(this, cst)
            this.quantities = struct();
            optNames = {};
            constrNames = {};
            for i = 1:size(cst, 1)
                for j = 1:numel(cst{i, 6})
                    optiFunc = cst{i, 6}{j};
                    if isa(optiFunc, 'DoseObjectives.matRad_DoseObjective')
                        optNames{end + 1} = this.getEvaluatedQuantityName(optiFunc);
                        if strcmp(optiFunc.robustness, 'PROB')
                            optNames{end + 1} = 'doseVariance';
                        end
                    elseif isa(optiFunc, 'DoseConstraints.matRad_DoseConstraint')
                        constrNames{end + 1} = this.getEvaluatedQuantityName(optiFunc);
                    end
                end
            end
            this.optimizationQuantities = unique(optNames);
            this.constraintQuantities = unique(constrNames);

            cellfun(@(name) this.addQuantity(name), [this.optimizationQuantities this.constraintQuantities], 'UniformOutput', false);
        end

        function quantity = addQuantity(this, quantityName)
            % Instantiates a quantity and its required subquantities
            if ~isfield(this.quantities, quantityName)
                quantity = matRad_OptimizationQuantity.create(quantityName);
                if ~isa(quantity, 'matRad_DistributionQuantity') && ~isa(quantity, 'matRad_ScalarQuantity')
                    matRad_cfg = MatRad_Config.instance();
                    matRad_cfg.dispError('Only distribution and scalar quantities are supported, ''%s'' is not!', quantityName);
                end
                for sub = quantity.requiredSubquantities
                    quantity.subQuantities.(sub{1}) = this.addQuantity(sub{1});
                end
                this.quantities.(quantityName) = quantity;
            end
            quantity = this.quantities.(quantityName);
        end

        function quantityName = getQuantityName(this, optiFunc)
            % quantity requested by the objective / constraint
            quantityName = optiFunc.quantity;
            if isempty(quantityName)
                quantityName = this.defaultQuantity;
            end
        end

        function quantityName = getEvaluatedQuantityName(this, optiFunc)
            % quantity the objective / constraint is evaluated on. PROB
            % robustness uses the expected value of the requested quantity,
            % which is only available for the physical dose.
            quantityName = this.getQuantityName(optiFunc);
            if strcmp(optiFunc.robustness, 'PROB')
                if ~strcmp(quantityName, 'physicalDose')
                    matRad_cfg = MatRad_Config.instance();
                    matRad_cfg.dispError('PROB robustness is only supported for the quantity ''physicalDose'', not ''%s''!', quantityName);
                end
                quantityName = 'expectedDose';
            elseif ~strcmp(optiFunc.robustness, 'none') && this.addQuantity(quantityName).isEvaluatedPerCtScenario()
                % only available on the nominal scenario of each CT scenario
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The quantity ''%s'' cannot be used with robustness ''%s''!', quantityName, optiFunc.robustness);
            end
        end

        function quantity = getQuantity(this, quantityNameOrOptiFunc)
            if ischar(quantityNameOrOptiFunc)
                quantityName = quantityNameOrOptiFunc;
            else
                quantityName = this.getEvaluatedQuantityName(quantityNameOrOptiFunc);
            end
            quantity = this.addQuantity(quantityName);
        end

        function dij = prepareDij(this, dij, cst, pln)
            % pln (optional) provides the scenario model for probabilistic quantities
            if nargin < 4
                pln = [];
            end
            for name = fieldnames(this.quantities)'
                dij = this.quantities.(name{1}).prepareDij(dij, cst, pln);
            end
        end

        function grad = getEmptyGradient(this, dij, quantityName)
            % zero gradient wrt quantityName for all used scenarios
            quantity = this.getQuantity(quantityName);
            grad = cell(size(dij.physicalDose));
            grad(this.getEvaluationScenarios(quantity, dij)) = {zeros(quantity.getResultSize(dij), 1)};
        end

        function scens = getEvaluationScenarios(this, quantity, dij)
            % scenarios a quantity is evaluated on: all used scenarios, or
            % only the nominal scenario of each used CT scenario for
            % quantities accumulated over the error scenarios (expectedDose,
            % doseVariance). If such a quantity is accumulated over all CT
            % scenarios in dij (pln.propOpt.prob4D = 'all'), only the first
            % of them is used.
            % call: scens = getEvaluationScenarios(quantity[, dij])
            if ischar(quantity)
                quantity = this.getQuantity(quantity);
            end
            if quantity.isEvaluatedPerCtScenario()
                scens = this.scenarios(this.nominalCtScenarios);
                if nargin > 2 && ~isempty(scens) && quantity.isAccumulatedOverCtScenarios(dij)
                    scens = scens(1);
                end
            else
                scens = this.scenarios;
            end
        end

        function [scens, voxels] = getProbabilisticEvaluation(this, dij, structureVoxels)
            % scenarios on which PROB objectives evaluate expectedDose and
            % doseVariance, and the structure voxels for each of them: the
            % contour on the CT scenario, or the union of the contours on all
            % CT scenarios if the quantities are accumulated over them
            % call: [scens, voxels] = getProbabilisticEvaluation(dij, cst{i,4})
            scens = this.getEvaluationScenarios('expectedDose', dij);
            if this.getQuantity('expectedDose').isAccumulatedOverCtScenarios(dij)
                voxels = {unique(vertcat(structureVoxels{:}))};
            else
                [ctScens, ~] = ind2sub(size(dij.physicalDose), scens);
                voxels = reshape(structureVoxels(ctScens), 1, []);
            end
        end

        function obj = compute(obj, dij, w)
            obj.d = struct();
            for name = obj.getUsedQuantityNames()
                quantity = obj.getQuantity(name{1});
                dQuantity = cell(size(dij.physicalDose));
                for scen = obj.getEvaluationScenarios(quantity, dij)
                    dQuantity{scen} = quantity.getResult(dij, w, scen);
                end
                obj.d.(name{1}) = dQuantity;
            end
        end

        function obj = computeGradient(obj, dij, fGrad, w)
            % fGrad.(quantityName){scen}: objective gradient wrt the quantity
            obj.wGrad = zeros(dij.totalNumOfBixels, 1);
            for name = fieldnames(fGrad)'
                quantity = obj.getQuantity(name{1});
                for scen = obj.getEvaluationScenarios(quantity, dij)
                    if scen <= numel(fGrad.(name{1})) && ~isempty(fGrad.(name{1}){scen})
                        obj.wGrad = obj.wGrad + quantity.projectGradient(dij, fGrad.(name{1}){scen}, w, scen);
                    end
                end
            end
        end

        function d = GetResult(obj)
            d = obj.d;
        end

        function wGrad = GetGradient(obj)
            wGrad = obj.wGrad;
        end

        % Deprecated single-scenario interface, evaluates defaultQuantity
        function d = computeSingleScenario(obj, dij, scen, w)
            d = obj.getQuantity(obj.defaultQuantity).computeQuantity(dij, w, scen);
        end

        function wGrad = projectSingleScenarioGradient(obj, dij, doseGrad, scen, w)
            wGrad = obj.getQuantity(obj.defaultQuantity).projectGradient(dij, doseGrad{scen}, w, scen);
        end
    end

    methods (Access = protected)
        function [optiFunc, prescription] = resolvePrescription(this, optiFunc, tissue, numOfFractions)
            % resolves quantity and dose parameters of one dose objective /
            % constraint of a structure with the tissue parameters cst{i,5}
            prescription = struct('cstIndex', [], 'functionIndex', [], 'quantity', '', 'isAutomatic', false, ...
                                  'values', [], 'dosePerFraction', []);

            % PROB functions follow the rules of the quantity they request
            % (physicalDose), not of expectedDose they are evaluated on
            quantityName = this.getQuantityName(optiFunc);

            if ~optiFunc.isPrescriptionResolved
                quantity = this.addQuantity(quantityName);
                if isempty(optiFunc.quantity)
                    % dose prescription: fractionate, then convert
                    prescription.isAutomatic = true;
                    prescription.dosePerFraction = optiFunc.getDoseParameters() / numOfFractions;
                    optiFunc = optiFunc.setDoseParameters(prescription.dosePerFraction);
                    optiFunc = quantity.setBiologicalDosePrescriptions(optiFunc, matRad_getFieldOrDefault(tissue, 'alphaX', []), ...
                                                                       matRad_getFieldOrDefault(tissue, 'betaX', []));
                else
                    % literal value of the quantity
                    optiFunc = quantity.fractionatePrescription(optiFunc, numOfFractions);
                end
                optiFunc.quantity = quantityName;
                optiFunc.isPrescriptionResolved = true;
            end

            prescription.quantity = quantityName;
            prescription.values = optiFunc.getDoseParameters();
        end

        function names = getUsedQuantityNames(obj)
            % quantities used in the cst, defaultQuantity if none were instantiated
            names = unique([obj.optimizationQuantities obj.constraintQuantities]);
            if isempty(names)
                names = {obj.defaultQuantity};
            end
        end

        function warnDeprecatedProjection(obj)
            matRad_cfg = MatRad_Config.instance();
            matRad_cfg.dispDeprecationWarning('%s is deprecated. Use matRad_BackProjection with defaultQuantity ''%s'' or set the quantity of the objectives.', class(obj), obj.defaultQuantity);
        end
    end

    methods (Static)
        % Deprecated, use the setBiologicalDosePrescriptions of the quantity
        function optiFunc = setBiologicalDosePrescriptions(optiFunc, ~, ~)
        end
    end
end
