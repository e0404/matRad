classdef matRad_BackProjection < handle
% matRad_BackProjection manages the optimization quantities found in the
% cst and the scenarios used during optimization
%
% prepareCst resolves the quantity and the prescription of every dose
% objective / constraint once, before the optimization:
%
%   - without quantity (automatic) the dose parameters are a dose
%     prescription for the whole treatment. They are divided by the number of
%     fractions and then converted to defaultQuantity with the alphaX / betaX
%     of the structure
%   - with an explicit quantity the dose parameters are values of that
%     quantity for the whole treatment. They are not converted and divided
%     by numOfFractions^p, with the fractionExponent p of the quantity
%
% The optimization problem evaluates the prepared functions as they are.
%
% instantiateQuantities(cst, dij) creates one shared instance of every
% quantity used in the cst and of the subquantities they need for the given
% dij (matRad_OptimizationQuantity.getRequiredSubquantities). Without dij all
% possible subquantities are instantiated. Deprecated quantity names
% ('constantRBExDose') are accepted wherever a quantity name is and replaced
% by their successor with a deprecation warning.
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

    properties (SetAccess = protected)
        rootQuantities = {}             % quantityNames requested directly (not only as subquantity)
        quantityProperties = struct()   % quantityName -> struct of property values assigned to the instance, see setQuantityProperties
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

        function set.defaultQuantity(this, quantityName)
            this.defaultQuantity = this.resolveQuantityName(quantityName);
        end

        function quantityName = resolveQuantityName(this, quantityName)
            % replaces a deprecated quantity name by its successor (with a
            % deprecation warning) and configures the successor to reproduce
            % it, see matRad_OptimizationQuantity.resolveQuantityName
            [quantityName, properties] = matRad_OptimizationQuantity.resolveQuantityName(quantityName);
            if ~isempty(fieldnames(properties))
                this.setQuantityProperties(quantityName, properties);
            end
        end

        function setQuantityProperties(this, quantityName, properties)
            % property values assigned to the instance of a quantity, now if
            % it exists and whenever it is instantiated. Set them before
            % instantiateQuantities if they change the required subquantities.
            % call: setQuantityProperties('RBExDose', struct('calculationPath', 'constantRBE'))
            if ~isfield(this.quantityProperties, quantityName)
                this.quantityProperties.(quantityName) = struct();
            end
            for name = fieldnames(properties)'
                this.quantityProperties.(quantityName).(name{1}) = properties.(name{1});
            end
            if isfield(this.quantities, quantityName)
                this.assignQuantityProperties(this.quantities.(quantityName));
            end
        end

        function setBiologicalModel(this, bioModel)
            % configures the quantities for the biological model of the plan:
            % with a constant RBE model, RBExDose is RBE .* physicalDose also
            % if the dij holds the dose influence of an LQ model, for
            % objectives / constraints with and without explicit quantity
            % call: setBiologicalModel(pln.bioModel)
            if isa(bioModel, 'matRad_ConstantRBE')
                this.setQuantityProperties('RBExDose', struct('calculationPath', 'constantRBE'));
            end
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

        function instantiateQuantities(this, cst, dij)
            % instantiates the quantities used by the objectives and
            % constraints in cst, replacing all existing instances. With the
            % dij used for the optimization only the subquantities needed
            % for this dij are instantiated, without it all possible ones.
            % Warns if the cst was not prepared with prepareCst.
            % call:
            %   instantiateQuantities(cst, dij)
            %   instantiateQuantities(cst)
            if nargin < 3
                dij = [];
            end
            optNames = {};
            constrNames = {};
            numOfUnresolved = 0;
            for i = 1:size(cst, 1)
                for j = 1:numel(cst{i, 6})
                    optiFunc = cst{i, 6}{j};
                    numOfUnresolved = numOfUnresolved + (isa(optiFunc, 'matRad_DoseOptimizationFunction') && ~optiFunc.isPrescriptionResolved);
                    if isa(optiFunc, 'DoseObjectives.matRad_DoseObjective')
                        optNames{end + 1} = this.getEvaluatedQuantityName(optiFunc); %#ok<AGROW>
                        if strcmp(optiFunc.robustness, 'PROB')
                            optNames{end + 1} = 'doseVariance'; %#ok<AGROW>
                        end
                    elseif isa(optiFunc, 'DoseConstraints.matRad_DoseConstraint')
                        constrNames{end + 1} = this.getEvaluatedQuantityName(optiFunc); %#ok<AGROW>
                    end
                end
            end
            this.optimizationQuantities = unique(optNames);
            this.constraintQuantities = unique(constrNames);

            if numOfUnresolved > 0
                % the optimization problem evaluates the cst as it is
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispWarning(['%d dose objectives / constraints were not prepared for the optimization: their parameters are used ' ...
                                        'as values of their quantity for a single fraction, without fractionation and conversion of dose ' ...
                                        'prescriptions. Prepare the cst with matRad_BackProjection.prepareCst(cst, numOfFractions).\n'], numOfUnresolved);
            end

            % all names (and deprecated names) of the cst are known: start
            % over with new instances
            this.quantities = struct();
            this.rootQuantities = {};
            cellfun(@(name) this.addQuantity(name, dij), [this.optimizationQuantities this.constraintQuantities], 'UniformOutput', false);
        end

        function quantity = addQuantity(this, quantityName, dij)
            % Returns the instance of a quantity. If it does not exist yet,
            % it is instantiated together with its required subquantities:
            % the ones needed for the dij, or all possible ones without dij.
            % call:
            %   quantity = addQuantity(quantityName)
            %   quantity = addQuantity(quantityName, dij)
            if nargin < 3
                dij = [];
            end
            quantityName = this.resolveQuantityName(quantityName);
            quantity = this.createQuantity(quantityName, dij, {});
            if ~any(strcmp(quantityName, this.rootQuantities))
                this.rootQuantities{end + 1} = quantityName;
            end
        end

        function quantityName = getQuantityName(this, optiFunc)
            % quantity requested by the objective / constraint
            if isempty(optiFunc.quantity)
                quantityName = this.defaultQuantity;
            else
                quantityName = this.resolveQuantityName(optiFunc.quantity);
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
            for name = this.getRequiredQuantityNames(dij)
                dij = this.quantities.(name{1}).prepareDij(dij, cst, pln);
            end
        end

        function names = getRequiredQuantityNames(this, dij)
            % names of the instantiated quantities needed for the given dij:
            % the quantities requested directly and the subquantities they
            % select for this dij
            % call: names = getRequiredQuantityNames(dij)
            names = {};
            candidates = this.rootQuantities;
            while ~isempty(candidates)
                name = candidates{1};
                candidates(1) = [];
                if isfield(this.quantities, name) && ~any(strcmp(name, names))
                    names{end + 1} = name; %#ok<AGROW>
                    candidates = [candidates reshape(this.quantities.(name).getRequiredSubquantities(dij), 1, [])]; %#ok<AGROW>
                end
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

        function quantity = createQuantity(this, quantityName, dij, dependents)
            % instance of a quantity, created with its subquantities if it
            % does not exist. dependents: names of the quantities that are
            % being instantiated and need this one, to detect cycles
            if isfield(this.quantities, quantityName)
                quantity = this.quantities.(quantityName);
                return
            end
            matRad_cfg = MatRad_Config.instance();
            if any(strcmp(quantityName, dependents))
                matRad_cfg.dispError('Cyclic dependency between optimization quantities: %s!', strjoin([dependents {quantityName}], ' -> '));
            end

            quantity = matRad_OptimizationQuantity.create(quantityName);
            if ~isa(quantity, 'matRad_FluenceDependentQuantity')
                % the back projection evaluates the quantities from the dij
                % and the bixel weights (getResult / projectGradient)
                matRad_cfg.dispError(['Only quantities computed from the bixel weights (matRad_FluenceDependentQuantity, e.g. a ' ...
                                      'matRad_DistributionQuantity or matRad_ScalarQuantity) are supported, ''%s'' is not!'], quantityName);
            end
            this.assignQuantityProperties(quantity);

            for sub = reshape(quantity.getRequiredSubquantities(dij), 1, [])
                quantity.subQuantities.(sub{1}) = this.createQuantity(this.resolveQuantityName(sub{1}), dij, [dependents {quantityName}]);
            end
            this.quantities.(quantityName) = quantity;
        end

        function assignQuantityProperties(this, quantity)
            % assigns the property values set with setQuantityProperties
            if isfield(this.quantityProperties, quantity.quantityName)
                properties = this.quantityProperties.(quantity.quantityName);
                for name = fieldnames(properties)'
                    quantity.(name{1}) = properties.(name{1});
                end
            end
        end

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
        function [defaultQuantity, quantityOpt] = getDefaultQuantityFromPln(pln)
            % quantity for objectives / constraints without explicit quantity:
            % pln.propOpt.quantityOpt, or the quantity suggested by the
            % biological model of the plan if it is not set. An unknown
            % quantity is replaced by 'physicalDose' with a warning.
            % call: [defaultQuantity, quantityOpt] = matRad_BackProjection.getDefaultQuantityFromPln(pln)
            %
            % output:
            %   defaultQuantity: value for the property defaultQuantity
            %   quantityOpt:     value for pln.propOpt.quantityOpt
            matRad_cfg = MatRad_Config.instance();

            quantityOpt = '';
            if isfield(pln, 'propOpt') && isfield(pln.propOpt, 'quantityOpt')
                quantityOpt = pln.propOpt.quantityOpt;
            end

            if isempty(quantityOpt)
                bioModel = matRad_getFieldOrDefault(pln, 'bioModel', 'none');
                if ~isa(bioModel, 'matRad_BiologicalModel')
                    bioModel = matRad_BiologicalModel.validate(bioModel, pln.radiationMode);
                end
                quantityOpt = bioModel.defaultReportQuantity;
                matRad_cfg.dispWarning('quantityOpt was not provided, using quantity suggested by biological model: %s', quantityOpt);
            end

            % deprecated quantity names are replaced by the back projection
            defaultQuantity = quantityOpt;
            deprecatedQuantities = {'constantRBExDose'};

            availableQuantities = matRad_OptimizationQuantity.getAvailableQuantities();
            if ~any(strcmp([{availableQuantities.quantityName} deprecatedQuantities], defaultQuantity))
                matRad_cfg.dispWarning('Did not recognize optimization quantity ''%s''! Using physical dose optimization!', defaultQuantity);
                defaultQuantity = 'physicalDose';
            end
        end

        % Deprecated, use the setBiologicalDosePrescriptions of the quantity
        function optiFunc = setBiologicalDosePrescriptions(optiFunc, ~, ~)
        end
    end
end
