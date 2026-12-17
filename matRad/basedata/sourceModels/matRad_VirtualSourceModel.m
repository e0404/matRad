classdef (Abstract) matRad_VirtualSourceModel < handle
    % matRad_VirtualSourceModel: abstract base class of virtual source models
    %
    % A virtual source model describes the particles that leave the
    % treatment head of a machine: the geometry of its sources (e.g. a
    % Gaussian focal spot in the target plane), their fluence and the
    % spectra of their particles. Dose engines that transport particles
    % themselves (collapsed cone, Monte Carlo) take the beam from a source
    % model instead of from data fitted for one engine.
    %
    % Machine data layout:
    %
    % - machine.data.spectra.<id>: the spectra of the machine, stored once
    %   as spectrum structs (see matRad_FluenceSpectrum, e.g. total,
    %   primary, extraFocal, electronContamination); each states its
    %   particle and the beam component it holds
    % - machine.data.sourceModels.<type>: one struct per model type (the
    %   shortName of a subclass, e.g. tacke) with the parameters of the
    %   model. Spectra are referenced by their id. A field type, if
    %   present, must equal the field name.
    %
    % Dose engines list the model types they can use in the constant
    % supportedSourceModels, in the order of their preference, and take
    % the model from pln.propDoseCalc.sourceModel (see select): empty
    % selects the first supported model of the machine. A model type the
    % machine does not contain is inferred from the remaining machine data
    % where the subclass supports this (e.g. the Tacke model from
    % primaryFluence, penumbraFWHMatIso and the spectrum), with a message.
    %
    % Models are converted with create (struct or object) and struct (back
    % to a plain struct). The stored parameters are the public properties
    % of a subclass (assigned with matRad_assignPropertiesFromStruct).
    % bindToMachine resolves the spectrum ids of a model and completes
    % missing parameters from the machine.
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

    properties (Constant, Abstract)
        shortName % identifier of the model type, the field name in machine.data.sourceModels
        name % user readable name
        possibleRadiationModes % radiation modes the model can describe
    end

    properties
        provenance = '' % where the parameters come from (data, fit, conditions)
    end

    properties (SetAccess = protected)
        inferredProperties = {} % names of the parameters that were inferred from other machine data by bindToMachine
        isBound = false % true once bindToMachine resolved the references of the model
    end

    % Octave cannot parse abstract method declarations outside of @-folders,
    % so the abstract methods are implemented here and throw an error
    methods (Access = protected) % (Abstract)

        function msg = completeFromMachine(this, machine) %#ok<STOUT,INUSD>
            % Resolves the references of the model (e.g. spectrum ids) and
            % fills missing parameters from the machine data; returns a
            % message on what was inferred
            throw(MException('MATLAB:class:AbstractMember', 'completeFromMachine of %s needs to be implemented.', class(this)));
        end

    end

    methods

        function set.provenance(this, value)
            if ~ischar(value)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The provenance of a source model must be a char array.');
            end
            this.provenance = value;
        end

        function msg = bindToMachine(this, machine)
            % Resolves the references of the model in the machine data and
            % completes missing parameters from it
            %
            % call:
            %   msg = this.bindToMachine(machine)
            %
            % input:
            %   machine:    matRad machine struct
            %
            % output:
            %   msg:        message on the inferred parameters and the
            %               spectra used, empty if there is nothing to note
            matRad_cfg = MatRad_Config.instance();
            radiationMode = '';
            if isstruct(machine) && isfield(machine, 'meta') && isfield(machine.meta, 'radiationMode')
                radiationMode = machine.meta.radiationMode;
            end
            if ~any(strcmp(radiationMode, cellstr(this.possibleRadiationModes)))
                matRad_cfg.dispError('The %s describes %s machines, not ''%s''.', this.name, strjoin(cellstr(this.possibleRadiationModes), ', '), ...
                                     radiationMode);
            end
            msg = this.completeFromMachine(machine);
            this.isBound = true;
        end

        function s = struct(this)
            % Converts the model to a plain struct with the field type and
            % its parameters, e.g. for machine.data.sourceModels.<type>
            s = struct('type', this.shortName);
            names = properties(this);
            names = names(~ismember(names, matRad_VirtualSourceModel.nonParameterProperties()));
            for i = 1:numel(names)
                s.(names{i}) = this.(names{i});
            end
        end

    end

    methods (Access = protected)

        function assignParameters(this, parameters)
            % Assigns the fields of a parameter struct to the properties of
            % the same name; the field type is ignored. Unknown fields give
            % a warning, invalid values an error
            matRad_cfg = MatRad_Config.instance();
            if ~isstruct(parameters) || ~isscalar(parameters)
                matRad_cfg.dispError('The parameters of the %s must be given as struct.', this.name);
            end
            if isfield(parameters, 'type')
                parameters = rmfield(parameters, 'type');
            end
            reserved = intersect(fieldnames(parameters), matRad_VirtualSourceModel.nonParameterProperties());
            if ~isempty(reserved)
                parameters = rmfield(parameters, reserved);
            end
            % struct parameters replace non-struct defaults (e.g. empty)
            % instead of being merged into them
            names = intersect(fieldnames(parameters), properties(this));
            for i = 1:numel(names)
                if isstruct(parameters.(names{i})) && ~isstruct(this.(names{i}))
                    this.(names{i}) = struct();
                end
            end
            matRad_assignPropertiesFromStruct(this, parameters, 'throwOnError', true);
        end

    end

    methods (Static)

        function model = create(input, machine)
            % Creates a source model object
            %
            % call:
            %   model = matRad_VirtualSourceModel.create(input)
            %   model = matRad_VirtualSourceModel.create(input, machine)
            %
            % input:
            %   input:      source model object (returned as is) or struct
            %               with a field type naming the model class by its
            %               shortName and its parameters
            %   machine:    (optional) machine the model is bound to (see
            %               bindToMachine)
            matRad_cfg = MatRad_Config.instance();
            if isa(input, 'matRad_VirtualSourceModel')
                model = input;
            elseif isstruct(input) && isscalar(input) && isfield(input, 'type') && ischar(input.type)
                classList = matRad_VirtualSourceModel.getAvailableModels();
                ix = find(strcmp({classList.shortName}, input.type), 1);
                if isempty(ix)
                    matRad_cfg.dispError('Unknown source model type ''%s''. Available: %s.', input.type, strjoin({classList.shortName}, ', '));
                end
                model = classList(ix).handle(input);
            else
                matRad_cfg.dispError('A source model must be given as source model object or as struct with a field type.');
            end
            if nargin > 1
                model.bindToMachine(machine);
            end
        end

        function [model, msg] = fromMachine(machine, type)
            % Returns the source model of a type stored in the machine,
            % bound to the machine. If the machine contains no such model,
            % it is inferred from the other machine data where the model
            % type allows it (msg names the inferred parameters).
            %
            % call:
            %   [model, msg] = matRad_VirtualSourceModel.fromMachine(machine, type)
            matRad_cfg = MatRad_Config.instance();
            parameters = struct();
            if ismember(type, matRad_VirtualSourceModel.machineModelTypes(machine))
                parameters = machine.data.sourceModels.(type);
                if ~isstruct(parameters) || ~isscalar(parameters)
                    matRad_cfg.dispError('machine.data.sourceModels.%s must be a struct.', type);
                end
                if isfield(parameters, 'type') && ~strcmp(parameters.type, type)
                    matRad_cfg.dispError('machine.data.sourceModels.%s holds a source model of type ''%s''.', type, parameters.type);
                end
            end
            parameters.type = type;
            model = matRad_VirtualSourceModel.create(parameters);
            msg = model.bindToMachine(machine);
        end

        function [model, msg] = select(machine, requested, supported, engineName)
            % Selects the source model for a dose engine
            %
            % call:
            %   [model, msg] = matRad_VirtualSourceModel.select(machine, requested, supported)
            %   [model, msg] = matRad_VirtualSourceModel.select(machine, requested, supported, engineName)
            %
            % input:
            %   machine:    matRad machine struct
            %   requested:  pln.propDoseCalc.sourceModel: empty (the first
            %               model type of supported that the machine
            %               contains, else the first one that can be
            %               inferred), a model type (shortName), a model
            %               struct with a field type or a model object
            %   supported:  cell array of the model types the engine can
            %               use, in the order of preference
            %   engineName: (optional) name of the engine for messages
            %
            % output:
            %   model:      source model object bound to the machine
            %   msg:        message on the model used and inferred
            %               parameters
            matRad_cfg = MatRad_Config.instance();
            if nargin < 4
                engineName = 'dose engine';
            end
            if isempty(supported)
                matRad_cfg.dispError('The %s uses no virtual source model.', engineName);
            end
            if isempty(requested)
                stored = supported(ismember(supported, matRad_VirtualSourceModel.machineModelTypes(machine)));
                candidates = [stored supported(~ismember(supported, stored))];
                errors = {};
                for i = 1:numel(candidates)
                    try
                        [model, msg] = matRad_VirtualSourceModel.fromMachine(machine, candidates{i});
                        return
                    catch err
                        errors{end + 1} = sprintf('%s: %s', candidates{i}, err.message); %#ok<AGROW>
                    end
                end
                matRad_cfg.dispError('No virtual source model of the %s (%s) available for the machine. %s', engineName, ...
                                     strjoin(supported, ', '), strjoin(errors, ' '));
            end
            if ischar(requested)
                type = requested;
            elseif isstruct(requested) && isscalar(requested) && isfield(requested, 'type')
                type = requested.type;
            elseif isa(requested, 'matRad_VirtualSourceModel')
                type = requested.shortName;
            else
                matRad_cfg.dispError('pln.propDoseCalc.sourceModel must be a source model type, struct or object.');
            end
            if ~ischar(type) || ~any(strcmp(type, supported))
                matRad_cfg.dispError('The %s supports the virtual source models %s, not ''%s''.', engineName, strjoin(supported, ', '), ...
                                     matRad_VirtualSourceModel.typeName(type));
            end
            if ischar(requested)
                [model, msg] = matRad_VirtualSourceModel.fromMachine(machine, type);
            else
                model = matRad_VirtualSourceModel.create(requested);
                msg = model.bindToMachine(machine);
            end
        end

        function types = machineModelTypes(machine)
            % Names of the source models stored in machine.data.sourceModels
            types = {};
            if isstruct(machine) && isfield(machine, 'data') && isstruct(machine.data) && isscalar(machine.data) && ...
                    isfield(machine.data, 'sourceModels') && isstruct(machine.data.sourceModels)
                types = fieldnames(machine.data.sourceModels)';
            end
        end

        function classList = getAvailableModels()
            % Lists the available source model classes (shortName, name,
            % className, handle)
            persistent cachedClassList
            if isempty(cachedClassList)
                metaClasses = matRad_findSubclasses('matRad_VirtualSourceModel', 'folders', {fileparts(mfilename('fullpath'))}, ...
                                                    'includeAbstract', false);
                cachedClassList = matRad_identifyClassesByConstantProperties(metaClasses, 'shortName', 'additionalPropertyNames', {'name'});
            end
            classList = cachedClassList;
        end

        function value = checkDistance(value, propertyName, allowEmpty)
            % Returns value as double if it is a positive finite scalar
            % (or empty, if allowed), else raises an error naming the
            % property
            if allowEmpty && isempty(value)
                value = [];
                return
            end
            if ~(isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value) && value > 0)
                matRad_cfg = MatRad_Config.instance();
                matRad_cfg.dispError('The source model parameter %s must be a positive distance [mm].', propertyName);
            end
            value = double(value);
        end

    end

    methods (Static, Access = protected)

        function names = nonParameterProperties()
            % Properties that are not stored parameters of a model
            names = {'shortName', 'name', 'possibleRadiationModes', 'inferredProperties', 'isBound', 'spectrumModel', ...
                     'spectrumMessage', 'electronSpectrumModel', 'electronSpectrumMessage'};
        end

        function name = typeName(type)
            % Printable name of a requested model type
            if ischar(type)
                name = type;
            else
                name = class(type);
            end
        end

    end
end
