function matRad_assignPropertiesFromStruct(obj, propertiesStruct, varargin)
% matRad helper function to configure object from structure
%
% Assigns the fields of a struct to the properties of the same name of an
% object. Struct-valued properties are merged recursively (see
% matRad_recursiveFieldAssignment). Fields without a matching property
% produce a warning. Failed assignments (e.g. a set method rejecting the
% value, or a read-only property) produce a warning and leave the property
% unchanged, or raise an error with throwOnError.
%
% call:
%   matRad_assignPropertiesFromStruct(obj,propertiesStruct)
%   matRad_assignPropertiesFromStruct(obj,propertiesStruct,overwrite)
%   matRad_assignPropertiesFromStruct(obj,propertiesStruct,overwrite,fieldChangedWarningMessage)
%   matRad_assignPropertiesFromStruct(...,'throwOnError',true)
%
% input:
%   obj:                        Object (handle) to be configured
%   propertiesStruct:           Structure containing properties to be
%                               assigned
%   overwrite:                  (optional) Boolean flag to overwrite
%                               existing properties (default: true)
%   fieldChangedWarningMessage: (optional) Custom warning message for
%                               changed fields (default: '')
%   throwOnError:               (name-value, optional) raise an error
%                               instead of a warning if a property cannot
%                               be assigned (default: false)
%
% References
%   -
%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Copyright 2016-2026 the matRad development team.
%
% This file is part of the matRad project. It is subject to the license
% terms in the LICENSE file found in the top-level directory of this
% distribution and at https://github.com/e0404/matRad/LICENSE.md. No part
% of the matRad project, including this file, may be copied, modified,
% propagated, or distributed except according to the terms contained in the
% LICENSE file.
%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

matRad_cfg = MatRad_Config.instance();

p = inputParser;
p.FunctionName = 'matRad_assignPropertiesFromStruct';
p.addRequired('obj');
p.addRequired('propertiesStruct', @(x) isstruct(x) && isscalar(x));
p.addOptional('overwrite', true, @(x) isscalar(x) && (islogical(x) || isnumeric(x)));
% the message is optional and a char, so it must not swallow the parameter name
p.addOptional('fieldChangedWarningMessage', '', @(x) ischar(x) && ~strcmpi(x, 'throwOnError'));
p.addParameter('throwOnError', false, @(x) isscalar(x) && (islogical(x) || isnumeric(x)));
p.parse(obj, propertiesStruct, varargin{:});

overwrite = logical(p.Results.overwrite);
fieldChangedWarningMessage = p.Results.fieldChangedWarningMessage;
throwOnError = logical(p.Results.throwOnError);

if matRad_cfg.isOctave
    c2sWarningState = warning('off', 'Octave:classdef-to-struct');
    restoreWarning = onCleanup(@() warning(c2sWarningState.state, 'Octave:classdef-to-struct'));
end

fields = fieldnames(propertiesStruct);

for i = 1:numel(fields)
    field = fields{i};
    if ~matRad_ispropCompat(obj, field)
        matRad_cfg.dispWarning('Tried to assign nonexisting property ''%s'' from property struct to Object of class %s!', field, class(obj));
        continue
    end
    try
        obj.(field) = matRad_recursiveFieldAssignment(obj.(field), propertiesStruct.(field), overwrite, fieldChangedWarningMessage, field);
    catch ME
        if throwOnError
            matRad_cfg.dispError('Could not assign property %s of class %s: %s', field, class(obj), ME.message);
        end
        switch ME.identifier
            case {'MATLAB:class:noPublicField', 'MATLAB:class:noSetMethod'}
                matRad_cfg.dispWarning('Could not assign field %s to object of class %s: %s', field, class(obj), ME.message);
            otherwise
                matRad_cfg.dispWarning('Problem while setting up object of class %s from struct:%s %s', class(obj), field, ME.message);
        end
    end
end

end
