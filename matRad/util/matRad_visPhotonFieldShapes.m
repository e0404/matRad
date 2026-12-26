function matRad_visPhotonFieldShapes(stf)
% matRad function to visualize the net field shape of each beam of a plan
% with field shapes, e.g. from a DICOM import or a sequenced plan
%
% call:
%   matRad_visPhotonFieldShapes(stf)
%
% input:
%   stf: matRad steering information with field shapes, see
%        matRad_FieldShape
%
% output:
%   -
%
% References
%   -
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

matRad_cfg = MatRad_Config.instance();

if isstruct(stf) && isfield(stf, 'propStf') && isfield(stf.propStf, 'collimation')
    % plan imported with matRad 3.2 or earlier, one entry per control point
    matRad_cfg.dispDeprecationWarning('Field shapes in pln.propStf.collimation are deprecated, pass the stf to matRad_visPhotonFieldShapes.');
    collimation = stf.propStf.collimation;
    stf = arrayfun(@(field) struct('gantryAngle', field.GantryAngle, 'couchAngle', field.CouchAngle, 'bixelWidth', 'field', ...
                                   'ray', struct('shape', field.Shape, 'shapeResolution', collimation.convResolution)), collimation.Fields);
end
if ~isstruct(stf) || ~matRad_FieldShape.isFieldBased(stf)
    matRad_cfg.dispError('The stf contains no field shapes. For apertureInfo structs, use matRad_visApertureInfo.');
end

resolution = 0.5; % [mm]
hFig = figure;
hAx = axes(hFig);

for i = 1:numel(stf)
    ray = stf(i).ray(1);
    coords = matRad_FieldShape.getPixelCenters(matRad_FieldShape.getHalfExtent(ray), resolution);

    cla(hAx);
    imagesc(hAx, coords, coords, matRad_FieldShape.getNetShape(ray, coords));
    axis(hAx, 'xy', 'equal', 'tight');
    xlabel(hAx, 'x [mm]');
    ylabel(hAx, 'z [mm]');
    title(hAx, sprintf('Beam %d: gantry = %g deg, couch = %g deg', i, stf(i).gantryAngle, stf(i).couchAngle));

    drawnow;
    pause(.1);
end

end
