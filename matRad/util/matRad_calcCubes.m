function resultGUI = matRad_calcCubes(w, dij, scenNum)
% matRad computation of all cubes for the resultGUI struct
% which is used as result container and for visualization in matRad's GUI
%
% call:
%   resultGUI = matRad_calcCubes(w,dij)
%   resultGUI = matRad_calcCubes(w,dij,scenNum)
%
% input:
%   w:       bixel weight vector
%   dij:     dose influence matrix
%   scenNum: optional: number of scenario to calculated (default 1)
%
% output:
%   resultGUI: matRad result struct
%
% The cubes that correspond to an optimization quantity (physicalDose, LET x
% dose, alphaDose, sqrtBetaDose, effect, RBExDose and BED) are computed by the
% quantity classes in matRad/optimization/quantities, so that resultGUI and the
% optimization share one implementation. The masks of resultGUI (voxels
% without dose or below dij.doseWeightingThreshold, voxels without tissue
% parameters) are applied on top. The weight scaling dij.scaleFactor of the
% direct aperture optimization is not applied: w are the final weights.
%
% References
%   -
%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Copyright 2024-2026 the matRad development team.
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

if nargin < 3
    scenNum = 1;
end

resultGUI.w = w;

if isfield(dij, 'numParticlesPerMU')
    resultGUI.MU = (w .* 1e6) ./ dij.numParticlesPerMU;
end

% get bixel - beam correspondence
for i = 1:dij.numOfBeams
    beamInfo(i).suffix = ['_beam', num2str(i)];
    beamInfo(i).logIx  = (dij.beamNum == i);
end
beamInfo(dij.numOfBeams + 1).suffix = '';
beamInfo(dij.numOfBeams + 1).logIx  = true(size(resultGUI.w, 1), 1);

if ~isfield(dij, 'doseWeightingThreshold')
    dij.doseWeightingThreshold = 0.01;
end

calc = helper_initQuantityCalculation(dij, scenNum);
rbe = helper_initRBECalculation(dij, calc);

% compute the cubes for all beams together and individually. The total dose
% comes first, it defines the dose weighting threshold
isPhotonEquivalentBED = false;
for i = [numel(beamInfo) 1:dij.numOfBeams]
    wBeam = resultGUI.w .* beamInfo(i).logIx;
    suffix = beamInfo(i).suffix;

    resultGUI = helper_calcDoseCubes(resultGUI, dij, calc, wBeam, suffix);
    if isempty(suffix)
        calc.totalDose = resultGUI.physicalDose;
        calc.absoluteDoseWeightingThreshold = dij.doseWeightingThreshold * max(resultGUI.physicalDose(:));
    end

    resultGUI = helper_calcLETCubes(resultGUI, dij, calc, wBeam, suffix);
    resultGUI = helper_calcRBECubes(resultGUI, dij, calc, rbe, wBeam, suffix);
    [resultGUI, isPhotonEquivalentBED] = helper_calcBEDCubes(resultGUI, dij, calc, wBeam, suffix);
end

if isPhotonEquivalentBED
    matRad_cfg.dispWarning('Photon Equiavlent BED calculated');
end

% add some dij meta
if isfield(dij, 'meta') && isstruct(dij.meta)
    resultGUI.meta = dij.meta;
end

%% Final processing
% Remove suffix for RBExDose if there's only one available
if any(cellfun(@(teststr) ~isempty(strfind(lower(teststr), 'alpha')), fieldnames(dij))) && isfield(dij, 'RBE_models') && length(dij.RBE_models) == 1
    % Get fieldnames that include the specified RBE model
    fnames = fieldnames(resultGUI);
    fnames = fnames(cellfun(@(teststr) ~isempty(strfind(lower(teststr), lower(dij.RBE_models{1}))), fnames));

    % Rename fields and remove model specifier if there's only one
    for f = 1:length(fnames)
        resultGUI.(erase(fnames{f}, ['_', dij.RBE_models{1}])) = resultGUI.(fnames{f});
    end

    % Remove old fields
    resultGUI = rmfield(resultGUI, fnames);
end

% group similar fields together
resultGUI = orderfields(resultGUI);

% interpolation if dose grid does not match ct grid (the dimensions alone are
% not sufficient, a slightly coarser dose grid can have the same dimensions)
if isfield(dij, 'ctGrid') && ~matRad_isSameGrid(dij.ctGrid, dij.doseGrid)
    myFields = fieldnames(resultGUI);

    % The dose grid covers the CT, but its outermost voxel centers can lie
    % beyond the CT voxel centers and vice versa. Voxels between the outermost
    % dose voxel center and the dose grid boundary take the value of the
    % outermost dose voxel (nearest extrapolation), whereas CT voxels outside
    % of the dose grid volume (e.g. for user-provided dose grids) get zero dose.
    inDoseGrid = true(dij.ctGrid.dimensions);
    halfRes = [dij.doseGrid.resolution.x dij.doseGrid.resolution.y dij.doseGrid.resolution.z] / 2;
    outsideX = dij.ctGrid.x < min(dij.doseGrid.x) - halfRes(1) | dij.ctGrid.x > max(dij.doseGrid.x) + halfRes(1);
    outsideY = dij.ctGrid.y < min(dij.doseGrid.y) - halfRes(2) | dij.ctGrid.y > max(dij.doseGrid.y) + halfRes(2);
    outsideZ = dij.ctGrid.z < min(dij.doseGrid.z) - halfRes(3) | dij.ctGrid.z > max(dij.doseGrid.z) + halfRes(3);
    inDoseGrid(:, outsideX, :) = false;
    inDoseGrid(outsideY, :, :) = false;
    inDoseGrid(:, :, outsideZ) = false;

    for i = 1:numel(myFields)
        if numel(resultGUI.(myFields{i})) == dij.doseGrid.numOfVoxels

            % interpolate!
            resultGUI.(myFields{i}) = matRad_interp3(dij.doseGrid.x, dij.doseGrid.y', dij.doseGrid.z, ...
                                                     resultGUI.(myFields{i}), ...
                                                     dij.ctGrid.x, dij.ctGrid.y', dij.ctGrid.z, 'linear', 'nearest');
            resultGUI.(myFields{i})(~inDoseGrid) = 0;

        end
    end
end

end

function calc = helper_initQuantityCalculation(dij, scenNum)
% everything needed to evaluate optimization quantities on the dij: the dij as
% the quantities see it, the scenario and a back projection managing the
% (shared, cached) quantity instances
if isfield(dij, 'scaleFactor')
    % weight scaling of the direct aperture optimization, not part of resultGUI
    dij = rmfield(dij, 'scaleFactor');
end
if ~isfield(dij.doseGrid, 'numOfVoxels')
    dij.doseGrid.numOfVoxels = prod(dij.doseGrid.dimensions);
end

calc.dij = dij;
calc.scenNum = scenNum;
[calc.ctScen, ~] = ind2sub(size(dij.physicalDose), scenNum);
calc.backProjection = matRad_BackProjection();

end

function rbe = helper_initRBECalculation(dij, calc)
% decides how the RBE weighted dose is computed: with a constant scalar RBE,
% with the LQ model (rbe.models, one entry per RBE model with dose influence
% in the dij) or not at all
rbe.mode = 'none';
rbe.models = struct('suffix', {}, 'calc', {});

if isfield(dij, 'RBE') && isscalar(dij.RBE)
    % consider RBE for protons and skip varRBE calculation
    rbe.mode = 'constantRBE';
    calc.backProjection.setQuantityProperties('RBExDose', struct('calculationPath', 'constantRBE'));
elseif any(cellfun(@(teststr) ~isempty(strfind(lower(teststr), 'alpha')), fieldnames(dij)))
    rbe.mode = 'LQ';

    % Load RBE models if MonteCarlo was calculated for multiple models
    if isfield(dij, 'RBE_models')
        suffixes = cellfun(@(model) ['_' model], reshape(dij.RBE_models, 1, []), 'UniformOutput', false);
    else
        suffixes = {''};
    end

    for j = 1:numel(suffixes)
        % Check if combination is a field in dij, otherwise skip
        if isfield(dij, ['mAlphaDose' suffixes{j}])
            modelCalc = calc;
            if ~isempty(suffixes{j})
                % the quantities read the dose influence of this RBE model
                modelCalc.dij.mAlphaDose = dij.(['mAlphaDose' suffixes{j}]);
                modelCalc.dij.mSqrtBetaDose = dij.(['mSqrtBetaDose' suffixes{j}]);
                modelCalc.backProjection = matRad_BackProjection();
            end
            modelCalc.backProjection.setQuantityProperties('RBExDose', struct('calculationPath', 'LQ'));
            rbe.models(end + 1) = struct('suffix', suffixes{j}, 'calc', modelCalc);
        end
    end
end

end

function cube = helper_computeQuantityCube(quantityName, calc, w)
% value of an optimization quantity for the weights w as cube on the dose grid
quantity = calc.backProjection.addQuantity(quantityName, calc.dij);
cube = reshape(full(quantity.getResult(calc.dij, w, calc.scenNum)), calc.dij.doseGrid.dimensions);

end

function resultGUI = helper_calcDoseCubes(resultGUI, dij, calc, wBeam, suffix)
% physical dose, dose to water and their uncertainties for the weights wBeam
doseFields = {'physicalDose', 'doseToWater'};
doseQuantities = {'', '_std', '_batchStd', '_MCvar'};
for j = 1:length(doseFields)
    for k = 1:length(doseQuantities)
        fieldName = [doseFields{j} doseQuantities{k}];
        % Check if combination is a field in dij, otherwise skip
        if ~isfield(dij, fieldName)
            continue
        end
        if ~isempty(strfind(lower(doseQuantities{k}), 'std'))
            % Standard deviation fields are added quadratically with squared weights
            cube = full(dij.(fieldName){calc.scenNum}.^2 * (wBeam.^2));
            cube = sqrt(reshape(cube, dij.doseGrid.dimensions));
            cube(isnan(cube)) = 0;
        elseif ~isempty(strfind(lower(doseQuantities{k}), 'var'))
            % Variance fields scale with the squared weights
            cube = full(dij.(fieldName){calc.scenNum} * (wBeam.^2));
            cube = reshape(cube, dij.doseGrid.dimensions);
            cube(isnan(cube)) = 0;
        elseif strcmp(fieldName, 'physicalDose')
            cube = helper_computeQuantityCube('physicalDose', calc, wBeam);
        else
            % Handle normal fields as usual
            cube = reshape(full(dij.(fieldName){calc.scenNum} * wBeam), dij.doseGrid.dimensions);
        end
        resultGUI.([fieldName, suffix]) = cube;
    end
end

end

function resultGUI = helper_calcLETCubes(resultGUI, dij, calc, wBeam, suffix)
% dose-averaged LET in the voxels above the dose weighting threshold
if isfield(dij, 'mLETDose')
    LETDoseCube = helper_computeQuantityCube('LETxDose', calc, wBeam);
    physicalDose = resultGUI.(['physicalDose', suffix]);
    ix = physicalDose > calc.absoluteDoseWeightingThreshold;
    resultGUI.(['LET', suffix]) = zeros(dij.doseGrid.dimensions);
    resultGUI.(['LET', suffix])(ix) = LETDoseCube(ix) ./ physicalDose(ix);
end

end

function resultGUI = helper_calcRBECubes(resultGUI, dij, calc, rbe, wBeam, suffix)
% RBE weighted dose and, for the LQ model, effect, RBE and the alpha / beta
% cubes of every RBE model
physicalDose = resultGUI.(['physicalDose', suffix]);

if strcmp(rbe.mode, 'constantRBE')
    if isfinite(dij.RBE)
        resultGUI.(['RBExDose', suffix]) = helper_computeQuantityCube('RBExDose', calc, wBeam);
    else
        % no value of the quantity RBExDose for a NaN / Inf RBE
        resultGUI.(['RBExDose', suffix]) = physicalDose * dij.RBE;
    end
    return
end

for j = 1:numel(rbe.models)
    modelCalc = rbe.models(j).calc;
    modelSuffix = [rbe.models(j).suffix, suffix];

    % consider biological optimization
    ix = dij.bx{calc.ctScen} ~= 0 & physicalDose(:) > 0;
    ixWeighted = dij.bx{calc.ctScen} ~= 0 & physicalDose(:) > calc.absoluteDoseWeightingThreshold;

    % effect from alpha- and sqrtBetaDose
    resultGUI.(['effect', modelSuffix]) = helper_computeQuantityCube('effect', modelCalc, wBeam);

    % RBExDose from the effect. The quantity also has values in voxels with
    % bx = 0 and ax > 0 (effect / ax) and in voxels without dose, which are
    % zero in resultGUI
    RBExDose = helper_computeQuantityCube('RBExDose', modelCalc, wBeam);
    resultGUI.(['RBExDose', modelSuffix]) = zeros(dij.doseGrid.dimensions);
    resultGUI.(['RBExDose', modelSuffix])(ix) = RBExDose(ix);

    % Divide RBExDose with the physicalDose to get the plain RBE cube
    resultGUI.(['RBE', modelSuffix]) = zeros(dij.doseGrid.dimensions);
    resultGUI.(['RBE', modelSuffix])(ixWeighted) = resultGUI.(['RBExDose', modelSuffix])(ixWeighted) ./ physicalDose(ixWeighted);

    % alpha and weighted alphaDose
    alphaDoseCube = helper_computeQuantityCube('alphaDose', modelCalc, wBeam);
    resultGUI.(['alpha', modelSuffix]) = zeros(dij.doseGrid.dimensions);
    resultGUI.(['alpha', modelSuffix])(ix) = alphaDoseCube(ix) ./ physicalDose(ix);
    resultGUI.(['alphaDoseCube', modelSuffix]) = zeros(dij.doseGrid.dimensions);
    resultGUI.(['alphaDoseCube', modelSuffix])(ix) = alphaDoseCube(ix);

    % beta and weighted sqrtBetaDose
    sqrtBetaDoseCube = helper_computeQuantityCube('sqrtBetaDose', modelCalc, wBeam);
    resultGUI.(['beta', modelSuffix]) = zeros(dij.doseGrid.dimensions);
    resultGUI.(['beta', modelSuffix])(ix) = (sqrtBetaDoseCube(ix) ./ physicalDose(ix)).^2;
    resultGUI.(['SqrtBetaDoseCube', modelSuffix]) = zeros(dij.doseGrid.dimensions);
    resultGUI.(['SqrtBetaDoseCube', modelSuffix])(ix) = sqrtBetaDoseCube(ix);
end

end

function [resultGUI, isPhotonEquivalent] = helper_calcBEDCubes(resultGUI, dij, calc, wBeam, suffix)
% Biological Effective Dose (BED) if the dij holds the tissue parameters, in
% the voxels with ax > 0 and bx > 0 above the dose weighting threshold of the
% total dose
isPhotonEquivalent = false;
if ~isfield(dij, 'ax') || ~isfield(dij, 'bx')
    return
end

ax = dij.ax{calc.ctScen};
bx = dij.bx{calc.ctScen};
ixWeighted = ax > 0 & bx > 0 & calc.totalDose(:) > calc.absoluteDoseWeightingThreshold;

if isfield(dij, 'mAlphaDose') && isfield(dij, 'mSqrtBetaDose')
    % photon equivalent BED = effect / alphax
    BED = helper_computeQuantityCube('BED', calc, wBeam);
    isPhotonEquivalent = true;
else
    % effect of the RBE weighted (or physical) dose with the tissue
    % parameters. The quantity BED does not apply a constant RBE
    if isfield(resultGUI, 'RBExDose')
        dose = resultGUI.(['RBExDose', suffix]);
        isPhotonEquivalent = true;
    else
        dose = resultGUI.(['physicalDose', suffix]);
    end
    BED = (ax .* dose(:) + bx .* dose(:).^2) ./ ax;
end

resultGUI.(['BED', suffix]) = zeros(dij.doseGrid.dimensions);
resultGUI.(['BED', suffix])(ixWeighted) = BED(ixWeighted);

end
