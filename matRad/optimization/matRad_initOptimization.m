function [dij, cst, pln, wInit, optiProb] = matRad_initOptimization(dij, cst, pln, wInit)
% matRad_initOptimization prepares dij, cst and the optimization problem
% for fluence optimization
%
% call:
%   [dij,cst,pln,wInit,optiProb] = matRad_initOptimization(dij,cst,pln)
%   [dij,cst,pln,wInit,optiProb] = matRad_initOptimization(dij,cst,pln,wInit)
%
% input:
%   dij:        matRad dij struct. For VMAT plans the dij carries the FMO
%               beam bookkeeping (dij.isFMOBeam)
%   cst:        matRad cst struct
%   pln:        matRad pln struct
%   wInit:      (optional) custom weights to initialize problems
%
% output:
%   dij:        dij prepared for optimization
%   cst:        internal copy of the cst on the dose grid. Its objectives
%               and constraints carry their resolved quantity and their
%               final parameters for a single fraction, see
%               matRad_BackProjection.prepareCst
%   pln:        pln with validated bioModel, multScen and propOpt
%   wInit:      initial weights
%   optiProb:   matRad_OptimizationProblem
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

if ~isfield(pln, 'propOpt')
    pln.propOpt = struct();
end

[dij, cst] = matRad_moveToGPU(dij, cst, pln);

% consider VOI priorities
cst = matRad_setOverlapPriorities(cst);

pln.bioModel = matRad_getFieldOrDefault(pln, 'bioModel', 'none');
if ~isa(pln.bioModel, 'matRad_BiologicalModel')
    pln.bioModel = matRad_BiologicalModel.validate(pln.bioModel, pln.radiationMode);
end

% check objectives and constraints and resolve their quantity and
% prescription for a single fraction on the internal copy of the cst
[pln, defaultQuantity] = matRad_getDefaultQuantity(pln);
backProjection = matRad_BackProjection();
backProjection.defaultQuantity = defaultQuantity;
% RBExDose chooses its computation from the dij, a constant RBE model wins
backProjection.setBiologicalModel(pln.bioModel);
[cst, prescriptions] = backProjection.prepareCst(cst, pln.numOfFractions);

% resizing cst to dose cube resolution
cst = matRad_resizeCstToGrid(cst, dij.ctGrid.x,  dij.ctGrid.y,  dij.ctGrid.z, ...
                             dij.doseGrid.x, dij.doseGrid.y, dij.doseGrid.z);

% Get rid of voxels that are not interesting for the optimization problem
pln.propOpt.clearUnusedVoxels = matRad_getFieldOrDefault(pln.propOpt, 'clearUnusedVoxels', matRad_cfg.defaults.propOpt.clearUnusedVoxels);
if pln.propOpt.clearUnusedVoxels
    dij = matRad_clearUnusedVoxelsFromDij(cst, dij);
end

% Validate / Create scenario model. Workaround until future release with
% consistent data management
totNumCtScen = size(dij.physicalDose, 1);
pln.multScen = matRad_getFieldOrDefault(pln, 'multScen', 'nomScen');
if ~isa(pln.multScen, 'matRad_ScenarioModel')
    pln.multScen = matRad_ScenarioModel.create(pln.multScen, struct('numOfCtScen', totNumCtScen));
end

% CT scenarios used for optimization and the nominal scenario of the first
% of them with dose influence, used for the weight initialization
[scen4D, ixInitScen] = matRad_getCtScenarios(dij, pln);

% Instantiate the quantities found in the cst and prepare the dij for them
backProjection.instantiateQuantities(cst, dij);
dij = backProjection.prepareDij(dij, cst, pln);

% calculate initial beam intensities wInit
matRad_cfg.dispInfo('Estimating initial weights... ');
if nargin >= 4 && ~isempty(wInit)
    matRad_cfg.dispInfo('chosen provided wInit!\n');
else
    wInit = matRad_initWeights(dij, cst, prescriptions, backProjection, ixInitScen);
end

if any(~isfinite(wInit))
    matRad_cfg.dispWarning(['Invalid number in fluence weight initialization. Something might ' ...
                            'be off with your geometry. Setting invalid values to 1.']);
    wInit(~isfinite(wInit)) = 1;
end

matRad_setOptimizationScenarios(backProjection, dij, cst, pln, scen4D);

optiProb = matRad_OptimizationProblem(backProjection);

% objectives acting directly on the fluence (e.g. smoothing), handed over in
% pln.propOpt.fluenceObjectives or within the cst
optiProb.fluenceObjectives = matRad_getFluenceObjectives(pln, cst, dij);

if isfield(pln.propOpt, 'useLogSumExpForRobOpt')
    optiProb.useLogSumExpForRobOpt = pln.propOpt.useLogSumExpForRobOpt;
end

pln.propOpt.boundMU = matRad_getFieldOrDefault(pln.propOpt, 'boundMU', false);
optiProb = matRad_setMUBounds(optiProb, dij, pln);

if isfield(pln.propOpt, 'runVMAT') && pln.propOpt.runVMAT
    [optiProb, wInit] = matRad_restrictToFMOBeams(optiProb, dij, wInit);
end

end

function [dij, cst] = matRad_moveToGPU(dij, cst, pln)
% moves dij and cst to the GPU if requested and possible

matRad_cfg = MatRad_Config.instance();

enableGPU = matRad_getFieldOrDefault(pln.propOpt, 'enableGPU', matRad_cfg.defaults.propOpt.enableGPU);
if ~enableGPU
    return
end

try
    gpu = gpuDevice;
    cst = matRad_moveCstToGPU(cst);
    dij = matRad_moveDijToGPU(dij);
    matRad_cfg.dispInfo('Running optimization on the GPU (as far as possible). Selected device: %s\n', gpu.Name);
catch ME
    matRad_cfg.dispWarning('Failed to prepare GPU-based optimization, reverting to CPU. Reason: %s\n', ME.message);
end

end

function [scen4D, ixInitScen] = matRad_getCtScenarios(dij, pln)
% CT scenarios used for optimization and the scenario used for weight
% initialization

totNumCtScen = size(dij.physicalDose, 1);

if isfield(pln.propOpt, 'scen4D')
    scen4D = pln.propOpt.scen4D;
else
    % Use only the first CT scenario with nominal dose influence (if only a
    % subset of the CT scenarios was used for dose calculation, this is not
    % necessarily 1)
    scen4D = find(~cellfun(@isempty, dij.physicalDose(:, 1, 1)), 1, 'first');
    if isempty(scen4D)
        scen4D = 1;
    end
end

if isequal(scen4D, 'all')
    scen4D = 1:totNumCtScen;
end

ixInitScen = scen4D(find(~cellfun(@isempty, dij.physicalDose(scen4D, 1, 1)), 1, 'first'));
if isempty(ixInitScen)
    ixInitScen = 1;
end

end

function [pln, defaultQuantity] = matRad_getDefaultQuantity(pln)
% quantity for objectives / constraints without explicit quantity

matRad_cfg = MatRad_Config.instance();

if ~isfield(pln.propOpt, 'quantityOpt') || isempty(pln.propOpt.quantityOpt)
    pln.propOpt.quantityOpt = pln.bioModel.defaultReportQuantity;
    matRad_cfg.dispWarning('quantityOpt was not provided, using quantity suggested by biological model: %s', pln.propOpt.quantityOpt);
end

% deprecated quantity names are replaced by the back projection
defaultQuantity = pln.propOpt.quantityOpt;
deprecatedQuantities = {'constantRBExDose'};

availableQuantities = matRad_OptimizationQuantity.getAvailableQuantities();
if ~any(strcmp([{availableQuantities.quantityName} deprecatedQuantities], defaultQuantity))
    matRad_cfg.dispWarning('Did not recognize optimization quantity ''%s''! Using physical dose optimization!', defaultQuantity);
    defaultQuantity = 'physicalDose';
end

end

function matRad_setOptimizationScenarios(backProjection, dij, cst, pln, scen4D)
% selects the scenarios (and their probabilities) used for optimization

matRad_cfg = MatRad_Config.instance();

% Full scenario indices (into dij.physicalDose) of all computed scenarios on
% the CT scenarios used for optimization
isComputedScen = ~cellfun(@isempty, dij.physicalDose);
isUsedScen = false(size(isComputedScen));
isUsedScen(scen4D, :, :) = true;
linIxDij = reshape(find(isComputedScen & isUsedScen), 1, []);

% Full scenario indices of the nominal scenarios (no shift and range error)
% of the used CT scenarios, i.e., the CT scenario ids
nominalScenIx = find(isComputedScen(:, 1, 1) & isUsedScen(:, 1, 1))';

isRobust = false;
for i = 1:size(cst, 1)
    for j = 1:numel(cst{i, 6})
        if ~isa(cst{i, 6}{j}, 'matRad_DoseOptimizationFunction')
            continue % only dose related functions have a robustness setting
        end
        % PROB works on the precomputed expected dose and variance, not on
        % the individual scenarios
        isRobust = isRobust || ~any(strcmp(cst{i, 6}{j}.robustness, {'none', 'PROB'}));
    end
end

if isRobust && numel(linIxDij) > 1
    ixForOpt = linIxDij;
else
    ixForOpt = nominalScenIx;
end

% Scenario probabilities in the order of the scenarios used for optimization
scenNumForOpt = pln.multScen.scenNum(ixForOpt);
if numel(scenNumForOpt) == numel(ixForOpt)
    scenProbForOpt = pln.multScen.scenProb(scenNumForOpt);
else
    matRad_cfg.dispWarning('The scenario model does not contain all scenarios in dij, using equal scenario probabilities!');
    scenProbForOpt = ones(numel(ixForOpt), 1) ./ numel(ixForOpt);
end

backProjection.scenarios = ixForOpt;
backProjection.scenarioProb = scenProbForOpt;
% Positions of the nominal CT scenarios within the scenarios used for optimization
backProjection.nominalCtScenarios = find(ismember(ixForOpt, nominalScenIx));

end

function optiProb = matRad_setMUBounds(optiProb, dij, pln)
% applies the machine MU bounds from dij if requested

matRad_cfg = MatRad_Config.instance();

if ~pln.propOpt.boundMU
    matRad_cfg.dispInfo('Using standard MU bounds of [0,Inf]!\n');
    return
end

if (isfield(dij, 'minMU') || isfield(dij, 'maxMU')) && ~isfield(dij, 'numParticlesPerMU')
    matRad_cfg.dispWarning(['Requested MU bounds but number of particles per MU not set! ' ...
                            'Bounds will not be enforced and standard [0,Inf] will be used instead!']);
elseif ~isfield(dij, 'minMU') && ~isfield(dij, 'maxMU')
    matRad_cfg.dispWarning(['Requested MU bounds but machine bounds not defined in dij.minMU ' ...
                            '& dij.maxMU! Bounds will not be enforced and standard [0,Inf] will be used instead!']);
else
    if isfield(dij, 'minMU')
        optiProb.minimumW = dij.numParticlesPerMU .* dij.minMU / 1e6;
        matRad_cfg.dispInfo('Using lower MU bounds provided in dij!\n');
    end
    if isfield(dij, 'maxMU')
        optiProb.maximumW = dij.numParticlesPerMU .* dij.maxMU / 1e6;
        matRad_cfg.dispInfo('Using upper MU bounds provided in dij!\n');
    end
end

end

function [optiProb, wInit] = matRad_restrictToFMOBeams(optiProb, dij, wInit)
% VMAT: only the bixels of FMO gantry angles are optimized, the others are
% initialized and bounded to zero. The total initial weight is preserved.

matRad_cfg = MatRad_Config.instance();

if ~isfield(dij, 'isFMOBeam')
    matRad_cfg.dispError(['VMAT fluence optimization requires the FMO beam bookkeeping in the dij ' ...
                          '(dij.isFMOBeam), which the dose calculation copies from VMAT steering information. ' ...
                          'Recompute the dose influence matrix from a VMAT stf.']);
end

isFMOBixel = true(dij.totalNumOfBixels, 1);
offset = 0;
for i = 1:dij.numOfBeams
    if ~dij.isFMOBeam(i)
        isFMOBixel(offset + (1:dij.numOfRaysPerBeam(i))) = false;
    end
    offset = offset + dij.numOfRaysPerBeam(i);
end

totalWeightInit = sum(wInit);
wInit = wInit .* isFMOBixel;
wInit = wInit .* totalWeightInit ./ sum(wInit);

optiProb.maximumW = zeros(dij.totalNumOfBixels, 1);
optiProb.maximumW(isFMOBixel) = Inf;

end

function wInit = matRad_initWeights(dij, cst, prescriptions, backProjection, ixInitScen)
% uniform initial weights scaled to the maximum target prescription.
% prescriptions describes the prepared dose functions in cst, see
% matRad_BackProjection.prepareCst

matRad_cfg = MatRad_Config.instance();

[doseTarget, targetVoxels, ixTarget, quantityInit, isDose] = matRad_getMaxTargetPrescription(cst, prescriptions);

wOnes = ones(dij.totalNumOfBixels, 1);

if isempty(doseTarget)
    matRad_cfg.dispInfo('no target prescription found, chosen uniform weight of 1!\n');
    wInit = wOnes;
    return
end

doseTmp = dij.physicalDose{ixInitScen} * wOnes;

% RBExDose is initialized according to the computation it uses for this dij
if strcmp(quantityInit, 'RBExDose') && strcmp(backProjection.getQuantity('RBExDose').getCalculationPath(dij), 'constantRBE')
    quantityInit = 'RBExDose with constant RBE';
end

switch quantityInit
    case 'RBExDose with constant RBE'
        rbeDoseTmp = dij.RBE .* doseTmp;
        bixelWeight = doseTarget / mean(rbeDoseTmp(targetVoxels));
        wInit = wOnes * bixelWeight;
        matRad_cfg.dispInfo('chosen uniform weight of %f!\n', bixelWeight);

    case {'effect', 'RBExDose', 'BED'}
        matRad_checkBiologicalPrescriptions(cst, prescriptions);

        aTmp = backProjection.getQuantity('alphaDose').computeQuantity(dij, wOnes, ixInitScen);
        bTmp = backProjection.getQuantity('sqrtBetaDose').computeQuantity(dij, wOnes, ixInitScen);
        aTarget = aTmp(targetVoxels);
        bTarget = bTmp(targetVoxels);
        alphaX = cst{ixTarget, 5}.alphaX;
        betaX = cst{ixTarget, 5}.betaX;

        switch quantityInit
            case 'effect'
                effectTarget = doseTarget; % literal effect prescription
                if isDose
                    effectTarget = alphaX * doseTarget + betaX * doseTarget^2;
                end
                p = sum(aTarget) / sum(bTarget.^2);
                q = -(effectTarget * numel(targetVoxels)) / sum(bTarget.^2);
                wInit = -(p / 2) + sqrt((p^2) / 4 - q) * wOnes;

            case 'RBExDose'
                % ensure an underestimated biological effective dose
                tolEstBio = 1.2;
                % maximal RBE in target
                currEffectTarget = aTarget + bTarget.^2;
                maxCurrRBE = max(-alphaX + sqrt(alphaX^2 + 4 * betaX .* currEffectTarget) ./ (2 * betaX * doseTmp(targetVoxels)));
                wInit = (doseTarget / (tolEstBio * maxCurrRBE * max(doseTmp(targetVoxels)))) * wOnes;

            case 'BED'
                meanBED = mean((aTarget + bTarget.^2) ./ alphaX);
                bedTarget = doseTarget; % literal BED prescription
                if isDose
                    bedTarget = doseTarget .* (1 + doseTarget ./ (alphaX ./ betaX));
                end
                wInit = wOnes * (bedTarget / meanBED);
        end

        matRad_cfg.dispInfo('chosen weights adapted to biological dose calculation!\n');

    otherwise
        bixelWeight = doseTarget / mean(doseTmp(targetVoxels));
        wInit = wOnes * bixelWeight;
        matRad_cfg.dispInfo('chosen uniform weight of %f!\n', bixelWeight);
end

end

function [target, targetVoxels, ixTarget, quantityInit, isDose] = matRad_getMaxTargetPrescription(cst, prescriptions)
% maximum finite target prescription per fraction of the quantities that
% drive the weight initialization. Objectives / constraints without explicit
% quantity contribute their dose prescription (isDose = true, the weight
% initialization converts it to quantityInit), the ones with an explicit
% quantity the value of that quantity (isDose = false).

% quantities whose prescriptions are used for the weight scaling
initQuantities = {'physicalDose', 'RBExDose', 'effect', 'BED'};

isTarget = cellfun(@(voiType) isequal(voiType, 'TARGET'), cst(:, 3)) & ~cellfun(@isempty, cst(:, 6));
targetVoxels = cellfun(@(voxels) voxels{1}, cst(isTarget, 4), 'UniformOutput', false);
targetVoxels = vertcat(targetVoxels{:});

targets = [];
ixPrescriptions = [];

for k = 1:numel(prescriptions)
    prescription = prescriptions(k);
    if ~isTarget(prescription.cstIndex) || ~any(strcmp(prescription.quantity, initQuantities))
        continue
    end
    if prescription.isAutomatic
        values = prescription.dosePerFraction;
    else
        values = prescription.values;
    end
    values = values(isfinite(values));
    targets = [targets values]; %#ok<AGROW>
    ixPrescriptions = [ixPrescriptions k * ones(1, numel(values))]; %#ok<AGROW>
end

if isempty(targets)
    target = [];
    ixTarget = [];
    quantityInit = '';
    isDose = false;
    return
end

[target, ix] = max(targets);
prescription = prescriptions(ixPrescriptions(ix));
ixTarget = prescription.cstIndex;
quantityInit = prescription.quantity;
isDose = prescription.isAutomatic;

end

function matRad_checkBiologicalPrescriptions(cst, prescriptions)
% target dose prescriptions need to be within the valid domain of the base
% data. Checks the dose per fraction of the objectives / constraints without
% explicit quantity and of the ones on a dose quantity.

matRad_cfg = MatRad_Config.instance();

doseQuantities = {'physicalDose', 'RBExDose'};

for k = 1:numel(prescriptions)
    prescription = prescriptions(k);
    if ~isequal(cst{prescription.cstIndex, 3}, 'TARGET')
        continue
    end
    if prescription.isAutomatic
        doses = prescription.dosePerFraction;
    elseif any(strcmp(prescription.quantity, doseQuantities))
        doses = prescription.values;
    else
        doses = [];
    end
    if any(doses > 5)
        matRad_cfg.dispError(['Reference dose > 5 Gy[RBE] for target. Biological optimization outside the ' ...
                              'valid domain of the base data. Reduce dose prescription or use more fractions.\n']);
    end
end

end
