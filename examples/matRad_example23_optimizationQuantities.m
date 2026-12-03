%% Example: Optimization quantities - physical dose and LET
%
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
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
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% In this example we will show
% (i)   how every objective and constraint selects the quantity it acts on
%       with its quantity property
% (ii)  how to optimize the physical dose of a proton plan
% (iii) how to add an objective on LET x dose to reduce the LET in an organ
%       at risk
% (iv)  how to compare the plans with dose and LET volume histograms
%
% Available quantities are, e.g., 'physicalDose', 'LETxDose' (LET x dose),
% 'LETd' (dose-averaged LET), 'RBExDose' (with the constant RBE or the
% variable RBE model of the dose influence matrix), 'effect', 'BED',
% 'alphaDose' and 'sqrtBetaDose'. Objectives and constraints without a
% quantity use pln.propOpt.quantityOpt.

%% set matRad runtime configuration
matRad_rc; % If this throws an error, run it from the parent directory first to set the paths
matRad_cfg = MatRad_Config.instance();

%% Patient Data Import
% We use the TG119 phantom: a C-shaped target (OuterTarget) around an organ
% at risk (Core)
load('TG119.mat');

ixTarget = find(strcmp(cst(:, 2), 'OuterTarget'));
ixCore   = find(strcmp(cst(:, 2), 'Core'));
ixBody   = find(strcmp(cst(:, 2), 'BODY'));

%% Treatment Plan
% Two opposing proton beams. The LET calculation is needed for the
% 'LETxDose' quantity.
pln.radiationMode  = 'protons';
pln.machine        = 'Generic';
pln.bioModel       = 'none';
pln.multScen       = 'nomScen';
pln.numOfFractions = 30;

pln.propStf.gantryAngles = [90 270];
pln.propStf.couchAngles  = [0 0];
pln.propStf.bixelWidth   = 5;
pln.propStf.isoCenter    = matRad_getIsoCenter(cst, ct, 0);

% dose calculation settings
pln.propDoseCalc.engine  = 'HongPB';
pln.propDoseCalc.calcLET = true; % dij.mLETDose, required for the 'LETxDose' quantity
pln.propDoseCalc.doseGrid.resolution.x = 5; % [mm]
pln.propDoseCalc.doseGrid.resolution.y = 5; % [mm]
pln.propDoseCalc.doseGrid.resolution.z = 5; % [mm]

% default quantity for objectives / constraints without a quantity
pln.propOpt.quantityOpt = 'physicalDose';

%% Generate Beam Geometry STF and calculate the dose influence matrix
stf = matRad_generateStf(ct, cst, pln);
dij = matRad_calcDoseInfluence(ct, cst, stf, pln);

%% Plan 1: physical dose
% Dose parameters are given for the whole treatment (here 60 Gy in 30
% fractions). The objectives do not set a quantity, so they act on
% pln.propOpt.quantityOpt = 'physicalDose'.
cstPhys = cst;
cstPhys(:, 6) = {[]};
cstPhys{ixTarget, 6} = {DoseObjectives.matRad_SquaredDeviation(800, 60)};
cstPhys{ixCore, 6}   = {DoseObjectives.matRad_SquaredOverdosing(300, 25)};
cstPhys{ixBody, 6}   = {DoseObjectives.matRad_SquaredOverdosing(100, 30)};

resultPhys = matRad_fluenceOptimization(dij, cstPhys, pln);

%%
% The 'LETxDose' quantity is the product of LET and dose (dij.mLETDose * w,
% in keV/um x Gy), which is linear in the weights. (The quantity 'LETd' is
% the dose-averaged LET itself, i.e. 'LETxDose' divided by the physical
% dose.) The result cubes contain the dose-averaged LET (resultGUI.LET) and
% the dose per fraction, so the LET x dose per fraction is their product.
coreVoxels = cst{ixCore, 4}{1};
targetVoxels = cst{ixTarget, 4}{1};
letDosePhys = resultPhys.LET .* resultPhys.physicalDose;

%% Plan 2: physical dose plus an LET x dose objective in the core
% The new objective acts on the quantity 'LETxDose'. As the quantity is set
% explicitly, its parameter is a value of that quantity (and not a dose
% prescription that is converted to the default quantity). Like dose
% parameters, it refers to the whole treatment, and as LET x dose adds up
% over the fractions, it is divided by the number of fractions for the
% optimization. The per-fraction value of plan 1 is therefore multiplied by
% the number of fractions. (The parameter of an objective on the dose-averaged
% LET, quantity 'LETd', would be used as it is.) We strongly penalize
% LET x dose above 40% of the maximum of plan 1.
letDoseThreshold = 0.4 * max(letDosePhys(coreVoxels)) * pln.numOfFractions;

cstLET = cstPhys;
cstLET{ixCore, 6}{end + 1} = DoseObjectives.matRad_SquaredOverdosing(3000, letDoseThreshold);
cstLET{ixCore, 6}{end}.quantity = 'LETxDose';

resultLET = matRad_fluenceOptimization(dij, cstLET, pln);
letDoseLET = resultLET.LET .* resultLET.physicalDose;

%% Compare the plans
% Mean dose in target and core, mean dose averaged LET and mean / max
% LET x dose in the core (all per fraction)
results = {resultPhys, resultLET};
letDose = {letDosePhys, letDoseLET};
names = {'physical dose', 'physical dose + LETxDose'};

matRad_cfg.dispInfo('\n%-24s | %-14s | %-14s | %-16s | %-18s\n', 'plan', 'target D mean', 'core D mean', 'core LET mean', 'core LETxD mean/max');
for i = 1:numel(results)
    matRad_cfg.dispInfo('%-24s | %8.3f Gy    | %8.3f Gy    | %6.2f keV/um    | %6.2f / %6.2f\n', names{i}, ...
                        mean(results{i}.physicalDose(targetVoxels)), mean(results{i}.physicalDose(coreVoxels)), ...
                        mean(results{i}.LET(coreVoxels)), mean(letDose{i}(coreVoxels)), max(letDose{i}(coreVoxels)));
end

%% Dose and LET volume histograms of target and core
% Cumulative histograms: fraction of the structure volume receiving at
% least a given physical dose (DVH) or dose averaged LET (LET-VH). Solid
% lines show plan 1, dashed lines plan 2.
structures = [ixTarget ixCore];
lineStyles = {'-', '--'};
colors = [0 0.447 0.741; 0.85 0.325 0.098];
figure('Name', 'DVH and LET-VH comparison');
for i = 1:numel(results)
    for s = 1:numel(structures)
        voxels = cst{structures(s), 4}{1};
        volume = (1:numel(voxels))' / numel(voxels) * 100;
        legendName = [cst{structures(s), 2} ', ' names{i}];

        subplot(1, 2, 1);
        hold on;
        plot(sort(results{i}.physicalDose(voxels), 'descend'), volume, lineStyles{i}, ...
             'Color', colors(s, :), 'LineWidth', 1.5, 'DisplayName', legendName);

        subplot(1, 2, 2);
        hold on;
        plot(sort(results{i}.LET(voxels), 'descend'), volume, lineStyles{i}, ...
             'Color', colors(s, :), 'LineWidth', 1.5, 'DisplayName', legendName);
    end
end
subplot(1, 2, 1);
xlabel('physical dose per fraction [Gy]');
ylabel('volume [%]');
title('DVH');
legend('show', 'Location', 'southwest');
grid on;
box on;
subplot(1, 2, 2);
xlabel('dose averaged LET [keV/\mum]');
ylabel('volume [%]');
title('LET-VH');
legend('show', 'Location', 'northeast');
grid on;
box on;

%% Physical dose and LET x dose in the central slice
slice = matRad_world2cubeIndex(pln.propStf.isoCenter(1, :), ct);
slice = slice(3);
figure('Name', 'Optimization quantities');
for i = 1:numel(results)
    subplot(2, numel(results), i);
    imagesc(results{i}.physicalDose(:, :, slice));
    axis image off;
    colorbar;
    title(['dose: ' names{i}]);

    subplot(2, numel(results), numel(results) + i);
    imagesc(letDose{i}(:, :, slice));
    axis image off;
    colorbar;
    title(['LET x dose: ' names{i}]);
end
colormap(jet);
