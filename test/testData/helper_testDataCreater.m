% this script creates a testing ct,cst,stf,pln for external radiation
% therapy, that can be red in and used in testing
matRad_cfg = MatRad_Config.instance();
matRad_cfg.setDefaultPropertiesForTesting();
%% create ct
ct = struct();
ct.cubeDim = [20, 10, 10];
ct.resolution.x = 10;
ct.resolution.y = 10;
ct.resolution.z = 10;
ct.numOfCtScen = 1;
ct.cubeHU{1} = ones(ct.cubeDim) * -1000;

ct.cubeHU{1}(2:19, 2:9, 2:9) = 0;
VolHelper = false(ct.cubeDim);
VolHelper(2:19, 2:9, 2:9) = true;
ixBody = find(VolHelper);
VolHelper = false(ct.cubeDim);
VolHelper(10:11, 5:6, 5:6) = true;
ixTarget = find(VolHelper);

for i = 1:2
    cst{i, 1}                = i - 1;
    cst{i, 5}.TissueClass    = 1;
    cst{i, 5}.alphaX         =  0.1000;
    cst{i, 5}.betaX          = 0.0500;
    cst{i, 5}.Priority       = i;
    cst{i, 5}.Visible        = 1;
    cst{i, 5}.visibleColor   = [0 0 0];

end
cst{1, 2} = 'Target';
cst{1, 3} = 'TARGET';
cst{1, 4}{1} = ixTarget;
cst{1, 6}{1} = struct(DoseObjectives.matRad_SquaredDeviation(800, 45));
cst{2, 2} = 'Body';
cst{2, 3} = 'OAR';
cst{2, 4}{1} = ixBody;
cst{2, 6}{1} = struct(DoseObjectives.matRad_SquaredOverdosing(400, 0));

clear VolHelper ixBody ixTarget i;
%% create pln, stf
radModes = ["photons", "protons", "helium", "carbon", "oxygen", "VHEE"];
for radMode = radModes
    % radMode = 'carbon'; %protons,helium,carbon;

    pln.radiationMode = char(radMode);
    pln.machine               = 'Generic';
    pln.numOfFractions        = 30;
    pln.propStf.gantryAngles  = [0, 180];
    pln.propStf.couchAngles   = zeros(size(pln.propStf.gantryAngles));
    pln.propStf.isoCenter     = matRad_getIsoCenter(cst, ct, 0);

    pln.propStf.longitudinalSpotSpacing = 8;
    pln.propStf.bixelWidth = 10;
    pln.propDoseCalc.doseGrid.resolution = struct('x', 10, 'y', 10, 'z', 10); % [mm]
    if radMode == "photons"
        % Deterministic reference that does not depend on the (testing)
        % defaults; the same file is used to validate pyRadPlan
        pln.propDoseCalc.enableDijSampling = false;
        pln.propDoseCalc.geometricLateralCutOff = 50;
        pln.propDoseCalc.dosimetricLateralCutOff = 0.995;
        pln.propDoseCalc.kernelCutOff = Inf;
    end
    if radMode == "carbon" || radMode == "oxygen"
        pln.bioModel = 'LEM';
    else
        pln.bioModel = 'none';
    end

    %% Generate Beam Geometry STF
    pln.propStf.addMargin    = false; % to make smaller stf, les bixel
    stf = matRad_generateStf(ct, cst, pln);
    ct = matRad_calcWaterEqD(ct, pln);
    %% Dose Calculation
    dij = matRad_calcDoseInfluence(ct, cst, stf, pln);
    resultGUI = matRad_calcCubes(ones(dij.totalNumOfBixels, 1), dij);

    %% save basic data
    save([char(radMode) '_testData.mat'], 'ct', 'cst', 'pln', 'stf', 'dij', 'resultGUI', '-v7');
end

%% brachytherapy: needles through a checkerboard template in the same phantom
pln = struct();
pln.radiationMode = 'brachy';
pln.machine = 'HDR';
pln.bioModel = 'none';
pln.multScen = 'nomScen';
pln.numOfFractions = 1;
pln.propStf.bixelWidth = 5; % [mm] template grid distance
pln.propStf.needle.seedDistance = 5; % [mm]
pln.propStf.needle.seedsNo = 3;
pln.propStf.template.type = 'checkerboard';
pln.propStf.template.root = matRad_getTemplateRoot(ct, cst);
pln.propDoseCalc.engine = 'TG43';
pln.propDoseCalc.doseGrid.resolution = struct('x', 10, 'y', 10, 'z', 10); % [mm]
pln.propOpt.quantityOpt = 'physicalDose';

stf = matRad_generateStf(ct, cst, pln);
stf.machine = pln.machine;
dij = matRad_calcDoseInfluence(ct, cst, stf, pln);
resultGUI = matRad_calcCubes(ones(dij.totalNumOfBixels, 1), dij);

save('brachy_testData.mat', 'ct', 'cst', 'pln', 'stf', 'dij', 'resultGUI', '-v7');
