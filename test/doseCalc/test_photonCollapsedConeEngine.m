function test_suite = test_photonCollapsedConeEngine

test_functions = localfunctions();

initTestSuite;

function [ct, cst, pln, stf] = helper_waterBox(numVox, res, targetSize, bixelWidth)
builder = matRad_PhantomBuilder([numVox numVox numVox], [res res res], 1);
builder.addBoxTarget('Target', targetSize * [1 1 1], 'HU', 0, ...
                     'objectives', struct(DoseObjectives.matRad_SquaredDeviation(800, 60)));
builder.addBoxOAR('Water', (numVox - 4) * [1 1 1], 'HU', 0, ...
                  'objectives', struct(DoseObjectives.matRad_SquaredOverdosing(10, 30)));
[ct, cst] = builder.getctcst();

pln.radiationMode = 'photons';
pln.machine = 'Generic';
pln.numOfFractions = 1;
pln.propStf.gantryAngles = 0;
pln.propStf.couchAngles = 0;
pln.propStf.bixelWidth = bixelWidth;
pln.propStf.isoCenter = matRad_getIsoCenter(cst, ct, 0);
pln.propDoseCalc.engine = 'CCC';
pln.propDoseCalc.doseGrid.resolution = struct('x', res, 'y', res, 'z', res);
pln.propDoseCalc.kernelSettings.numPolarAngles = 4;
pln.propDoseCalc.kernelSettings.numAzimuthalAngles = 4;
pln.propDoseCalc.scatterCutOff = 50;
pln.propDoseCalc.enableDijSampling = false;
stf = matRad_generateStf(ct, cst, pln);

function [edkDatabase, spectrum] = helper_shortRangeDatabase()
% Database with a single 1 MeV kernel whose primary and scatter components
% are exponentials of short range (2 and 1 1/mm) with a polar distribution
% proportional to the solid angle (energy fractions 0.6 and 0.3)
angleEdges = 0:3.75:180;
radiusEdges = [0:0.25:5 6:20 25:5:100];
solidAngle = (cosd(angleEdges(1:end - 1)) - cosd(angleEdges(2:end)))' / 2;
shell = @(att) exp(-att * radiusEdges(1:end - 1)) - exp(-att * radiusEdges(2:end));
kernel.energy = 1;
kernel.angleEdges = angleEdges;
kernel.radiusEdges = radiusEdges;
kernel.primary = 0.6 * solidAngle * shell(2);
kernel.scatter = 0.3 * solidAngle * shell(1);
edkDatabase.meta.description = 'synthetic short range kernel';
edkDatabase.kernels = kernel;
edkDatabase.attenuation = struct('energy', [0.1; 10], 'muRho', [0.17; 0.022]);
spectrum = struct('energy', 1, 'fluence', 1);

function spectrum = helper_genericSpectrum()
machine = matRad_loadMachine(struct('radiationMode', 'photons', 'machine', 'Generic'));
spectrum = DoseEngines.matRad_PhotonCollapsedConeEngine.getEnergySpectrum([], machine);
spectrum = spectrum.getReferenceSpectrum();

function helper_assertSameSpectrum(spectrum, expected)
% compares the central axis binned spectra of two spectrum objects
a = spectrum.getBinnedSpectrum(0);
b = expected.getBinnedSpectrum(0);
assertElementsAlmostEqual(a.energy, b.energy, 'relative', 1e-12);
assertElementsAlmostEqual(a.fluence, b.fluence, 'relative', 1e-12);

function machine = helper_removeSpectrum(machine)
machine.data = rmfield(machine.data, intersect(fieldnames(machine.data), {'energySpectrum', 'spectra'}));

function test_getCCCEngineFromPln
pln = struct('radiationMode', 'photons', 'machine', 'Generic');
pln.propDoseCalc.engine = 'CCC';
pln.propDoseCalc.kernelSettings.numAzimuthalAngles = 6;
pln.propDoseCalc.scatterCutOff = 80;
engine = DoseEngines.matRad_DoseEngineBase.getEngineFromPln(pln);
assertTrue(isa(engine, 'DoseEngines.matRad_PhotonCollapsedConeEngine'));
assertEqual(engine.scatterCutOff, 80);
% a partial kernelSettings struct keeps the defaults of the other fields
defaults = DoseEngines.matRad_PhotonCollapsedConeEngine.defaultKernelSettings();
defaults.numAzimuthalAngles = 6;
assertEqual(engine.kernelSettings, defaults);

function test_isAvailable
pln = struct('radiationMode', 'photons', 'machine', 'Generic');
assertTrue(DoseEngines.matRad_PhotonCollapsedConeEngine.isAvailable(pln));
pln = struct('radiationMode', 'protons', 'machine', 'Generic');
assertFalse(DoseEngines.matRad_PhotonCollapsedConeEngine.isAvailable(pln));
pln = struct('radiationMode', 'photons', 'machine', 'Generic');
pln.propDoseCalc.kernelSettings.database = fullfile(tempdir(), 'matRad_noSuchKernelDatabase.mat');
assertFalse(DoseEngines.matRad_PhotonCollapsedConeEngine.isAvailable(pln));

function test_kernelFromDatabase
fileName = DoseEngines.matRad_PhotonCollapsedConeEngine.defaultKernelDatabase();
spectrum = helper_genericSpectrum();
kernel = matRad_getCollapsedConeKernel(fileName, spectrum, struct('numPolarAngles', 12, 'minRadius', 1.5));
assertEqual(numel(kernel.A), 12);
assertTrue(all(kernel.A >= 0 & kernel.B >= 0 & kernel.a > 0 & kernel.b > 0));
total = sum(kernel.A + kernel.B);
assertTrue(total > 0.9 && total < 1);
kernel6 = matRad_getCollapsedConeKernel(fileName, spectrum, struct('numPolarAngles', 6, 'minRadius', 1.5));
assertElementsAlmostEqual(sum(kernel6.A + kernel6.B), total, 'relative', 1e-10);
kernel2 = matRad_getCollapsedConeKernel(fileName, spectrum, struct('numPolarAngles', 12, 'minRadius', 1.5, 'numScatterExponentials', 2));
assertEqual(size(kernel2.B), [2 12]);
assertElementsAlmostEqual(sum(kernel2.A) + sum(kernel2.B(:)), total, 'relative', 1e-10);

function test_kernelCacheAndInputs
% The fit is cached for identical inputs, a database struct gives the same
% kernel as its file and a harder spectrum gives a different kernel
fileName = DoseEngines.matRad_PhotonCollapsedConeEngine.defaultKernelDatabase();
spectrum = helper_genericSpectrum();
settings = struct('numPolarAngles', 12, 'minRadius', 1.5, 'numScatterExponentials', 1, 'scatterFitRadius', 200);
[kernel, info] = matRad_getCollapsedConeKernel(fileName, spectrum, settings);
assertEqual(matRad_getCollapsedConeKernel(fileName, spectrum, settings), kernel);
data = load(fileName, 'edkDatabase');
assertEqual(matRad_getCollapsedConeKernel(data.edkDatabase, spectrum, settings), kernel);
assertEqual(kernel.minRadius, 1.5);
assertEqual(kernel.scatterFitRadius, 200);

harder = spectrum;
harder.fluence = spectrum.fluence .* spectrum.energy;
[kernelHard, infoHard] = matRad_getCollapsedConeKernel(fileName, harder, settings);
assertFalse(isequal(kernelHard.b, kernel.b));
meanEnergy = @(i) sum(i.kernelWeights .* i.kernelEnergies);
assertTrue(meanEnergy(infoHard) > meanEnergy(info));

function test_combineSpectrumWeights
data = load(DoseEngines.matRad_PhotonCollapsedConeEngine.defaultKernelDatabase(), 'edkDatabase');
db = data.edkDatabase;
energies = [db.kernels.energy];
% a bin between two kernel energies is distributed linearly
[poly, info] = matRad_combineCollapsedConeKernel(db, struct('energy', 0.75, 'fluence', 1));
assertEqual(info.kernelEnergies, energies);
expectedWeights = zeros(size(energies));
expectedWeights(energies == 0.5 | energies == 1) = 0.5;
assertElementsAlmostEqual(info.kernelWeights, expectedWeights, 'absolute', 1e-14);
ix = find(expectedWeights);
assertElementsAlmostEqual(poly.primary, 0.5 * (double(db.kernels(ix(1)).primary) + double(db.kernels(ix(2)).primary)), 'absolute', 1e-15);
assertEqual(info.termaAboveRange, 0);
% bins above the database range are reported and use the highest energy
[~, info] = matRad_combineCollapsedConeKernel(db, struct('energy', [3 30], 'fluence', [1 1]));
assertElementsAlmostEqual(info.termaAboveRange, info.termaWeight(2), 'relative', 1e-14);
assertTrue(info.kernelWeights(end) > info.termaWeight(2) - 1e-14);
assertElementsAlmostEqual(sum(info.kernelWeights), 1, 'relative', 1e-14);
assertExceptionThrown(@() matRad_combineCollapsedConeKernel(db, struct('energy', [1 2], 'fluence', [1 -1])));
assertExceptionThrown(@() matRad_combineCollapsedConeKernel(db, struct('energy', [1 2], 'fluence', 1)));

function test_dijSmallBox
[ct, cst, pln, stf] = helper_waterBox(16, 6, 4, 12);
dij = matRad_calcDoseInfluence(ct, cst, stf, pln);
assertEqual(size(dij.physicalDose{1}), [dij.doseGrid.numOfVoxels sum([stf.totalNumOfBixels])]);
D = dij.physicalDose{1};
assertTrue(nnz(D) > 0);
assertTrue(all(isfinite(nonzeros(D))));
assertTrue(all(nonzeros(D) >= 0));
assertTrue(all(full(sum(D, 1)) > 0));

function test_forwardEqualsDijTimesWeights
[ct, cst, pln, stf] = helper_waterBox(16, 6, 4, 12);
pln.propDoseCalc.beamForward = false;
dij = matRad_calcDoseInfluence(ct, cst, stf, pln);
w = linspace(0.5, 1.5, dij.totalNumOfBixels)';
resultGUI = matRad_calcDoseForward(ct, cst, stf, pln, w);
assertEqual(dij.doseGrid.dimensions, dij.ctGrid.dimensions);
doseDij = reshape(full(dij.physicalDose{1} * w), dij.doseGrid.dimensions);
assertElementsAlmostEqual(resultGUI.physicalDose, doseDij, 'absolute', 1e-10 * max(doseDij(:)));
assertTrue(all(resultGUI.physicalDose(:) >= 0));
assertFalse(any(isnan(resultGUI.physicalDose(:))));

function test_beamForwardEqualsDijTimesWeights
[ct, cst, pln, stf] = helper_waterBox(16, 6, 4, 12);
ct.cubeHU{1}(7:9, :, :) = -700;
pln.propStf.gantryAngles = [0 120];
pln.propStf.couchAngles = [0 0];
stf = matRad_generateStf(ct, cst, pln);
pln.propDoseCalc.scatterCutOff = 1000;
pln.propDoseCalc.geometricLateralCutOff = 1000;
dij = matRad_calcDoseInfluence(ct, cst, stf, pln);
w = linspace(0.5, 1.5, dij.totalNumOfBixels)';
resultGUI = matRad_calcDoseForward(ct, cst, stf, pln, w);
doseDij = reshape(full(dij.physicalDose{1} * w), dij.doseGrid.dimensions);
assertElementsAlmostEqual(resultGUI.physicalDose, doseDij, 'absolute', 1e-10 * max(doseDij(:)));
assertElementsAlmostEqual(resultGUI.w, w);

function test_fieldShapesMatchBixels
[ct, cst, pln, stf] = helper_waterBox(20, 5, 20, 5);
% the same voxels for the bixels and the field
pln.propDoseCalc.geometricLateralCutOff = 200;
pln.propDoseCalc.scatterCutOff = 200;
rayPos = reshape([stf.ray.rayPos_bev], 3, [])';
isInField = abs(rayPos(:, 1)) < 8 & abs(rayPos(:, 3)) < 6;
bixels = matRad_calcDoseForward(ct, cst, stf, pln, double(isInField));
bixels = bixels.physicalDose;

% two segments with leaves of different widths that add up to the bixels
xLim = [min(rayPos(isInField, 1)) max(rayPos(isInField, 1))] + [-2.5 2.5];
zLim = [min(rayPos(isInField, 3)) max(rayPos(isInField, 3))] + [-2.5 2.5];
mlc = @(positions) {struct('type', 'mlc', 'leafBoundaries', [zLim(1) zLim(1) + 5 zLim(2)], 'leafPositions', positions)};
fieldStf = matRad_FieldShape.toFieldBeam(stf, stf.ray(1).energy);
fieldStf.ray.shapes = struct('weight', {1, 1}, 'collimatorAngle', 0, 'devices', {mlc([xLim; 0 0]), mlc([0 0; xLim])});
field = matRad_calcDoseForward(ct, cst, fieldStf, pln);
assertElementsAlmostEqual(field.physicalDose, bixels, 'absolute', 1e-3 * max(bixels(:)));

% a dose influence matrix has one column per beam
dij = matRad_calcDoseInfluence(ct, cst, fieldStf, pln);
assertEqual(size(dij.physicalDose{1}, 2), 1);
assertElementsAlmostEqual(full(dij.physicalDose{1}), field.physicalDose(:), 'absolute', 1e-3 * max(bixels(:)));

% a net map gets the penumbra of the bixel edges
netStf = fieldStf;
netStf.ray = matRad_FieldShape.reduceToNetShape(fieldStf.ray, 0.5);
net = matRad_calcDoseForward(ct, cst, netStf, pln);
assertElementsAlmostEqual(net.physicalDose, bixels, 'absolute', 1e-3 * max(bixels(:)));

% the penumbra is not applied to a convolved map
netStf.ray.shapeIsConvolved = true;
sharp = matRad_calcDoseForward(ct, cst, netStf, pln);
assertTrue(max(abs(sharp.physicalDose(:) - net.physicalDose(:))) > 1e-2 * max(bixels(:)));

function test_mexMatchesMatlabEngine
if exist('matRad_collapsedConeMex', 'file') ~= 3
    moxunit_throw_test_skipped_exception('matRad_collapsedConeMex not compiled');
end
[ct, cst, pln, stf] = helper_waterBox(16, 6, 4, 12);
ct.cubeHU{1}(:, 7:9, :) = -700;
w = ones(sum([stf.totalNumOfBixels]), 1);
pln.propDoseCalc.useMex = true;
doseMex = matRad_calcDoseForward(ct, cst, stf, pln, w);
pln.propDoseCalc.useMex = false;
doseRef = matRad_calcDoseForward(ct, cst, stf, pln, w);
relTol = 1e-10;
assertElementsAlmostEqual(doseMex.physicalDose, doseRef.physicalDose, 'absolute', relTol * max(doseRef.physicalDose(:)));

function test_shortRangeKernelCentralAxis
[ct, cst, pln, stf] = helper_waterBox(30, 6, 10, 20);
[pln.propDoseCalc.kernelSettings.database, pln.propDoseCalc.energySpectrum] = helper_shortRangeDatabase();
pln.propDoseCalc.kernelSettings.numPolarAngles = 4;
pln.propDoseCalc.scatterCutOff = 20;
engine = DoseEngines.matRad_PhotonCollapsedConeEngine(pln);
resultGUI = engine.calcDoseForward(ct, cst, stf, ones(sum([stf.totalNumOfBixels]), 1));
assertTrue(all(resultGUI.physicalDose(:) >= 0));
assertFalse(any(isnan(resultGUI.physicalDose(:))));

machine = matRad_loadMachine(pln);
center = round(ct.cubeDim / 2);
column = resultGUI.physicalDose(:, center(2), center(3));
first = find(column > 0, 1);
rows = (first + 3:first + 20)';
profile = column(rows);
depth = (rows - first + 0.5) * ct.resolution.y;
voxIx = sub2ind(ct.cubeDim, rows, center(2) * ones(numel(rows), 1), center(3) * ones(numel(rows), 1));
voxWorld = matRad_cubeIndex2worldCoords(voxIx, ct);
source = stf.isoCenter + stf.sourcePoint;
invSquare = (machine.meta.SAD ./ sqrt(sum((voxWorld - repmat(source, numel(rows), 1)).^2, 2))).^2;

% with one energy there is no hardening: both kernel parts get the same exponential TERMA
mu = matRad_FluenceSpectrum.massAttenuation('water', 1) / 10;
assertEqual(engine.hardeningCorrection, 'spectrum');
terma = mu * exp(-mu * depth) .* invSquare;
assertElementsAlmostEqual(engine.termaPerFluence(0, depth), mu * exp(-mu * depth) * [1 1], 'relative', 1e-10);
expected = engine.normalizationFactor * sum(engine.kernel.A + engine.kernel.B) * terma;
assertElementsAlmostEqual(profile, expected, 'relative', 0.01);

dose = interp1(depth, profile ./ invSquare, engine.normalizationDepth);
reference = DoseEngines.matRad_PhotonCollapsedConeEngine.calcAnalyticalDepthDose(machine, engine.normalizationDepth);
assertElementsAlmostEqual(dose, reference, 'relative', 0.01);

function test_hardeningFit
machine = matRad_loadMachine(struct('radiationMode', 'photons', 'machine', 'Generic'));
fileName = DoseEngines.matRad_PhotonCollapsedConeEngine.defaultKernelDatabase();
settings = struct('numPolarAngles', 12, 'minRadius', 2.5, 'numScatterExponentials', 1, 'scatterFitRadius', 200);
kernel = matRad_getCollapsedConeKernel(fileName, helper_genericSpectrum(), settings);
[mu0, beta] = DoseEngines.matRad_PhotonCollapsedConeEngine.fitHardening(kernel, machine, 5, 100);
assertTrue(mu0 > 0 && beta > 0);
depths = [30 100 200 300];
reference = DoseEngines.matRad_PhotonCollapsedConeEngine.calcAnalyticalDepthDose(machine, depths);
reference = reference / reference(2);
terma = @(mu, b) @(z) DoseEngines.matRad_PhotonCollapsedConeEngine.termaDepthFactor(mu, b, z);
corrected = DoseEngines.matRad_PhotonCollapsedConeEngine.calcBroadFieldDepthDose(kernel, terma(mu0, beta), depths, 5);
corrected = corrected / corrected(2);
mono = DoseEngines.matRad_PhotonCollapsedConeEngine.calcBroadFieldDepthDose(kernel, terma(machine.data.m, 0), depths, 5);
mono = mono / mono(2);
assertTrue(max(abs(corrected ./ reference - 1)) < 0.02);
assertTrue(max(abs(corrected ./ reference - 1)) < max(abs(mono ./ reference - 1)));
assertElementsAlmostEqual(DoseEngines.matRad_PhotonCollapsedConeEngine.termaDepthFactor(0.005, 0, depths), ...
                          0.005 * exp(-0.005 * depths), 'relative', 1e-14);

function test_hardeningCorrectionOptions
[ct, cst, pln, stf] = helper_waterBox(12, 6, 4, 12);
machine = matRad_loadMachine(pln);
pln.propDoseCalc.hardeningCorrection = 'none';
engine = DoseEngines.matRad_PhotonCollapsedConeEngine(pln);
engine.calcDoseInfluence(ct, cst, stf);
assertEqual(engine.hardeningBeta, 0);
assertEqual(engine.hardeningMu0, machine.data.m);
assertElementsAlmostEqual(engine.termaPerFluence(0, [0; 55]), machine.data.m * exp(-machine.data.m * [0; 55]), 'relative', 1e-10);

% the fitted attenuation is interpolated between the depths of the table
pln.propDoseCalc.hardeningCorrection = 'fit';
engine = DoseEngines.matRad_PhotonCollapsedConeEngine(pln);
engine.calcDoseInfluence(ct, cst, stf);
assertTrue(engine.hardeningBeta > 0);
depths = [3; 47; 333];
expected = DoseEngines.matRad_PhotonCollapsedConeEngine.termaDepthFactor(engine.hardeningMu0, engine.hardeningBeta, depths);
assertElementsAlmostEqual(engine.termaPerFluence(0, depths), expected, 'relative', 2e-4);

for value = {'auto', true}
    pln.propDoseCalc.hardeningCorrection = value{1};
    engine = DoseEngines.matRad_PhotonCollapsedConeEngine(pln);
    assertExceptionThrown(@() engine.calcDoseInfluence(ct, cst, stf));
end

function test_spectralTerma
% a mixture of two energies deposits the energy of its monoenergetic parts
[edkDatabase, ~] = helper_shortRangeDatabase();
edkDatabase.kernels(2) = edkDatabase.kernels(1);
edkDatabase.kernels(2).energy = 4;
edkDatabase.kernels(2).primary = 1.2 * edkDatabase.kernels(1).primary;
edkDatabase.kernels(2).scatter = 0.5 * edkDatabase.kernels(1).scatter;
spectrum = struct('energy', [1 4], 'fluence', [3 1]);
[poly, info] = matRad_combineCollapsedConeKernel(edkDatabase, spectrum);
part = @(k) [sum(k.primary(:)), sum(k.scatter(:))];
assertElementsAlmostEqual(info.kernelEnergyFractions, [part(edkDatabase.kernels(1)); part(edkDatabase.kernels(2))]', 'relative', 1e-12);

depths = [0 100 300];
mu = matRad_FluenceSpectrum.massAttenuation('water', [1 4]) / 10;
terma = matRad_calcCollapsedConeTerma(spectrum, depths, info);
expected = 0.75 * mu(1) * exp(-mu(1) * depths') * part(edkDatabase.kernels(1)) + ...
    0.25 * 4 * mu(2) * exp(-mu(2) * depths') * part(edkDatabase.kernels(2));
assertElementsAlmostEqual(terma, expected, 'relative', 1e-12);
% the hardened beam deposits more of its energy in the primary part
assertTrue(all(diff(terma(:, 1) ./ sum(terma, 2)) > 0));

% energies between and beyond those of the kernels
between = matRad_calcCollapsedConeTerma(struct('energy', 2.5, 'fluence', 1), 0, info);
assertElementsAlmostEqual(between / sum(between), mean(info.kernelEnergyFractions, 2)' / sum(mean(info.kernelEnergyFractions, 2)), 'relative', 1e-12);
beyond = matRad_calcCollapsedConeTerma(struct('energy', 10, 'fluence', 1), 0, info);
assertElementsAlmostEqual(beyond(1) / beyond(2), info.kernelEnergyFractions(1, 2) / info.kernelEnergyFractions(2, 2), 'relative', 1e-12);
assertTrue(isstruct(poly));

function test_spectralTermaOfEngine
% the two TERMAs of the Generic machine: both equal the TERMA at the surface
% for the kernel's own spectrum, the primary part grows with depth and
% shrinks off axis, and the dose at the normalization depth is the machine's
[ct, cst, pln, stf] = helper_waterBox(12, 6, 4, 12);
machine = matRad_loadMachine(pln);
engine = DoseEngines.matRad_PhotonCollapsedConeEngine(pln);
engine.calcDoseInfluence(ct, cst, stf);
assertEqual(engine.hardeningCorrection, 'spectrum');
assertTrue(isempty(engine.hardeningMu0));
assertEqual(size(engine.termaTable.terma, 3), 2);

energy = [sum(engine.kernel.A(:)), sum(engine.kernel.B(:))];
fraction = @(t) t(:, 1) * energy(1) ./ (t * energy');
onAxis = fraction(engine.termaPerFluence(0, [0; 100; 250]));
offAxis = fraction(engine.termaPerFluence(200, [0; 100; 250]));
assertElementsAlmostEqual(onAxis(1), energy(1) / sum(energy), 'absolute', 5e-3);
assertTrue(all(diff(onAxis) > 0.01));
assertTrue(all(offAxis < onAxis - 0.01));

% interpolation between the nodes of the table
spectrum = engine.activeSourceModel.getBinnedSpectrum(0);
depths = [0; 47; 333];
exact = matRad_calcCollapsedConeTerma(spectrum, depths, engine.kernelSpectrumInfo) / sum(spectrum.fluence .* spectrum.energy);
terma = engine.termaPerFluence(0, depths) .* repmat(energy, 3, 1);
assertElementsAlmostEqual(terma, exact, 'relative', 2e-4);

dose = engine.calcBroadFieldDepthDose(engine.kernel, @(z) engine.termaPerFluence(0, z), 100, 6) * engine.normalizationFactor;
assertElementsAlmostEqual(dose, engine.calcAnalyticalDepthDose(machine, 100), 'relative', 1e-12);

function test_twoScatterExponentials
% the spectral correction with two scatter exponentials (one TERMA for both)
[ct, cst, pln, stf] = helper_waterBox(12, 6, 4, 12);
pln.propDoseCalc.kernelSettings.numScatterExponentials = 2;
dij = matRad_calcDoseInfluence(ct, cst, stf, pln);
pln.propDoseCalc.kernelSettings.numScatterExponentials = 1;
reference = matRad_calcDoseInfluence(ct, cst, stf, pln);
dose = full(sum(dij.physicalDose{1}, 2));
reference = full(sum(reference.physicalDose{1}, 2));
ix = reference > 0.2 * max(reference);
assertElementsAlmostEqual(dose(ix), reference(ix), 'relative', 0.03);

function test_energySpectrumSelection
pln = struct('radiationMode', 'photons', 'machine', 'Generic');
machine = helper_removeSpectrum(matRad_loadMachine(pln));
matRad_cfg = MatRad_Config.instance();
spectrumFile = fullfile(matRad_cfg.matRadRoot, 'thirdParty', 'ompMC', 'spectra', 'mohan6.spectrum');

% machine without spectrum: the generic Ali-Rogers spectrum of its nominal
% energy, with flattening filter unless the machine says otherwise
[spectrum, msg] = DoseEngines.matRad_PhotonCollapsedConeEngine.getEnergySpectrum([], machine);
assertFalse(isempty(strfind(msg, 'generic 6 MV flattened')));
helper_assertSameSpectrum(spectrum, matRad_PhotonSpectrumAliRogers.fromPreset('varian6'));
machine.data.energy = 8;
machine.data.hasFlatteningFilter = false;
[spectrum, msg] = DoseEngines.matRad_PhotonCollapsedConeEngine.getEnergySpectrum([], machine);
assertFalse(isempty(strfind(msg, 'flattening filter free')));
helper_assertSameSpectrum(spectrum, matRad_PhotonSpectrumAliRogers.fromNominalEnergy(8, false));
assertTrue(DoseEngines.matRad_PhotonCollapsedConeEngine.isAvailable(pln, machine));
machine.data.energy = 6;

% spectrum of the machine (untyped histogram or typed struct), overruled by
% a given spectrum, spectrum file or spectrum object
machine.data.energySpectrum = struct('energy', [1 2], 'fluence', [1 1]);
[spectrum, msg] = DoseEngines.matRad_PhotonCollapsedConeEngine.getEnergySpectrum([], machine);
assertTrue(isempty(msg));
binned = spectrum.getBinnedSpectrum(0);
assertEqual(binned.energy, [1 2]);
assertEqual(binned.fluence, [0.5 0.5]);
fippel = struct('type', 'fippel', 'l', 0.3, 'b', 0.6, 'minEnergy', 0.1, 'maxEnergy', 6);
machine.data.energySpectrum = fippel;
spectrum = DoseEngines.matRad_PhotonCollapsedConeEngine.getEnergySpectrum([], machine);
assertTrue(isa(spectrum, 'matRad_PhotonSpectrumFippel'));
given = struct('energy', 3, 'fluence', 1);
helper_assertSameSpectrum(DoseEngines.matRad_PhotonCollapsedConeEngine.getEnergySpectrum(given, machine), ...
                          matRad_FluenceSpectrumHistogram(given));
helper_assertSameSpectrum(DoseEngines.matRad_PhotonCollapsedConeEngine.getEnergySpectrum(spectrumFile, machine), ...
                          matRad_FluenceSpectrumHistogram(spectrumFile));
preset = matRad_PhotonSpectrumAliRogers.fromPreset('varian6');
returned = DoseEngines.matRad_PhotonCollapsedConeEngine.getEnergySpectrum(preset, machine);
% the same handle is returned (eq of handles is not available in Octave)
preset.c3 = -1;
assertEqual(returned.c3, -1);

% the engine needs all photons: a primary spectrum is used with a message,
% extra-focal and contamination spectra are rejected
[spectrum, msg] = DoseEngines.matRad_PhotonCollapsedConeEngine.getEnergySpectrum(setfield(given, 'component', 'primary'), machine); %#ok<SFLD>
assertEqual(spectrum.component, 'primary');
assertFalse(isempty(strfind(msg, 'primary photons only')));
[spectrum, msg] = DoseEngines.matRad_PhotonCollapsedConeEngine.getEnergySpectrum(setfield(given, 'component', 'extraFocal'), machine); %#ok<SFLD>
assertTrue(isempty(spectrum));
assertFalse(isempty(strfind(msg, 'extraFocal')));
% the spectra of the machine are stored in machine.data.spectra
machine.data.spectra.total = given;
helper_assertSameSpectrum(DoseEngines.matRad_PhotonCollapsedConeEngine.getEnergySpectrum([], machine), matRad_FluenceSpectrumHistogram(given));

% energies outside 4 to 25 MV need a spectrum
machine = helper_removeSpectrum(machine);
machine.data.energy = 30;
[spectrum, msg] = DoseEngines.matRad_PhotonCollapsedConeEngine.getEnergySpectrum([], machine);
assertTrue(isempty(spectrum));
assertFalse(isempty(strfind(msg, '30 MV')));
assertFalse(DoseEngines.matRad_PhotonCollapsedConeEngine.isAvailable(pln, machine));
pln.propDoseCalc.energySpectrum = given;
assertTrue(DoseEngines.matRad_PhotonCollapsedConeEngine.isAvailable(pln, machine));
pln.propDoseCalc.energySpectrum = fullfile(tempdir(), 'matRad_noSuchSpectrum.spectrum');
assertFalse(DoseEngines.matRad_PhotonCollapsedConeEngine.isAvailable(pln, machine));
pln.propDoseCalc.energySpectrum = struct('type', 'noSuchSpectrumType');
[available, msg] = DoseEngines.matRad_PhotonCollapsedConeEngine.isAvailable(pln, machine);
assertFalse(available);
assertFalse(isempty(msg));
% an electron spectrum cannot be used for the photon TERMA
pln.propDoseCalc.energySpectrum = struct('energy', [1 2], 'fluence', [1 1], 'particle', 'electron');
[available, msg] = DoseEngines.matRad_PhotonCollapsedConeEngine.isAvailable(pln, machine);
assertFalse(available);
assertFalse(isempty(strfind(msg, 'electron')));

function test_energySpectrumUsedByEngine
[ct, cst, pln, stf] = helper_waterBox(12, 6, 4, 12);
pln.propDoseCalc.energySpectrum = struct('energy', 2, 'fluence', 1);
engine = DoseEngines.matRad_PhotonCollapsedConeEngine(pln);
engine.calcDoseInfluence(ct, cst, stf);
info = engine.kernelSpectrumInfo;
assertEqual(info.kernelWeights, double(info.kernelEnergies == 2));
assertEqual(engine.kernel.minRadius, 3);
assertTrue(isa(engine.spectrumModel, 'matRad_FluenceSpectrumHistogram'));

% an analytical spectrum object is binned on its native grid
pln.propDoseCalc.energySpectrum = matRad_PhotonSpectrumAliRogers.fromPreset('varian6');
engine = DoseEngines.matRad_PhotonCollapsedConeEngine(pln);
engine.calcDoseInfluence(ct, cst, stf);
binned = pln.propDoseCalc.energySpectrum.getBinnedSpectrum(0);
assertElementsAlmostEqual(engine.kernelSpectrumInfo.fluence, binned.fluence, 'relative', 1e-12);

% the kernel uses the reference spectrum, which differs from the central
% axis spectrum if the spectrum is softened off axis
softened = matRad_PhotonSpectrumAliRogers(struct('c1', 1.222, 'c2', 5.147, 'c3', -1.186, 'c4', 0.00881, 'electronEnergy', 5.76));
softened.offAxisSoftening = struct('type', 'filter', 'radius', [0 100], 'massThickness', [0 -10]);
pln.propDoseCalc.energySpectrum = softened;
engine = DoseEngines.matRad_PhotonCollapsedConeEngine(pln);
engine.calcDoseInfluence(ct, cst, stf);
reference = softened.getReferenceSpectrum();
assertElementsAlmostEqual(engine.kernelSpectrumInfo.fluence, reference.fluence, 'relative', 1e-12);
assertFalse(isequal(reference.fluence, softened.getBinnedSpectrum(0).fluence));

pln.propDoseCalc.energySpectrum = fullfile(tempdir(), 'matRad_noSuchSpectrum.spectrum');
engine = DoseEngines.matRad_PhotonCollapsedConeEngine(pln);
assertExceptionThrown(@() engine.calcDoseInfluence(ct, cst, stf));

function test_explicitSpectrumWithoutModelSpectrum
% a given spectrum replaces the one of a source model whose spectrum cannot be
% resolved (e.g. nominal energy outside of the generic spectra); without
% spectrum of the model there is no off-axis softening of the TERMA
[ct, cst, pln, stf] = helper_waterBox(12, 6, 4, 12);
machine = matRad_loadMachine(pln);
pln.propDoseCalc.sourceModel = machine.data.sourceModels.tacke;
pln.propDoseCalc.sourceModel.type = 'tacke';
pln.propDoseCalc.sourceModel.spectrum = 'noSuchSpectrum';
assertFalse(DoseEngines.matRad_PhotonCollapsedConeEngine.isAvailable(pln, machine));
engine = DoseEngines.matRad_PhotonCollapsedConeEngine(pln);
assertExceptionThrown(@() engine.calcDoseInfluence(ct, cst, stf));

pln.propDoseCalc.energySpectrum = struct('energy', 2, 'fluence', 1);
assertTrue(DoseEngines.matRad_PhotonCollapsedConeEngine.isAvailable(pln, machine));
engine = DoseEngines.matRad_PhotonCollapsedConeEngine(pln);
dij = engine.calcDoseInfluence(ct, cst, stf);
assertTrue(nnz(dij.physicalDose{1}) > 0);
assertFalse(engine.activeSourceModel.hasSpectrum());
assertElementsAlmostEqual(engine.termaPerFluence(200, 100), engine.termaPerFluence(0, 100), 'relative', 1e-12);
assertEqual(engine.kernelSpectrumInfo.kernelWeights, double(engine.kernelSpectrumInfo.kernelEnergies == 2));

function test_sourceModelOfMachine
% the Generic machine has a Tacke model: the bixel edges are blurred by the
% focal spot projected through the MLC leaf stack and, at the leaf ends,
% by the leaf shape, the TERMA follows its
% fluence in the isocenter plane and the off-axis softening of its
% spectrum, and the kernel uses its reference spectrum
[ct, cst, pln, stf] = helper_waterBox(12, 6, 4, 12);
machine = matRad_loadMachine(pln);
engine = DoseEngines.matRad_PhotonCollapsedConeEngine(pln);
engine.calcDoseInfluence(ct, cst, stf);
model = engine.activeSourceModel;
assertTrue(isa(model, 'matRad_VirtualSourceModelTacke'));
assertTrue(isempty(model.inferredProperties));
SAD = machine.meta.SAD;
mlc = machine.meta.headGeometry.mlc;
magnification = mean((SAD - mlc) ./ mlc);
blur = machine.meta.headGeometry.mlcEdgeBlurFWHM;
assertElementsAlmostEqual(engine.penumbraFWHM, sqrt((model.focalSpotFWHM * magnification).^2 + blur.^2), 'relative', 1e-12);
assertTrue(engine.penumbraFWHM(1) > engine.penumbraFWHM(2));
assertElementsAlmostEqual(engine.fluenceProfile, model.getFluenceProfile(SAD, 1), 'relative', 1e-12);
table = engine.termaTable;
assertTrue(table.radius(end) >= engine.fluenceProfile(end, 1));
% the energy of both kernel parts follows the softening factor, except that the
% energy deposited beyond the radius of the kernels depends on the spectrum
energy = table.terma(:, 1:11, 1) * sum(engine.kernel.A(:)) + table.terma(:, 1:11, 2) * sum(engine.kernel.B(:));
expected = model.getTermaSofteningFactor(atand(table.radius([1 end]) / SAD), table.depth([1 11]));
assertElementsAlmostEqual(energy([1 end], [1 11]) ./ energy([1 1], [1 11]), expected, 'relative', 1e-2);
reference = model.getSpectrum().getReferenceSpectrum();
assertElementsAlmostEqual(engine.kernelSpectrumInfo.fluence, reference.fluence, 'relative', 1e-12);
assertEqual(DoseEngines.matRad_PhotonCollapsedConeEngine.supportedSourceModels, {'tacke'});

% unknown source model types are rejected, a model struct is accepted
pln.propDoseCalc.sourceModel = 'noSuchModel';
engine = DoseEngines.matRad_PhotonCollapsedConeEngine(pln);
assertExceptionThrown(@() engine.calcDoseInfluence(ct, cst, stf));
[available, msg] = DoseEngines.matRad_PhotonCollapsedConeEngine.isAvailable(pln);
assertFalse(available);
assertFalse(isempty(strfind(msg, 'noSuchModel')));
pln.propDoseCalc.sourceModel = struct('type', 'tacke', 'focalSpotFWHM', [1 3]);
engine = DoseEngines.matRad_PhotonCollapsedConeEngine(pln);
engine.calcDoseInfluence(ct, cst, stf);
assertElementsAlmostEqual(engine.penumbraFWHM, sqrt(([1 3] * magnification).^2 + blur.^2), 'relative', 1e-12);
assertEqual(sort(engine.activeSourceModel.inferredProperties), sort({'fluence', 'fluencePlaneDistance', 'fluenceRadius', 'fluenceType'}));
% the inferred dose-shaped fluence is not softened again
assertEqual(engine.hardeningCorrection, 'spectrum');
assertElementsAlmostEqual(engine.termaPerFluence(200, 100), engine.termaPerFluence(0, 100), 'relative', 1e-12);

function test_offAxisSofteningOfTerma
% the TERMA of an off-axis ray is scaled with the softening factor of the
% spectrum at the radius of each voxel, compared to the same model with a dose-shaped fluence table
[ct, cst, pln] = helper_waterBox(24, 6, 4, 12);
pln.propStf.isoCenter = pln.propStf.isoCenter + [60 0 0];
stf = matRad_generateStf(ct, cst, pln);
rayPos = vertcat(stf.ray.rayPos_bev);
[rRay, j] = max(sqrt(rayPos(:, 1).^2 + rayPos(:, 3).^2));
stf.ray = stf.ray(j);
stf.numOfRays = 1;
stf.totalNumOfBixels = 1;
stf.numOfBixelsPerRay = 1;
machine = matRad_loadMachine(pln);
pln.propDoseCalc.hardeningCorrection = 'fit';
engine = DoseEngines.matRad_PhotonCollapsedConeEngine(pln);
dose = engine.calcDoseForward(ct, cst, stf, 1);
pln.propDoseCalc.sourceModel = machine.data.sourceModels.tacke;
pln.propDoseCalc.sourceModel.type = 'tacke';
pln.propDoseCalc.sourceModel.fluenceType = 'dose';
engineDose = DoseEngines.matRad_PhotonCollapsedConeEngine(pln);
doseShaped = engineDose.calcDoseForward(ct, cst, stf, 1);
ix = doseShaped.physicalDose > 0.1 * max(doseShaped.physicalDose(:));
ratio = dose.physicalDose(ix) ./ doseShaped.physicalDose(ix);
table = engine.termaTable;
bounds = interp1(table.radius, table.terma ./ repmat(table.terma(1, :), numel(table.radius), 1), rRay + [-12 12]);
assertTrue(all(ratio > min(bounds(:)) - 1e-3 & ratio < max(bounds(:)) + 1e-3));
assertTrue(max(ratio) - min(ratio) > 1e-3);

function test_sourceModelInferredFromPencilBeamData
% a Tacke model without parameters is inferred from the pencil beam data:
% it reproduces their primary fluence and penumbra (the leaf edge blur of
% the machine is part of the penumbra)
[ct, cst, pln, stf] = helper_waterBox(12, 6, 4, 12);
machine = matRad_loadMachine(pln);
pln.propDoseCalc.sourceModel = struct('type', 'tacke');
engine = DoseEngines.matRad_PhotonCollapsedConeEngine(pln);
engine.calcDoseInfluence(ct, cst, stf);
assertEqual(sort(engine.activeSourceModel.inferredProperties), ...
            sort({'focalSpotFWHM', 'fluence', 'fluencePlaneDistance', 'fluenceRadius', 'fluenceType'}));
assertEqual(engine.hardeningCorrection, 'spectrum');
assertElementsAlmostEqual(engine.termaPerFluence(200, 100), engine.termaPerFluence(0, 100), 'relative', 1e-12);
assertElementsAlmostEqual(engine.penumbraFWHM, machine.data.penumbraFWHMatIso * [1 1], 'relative', 1e-12);
profile = machine.data.primaryFluence;
assertElementsAlmostEqual(interp1(engine.fluenceProfile(:, 1), engine.fluenceProfile(:, 2), profile(:, 1)), profile(:, 2), 'absolute', 1e-14);
r = linspace(0, profile(end, 1), 777)';
assertElementsAlmostEqual(interp1(engine.fluenceProfile(:, 1), engine.fluenceProfile(:, 2), r), ...
                          interp1(profile(:, 1), profile(:, 2), r), 'absolute', 1e-12);
helper_assertSameSpectrum(engine.spectrumModel, matRad_FluenceSpectrum.create(machine.data.spectra.total));

function test_bixelFluence
% the bixel edges can have different penumbrae in x and z
isoLatDists = [0 0; 6 0; 0 6; 6 6];
fluence = DoseEngines.matRad_PhotonCollapsedConeEngine.bixelFluence([1 4], 12, isoLatDists);
edge = @(u, s) 0.5 * (erf((u + 6) / (sqrt(2) * s)) - erf((u - 6) / (sqrt(2) * s)));
assertElementsAlmostEqual(fluence, edge(isoLatDists(:, 1), 1) .* edge(isoLatDists(:, 2), 4), 'relative', 1e-12);
assertElementsAlmostEqual(DoseEngines.matRad_PhotonCollapsedConeEngine.bixelFluence(2, 12, isoLatDists), ...
                          DoseEngines.matRad_PhotonCollapsedConeEngine.bixelFluence([2 2], 12, isoLatDists), 'relative', 1e-14);

function test_invalidKernelSettings
[ct, cst, pln, stf] = helper_waterBox(12, 6, 4, 12);
pln.propDoseCalc.kernelSettings.tilt = 'voxel';
assertExceptionThrown(@() matRad_calcDoseInfluence(ct, cst, stf, pln));
pln.propDoseCalc.kernelSettings.tilt = 'beam';
pln.propDoseCalc.kernelSettings.numAzimuthalAngles = 0;
assertExceptionThrown(@() matRad_calcDoseInfluence(ct, cst, stf, pln));
pln.propDoseCalc.kernelSettings.numAzimuthalAngles = 4;
pln.propDoseCalc.kernelSettings.numPolarAngles = 49;
assertExceptionThrown(@() matRad_calcDoseInfluence(ct, cst, stf, pln));
pln.propDoseCalc.kernelSettings.numPolarAngles = 7;
pln.propDoseCalc.kernelSettings.polarBins = 'uniform';
assertExceptionThrown(@() matRad_calcDoseInfluence(ct, cst, stf, pln));

function test_unknownKernelSettingWarns
% a misspelled field of kernelSettings is not silently ignored
[ct, cst, pln, stf] = helper_waterBox(12, 6, 4, 12);
pln.propDoseCalc.kernelSettings.numPolarAngle = 6;
engine = DoseEngines.matRad_PhotonCollapsedConeEngine(pln);
logEntries = helper_captureLog(@() engine.calcDoseInfluence(ct, cst, stf));
assertTrue(helper_logContains(logEntries, 'WARNING', 'numPolarAngle'));
assertFalse(isfield(engine.kernelSettings, 'numPolarAngle'));
assertEqual(engine.kernel.numPolarAngles, 4);

function test_multiScenarioDijMatchesSingleScenarios
% Every scenario of a worst case dij (setup and range shifts) has to equal
% the same scenario computed alone
[ct, cst, pln, stf] = helper_waterBox(12, 6, 4, 12);
ct.cubeHU{1}(5:6, :, :) = -700;
model = matRad_WorstCaseScenarios(ct);
pln.multScen = model;
dij = matRad_calcDoseInfluence(ct, cst, stf, pln);

nominalIx = model.sub2scenIx(1, 1, 1);
nominalDose = full(dij.physicalDose{nominalIx});
isShift = any(model.isoShift ~= 0, 2);
isRange = model.relRangeShift ~= 0 | model.absRangeShift ~= 0;
assertTrue(any(isShift) && any(isRange));
for s = 1:model.totNumScen
    scenIx = model.scenNum2scenIx(s);
    scenDose = full(dij.physicalDose{scenIx});
    assertTrue(nnz(scenDose) > 0);
    assertTrue(all(isfinite(scenDose(:))) && all(scenDose(:) >= 0));

    pln.multScen = model.extractSingleScenario(s);
    dijRef = matRad_calcDoseInfluence(ct, cst, stf, pln);
    refDose = full(dijRef.physicalDose{1});
    assertElementsAlmostEqual(scenDose, refDose, 'absolute', 1e-6 * max(refDose(:)));

    if isShift(s) || isRange(s)
        assertTrue(max(abs(scenDose(:) - nominalDose(:))) > 1e-3 * max(nominalDose(:)));
    end
end

function test_multiCtScenarioBeamForward
% The beam level forward path has to reproduce dij * w on every CT scenario
[ct, cst, pln, stf] = helper_waterBox(12, 6, 4, 12);
ct.numOfCtScen = 2;
ct.cubeHU{2} = ct.cubeHU{1};
ct.cubeHU{2}(5:6, :, :) = -700;
cst(:, 4) = cellfun(@(c) repmat(c(1), 1, 2), cst(:, 4), 'UniformOutput', false);
pln.multScen = matRad_NominalScenario(ct);
pln.propDoseCalc.beamForward = true;
pln.propDoseCalc.scatterCutOff = 1000;
pln.propDoseCalc.geometricLateralCutOff = 1000;
dij = matRad_calcDoseInfluence(ct, cst, stf, pln);
w = linspace(0.5, 1.5, dij.totalNumOfBixels)';
resultGUI = matRad_calcDoseForward(ct, cst, stf, pln, w);
assertEqual(numel(resultGUI.phaseDose), 2);
for ctScen = 1:2
    doseDij = reshape(full(dij.physicalDose{ctScen} * w), dij.doseGrid.dimensions);
    assertElementsAlmostEqual(resultGUI.phaseDose{ctScen}, doseDij, 'absolute', 1e-10 * max(doseDij(:)));
end
assertTrue(max(abs(resultGUI.phaseDose{2}(:) - resultGUI.phaseDose{1}(:))) > 1e-3 * max(resultGUI.phaseDose{1}(:)));

function test_shiftScenarioBeamForward
% The beam level forward path has to reproduce dij * w in every setup and
% range scenario and return one weight per bixel
[ct, cst, pln, stf] = helper_waterBox(12, 6, 4, 12);
ct.cubeHU{1}(5:6, :, :) = -700;
model = matRad_WorstCaseScenarios(ct);
pln.multScen = model;
pln.propDoseCalc.beamForward = true;
pln.propDoseCalc.scatterCutOff = 1000;
pln.propDoseCalc.geometricLateralCutOff = 1000;
dij = matRad_calcDoseInfluence(ct, cst, stf, pln);
w = linspace(0.5, 1.5, dij.totalNumOfBixels)';
resultGUI = matRad_calcDoseForward(ct, cst, stf, pln, w);
assertElementsAlmostEqual(resultGUI.w, w);
for s = 1:model.totNumScen
    scenIx = model.scenNum2scenIx(s);
    doseDij = reshape(full(dij.physicalDose{scenIx} * w), dij.doseGrid.dimensions);
    doseFwd = resultGUI.(sprintf('physicalDose_scen%d', s));
    assertElementsAlmostEqual(doseFwd, doseDij, 'absolute', 1e-10 * max(doseDij(:)));
end
