function test_suite = test_virtualSourceModels

test_functions = localfunctions();

initTestSuite;

function machine = helper_genericMachine()
machine = matRad_loadMachine(struct('radiationMode', 'photons', 'machine', 'Generic'));

function machine = helper_pencilBeamMachine()
% the Generic machine without source models and spectra
machine = helper_genericMachine();
machine.data = rmfield(machine.data, {'sourceModels', 'spectra'});

function test_availableModels
classList = matRad_VirtualSourceModel.getAvailableModels();
assertTrue(any(strcmp({classList.shortName}, 'tacke')));
assertExceptionThrown(@() matRad_VirtualSourceModel.create(struct('type', 'noSuchModel')));
assertExceptionThrown(@() matRad_VirtualSourceModel.create(42));

function test_genericMachineTacke
% the Tacke model of the ARTISTE 6 MV in photons_Generic.mat
machine = helper_genericMachine();
[model, msg] = matRad_VirtualSourceModel.fromMachine(machine, 'tacke');
assertTrue(isempty(msg));
assertTrue(isempty(model.inferredProperties));
assertEqual(model.focalSpotFWHM, [1.75 1.75]);
assertEqual(model.fluencePlaneDistance, 186.3);
assertEqual(model.spectrum, 'total');
assertEqual(model.fluenceType, 'photon');
assertEqual(model.getSourceFWHM(), [1.75 1.75]);
assertEqual(model.getSpectrum().component, 'total');
assertEqual(model.getElectronSpectrum().particle, 'electron');
assertEqual(model.electronContamination.particleRatio, 0.00156);
% Tacke's contamination: a main part aimed at the target plane and a flat
% part, both discs in the plane of the flattening filter
parts = model.electronContamination.lateralParts;
assertEqual({parts.form}, {'source', 'source'});
assertEqual({parts.aim}, {'target', 'openField'});
assertEqual([parts.planeDistance], [106 106]);
assertEqual([parts.radius], [40 1]);
assertElementsAlmostEqual(parts(1).aimFWHM, sqrt(8 * log(2)) * 10, 'relative', 1e-12);
assertEqual([parts.weight], [1 0.147]);
assertElementsAlmostEqual(model.fittedRadius * 1000 / model.fluencePlaneDistance, 273.00, 'absolute', 0.01);
assertEqual(machine.meta.SCD, 460);
assertEqual(machine.meta.headGeometry.mlc, [357 460]);
% the focal spot blurs the table by 7.6 mm FWHM at the isocenter
assertElementsAlmostEqual(model.getEdgePenumbraFWHM(model.fluencePlaneDistance, 1000), 1.75 * (1000 - 186.3) / 186.3 * [1 1], ...
                          'relative', 1e-12);
% penumbra of a thin edge at the SCD, the focused MLC leaf stack and the Y
% jaws (2.6 and 5.1 mm, as in the pyradvsm forward model)
assertElementsAlmostEqual(model.getEdgePenumbraFWHM(460, 1000), 1.75 * 540 / 460 * [1 1], 'relative', 1e-12);
planes = matRad_VirtualSourceModel.beamletCollimatorPlanes(machine);
assertEqual(planes, [357 460]);
assertElementsAlmostEqual(model.getEdgePenumbraFWHM(planes, 1000), [2.60 2.60], 'absolute', 0.01);
assertElementsAlmostEqual(model.getEdgePenumbraFWHM(machine.meta.headGeometry.jawsY, 1000), [5.11 5.11], 'absolute', 0.01);
assertExceptionThrown(@() model.getEdgePenumbraFWHM([460 357], 1000));
% the beamlet edges add the blur of the leaf ends (x) in quadrature
assertEqual(matRad_VirtualSourceModel.beamletEdgeBlurFWHM(machine), [3.5 0]);
fwhm = model.getBeamletEdgeFWHM(machine, 1000);
assertElementsAlmostEqual(fwhm, sqrt(model.getEdgePenumbraFWHM(planes, 1000).^2 + [3.5 0].^2), 'relative', 1e-12);
assertElementsAlmostEqual(fwhm, [4.36 2.60], 'absolute', 0.01);
assertElementsAlmostEqual(model.getBeamletEdgeFWHM(machine, 500), ...
                          sqrt(model.getEdgePenumbraFWHM(planes, 500).^2 + [1.75 0].^2), 'relative', 1e-12);
noBlur = machine;
noBlur.meta.headGeometry = rmfield(noBlur.meta.headGeometry, 'mlcEdgeBlurFWHM');
assertEqual(model.getBeamletEdgeFWHM(noBlur, 1000), model.getEdgePenumbraFWHM(planes, 1000));
noBlur.meta.headGeometry.mlcEdgeBlurFWHM = 2;
assertEqual(matRad_VirtualSourceModel.beamletEdgeBlurFWHM(noBlur), [2 2]);
noBlur.meta.headGeometry.mlcEdgeBlurFWHM = -1;
assertExceptionThrown(@() matRad_VirtualSourceModel.beamletEdgeBlurFWHM(noBlur));
% in its own plane the fluence is the table, below it the blurred table
zero = zeros(size(model.fluenceRadius));
assertElementsAlmostEqual(model.getFluence(model.fluenceRadius, zero, model.fluencePlaneDistance), model.fluence, 'absolute', 1e-14);
r = [0 100 170];
phi = model.getFluence(r, [0 0 0], 1000);
assertElementsAlmostEqual(phi, interp1(model.fluenceRadius * 1000 / 186.3, model.fluence, r), 'absolute', 0.01);
assertElementsAlmostEqual(model.getFluence(r / sqrt(2), r / sqrt(2), 1000), phi, 'relative', 1e-12);
% the blur lowers the shoulder of the table, where its fall-off steepens
rEdge = 240.4;
assertTrue(model.getFluence(rEdge, 0, 1000) < interp1(model.fluenceRadius * 1000 / 186.3, model.fluence, rEdge) - 0.01);
% the radial profile reproduces the fluence and reaches beyond the table
profile = model.getFluenceProfile(1000, 1);
assertTrue(max(diff(profile(:, 1))) <= 1 + 1e-12);
assertTrue(profile(end, 1) > model.fluenceRadius(end) * 1000 / 186.3);
assertElementsAlmostEqual(interp1(profile(:, 1), profile(:, 2), r), phi, 'absolute', 1e-3);
% the output correction plays the role of the head scatter factor
assertEqual(model.getOutputCorrection(100), 1);
assertElementsAlmostEqual(model.getOutputCorrection([2 45 1000]), [1.001 0.5 * (0.957 + 0.965) 1.018], 'absolute', 1e-12);
% struct round trip
copy = matRad_VirtualSourceModel.create(struct(model), machine);
assertEqual(struct(copy), struct(model));
stored = machine.data.sourceModels.tacke;
assertFalse(isfield(stored, 'type'));
assertEqual(rmfield(struct(model), 'type'), stored);

function test_inferredFromPencilBeamData
% without source model, the Tacke model is inferred: the fluence is the
% primary fluence in the isocenter plane (a dose profile, so the spectrum
% does not soften off axis) and the focal spot the penumbra without the
% leaf edge blur projected back through the beamlet collimator, so that the
% penumbra of the beamlet edges equals penumbraFWHMatIso on both axes
machine = helper_pencilBeamMachine();
[model, msg] = matRad_VirtualSourceModel.select(machine, [], {'tacke'}, 'test engine');
assertEqual(sort(model.inferredProperties), sort({'focalSpotFWHM', 'fluence', 'fluencePlaneDistance', 'fluenceRadius', 'fluenceType'}));
assertFalse(isempty(strfind(msg, 'inferred')));
assertFalse(isempty(strfind(msg, 'generic 6 MV')));
assertEqual(model.fluenceType, 'dose');
SAD = machine.meta.SAD;
planes = matRad_VirtualSourceModel.beamletCollimatorPlanes(machine);
blur = machine.meta.headGeometry.mlcEdgeBlurFWHM;
penumbra = machine.data.penumbraFWHMatIso;
assertElementsAlmostEqual(model.focalSpotFWHM, sqrt(penumbra^2 - blur.^2) / mean((SAD - planes) ./ planes), 'relative', 1e-12);
assertElementsAlmostEqual(model.getBeamletEdgeFWHM(machine, SAD), penumbra * [1 1], 'relative', 1e-12);
assertTrue(model.focalSpotFWHM(1) < model.focalSpotFWHM(2));
assertEqual(model.fluencePlaneDistance, SAD);
r = linspace(0, 300, 61);
profile = machine.data.primaryFluence;
assertElementsAlmostEqual(model.getFluence(r, zeros(size(r)), SAD), interp1(profile(:, 1), profile(:, 2), r), 'absolute', 1e-14);
assertTrue(isempty(model.electronContamination));
assertExceptionThrown(@() model.getElectronSpectrum());
% the dose-shaped fluence has the reference spectrum at every angle
reference = model.getSpectrum().getReferenceSpectrum();
assertEqual(model.getBinnedSpectrum(10).fluence, reference.fluence);
assertEqual(model.getTermaSofteningFactor([0 5 10], [0 100 300]), ones(3));
% a machine without head geometry uses the thin edge at the SCD
SCD = machine.meta.SCD;
noHead = machine;
noHead.meta = rmfield(noHead.meta, 'headGeometry');
assertEqual(matRad_VirtualSourceModel.beamletCollimatorPlanes(noHead), [SCD SCD]);
model = matRad_VirtualSourceModel.fromMachine(noHead, 'tacke');
assertElementsAlmostEqual(model.focalSpotFWHM, machine.data.penumbraFWHMatIso * SCD / (SAD - SCD) * [1 1], 'relative', 1e-12);
% without penumbra 5 mm are assumed
machine.data = rmfield(machine.data, 'penumbraFWHMatIso');
[model, msg] = matRad_VirtualSourceModel.fromMachine(machine, 'tacke');
assertElementsAlmostEqual(model.getBeamletEdgeFWHM(machine, SAD), [5 5], 'relative', 1e-12);
assertFalse(isempty(strfind(msg, '5 mm')));
% a leaf edge blur as large as the penumbra leaves no focal spot
machine.meta.headGeometry.mlcEdgeBlurFWHM = [5 0];
assertExceptionThrown(@() matRad_VirtualSourceModel.fromMachine(machine, 'tacke'));
% given parameters are kept, only the missing ones are inferred
machine = helper_pencilBeamMachine();
model = matRad_VirtualSourceModel.create(struct('type', 'tacke', 'focalSpotFWHM', 2), machine);
assertEqual(model.focalSpotFWHM, [2 2]);
assertEqual(sort(model.inferredProperties), sort({'fluence', 'fluencePlaneDistance', 'fluenceRadius', 'fluenceType'}));
% a machine without collimator or primary fluence cannot infer the model
noSCD = noHead;
noSCD.meta = rmfield(noSCD.meta, 'SCD');
assertExceptionThrown(@() matRad_VirtualSourceModel.fromMachine(noSCD, 'tacke'));
noFluence = machine;
noFluence.data = rmfield(noFluence.data, 'primaryFluence');
assertExceptionThrown(@() matRad_VirtualSourceModel.fromMachine(noFluence, 'tacke'));

function test_selectForEngine
% the engine's preference list, a requested type, struct or object
machine = helper_genericMachine();
model = matRad_VirtualSourceModel.select(machine, [], {'tacke'});
assertTrue(isa(model, 'matRad_VirtualSourceModelTacke'));
assertTrue(isempty(model.inferredProperties));
model = matRad_VirtualSourceModel.select(machine, 'tacke', {'tacke'});
assertEqual(model.focalSpotFWHM, [1.75 1.75]);
model = matRad_VirtualSourceModel.select(machine, struct('type', 'tacke', 'focalSpotFWHM', [1 2]), {'tacke'});
assertEqual(model.focalSpotFWHM, [1 2]);
given = matRad_VirtualSourceModelTacke(struct('focalSpotFWHM', 3));
model = matRad_VirtualSourceModel.select(machine, given, {'tacke'});
assertEqual(model.focalSpotFWHM, [3 3]);
assertTrue(model.isBound);
assertExceptionThrown(@() matRad_VirtualSourceModel.select(machine, 'noSuchModel', {'tacke'}));
assertExceptionThrown(@() matRad_VirtualSourceModel.select(machine, 'tacke', {'fippel'}));
assertExceptionThrown(@() matRad_VirtualSourceModel.select(machine, [], {}));
assertExceptionThrown(@() matRad_VirtualSourceModel.select(machine, 42, {'tacke'}));
% a stored model of another type name is rejected
machine.data.sourceModels.tacke.type = 'fippel';
assertExceptionThrown(@() matRad_VirtualSourceModel.fromMachine(machine, 'tacke'));
% photon models do not describe ion machines
ions = matRad_loadMachine(struct('radiationMode', 'protons', 'machine', 'Generic'));
assertExceptionThrown(@() matRad_VirtualSourceModel.create(struct('type', 'tacke', 'focalSpotFWHM', 1), ions));

function test_spectrumOfModel
% the spectrum is referenced by id or given directly; a missing spectrum is
% reported when it is requested, so that engines with a spectrum of their
% own can use the model
machine = helper_genericMachine();
model = matRad_VirtualSourceModel.create(struct('type', 'tacke', 'spectrum', 'primary'), machine);
assertEqual(model.getSpectrum().component, 'primary');
model = matRad_VirtualSourceModel.create(struct('type', 'tacke', 'spectrum', struct('energy', 2, 'fluence', 1)), machine);
assertEqual(model.getSpectrum().getBinnedSpectrum().energy, 2);
model = matRad_VirtualSourceModel.create(struct('type', 'tacke', 'spectrum', 'noSuchSpectrum'), machine);
assertExceptionThrown(@() model.getSpectrum());
assertExceptionThrown(@() matRad_VirtualSourceModel.create(struct('type', 'tacke', 'spectrum', 'extraFocal'), machine));
assertExceptionThrown(@() matRad_VirtualSourceModel.create(struct('type', 'tacke', 'spectrum', 'electronContamination'), machine));
% an unbound model cannot be evaluated
model = matRad_VirtualSourceModelTacke(struct('focalSpotFWHM', 1));
assertFalse(model.isBound);
assertExceptionThrown(@() model.getSpectrum());
assertExceptionThrown(@() model.getFluence(0, 0, 1000));

function test_deviceEdges
machine = helper_genericMachine();
model = matRad_VirtualSourceModel.fromMachine(machine, 'tacke');
SAD = machine.meta.SAD;
mlc = matRad_BeamLimitingDevice.create(struct('type', 'mlc', 'orientation', 'X', 'leafBoundaries', [-5 5], 'leafPositions', [-5 5]));
fwhm = model.getDeviceEdgeFWHM(machine, mlc, SAD);
assertElementsAlmostEqual(fwhm, model.getBeamletEdgeFWHM(machine, SAD), 'absolute', 1e-10);

% leaves along y swap the leaf ends and sides, a quarter turn the spot axes
blur = matRad_VirtualSourceModel.beamletEdgeBlurFWHM(machine);
spot = model.getEdgePenumbraFWHM(matRad_VirtualSourceModel.beamletCollimatorPlanes(machine), SAD) .* [1 1];
mlc.orientation = 'Y';
assertElementsAlmostEqual(model.getDeviceEdgeFWHM(machine, mlc, SAD), sqrt(spot.^2 + fliplr(blur).^2), 'absolute', 1e-10);
assertElementsAlmostEqual(model.getDeviceEdgeFWHM(machine, mlc, SAD, 90), sqrt(fliplr(spot).^2 + fliplr(blur).^2), 'absolute', 1e-10);

% jaws use their own distance and have no leaf blur
jaws = matRad_BeamLimitingDevice.create(struct('type', 'jaws', 'orientation', 'Y', 'positions', [-5 5]));
planes = machine.meta.headGeometry.jawsY;
assertElementsAlmostEqual(matRad_VirtualSourceModel.deviceCollimatorPlanes(machine, jaws), planes);
assertElementsAlmostEqual(model.getDeviceEdgeFWHM(machine, jaws, SAD), model.getEdgePenumbraFWHM(planes, SAD) .* [1 1], 'absolute', 1e-10);
% without jaws along x, the planes of the beamlet collimator are used
jaws.orientation = 'X';
assertEqual(matRad_VirtualSourceModel.deviceCollimatorPlanes(machine, jaws), matRad_VirtualSourceModel.beamletCollimatorPlanes(machine));

function test_invalidParameters
tacke = @(parameters) matRad_VirtualSourceModelTacke(parameters);
assertExceptionThrown(@() tacke(struct('focalSpotFWHM', -1)));
assertExceptionThrown(@() tacke(struct('focalSpotFWHM', [1 2 3])));
assertExceptionThrown(@() tacke(struct('spectrum', 42)));
assertExceptionThrown(@() tacke(struct('fluence', [1 1], 'fluenceRadius', [0 1])));
assertExceptionThrown(@() tacke(struct('fluencePlaneDistance', 100, 'fluenceRadius', [1 2], 'fluence', [1 1])));
assertExceptionThrown(@() tacke(struct('fluencePlaneDistance', 100, 'fluenceRadius', [0 1], 'fluence', [0 1])));
assertExceptionThrown(@() tacke(struct('fittedRadius', 0)));
assertExceptionThrown(@() tacke(struct('fluenceType', 'energy')));
assertExceptionThrown(@() tacke(struct('electronContamination', struct('spectrum', 'electrons'))));
assertExceptionThrown(@() tacke(struct('electronContamination', struct('spectrum', 'electrons', 'particleRatio', -1))));
% the flat layout without lateral parts is not a particle source
assertExceptionThrown(@() tacke(struct('electronContamination', struct('spectrum', 'electrons', 'particleRatio', 0.001, ...
                                                                       'planeDistance', 106, 'discRadius', 40))));
generic = helper_genericMachine();
electrons = generic.data.sourceModels.tacke.electronContamination;
electrons.particleRatio = [];
assertExceptionThrown(@() tacke(struct('electronContamination', electrons)));
electrons.particleRatio = 0.001;
electrons.spectrum = 42;
assertExceptionThrown(@() tacke(struct('electronContamination', electrons)));
% an unbound model has no electron spectrum yet
unbound = tacke(struct());
assertExceptionThrown(@() unbound.getElectronSpectrum());
assertExceptionThrown(@() tacke(struct('outputCorrection', struct('fieldSize', [100 50], 'factor', [1 1]))));
assertExceptionThrown(@() tacke(struct('provenance', 42)));
assertExceptionThrown(@() tacke(42));
model = tacke(struct('outputCorrection', struct('fieldSize', 100, 'factor', 0.98)));
assertEqual(model.getOutputCorrection([10 100 400]), 0.98 * [1 1 1]);
% a contamination spectrum of photons is rejected
machine = helper_genericMachine();
machine.data.spectra.electronContamination.particle = 'photon';
assertExceptionThrown(@() matRad_VirtualSourceModel.fromMachine(machine, 'tacke'));

function test_offAxisSoftening
% the photon fluence of the Generic model belongs to a spectrum that
% softens off axis: the TERMA per photon falls off axis and with depth
% relative to the central axis spectrum
machine = helper_genericMachine();
model = matRad_VirtualSourceModel.fromMachine(machine, 'tacke');
angles = atand([0 57 113 226] / 1000);
factor = model.getTermaSofteningFactor(angles, [0 100 200]);
assertEqual(size(factor), [4 3]);
assertEqual(factor(1, :), [1 1 1]);
assertTrue(all(all(diff(factor, 1, 1) < 0)));
assertTrue(all(all(diff(factor(2:end, :), 1, 2) < 0)));
% about the dose error of the pyradvsm water engine without softening
% (13 % at 113 mm, 20 % at 226 mm in the isocenter plane, depth 15 mm)
assertElementsAlmostEqual(factor(3:4, 1)', [0.90 0.85], 'absolute', 0.02);
spectrum = model.getBinnedSpectrum(angles(4));
assertTrue(sum(spectrum.fluence .* spectrum.energy) < model.getSpectrum().meanEnergy(0));
% water attenuation of the kernel database
mu = matRad_FluenceSpectrum.massAttenuation('water', [0.1 1 1.1180 6]);
assertElementsAlmostEqual(mu, [0.1707 0.07072 sqrt(0.07072 * 0.06323) 0.0277], 'relative', 1e-3);

function test_radialGaussianBlur
% the blur of a Gaussian table is the Gaussian of the summed variances
a = 5;
sigma = 2;
knots = 0:0.05:60;
q = 0:0.5:20;
phi = matRad_VirtualSourceModelTacke.radialGaussianBlur(knots, exp(-knots.^2 / (2 * a^2)), q, sigma);
expected = a^2 / (a^2 + sigma^2) * exp(-q.^2 / (2 * (a^2 + sigma^2)));
assertElementsAlmostEqual(phi, expected, 'absolute', 1e-4);
assertEqual(size(phi), size(q));
% a uniform disc keeps its value far inside and halves at its edge
phi = matRad_VirtualSourceModelTacke.radialGaussianBlur([0 50], [1 1], [0 50 70]', 1);
assertElementsAlmostEqual(phi, [1; 0.5; 0], 'absolute', 0.01);
% without blur the table is interpolated and zero beyond
assertEqual(matRad_VirtualSourceModelTacke.radialGaussianBlur([0 10], [1 0.5], [5 20], 0), [0.75 0]);

function phi = helper_fullTableBlur(knots, values, radius, sigma)
% quadrature over all nodes of the table for every radius
nodes = unique([knots 0:sigma / 10:knots(end)]);
widths = diff(nodes);
weights = ([widths 0] + [0 widths]) / 2 .* interp1(knots, values, nodes, 'linear', 0) .* nodes / sigma^2;
phi = zeros(size(radius));
for i = 1:numel(radius)
    r = radius(i);
    phi(i) = sum(weights .* exp(-(r - nodes).^2 / (2 * sigma^2)) .* besseli(0, r * nodes / sigma^2, 1));
end

function test_radialGaussianBlurWindow
% the nodes around each radius give the same values as the whole table
knots = [0 0.3 7 20.05 50 120];
values = [1 1.02 1.05 0.9 0.4 0.1];
for sigma = [40 2 0.05]
    around = knots' + sigma * [-9.5 -3 -0.33 0 0.05 1 8.99 9.5];
    radius = [around(around >= 0); 3.21; 85; 120 + 20 * sigma; 1000];
    phi = matRad_VirtualSourceModelTacke.radialGaussianBlur(knots, values, radius, sigma);
    assertElementsAlmostEqual(phi, helper_fullTableBlur(knots, values, radius, sigma), 'absolute', 1e-12);
end

function test_fluenceCloseToFluencePlane
% the blur vanishes at the fluence plane, which must not refine the
% quadrature without bound: the whole table would need 4.7e9 nodes at the
% first and 4.7e6 nodes at the last distance
model = matRad_VirtualSourceModelTacke(struct('focalSpotFWHM', 1, 'fluencePlaneDistance', 1000, 'fluenceRadius', [0 200], 'fluence', [1 0]));
model.bindToMachine(struct('meta', struct('radiationMode', 'photons', 'SAD', 1000), 'data', struct()));
x = [0 1 50 100 199 210];
for distance = [1000.001 999.999 1000 1000 + 1e-7 1001]
    phi = model.getFluence(x, zeros(size(x)), distance);
    % the trapezoidal rule is off by 8e-4 on the axis
    assertElementsAlmostEqual(phi, max(0, 1 - x * 1000 / distance / 200), 'absolute', 1e-3);
end
