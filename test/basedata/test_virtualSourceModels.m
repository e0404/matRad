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
assertEqual(model.getSpectrum().component, 'total');
assertEqual(model.getElectronSpectrum().particle, 'electron');
assertEqual(model.electronContamination.particleRatio, 0.00156);
assertElementsAlmostEqual(model.fittedRadius * 1000 / model.fluencePlaneDistance, 254.56, 'absolute', 0.01);
assertEqual(machine.meta.SCD, 460);
assertEqual(machine.meta.headGeometry.mlc, [357 460]);
% the focal spot blurs the table by 7.6 mm FWHM at the isocenter
assertElementsAlmostEqual(model.getProjectedFocalSpotFWHM(model.fluencePlaneDistance, 1000), 1.75 * (1000 - 186.3) / 186.3 * [1 1], ...
                          'relative', 1e-12);
assertElementsAlmostEqual(model.getProjectedFocalSpotFWHM(460, 1000), 1.75 * 540 / 460 * [1 1], 'relative', 1e-12);
% in its own plane the fluence is the table, below it the blurred table
assertElementsAlmostEqual(model.getFluence(model.fluenceRadius, model.fluencePlaneDistance), model.fluence, 'absolute', 1e-14);
r = [0 100 170];
phi = model.getFluence(r, 1000);
assertElementsAlmostEqual(phi, interp1(model.fluenceRadius * 1000 / 186.3, model.fluence, r), 'absolute', 0.01);
% the blur lowers the steep fall-off of the table
rEdge = model.fittedRadius * 1000 / model.fluencePlaneDistance;
assertTrue(model.getFluence(rEdge, 1000) < interp1(model.fluenceRadius, model.fluence, model.fittedRadius) - 0.02);
% the output correction plays the role of the head scatter factor
assertEqual(model.getOutputCorrection(100), 1);
assertElementsAlmostEqual(model.getOutputCorrection([2 45 1000]), [0.976 0.5 * (0.956 + 0.965) 1.019], 'absolute', 1e-12);
% struct round trip
copy = matRad_VirtualSourceModel.create(struct(model), machine);
assertEqual(struct(copy), struct(model));
stored = machine.data.sourceModels.tacke;
assertFalse(isfield(stored, 'type'));
assertEqual(rmfield(struct(model), 'type'), stored);

function test_inferredFromPencilBeamData
% without source model, the Tacke model is inferred: the fluence is the
% primary fluence in the isocenter plane and the focal spot the penumbra
% projected back through the collimator, so that the projected penumbra
% equals penumbraFWHMatIso
machine = helper_pencilBeamMachine();
[model, msg] = matRad_VirtualSourceModel.select(machine, [], {'tacke'}, 'test engine');
assertEqual(sort(model.inferredProperties), sort({'focalSpotFWHM', 'fluence', 'fluencePlaneDistance', 'fluenceRadius'}));
assertFalse(isempty(strfind(msg, 'inferred')));
assertFalse(isempty(strfind(msg, 'generic 6 MV')));
SAD = machine.meta.SAD;
SCD = machine.meta.SCD;
assertElementsAlmostEqual(model.focalSpotFWHM, machine.data.penumbraFWHMatIso * SCD / (SAD - SCD) * [1 1], 'relative', 1e-12);
assertElementsAlmostEqual(model.getProjectedFocalSpotFWHM(SCD, SAD), machine.data.penumbraFWHMatIso * [1 1], 'relative', 1e-12);
assertEqual(model.fluencePlaneDistance, SAD);
r = linspace(0, 300, 61);
profile = machine.data.primaryFluence;
assertElementsAlmostEqual(model.getFluence(r, SAD), interp1(profile(:, 1), profile(:, 2), r), 'absolute', 1e-14);
assertTrue(isempty(model.electronContamination));
assertExceptionThrown(@() model.getElectronSpectrum());
% without penumbra 5 mm are assumed
machine.data = rmfield(machine.data, 'penumbraFWHMatIso');
[model, msg] = matRad_VirtualSourceModel.fromMachine(machine, 'tacke');
assertElementsAlmostEqual(model.getProjectedFocalSpotFWHM(SCD, SAD), [5 5], 'relative', 1e-12);
assertFalse(isempty(strfind(msg, '5 mm')));
% given parameters are kept, only the missing ones are inferred
machine = helper_pencilBeamMachine();
model = matRad_VirtualSourceModel.create(struct('type', 'tacke', 'focalSpotFWHM', 2), machine);
assertEqual(model.focalSpotFWHM, [2 2]);
assertEqual(sort(model.inferredProperties), sort({'fluence', 'fluencePlaneDistance', 'fluenceRadius'}));
% a machine without SCD or primary fluence cannot infer the model
noSCD = machine;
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
assertExceptionThrown(@() model.getFluence(0, 1000));

function test_invalidParameters
tacke = @(parameters) matRad_VirtualSourceModelTacke(parameters);
assertExceptionThrown(@() tacke(struct('focalSpotFWHM', -1)));
assertExceptionThrown(@() tacke(struct('focalSpotFWHM', [1 2 3])));
assertExceptionThrown(@() tacke(struct('spectrum', 42)));
assertExceptionThrown(@() tacke(struct('fluence', [1 1], 'fluenceRadius', [0 1])));
assertExceptionThrown(@() tacke(struct('fluencePlaneDistance', 100, 'fluenceRadius', [1 2], 'fluence', [1 1])));
assertExceptionThrown(@() tacke(struct('fluencePlaneDistance', 100, 'fluenceRadius', [0 1], 'fluence', [0 1])));
assertExceptionThrown(@() tacke(struct('fittedRadius', 0)));
assertExceptionThrown(@() tacke(struct('electronContamination', struct('spectrum', 'electrons'))));
assertExceptionThrown(@() tacke(struct('electronContamination', struct('spectrum', 'electrons', 'particleRatio', -1))));
assertExceptionThrown(@() tacke(struct('outputCorrection', struct('fieldSize', [100 50], 'factor', [1 1]))));
assertExceptionThrown(@() tacke(struct('provenance', 42)));
assertExceptionThrown(@() tacke(42));
model = tacke(struct('outputCorrection', struct('fieldSize', 100, 'factor', 0.98)));
assertEqual(model.getOutputCorrection([10 100 400]), 0.98 * [1 1 1]);
% a contamination spectrum of photons is rejected
machine = helper_genericMachine();
machine.data.spectra.electronContamination.particle = 'photon';
assertExceptionThrown(@() matRad_VirtualSourceModel.fromMachine(machine, 'tacke'));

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
