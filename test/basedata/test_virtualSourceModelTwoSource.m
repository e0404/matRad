function test_suite = test_virtualSourceModelTwoSource

test_functions = localfunctions();

initTestSuite;

function machine = helper_genericMachine()
machine = matRad_loadMachine(struct('radiationMode', 'photons', 'machine', 'Generic'));

function parameters = helper_parameters(machine)
% the two-source parameters of the Generic machine with the field type
parameters = machine.data.sourceModels.twoSource;
parameters.type = 'twoSource';

function phi = helper_squareField(model, machine, side)
% photon fluence per source on the central axis at 1000 mm of a square
% field of side [mm] at the isocenter
apertures = matRad_VirtualSourceModel.rectangularFieldApertures(machine, side / 2 * [-1 1], side / 2 * [-1 1]);
phi = model.getPhotonFluence(0, 0, 1000, apertures);

function test_genericMachineTwoSource
% the two-source model of the ARTISTE 6 MV in photons_Generic.mat
machine = helper_genericMachine();
classList = matRad_VirtualSourceModel.getAvailableModels();
assertTrue(any(strcmp({classList.shortName}, 'twoSource')));
[model, msg] = matRad_VirtualSourceModel.fromMachine(machine, 'twoSource');
assertTrue(isa(model, 'matRad_VirtualSourceModelTwoSource'));
assertTrue(isempty(msg));
assertEqual({model.photonSources.name}, {'primary', 'extraFocal'});
assertEqual(model.getPrimarySourceIndex(), 1);
assertEqual(model.photonSources(2).planeDistance, 106);
assertEqual(model.photonSources(2).weight, 0.135);
assertEqual(model.getSourceFWHM(), [1.58 1.58]);
assertEqual(model.getSpectrum().component, 'primary');
assertEqual(model.getSourceSpectrum(2).component, 'extraFocal');
assertTrue(model.getSpectrum().hasOffAxisModel());
assertFalse(model.getSourceSpectrum(2).hasOffAxisModel());
assertEqual(model.getElectronSpectrum().particle, 'electron');
assertTrue(isempty(model.outputCorrection));
assertEqual(model.getOutputCorrection(100), 1);
% the electron contamination carries the Tacke values in parts
tacke = machine.data.sourceModels.tacke.electronContamination;
electrons = model.electronContamination;
assertEqual(electrons.particleRatio, tacke.particleRatio);
assertEqual({electrons.parts.aim}, {'target', 'openField'});
assertEqual([electrons.parts.radius], [tacke.discRadius tacke.flatDiscRadius]);
assertElementsAlmostEqual(electrons.parts(1).aimFWHM, 2.3548 * tacke.targetSigma, 'relative', 1e-12);
% the primary spectrum softens off axis, so does the TERMA factor
factor = model.getTermaSofteningFactor([0 10], 100);
assertElementsAlmostEqual(factor(1), 1, 'relative', 1e-12);
assertTrue(factor(2) < 1);
% edge penumbra of the primary spot through the leaf stack and the jaws
planes = matRad_VirtualSourceModel.beamletCollimatorPlanes(machine);
assertElementsAlmostEqual(model.getEdgePenumbraFWHM(planes, 1000), 1.58 * mean((1000 - planes) ./ planes) * [1 1], 'relative', 1e-12);
assertElementsAlmostEqual(model.getBeamletEdgeFWHM(machine, 1000), sqrt(model.getEdgePenumbraFWHM(planes, 1000).^2 + [3.5 0].^2), ...
                          'relative', 1e-12);
% the model survives the round trip through a struct
copy = matRad_VirtualSourceModel.create(struct(model), machine);
assertEqual(struct(copy), struct(model));
assertEqual(rmfield(struct(model), 'type'), machine.data.sourceModels.twoSource);

function test_inAirHeadScatter
% extra-focal share of the photon fluence and head scatter factor on the
% central axis at 1000 mm of square fields (specification of the model)
machine = helper_genericMachine();
model = matRad_VirtualSourceModel.fromMachine(machine, 'twoSource');
sides = [20 30 40 50 60 80 100 150 200 300 400];
share = [0.0080 0.0171 0.0285 0.0412 0.0542 0.0786 0.0982 0.1271 0.1387 0.1442 0.1445];
headScatter = [0.909 0.918 0.928 0.941 0.953 0.979 1.000 1.033 1.047 1.054 1.054];
reference = sum(helper_squareField(model, machine, 100));
for i = 1:numel(sides)
    phi = helper_squareField(model, machine, sides(i));
    assertElementsAlmostEqual(phi(2) / sum(phi), share(i), 'absolute', 2e-4);
    assertElementsAlmostEqual(sum(phi) / reference, headScatter(i), 'absolute', 1.5e-3);
end
% an open beam sees both sources completely
phi = model.getPhotonFluence(0, 0, 1000);
assertElementsAlmostEqual(phi, [1 0.135 * (1000 / 894)^2], 'relative', 1e-12);
assertElementsAlmostEqual(phi(2) / sum(phi), 0.1445, 'absolute', 1e-4);
% the extra-focal source is no Gaussian beyond its plane
assertExceptionThrown(@() model.getPhotonFluence(0, 0, 100));

function test_visibleSourceMass
% visible mass of the primary spot at the projection of a thin edge, and of
% a point source
machine = helper_genericMachine();
machine.meta.headGeometry = struct('mlc', 400);
parameters = helper_parameters(machine);
model = matRad_VirtualSourceModel.create(parameters, machine);
apertures = matRad_VirtualSourceModel.rectangularFieldApertures(machine, [-20 30], [-50 50]);
assertEqual(numel(apertures), 1);
% the projected edge of x = 30 mm at the isocenter lies at 24 mm at 800 mm
assertElementsAlmostEqual(model.getVisibleSourceMass(1, 24, 0, 800, apertures), 0.5, 'absolute', 1e-6);
assertElementsAlmostEqual(model.getVisibleSourceMass(1, [0; 100], [0; 0], 800, apertures), [1; 0], 'absolute', 1e-9);
mass = model.getVisibleSourceMass(1, [23 25], [0 0], 800, apertures);
assertTrue(mass(1) > 0.5 && mass(2) < 0.5);
assertElementsAlmostEqual(mass(1) + mass(2), 1, 'absolute', 1e-12);
parameters.photonSources(1).fwhm = 0;
model = matRad_VirtualSourceModel.create(parameters, machine);
assertEqual(model.getVisibleSourceMass(1, [23 24 25], [0 0 0], 800, apertures), [1 0.5 0]);
% machines without head geometry use a thin collimator at the SCD
noHead = rmfield(machine.meta, 'headGeometry');
apertures = matRad_VirtualSourceModel.rectangularFieldApertures(struct('meta', noHead), [-10 10], [-10 10]);
assertEqual(apertures.planes, [460 460]);
assertEqual(apertures.y, [-10 10]);

function test_intensityProfile
% the table and horn forms with their continuation to zero
machine = helper_genericMachine();
model = matRad_VirtualSourceModel.fromMachine(machine, 'twoSource');
intensity = model.photonSources(1).intensity;
assertEqual(model.getSourceIntensity(1, intensity.radius), intensity.value);
assertEqual(model.getSourceIntensity(1, 400), 0);
assertEqual(model.getSourceIntensity(2, [0 300]), [1 1]);
% the fluence of the primary at the isocenter radius of the ray
assertElementsAlmostEqual(model.getFluence([127.3 0] * 0.9, [0 0], 900), [1.2532 1], 'relative', 1e-12);
profile = model.getFluenceProfile(1000, 5);
assertEqual(profile(end, :), [350 0]);
assertTrue(all(ismember(intensity.radius, profile(:, 1))));
assertTrue(max(diff(profile(:, 1))) <= 5);
% a table that does not end at zero continues with its end slope
table = struct('form', 'table', 'radius', [0 100 200], 'value', [1 1.2 0.8]);
assertElementsAlmostEqual(matRad_VirtualSourceModelTwoSource.evaluateIntensity(table, [50 250 300 500]), [1.1 0.6 0.4 0], ...
                          'absolute', 1e-12);
% horn 1 - 0.1 rho^2: 0.6 at R = 200 mm, slope -0.004 / mm, zero at 350 mm
horn = struct('form', 'horn', 'coefficients', -0.1, 'cutoffRadius', 200);
assertElementsAlmostEqual(matRad_VirtualSourceModelTwoSource.evaluateIntensity(horn, [100 200 300 400]), [0.9 0.6 0.2 0], ...
                          'absolute', 1e-12);
assertEqual(matRad_VirtualSourceModelTwoSource.evaluateIntensity([], [0 1000]), [1 1]);
parameters = helper_parameters(machine);
parameters.photonSources(1).intensity = horn;
model = matRad_VirtualSourceModel.create(parameters, machine);
profile = model.getFluenceProfile(500, 10);
assertElementsAlmostEqual(profile(end, :), [175 0], 'absolute', 1e-9);
% a profile that does not fall at its end is refused
parameters.photonSources(1).intensity = struct('form', 'horn', 'coefficients', 0.1, 'cutoffRadius', 200);
assertExceptionThrown(@() matRad_VirtualSourceModel.create(parameters));
parameters.photonSources(1).intensity = struct('form', 'table', 'radius', [0 100], 'value', [1 1]);
assertExceptionThrown(@() matRad_VirtualSourceModel.create(parameters));
parameters.photonSources(1).intensity = [];
model = matRad_VirtualSourceModel.create(parameters, machine);
assertExceptionThrown(@() model.getFluenceProfile(1000, 5));

function test_notInferable
% pencil beam data hold no extra-focal source: engines fall back
machine = helper_genericMachine();
machine.data.sourceModels = rmfield(machine.data.sourceModels, 'twoSource');
assertExceptionThrown(@() matRad_VirtualSourceModel.fromMachine(machine, 'twoSource'));
model = matRad_VirtualSourceModel.select(machine, [], {'twoSource', 'tacke'}, 'test engine');
assertEqual(model.shortName, 'tacke');
model = matRad_VirtualSourceModel.select(helper_genericMachine(), [], {'twoSource', 'tacke'}, 'test engine');
assertEqual(model.shortName, 'twoSource');
% engines that do not list it refuse it
assertExceptionThrown(@() matRad_VirtualSourceModel.select(helper_genericMachine(), 'twoSource', {'tacke'}, 'test engine'));
% unbound models answer no queries
model = matRad_VirtualSourceModel.create(helper_parameters(helper_genericMachine()));
assertExceptionThrown(@() model.getPhotonFluence(0, 0, 1000));
assertExceptionThrown(@() model.getSpectrum());

function test_invalidParameters
machine = helper_genericMachine();
parameters = helper_parameters(machine);
invalid = {};
p = parameters;
p.photonSources(1).name = 'focal';
invalid{end + 1} = p;
p = parameters;
p.photonSources(2).name = 'primary';
invalid{end + 1} = p;
p = parameters;
p.photonSources(1).weight = 0.9;
invalid{end + 1} = p;
p = parameters;
p.photonSources(2).fwhm = -1;
invalid{end + 1} = p;
p = parameters;
p.photonSources(2).planeDistance = -1;
invalid{end + 1} = p;
p = parameters;
p.photonSources(1).intensity = struct('form', 'polynomial');
invalid{end + 1} = p;
p = parameters;
p.photonSources = rmfield(p.photonSources, 'spectrum');
invalid{end + 1} = p;
p = parameters;
p.electronContamination.type = 'phaseSpace';
invalid{end + 1} = p;
p = parameters;
p.electronContamination.parts(1).aim = 'nowhere';
invalid{end + 1} = p;
p = parameters;
p.outputCorrection = struct('jawX', [50 100], 'jawY', [50 100], 'factor', [1 1]);
invalid{end + 1} = p;
% the weights of the sources are relative to the intensity on the axis
p = parameters;
p.photonSources(1).intensity.value(1) = 1.02;
invalid{end + 1} = p;
% the parts of the electron contamination need a positive total weight
% and a form
p = parameters;
p.electronContamination.parts(1).weight = 0;
p.electronContamination.parts(2).weight = 0;
invalid{end + 1} = p;
p = parameters;
p.electronContamination.parts(1).form = 1;
invalid{end + 1} = p;
for i = 1:numel(invalid)
    assertExceptionThrown(@() matRad_VirtualSourceModel.create(invalid{i}));
end
% a source below the isocenter and a primary of the total spectrum are
% refused when binding
p = parameters;
p.photonSources(2).planeDistance = 1200;
assertExceptionThrown(@() matRad_VirtualSourceModel.create(p, machine));
p = parameters;
p.photonSources(1).spectrum = 'total';
assertExceptionThrown(@() matRad_VirtualSourceModel.create(p, machine));
p = parameters;
p.photonSources(2).spectrum = 'electronContamination';
assertExceptionThrown(@() matRad_VirtualSourceModel.create(p, machine));
% only the primary spectrum may vary off axis
p = parameters;
p.photonSources(2).spectrum = 'primary';
assertExceptionThrown(@() matRad_VirtualSourceModel.create(p, machine));
% a model without its spectra reports them when asked
noSpectra = machine;
noSpectra.data = rmfield(noSpectra.data, 'spectra');
model = matRad_VirtualSourceModel.create(parameters, noSpectra);
assertExceptionThrown(@() model.getSourceSpectrum(2));
assertExceptionThrown(@() model.getSourceSpectrum(3));
assertExceptionThrown(@() model.getElectronSpectrum());
% the aperture convolution form of AAA / Acuros XB
p = parameters;
p.electronContamination.parts = struct('form', 'apertureConvolution', 'planeDistance', [], 'shape', [], 'radius', [], 'fwhm', {20, 60}, ...
                                       'aim', [], 'aimFWHM', [], 'weight', {0.8, 0.2});
model = matRad_VirtualSourceModel.create(p, machine);
assertEqual(numel(model.electronContamination.parts), 2);

function test_outputCorrection
machine = helper_genericMachine();
parameters = helper_parameters(machine);
parameters.outputCorrection = struct('fieldSize', [50 100 200], 'factor', [0.98 1 1.01]);
model = matRad_VirtualSourceModel.create(parameters, machine);
assertElementsAlmostEqual(model.getOutputCorrection([20 75 100 400]), [0.98 0.99 1 1.01], 'absolute', 1e-12);
% rectangular jaws use the equivalent square
assertElementsAlmostEqual(model.getOutputCorrection(50, 200), model.getOutputCorrection(80), 'absolute', 1e-12);
% a table over the jaw openings, as the collimator backscatter of AAA
parameters.outputCorrection = struct('jawX', [50 100], 'jawY', [50 100 200], 'factor', [0.97 0.98 0.99; 0.99 1 1.02]);
model = matRad_VirtualSourceModel.create(parameters, machine);
assertElementsAlmostEqual(model.getOutputCorrection([50 100 75 400], [50 200 150 10]), [0.97 1.02 0.9975 0.99], 'absolute', 1e-12);
