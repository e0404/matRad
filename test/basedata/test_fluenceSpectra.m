function test_suite = test_fluenceSpectra

test_functions = localfunctions();

initTestSuite;

function spectrumFile = helper_mohan6File()
matRad_cfg = MatRad_Config.instance();
spectrumFile = fullfile(matRad_cfg.matRadRoot, 'thirdParty', 'ompMC', 'spectra', 'mohan6.spectrum');

function spectrum = helper_fippel()
spectrum = matRad_PhotonSpectrumFippel(struct('l', 0.3, 'b', 0.6, 'minEnergy', 0.1, 'maxEnergy', 6));

function test_availableSpectra
classList = matRad_FluenceSpectrum.getAvailableSpectra();
assertEqual(sort({classList.shortName}), {'aliRogers', 'fippel', 'histogram'});

function test_histogramFromStructKeepsBins
spectrum = matRad_FluenceSpectrum.create(struct('energy', [0.5 1 2 4], 'fluence', [1 2 3 2]));
assertTrue(isa(spectrum, 'matRad_FluenceSpectrumHistogram'));
binned = spectrum.getBinnedSpectrum();
assertEqual(binned.energy, [0.5 1 2 4]);
assertElementsAlmostEqual(binned.fluence, [1 2 3 2] / 8, 'relative', 1e-14);
assertElementsAlmostEqual(binned.energyEdges, [0.25 0.75 1.5 3 5], 'relative', 1e-14);
singleBinSpectrum = matRad_FluenceSpectrum.create(struct('energy', 2, 'fluence', 1));
singleBin = singleBinSpectrum.getBinnedSpectrum();
assertEqual(singleBin.energy, 2);
assertEqual(singleBin.fluence, 1);

function test_histogramFromEgsnrcFile
spectrum = matRad_FluenceSpectrum.create(helper_mohan6File());
data = matRad_readEgsnrcSpectrum(helper_mohan6File());
binned = spectrum.getBinnedSpectrum(0);
assertEqual(binned.energyEdges, data.energyEdges);
assertEqual(binned.energy, data.energy);
assertElementsAlmostEqual(binned.fluence, data.fluence, 'relative', 1e-12);

function test_histogramRebinningConservesFluence
spectrum = matRad_FluenceSpectrumHistogram(helper_mohan6File());
native = spectrum.getBinnedSpectrum(0);
% merging pairs of native bins sums their fluence
coarse = spectrum.getBinnedSpectrum(0, native.energyEdges(1:2:end));
assertElementsAlmostEqual(coarse.fluence, native.fluence(1:2:end) + native.fluence(2:2:end), 'absolute', 1e-14);
% splitting a bin distributes its fluence according to the width
fine = spectrum.getBinnedSpectrum(0, [0 0.125 0.25 6]);
assertElementsAlmostEqual(fine.fluence(1), fine.fluence(2), 'relative', 1e-12);
assertElementsAlmostEqual(fine.fluence(1) + fine.fluence(2), native.fluence(1), 'relative', 1e-12);
% bins beyond the tabulated range get no fluence
wide = spectrum.getBinnedSpectrum(0, [0 3 6 10]);
assertEqual(wide.fluence(3), 0);

function test_histogramOffAxisTable
table = struct('energyEdges', [0 1 2 3], 'fluence', [1 1 2; 2 1 1], 'offAxisAngles', [0 10]);
spectrum = matRad_FluenceSpectrumHistogram(table);
center = spectrum.getBinnedSpectrum(0);
edge = spectrum.getBinnedSpectrum(10);
middle = spectrum.getBinnedSpectrum(5);
assertElementsAlmostEqual(center.fluence, [1 1 2] / 4, 'relative', 1e-14);
assertElementsAlmostEqual(edge.fluence, [2 1 1] / 4, 'relative', 1e-14);
assertElementsAlmostEqual(middle.fluence, 0.5 * (center.fluence + edge.fluence), 'relative', 1e-14);
outside = spectrum.getBinnedSpectrum(20);
assertElementsAlmostEqual(outside.fluence, edge.fluence, 'relative', 1e-14);
assertTrue(spectrum.meanEnergy(10) < spectrum.meanEnergy(0));

function test_histogramOffAxisCroppedBins
% the angular interpolation must not depend on the requested energy range
table = struct('energyEdges', [0 1 2 3], 'fluence', [8 1 1; 1 1 8], 'offAxisAngles', [0 10]);
spectrum = matRad_FluenceSpectrumHistogram(table);
full = spectrum.getBinnedSpectrum(5);
cropped = spectrum.getBinnedSpectrum(5, [0 1 2]);
assertElementsAlmostEqual(full.fluence, [0.45 0.1 0.45], 'relative', 1e-14);
assertElementsAlmostEqual(cropped.fluence, full.fluence(1:2) / sum(full.fluence(1:2)), 'relative', 1e-14);
% an entry without fluence in the requested bins only contributes zero
table.fluence = [1 1 0; 0 0 1];
spectrum = matRad_FluenceSpectrumHistogram(table);
highBin = spectrum.getBinnedSpectrum(5, [2 3]);
assertEqual(highBin.fluence, 1);

function test_histogramInvalidInput
assertExceptionThrown(@() matRad_FluenceSpectrumHistogram(struct('energy', [1 2], 'fluence', [1 -1])));
assertExceptionThrown(@() matRad_FluenceSpectrumHistogram(struct('energyEdges', [0 1], 'fluence', [1 1])));
invalidTable = struct('energyEdges', [0 1 2], 'fluence', [1 1; 1 1], 'offAxisAngles', [5 0]);
assertExceptionThrown(@() matRad_FluenceSpectrumHistogram(invalidTable));
assertExceptionThrown(@() matRad_FluenceSpectrumHistogram(3));

function test_fippelBinFluenceMatchesIntegral
spectrum = helper_fippel();
edges = [0 0.05 0.5 1 2 4 6 8];
binned = spectrum.getBinnedSpectrum(0, edges);
density = @(E) E.^0.3 .* exp(-0.6 * E) .* (E >= 0.1 & E <= 6);
expected = zeros(1, numel(edges) - 1);
for i = 1:numel(expected)
    expected(i) = integral(density, edges(i), edges(i + 1), 'AbsTol', 1e-12, 'RelTol', 1e-10);
end
assertElementsAlmostEqual(binned.fluence, expected / sum(expected), 'relative', 1e-8);
assertEqual(binned.fluence(1), 0);
assertEqual(binned.fluence(end), 0);

function test_fippelMeanEnergy
% without truncation the mean energy is (l + 1) / b
spectrum = matRad_PhotonSpectrumFippel(struct('l', 1.5, 'b', 1, 'minEnergy', 0, 'maxEnergy', 60));
assertElementsAlmostEqual(spectrum.meanEnergy(0, linspace(0, 60, 6001)), 2.5, 'relative', 1e-4);

function test_fippelOffAxisSoftening
spectrum = helper_fippel();
assertEqual(spectrum.offAxisSoftening.type, 'hvl');
% equations 15 and 21 of Fippel et al 2003
theta = 8;
ratio = 1 + 0.00181 * theta + 0.00202 * theta^2 - 0.0000942 * theta^3;
s = ratio^(-1 / 0.45);
assertElementsAlmostEqual(spectrum.softeningFactor(theta), s, 'relative', 1e-12);
% the off-axis spectrum is the central axis spectrum with scaled energies
edges = linspace(0, 6, 61);
offAxis = spectrum.getBinnedSpectrum(theta, edges * s);
center = spectrum.getBinnedSpectrum(0, edges);
assertElementsAlmostEqual(offAxis.fluence, center.fluence, 'absolute', 1e-14);
assertElementsAlmostEqual(spectrum.meanEnergy(theta, edges * s), s * spectrum.meanEnergy(0, edges), 'relative', 1e-12);
% clamped beyond the maximum angle, no softening on the central axis
assertEqual(spectrum.softeningFactor(30), spectrum.softeningFactor(15));
assertEqual(spectrum.softeningFactor(0), 1);
spectrum.offAxisSoftening = struct('type', 'none');
assertEqual(spectrum.softeningFactor(10), 1);
spectrum.offAxisSoftening = struct('type', 'unknown');
assertExceptionThrown(@() spectrum.softeningFactor(10));

function test_fippelInvalidParameters
assertExceptionThrown(@() matRad_PhotonSpectrumFippel(struct('l', -2, 'b', 1, 'minEnergy', 0, 'maxEnergy', 6)));
assertExceptionThrown(@() matRad_PhotonSpectrumFippel(struct('l', 1, 'b', 1, 'minEnergy', 6, 'maxEnergy', 1)));
assertExceptionThrown(@() matRad_PhotonSpectrumFippel());

function test_aliRogersContinuum
spectrum = matRad_PhotonSpectrumAliRogers(struct('electronEnergy', 6, 'c1', 1.2, 'c2', 5, 'c3', -1.2));
Ee = 6;
edges = [0 0.3 1 2 4 5.9 6 7];
binned = spectrum.getBinnedSpectrum(0, edges);
psi = @(E) (1 - 1.2 * E / Ee + (E / Ee).^2) .* (log(Ee * (Ee - E) ./ E + 1.65) - 0.5) .* ...
    exp(-matRad_PhotonSpectrumAliRogers.muTungsten(E) * 1.2^2 - matRad_PhotonSpectrumAliRogers.muAluminium(E) * 5^2);
expected = zeros(1, numel(edges) - 1);
for i = 1:numel(expected)
    lo = max(edges(i), 0.01);
    hi = min(edges(i + 1), Ee);
    if hi > lo
        expected(i) = integral(@(E) psi(E) ./ E, lo, hi, 'AbsTol', 1e-14, 'RelTol', 1e-10);
    end
end
assertElementsAlmostEqual(binned.fluence, expected / sum(expected), 'relative', 1e-4);
assertEqual(binned.fluence(end), 0);

function test_aliRogersAnnihilationLine
% function 13 of Ali and Rogers (2012): the 511 keV line with the energy
% fluence c4 is part of psi_thin and filtered like the continuum
Ee = 6;
c1 = 1.2;
c2 = 5;
c4 = 0.05;
edges = [0 0.3 0.5 0.6 1 2 4 6];
lineSpectrum = matRad_PhotonSpectrumAliRogers(struct('electronEnergy', Ee, 'c1', c1, 'c2', c2, 'c3', -1.2, 'c4', c4));
line = lineSpectrum.getBinnedSpectrum(0, edges);
filtration = @(E) exp(-matRad_PhotonSpectrumAliRogers.muTungsten(E) * c1^2 - matRad_PhotonSpectrumAliRogers.muAluminium(E) * c2^2);
psi = @(E) (1 - 1.2 * E / Ee + (E / Ee).^2) .* (log(Ee * (Ee - E) ./ E + 1.65) - 0.5) .* filtration(E);
expected = zeros(1, numel(edges) - 1);
for i = 1:numel(expected)
    expected(i) = integral(@(E) psi(E) ./ E, max(edges(i), 0.01), edges(i + 1), 'AbsTol', 1e-14, 'RelTol', 1e-10);
end
expected(3) = expected(3) + c4 / 0.511 * filtration(0.511);
assertElementsAlmostEqual(line.fluence, expected / sum(expected), 'relative', 1e-4);
% with the filtration the line stays a small contribution even for the
% large c4 of the Elekta 25 MV fit
elekta25 = matRad_PhotonSpectrumAliRogers.fromPreset('elekta25');
binned = elekta25.getBinnedSpectrum(0);
lineBin = find(binned.energyEdges(1:end - 1) <= 0.511 & binned.energyEdges(2:end) > 0.511);
assertTrue(binned.fluence(lineBin) < 0.05);
assertTrue(elekta25.meanEnergy() > 4);

function test_aliRogersEnergySpread
base = struct('electronEnergy', 6, 'c1', 1.2, 'c2', 5, 'c3', -1.2);
spread = base;
spread.energySpread = 5;
edges = linspace(0, 8, 81);
monoSpectrum = matRad_PhotonSpectrumAliRogers(base);
mono = monoSpectrum.getBinnedSpectrum(0, edges);
spreadModel = matRad_PhotonSpectrumAliRogers(spread);
spreadSpectrum = spreadModel.getBinnedSpectrum(0, edges);
aboveEe = edges(1:end - 1) >= 6;
assertEqual(sum(mono.fluence(aboveEe)), 0);
assertTrue(sum(spreadSpectrum.fluence(aboveEe)) > 0);
assertTrue(all(spreadSpectrum.fluence(edges(1:end - 1) >= 6 * 1.075) == 0));

function test_aliRogersPresets
names = matRad_PhotonSpectrumAliRogers.presetNames();
assertEqual(numel(names), 9);
meanEnergy = zeros(size(names));
for i = 1:numel(names)
    spectrum = matRad_PhotonSpectrumAliRogers.fromPreset(names{i});
    binned = spectrum.getBinnedSpectrum(0);
    assertTrue(all(isfinite(binned.fluence)) && all(binned.fluence >= 0));
    meanEnergy(i) = spectrum.meanEnergy();
end
% the mean energy increases with the nominal energy of the Varian beams
assertTrue(all(diff(meanEnergy(1:4)) > 0));
assertTrue(meanEnergy(2) > 1.3 && meanEnergy(2) < 2);
assertExceptionThrown(@() matRad_PhotonSpectrumAliRogers.fromPreset('noSuchLinac'));

function test_aliRogersOffAxisTable
table = struct('electronEnergy', 6, 'c1', [1.2 2], 'c2', [5 5], 'c3', -1.2, 'offAxisAngles', [0 10]);
spectrum = matRad_PhotonSpectrumAliRogers(table);
edges = linspace(0, 6, 61);
center = spectrum.getBinnedSpectrum(0, edges);
edge = spectrum.getBinnedSpectrum(10, edges);
middle = spectrum.getBinnedSpectrum(5, edges);
assertElementsAlmostEqual(middle.fluence, 0.5 * (center.fluence + edge.fluence), 'relative', 1e-12);
% more tungsten hardens the spectrum
assertTrue(spectrum.meanEnergy(10, edges) > spectrum.meanEnergy(0, edges));
assertExceptionThrown(@() matRad_PhotonSpectrumAliRogers(struct('electronEnergy', 6, 'c1', [1 2 3], 'c2', 5, 'c3', -1, ...
                                                                'offAxisAngles', [0 10])));

function test_structRoundTrip
spectra = {matRad_FluenceSpectrumHistogram(helper_mohan6File()), helper_fippel(), ...
           matRad_PhotonSpectrumAliRogers.fromPreset('elekta6')};
for i = 1:numel(spectra)
    s = struct(spectra{i});
    copy = matRad_FluenceSpectrum.create(s);
    assertEqual(class(copy), class(spectra{i}));
    assertEqual(copy.getBinnedSpectrum(7), spectra{i}.getBinnedSpectrum(7));
end
assertExceptionThrown(@() matRad_FluenceSpectrum.create(struct('type', 'noSuchSpectrumType')));
assertExceptionThrown(@() matRad_FluenceSpectrum.create(42));

function test_writeEgsnrcSpectrum
spectrum = matRad_PhotonSpectrumAliRogers.fromPreset('varian10');
fileName = fullfile(helper_temporaryFolder('matRad_test_spectra'), 'varian10.spectrum');
spectrum.writeEgsnrcSpectrum(fileName, 5);
data = matRad_readEgsnrcSpectrum(fileName);
binned = spectrum.getBinnedSpectrum(5);
assertElementsAlmostEqual(data.energyEdges, binned.energyEdges, 'relative', 1e-7);
assertElementsAlmostEqual(data.fluence, binned.fluence, 'relative', 1e-8);

function test_invalidBinning
spectrum = helper_fippel();
assertExceptionThrown(@() spectrum.getBinnedSpectrum(0, [0 2 1]));
assertExceptionThrown(@() spectrum.getBinnedSpectrum(-1));
assertExceptionThrown(@() spectrum.getBinnedSpectrum(0, [7 8]));

function test_offAxisAngleFromIsoDistance
assertElementsAlmostEqual(matRad_FluenceSpectrum.offAxisAngleFromIsoDistance([0 -200], 1000), [0 atand(0.2)], 'relative', 1e-14);

function test_particleAndPlane
% all spectrum types describe photons in an unspecified plane by default
spectra = {matRad_FluenceSpectrumHistogram(helper_mohan6File()), helper_fippel(), ...
           matRad_PhotonSpectrumAliRogers(struct('electronEnergy', 6, 'c1', 1.2, 'c2', 5, 'c3', -1.2))};
for i = 1:numel(spectra)
    assertEqual(spectra{i}.particle, 'photon');
    assertEqual(spectra{i}.plane, 'unspecified');
    assertTrue(isempty(spectra{i}.planeDistance));
end
% the Ali-Rogers presets were scored at the phantom surface at 100 cm SSD
preset = matRad_PhotonSpectrumAliRogers.fromPreset('varian6');
assertEqual(preset.plane, 'phantomSurface');
assertEqual(preset.planeDistance, 1000);
% the metadata is passed on to the binned spectrum and kept in the struct
binned = preset.getBinnedSpectrum(5);
assertEqual({binned.particle, binned.plane, binned.planeDistance}, {'photon', 'phantomSurface', 1000});
s = struct(preset);
assertEqual({s.particle, s.plane, s.planeDistance}, {'photon', 'phantomSurface', 1000});
copy = matRad_FluenceSpectrum.create(s);
assertEqual({copy.plane, copy.planeDistance}, {'phantomSurface', 1000});
% assigned from a struct, with or without type
histogram = matRad_FluenceSpectrum.create(struct('energy', [1 2], 'fluence', [1 1], 'plane', 'preCollimator', ...
                                                 'planeDistance', 450));
assertEqual({histogram.plane, histogram.planeDistance}, {'preCollimator', 450});
fippel = matRad_FluenceSpectrum.create(struct('type', 'fippel', 'l', 0.3, 'b', 0.6, 'maxEnergy', 6, 'plane', 'target', ...
                                              'planeDistance', 0));
assertEqual({fippel.plane, fippel.planeDistance}, {'target', 0});
% the distance is written to the header of EGSnrc spectrum files
fileName = fullfile(helper_temporaryFolder('matRad_test_spectra'), 'preCollimator.spectrum');
histogram.writeEgsnrcSpectrum(fileName);
data = matRad_readEgsnrcSpectrum(fileName);
assertFalse(isempty(strfind(data.title, 'plane preCollimator at 450 mm')));
% only the listed values are accepted
assertExceptionThrown(@() matRad_FluenceSpectrumHistogram(struct('energy', [1 2], 'fluence', [1 1], 'plane', 'isocenter')));
assertExceptionThrown(@() matRad_FluenceSpectrumHistogram(struct('energy', [1 2], 'fluence', [1 1], 'particle', 'pion')));
spectrum = helper_fippel();
assertExceptionThrown(@() helper_setProperty(spectrum, 'plane', 'jaws'));
assertExceptionThrown(@() helper_setProperty(spectrum, 'plane', 2));
assertExceptionThrown(@() helper_setProperty(spectrum, 'planeDistance', -1));
assertExceptionThrown(@() helper_setProperty(spectrum, 'planeDistance', [1 2]));
assertExceptionThrown(@() helper_setProperty(spectrum, 'planeDistance', Inf));
helper_setProperty(spectrum, 'plane', 'target');
helper_setProperty(spectrum, 'planeDistance', []);
assertEqual(spectrum.plane, 'target');
assertTrue(isempty(spectrum.planeDistance));

function helper_setProperty(spectrum, name, value)
spectrum.(name) = value;

function test_particleTypes
% tabulated spectra can describe any particle type
for particle = {'electron', 'positron', 'neutron', 'proton'}
    spectrum = matRad_FluenceSpectrumHistogram(struct('energy', [0.5 1 2], 'fluence', [3 2 1], 'particle', particle{1}));
    binned = spectrum.getBinnedSpectrum(5);
    assertEqual(binned.particle, particle{1});
    assertEqual(binned.fluence, [3 2 1] / 6);
end
helper_setProperty(spectrum, 'particle', 'photon');
assertEqual(spectrum.particle, 'photon');
% the half-value layer softening is a photon attenuation model
electrons = matRad_FluenceSpectrumHistogram(struct('energy', [0.5 1 2], 'fluence', [3 2 1], 'particle', 'electron'));
electrons.offAxisSoftening = struct('type', 'hvl');
assertExceptionThrown(@() electrons.getBinnedSpectrum(5));
% photon parameterizations are fixed to photons
assertTrue(isa(helper_fippel(), 'matRad_PhotonSpectrum'));
assertExceptionThrown(@() matRad_PhotonSpectrumFippel(struct('l', 0.3, 'b', 0.6, 'maxEnergy', 6, 'particle', 'electron')));
assertExceptionThrown(@() matRad_PhotonSpectrumAliRogers(struct('electronEnergy', 6, 'c1', 1.2, 'c2', 5, 'c3', -1.2, ...
                                                                'particle', 'electron')));
fippel = helper_fippel();
assertExceptionThrown(@() helper_setProperty(fippel, 'particle', 'electron'));
assertEqual(fippel.particle, 'photon');
