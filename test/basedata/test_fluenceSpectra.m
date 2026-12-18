function test_suite = test_fluenceSpectra

test_functions = localfunctions();

initTestSuite;

function spectrumFile = helper_mohan6File()
matRad_cfg = MatRad_Config.instance();
spectrumFile = fullfile(matRad_cfg.matRadRoot, 'thirdParty', 'ompMC', 'spectra', 'mohan6.spectrum');

function spectrum = helper_fippel()
spectrum = matRad_PhotonSpectrumFippel(struct('l', 0.3, 'b', 0.6, 'minEnergy', 0.1, 'maxEnergy', 6));

function parameters = helper_primusParameters()
% all photons of a Siemens PRIMUS 6 MV beam in a 20 x 20 cm^2 field (the
% spectrum of photons_Generic.mat), Ali-Rogers spectrum on the central axis
% with aluminium softening off axis (fitted to 110 mm, extrapolated beyond)
softening = struct('type', 'filter', 'material', 'aluminium', 'radius', [0:10:110 150:50:350], ...
                   'massThickness', [0 0 -0.111 -1.211 -2.110 -3.231 -4.273 -5.112 -6.140 -7.172 -8.391 -9.542 ...
                                     -11.021 -12.863 -14.704 -16.549 -18.401]);
parameters = struct('electronEnergy', 6.2476, 'c1', 0.9058, 'c2', 5.2310, 'c3', -0.8932, 'c4', 0.0092, ...
                    'offAxisSoftening', softening);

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
assertExceptionThrown(@() helper_setProperty(spectrum, 'offAxisSoftening', struct('type', 'unknown')));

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
    exp(-matRad_FluenceSpectrum.massAttenuation('tungsten', E) * 1.2^2 - matRad_FluenceSpectrum.massAttenuation('aluminium', E) * 5^2);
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
filtration = @(E) exp(-matRad_FluenceSpectrum.massAttenuation('tungsten', E) * c1^2 - matRad_FluenceSpectrum.massAttenuation('aluminium', E) * c2^2);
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
assertEqual(numel(names), 18);
for i = 1:numel(names)
    spectrum = matRad_PhotonSpectrumAliRogers.fromPreset(names{i});
    binned = spectrum.getBinnedSpectrum(5);
    assertTrue(all(isfinite(binned.fluence)) && all(binned.fluence >= 0));
    assertEqual({spectrum.plane, spectrum.planeDistance}, {'phantomSurface', 1000});
end
% the mean energy increases with the nominal energy of the Varian beams,
% and removing the flattening filter softens the beam
varianBeams = {'varian4', 'varian6', 'varian10', 'varian15', 'varian18'};
meanEnergy = zeros(2, numel(varianBeams));
suffixes = {'', 'FFF'};
for i = 1:numel(varianBeams)
    for k = 1:2
        spectrum = matRad_PhotonSpectrumAliRogers.fromPreset([varianBeams{i} suffixes{k}]);
        meanEnergy(k, i) = spectrum.meanEnergy('reference');
    end
end
assertTrue(all(all(diff(meanEnergy, 1, 2) > 0)));
assertTrue(all(meanEnergy(2, :) < meanEnergy(1, :)));
assertTrue(meanEnergy(1, 2) > 1.3 && meanEnergy(1, 2) < 2);
assertExceptionThrown(@() matRad_PhotonSpectrumAliRogers.fromPreset('noSuchLinac'));
assertExceptionThrown(@() matRad_PhotonSpectrumAliRogers.fromPreset(6));

function test_aliRogersPresetOffAxisTable
% Varian 6 MV: the central fit (CLRP-11-01 table 1, row 5) up to the edge
% of the 100 cm^2 disc and thus as reference spectrum, the off-axis fit
% (row 6) at the mean radius of the rim between 15 and 20 cm
preset = matRad_PhotonSpectrumAliRogers.fromPreset('varian6');
central = matRad_PhotonSpectrumAliRogers(struct('c1', 1.222, 'c2', 5.147, 'c3', -1.186, 'c4', 0.00881, 'electronEnergy', 5.76));
rim = matRad_PhotonSpectrumAliRogers(struct('c1', 1.087, 'c2', 3.865, 'c3', -1.203, 'c4', 0.00790, 'electronEnergy', 5.66));
assertElementsAlmostEqual(preset.offAxisAngles, atand([sqrt(100 / pi) * 10, 176.190476] / 1000), 'absolute', 1e-6);
edges = linspace(0, 5.76, 116);
centralFluence = central.getBinnedSpectrum(0, edges).fluence;
rimFluence = rim.getBinnedSpectrum(0, edges).fluence;
for angle = {0, 3, 'reference'}
    assertElementsAlmostEqual(preset.getBinnedSpectrum(angle{1}, edges).fluence, centralFluence, 'relative', 1e-10);
end
for angle = {preset.offAxisAngles(2), 15}
    assertElementsAlmostEqual(preset.getBinnedSpectrum(angle{1}, edges).fluence, rimFluence, 'relative', 1e-10);
end
middle = preset.getBinnedSpectrum(mean(preset.offAxisAngles), edges).fluence;
assertElementsAlmostEqual(middle, 0.5 * (centralFluence + rimFluence), 'relative', 1e-10);

function test_spectrumFromNominalEnergy
% at the nominal energies of the Varian beams and the Elekta 25 MV beam the
% presets themselves
assertEqual(struct(matRad_PhotonSpectrumAliRogers.fromNominalEnergy(10)), ...
            struct(matRad_PhotonSpectrumAliRogers.fromPreset('varian10')));
assertEqual(struct(matRad_PhotonSpectrumAliRogers.fromNominalEnergy(25, false)), ...
            struct(matRad_PhotonSpectrumAliRogers.fromPreset('elekta25FFF')));
% in between interpolated histograms whose mean energy increases with the
% nominal energy
energies = [4 5 6 8 10 12 15 16.5 18 20 22 25];
for hasFlatteningFilter = [true false]
    previous = 0;
    for energy = energies
        spectrum = matRad_PhotonSpectrumAliRogers.fromNominalEnergy(energy, hasFlatteningFilter);
        binned = spectrum.getBinnedSpectrum(10);
        assertTrue(all(isfinite(binned.fluence)) && all(binned.fluence >= 0));
        current = spectrum.meanEnergy('reference');
        assertTrue(current > previous);
        previous = current;
    end
end
spectrum = matRad_PhotonSpectrumAliRogers.fromNominalEnergy(20);
preset = matRad_PhotonSpectrumAliRogers.fromPreset('varian18');
assertTrue(isa(spectrum, 'matRad_FluenceSpectrumHistogram'));
assertEqual(spectrum.offAxisAngles, preset.offAxisAngles);
assertEqual({spectrum.particle, spectrum.plane, spectrum.planeDistance}, {'photon', 'phantomSurface', 1000});
% the 511 keV line stays at 511 keV
reference = spectrum.getReferenceSpectrum();
lineBin = find(reference.energyEdges(1:end - 1) <= 0.511 & reference.energyEdges(2:end) > 0.511);
assertTrue(reference.fluence(lineBin) > 2 * max(reference.fluence([lineBin - 1, lineBin + 1])));
% close to a nominal energy the interpolation approaches the preset
near = matRad_PhotonSpectrumAliRogers.fromNominalEnergy(6 - 1e-6);
preset = matRad_PhotonSpectrumAliRogers.fromPreset('varian6');
edges = linspace(0, 5.76, 116);
assertElementsAlmostEqual(near.getBinnedSpectrum(10, edges).fluence, preset.getBinnedSpectrum(10, edges).fluence, 'absolute', 5e-4);
invalid = {{3}, {30}, {'6'}, {[6 10]}, {6, 2}, {6, 'yes'}};
for i = 1:numel(invalid)
    assertExceptionThrown(@() matRad_PhotonSpectrumAliRogers.fromNominalEnergy(invalid{i}{:}));
end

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
           matRad_PhotonSpectrumAliRogers.fromPreset('elekta6'), matRad_PhotonSpectrumAliRogers(helper_primusParameters())};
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
% readers that do not accept commas (e.g. ompMC) get spaces only
spectrum.writeEgsnrcSpectrum(fileName, 5, [], ' ');
lines = strsplit(strtrim(fileread(fileName)), sprintf('\n'));
assertTrue(all(cellfun(@isempty, strfind(lines(2:end), ','))));
assertEqual(sscanf(lines{2}, '%f')', [numel(binned.fluence) binned.energyEdges(1) 0]);
data = matRad_readEgsnrcSpectrum(fileName);
assertElementsAlmostEqual(data.fluence, binned.fluence, 'relative', 1e-8);
assertExceptionThrown(@() spectrum.writeEgsnrcSpectrum(fileName, 5, [], ';'));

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
% the component and the field size: all photons of a 40 x 40 cm^2 field for
% the presets and the generic spectra, not given by default
assertEqual({spectra{1}.component, spectra{2}.component, spectra{3}.fieldSize}, {'total', 'total', []});
assertEqual({preset.component, preset.fieldSize}, {'total', 400});
generic = matRad_PhotonSpectrumAliRogers.fromNominalEnergy(8);
assertEqual({generic.component, generic.fieldSize}, {'total', 400});
assertEqual({binned.component, binned.fieldSize}, {'total', 400});
assertEqual({s.component, s.fieldSize}, {'total', 400});
assertEqual({copy.component, copy.fieldSize}, {'total', 400});
primary = matRad_FluenceSpectrum.create(struct('energy', [1 2], 'fluence', [1 1], 'component', 'primary', 'fieldSize', 100));
assertEqual({primary.component, primary.fieldSize}, {'primary', 100});
% the distance is written to the header of EGSnrc spectrum files
fileName = fullfile(helper_temporaryFolder('matRad_test_spectra'), 'preCollimator.spectrum');
histogram.writeEgsnrcSpectrum(fileName);
data = matRad_readEgsnrcSpectrum(fileName);
assertFalse(isempty(strfind(data.title, 'photon (total), plane preCollimator at 450 mm')));
% only the listed values are accepted
assertExceptionThrown(@() matRad_FluenceSpectrumHistogram(struct('energy', [1 2], 'fluence', [1 1], 'plane', 'isocenter')));
assertExceptionThrown(@() matRad_FluenceSpectrumHistogram(struct('energy', [1 2], 'fluence', [1 1], 'particle', 'pion')));
spectrum = helper_fippel();
assertExceptionThrown(@() helper_setProperty(spectrum, 'plane', 'jaws'));
assertExceptionThrown(@() helper_setProperty(spectrum, 'plane', 2));
assertExceptionThrown(@() helper_setProperty(spectrum, 'planeDistance', -1));
assertExceptionThrown(@() helper_setProperty(spectrum, 'planeDistance', [1 2]));
assertExceptionThrown(@() helper_setProperty(spectrum, 'planeDistance', Inf));
assertExceptionThrown(@() helper_setProperty(spectrum, 'component', 'focal'));
assertExceptionThrown(@() helper_setProperty(spectrum, 'component', 'headScatter'));
assertExceptionThrown(@() helper_setProperty(spectrum, 'fieldSize', 0));
assertExceptionThrown(@() helper_setProperty(spectrum, 'fieldSize', [100 100]));
helper_setProperty(spectrum, 'plane', 'target');
helper_setProperty(spectrum, 'planeDistance', []);
helper_setProperty(spectrum, 'component', 'extraFocal');
helper_setProperty(spectrum, 'fieldSize', 50);
assertEqual({spectrum.component, spectrum.fieldSize}, {'extraFocal', 50});
helper_setProperty(spectrum, 'component', 'contamination');
assertEqual(matRad_FluenceSpectrum.componentNames(), {'total', 'primary', 'extraFocal', 'contamination'});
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

function test_filterSofteningAliRogersExact
% an aluminium mass thickness t(r) gives the Ali-Rogers spectrum with
% c2(r)^2 = c2^2 + t(r)
parameters = helper_primusParameters();
spectrum = matRad_PhotonSpectrumAliRogers(parameters);
theta = atand(75 / 1000);
t = 0.5 * (-5.112 - 6.140);
assertElementsAlmostEqual(spectrum.filterThickness(theta), t, 'relative', 1e-12);
assertEqual(spectrum.filterThickness(0), 0);
assertElementsAlmostEqual(spectrum.filterThickness(atand(300 / 1000)), -16.549, 'relative', 1e-12);
assertEqual(spectrum.filterThickness(atand(400 / 1000)), -18.401);
softened = rmfield(parameters, 'offAxisSoftening');
softened.c2 = sqrt(parameters.c2^2 + t);
expected = matRad_PhotonSpectrumAliRogers(softened);
edges = linspace(0.1, 6.2476, 241);
assertElementsAlmostEqual(spectrum.getBinnedSpectrum(theta, edges).fluence, expected.getBinnedSpectrum(0, edges).fluence, ...
                          'relative', 1e-12);
unsoftened = matRad_PhotonSpectrumAliRogers(rmfield(parameters, 'offAxisSoftening'));
assertEqual(spectrum.getBinnedSpectrum(0, edges).fluence, unsoftened.getBinnedSpectrum(0, edges).fluence);
% tungsten adds to c1^2 instead
spectrum.offAxisSoftening = struct('type', 'filter', 'material', 'tungsten', 'radius', [0 100], 'massThickness', [0 -0.5]);
hardened = rmfield(parameters, 'offAxisSoftening');
hardened.c1 = sqrt(parameters.c1^2 - 0.5);
expected = matRad_PhotonSpectrumAliRogers(hardened);
assertElementsAlmostEqual(spectrum.getBinnedSpectrum(atand(0.1), edges).fluence, expected.getBinnedSpectrum(0, edges).fluence, ...
                          'relative', 1e-12);

function test_filterSofteningOtherSpectra
% the generic filtration of a histogram matches the exact Ali-Rogers one
primus = matRad_PhotonSpectrumAliRogers(helper_primusParameters());
fineEdges = 0.1:0.005:6.3;
central = primus.getBinnedSpectrum(0, fineEdges);
histogram = matRad_FluenceSpectrumHistogram(struct('energyEdges', fineEdges, 'fluence', central.fluence, ...
                                                   'offAxisSoftening', primus.offAxisSoftening));
edges = linspace(0.1, 6.3, 63);
for radius = [25 75 150]
    theta = atand(radius / 1000);
    assertElementsAlmostEqual(histogram.getBinnedSpectrum(theta, edges).fluence, primus.getBinnedSpectrum(theta, edges).fluence, ...
                              'absolute', 5e-5);
end
% a negative thickness softens a Fippel spectrum
fippel = helper_fippel();
fippel.offAxisSoftening = primus.offAxisSoftening;
assertTrue(fippel.meanEnergy(atand(0.1)) < fippel.meanEnergy(0));
assertElementsAlmostEqual(fippel.getBinnedSpectrum(atand(0.005)).fluence, fippel.getBinnedSpectrum(0).fluence, 'relative', 1e-12);
% the filter softens photons only and has no energy scaling factor
assertExceptionThrown(@() fippel.softeningFactor(5));
electrons = matRad_FluenceSpectrumHistogram(struct('energy', [0.5 1 2], 'fluence', [3 2 1], 'particle', 'electron', ...
                                                   'offAxisSoftening', primus.offAxisSoftening));
assertExceptionThrown(@() electrons.getBinnedSpectrum(5));

function test_filterSofteningValidation
spectrum = helper_fippel();
model = struct('type', 'filter', 'radius', [0 50 100], 'massThickness', [0 -1 -2]);
spectrum.offAxisSoftening = model;
assertEqual(spectrum.offAxisSoftening.material, 'aluminium');
spectrum.offAxisSoftening = [];
assertEqual(spectrum.offAxisSoftening.type, 'none');
invalid = {setfield(model, 'material', 'lead'), rmfield(model, 'radius'), setfield(model, 'radius', [10 50 100]), ...
           setfield(model, 'massThickness', [1 -1 -2]), setfield(model, 'massThickness', [0 -1]), ...
           setfield(model, 'radius', [0 100 50]), setfield(model, 'massThickness', [0 NaN -2]), ...
           setfield(model, 'radius', 0), struct('radius', [0 1]), 'filter'}; %#ok<SFLD>
for i = 1:numel(invalid)
    assertExceptionThrown(@() helper_setProperty(spectrum, 'offAxisSoftening', invalid{i}));
end
assertExceptionThrown(@() matRad_PhotonSpectrumAliRogers(setfield(helper_primusParameters(), 'offAxisSoftening', ...
                                                                  invalid{1}))); %#ok<SFLD>

function test_filterThicknessStaysPhysical
% the 'filter' model must not remove more aluminium (tungsten) than an
% Ali-Rogers spectrum contains, c2^2 + t >= 0 (c1^2 + t >= 0)
parameters = struct('electronEnergy', 6, 'c1', 0.9, 'c2', 1, 'c3', -0.9, ...
                    'offAxisSoftening', struct('type', 'filter', 'radius', [0 100], 'massThickness', [0 -1]));
spectrum = matRad_PhotonSpectrumAliRogers(parameters);
assertTrue(spectrum.meanEnergy(atand(0.1)) < spectrum.meanEnergy(0));
assertExceptionThrown(@() matRad_PhotonSpectrumAliRogers(setfield(parameters, 'c2', 0.99))); %#ok<SFLD>
spectrum.offAxisSoftening = struct('type', 'filter', 'material', 'tungsten', 'radius', [0 50], 'massThickness', [0 -1]);
assertTrue(spectrum.meanEnergy(atand(0.025)) < spectrum.meanEnergy(0));
assertExceptionThrown(@() spectrum.getBinnedSpectrum(atand(0.05)));
assertExceptionThrown(@() spectrum.getReferenceSpectrum());

function test_genericMachineSpectrum
% photons_Generic.mat holds all photons of the PRIMUS 6 MV beam in a
% 20 x 20 cm^2 field at the phantom surface
machine = matRad_loadMachine(struct('radiationMode', 'photons', 'machine', 'Generic'));
assertFalse(isfield(machine.data, 'energySpectrum'));
spectrum = matRad_FluenceSpectrum.fromMachine(machine);
assertEqual({spectrum.component, spectrum.fieldSize, spectrum.plane, spectrum.planeDistance}, {'total', 200, 'phantomSurface', 1000});
assertTrue(isa(spectrum.offAxisSoftening.radius, 'double'));
expected = matRad_PhotonSpectrumAliRogers(helper_primusParameters());
edges = linspace(0.1, 6.2476, 121);
assertElementsAlmostEqual(spectrum.getReferenceSpectrum(edges).fluence, expected.getReferenceSpectrum(edges).fluence, 'relative', 1e-12);
assertTrue(machine.data.hasFlatteningFilter);

% the primary and extra-focal photons and the contamination electrons of the
% same phase spaces (mean energies above 0.1 MeV)
primary = matRad_FluenceSpectrum.fromMachine(machine, 'primary');
radii = [0 25 50 75 105];
energies = arrayfun(@(r) primary.meanEnergy(atand(r / 1000), linspace(0.1, primary.electronEnergy, 601)), radii);
assertElementsAlmostEqual(energies, [1.888 1.871 1.798 1.722 1.616], 'absolute', 1e-3);
extraFocal = matRad_FluenceSpectrum.fromMachine(machine, 'extraFocal');
assertElementsAlmostEqual(extraFocal.meanEnergy(0, linspace(0.1, extraFocal.electronEnergy, 601)), 1.025, 'absolute', 2e-3);
electrons = matRad_FluenceSpectrum.fromMachine(machine, 'electronContamination');
assertEqual({primary.component, extraFocal.component, electrons.component, electrons.particle}, ...
            {'primary', 'extraFocal', 'contamination', 'electron'});
assertElementsAlmostEqual(electrons.meanEnergy(), 1.745, 'absolute', 1e-3);

function test_spectrumFromMachine
% spectra are looked up by id in machine.data.spectra; 'total' falls back to
% machine.data.energySpectrum and to the generic spectrum of the energy
given = struct('energy', [1 2], 'fluence', [1 3]);
machine = struct('meta', struct('radiationMode', 'photons'), 'data', struct('energy', 6));
machine.data.spectra.primary = given;
assertTrue(isa(matRad_FluenceSpectrum.fromMachine(machine, 'primary'), 'matRad_FluenceSpectrumHistogram'));
[spectrum, msg] = matRad_FluenceSpectrum.fromMachine(machine, 'extraFocal');
assertTrue(isempty(spectrum));
assertFalse(isempty(strfind(msg, 'extraFocal')));
[spectrum, msg] = matRad_FluenceSpectrum.fromMachine(machine);
assertTrue(isa(spectrum, 'matRad_PhotonSpectrumAliRogers'));
assertFalse(isempty(strfind(msg, 'generic 6 MV flattened')));
machine.data.energySpectrum = given;
[spectrum, msg] = matRad_FluenceSpectrum.fromMachine(machine);
assertTrue(isempty(msg));
assertEqual(spectrum.getBinnedSpectrum().fluence, [0.25 0.75]);
machine.data.spectra.total = struct('energy', 3, 'fluence', 1);
assertEqual(matRad_FluenceSpectrum.fromMachine(machine).getBinnedSpectrum().energy, 3);
% only photon machines get the generic spectrum
machine = struct('meta', struct('radiationMode', 'protons'), 'data', struct('energy', 6));
[spectrum, msg] = matRad_FluenceSpectrum.fromMachine(machine);
assertTrue(isempty(spectrum));
assertFalse(isempty(msg));

function test_referenceSpectrum
% without off-axis variation the reference is the central axis spectrum
preset = matRad_PhotonSpectrumAliRogers(struct('c1', 1.184, 'c2', 4.840, 'c3', -1.161, 'c4', 0.01416, 'electronEnergy', 6.83));
reference = preset.getReferenceSpectrum();
central = preset.getBinnedSpectrum(0);
assertEqual(reference.offAxisAngle, 'reference');
assertEqual(reference.fluence, central.fluence);
assertEqual(preset.getBinnedSpectrum('reference'), reference);
% PRIMUS 6 MV spectrum: mean energies on the axis, off axis and over the
% 100 cm^2 reference disc at 100 cm, as in the phase space (above 0.1 MeV)
primus = matRad_PhotonSpectrumAliRogers(helper_primusParameters());
edges = linspace(0.1, 6.2476, 241);
assertElementsAlmostEqual(primus.meanEnergy(0, edges), 1.776, 'absolute', 1e-3);
assertElementsAlmostEqual(primus.meanEnergy(atand(0.05), edges), 1.686, 'absolute', 1e-3);
assertElementsAlmostEqual(primus.meanEnergy(atand(0.1), edges), 1.540, 'absolute', 1e-3);
assertElementsAlmostEqual(primus.meanEnergy('reference', edges), 1.720, 'absolute', 1e-3);
reference = primus.getReferenceSpectrum(edges);
assertElementsAlmostEqual(sum(reference.fluence), 1, 'relative', 1e-12);
% a uniform fluence profile is the default, a profile confined to the
% central part of the disc averages less softened spectra
assertElementsAlmostEqual(primus.getReferenceSpectrum(edges, @(r) 3 * ones(size(r))).fluence, reference.fluence, 'relative', 1e-12);
central = primus.getReferenceSpectrum(edges, @(r) double(r < 20));
assertTrue(sum(central.fluence .* central.energy) > sum(reference.fluence .* reference.energy));
primus.referenceRadius = 20;
assertTrue(primus.meanEnergy('reference', edges) > 1.720 + 0.04);
assertExceptionThrown(@() primus.getReferenceSpectrum(edges, @(r) -ones(size(r))));
assertExceptionThrown(@() primus.getReferenceSpectrum(edges, @(r) 1));
assertExceptionThrown(@() primus.getReferenceSpectrum(edges, 'uniform'));
assertExceptionThrown(@() primus.getBinnedSpectrum('center'));
assertExceptionThrown(@() helper_setProperty(primus, 'referenceRadius', 0));
assertExceptionThrown(@() helper_setProperty(primus, 'referenceDistance', [1000 1000]));
% the hvl softening of the Fippel spectrum and off-axis tables are averaged
% as well
fippel = helper_fippel();
assertTrue(fippel.meanEnergy('reference') < fippel.meanEnergy(0));
assertTrue(fippel.meanEnergy('reference') > fippel.meanEnergy(atand(56.42 / 1000)));
offAxisTable = matRad_PhotonSpectrumAliRogers(struct('electronEnergy', 6, 'c1', [1.2 2], 'c2', 5, 'c3', -1.2, 'offAxisAngles', [0 10]));
assertTrue(offAxisTable.meanEnergy('reference') > offAxisTable.meanEnergy(0));

function test_referenceSpectrumHvlShiftedSupport
% the hvl softening shifts a spectrum that starts above 0 MeV below its
% native range: each ring is normalized over its whole shifted spectrum, so
% the reference does not depend on the requested range
fippel = matRad_PhotonSpectrumFippel(struct('l', 0.3, 'b', 0.6, 'minEnergy', 0.5, 'maxEnergy', 6));
narrow = fippel.getReferenceSpectrum(linspace(0.5, 6, 56));
wide = fippel.getReferenceSpectrum(linspace(0, 6, 61));
shared = wide.fluence(6:end);
assertElementsAlmostEqual(narrow.fluence, shared / sum(shared), 'relative', 1e-10);
assertTrue(sum(wide.fluence(1:5)) > 0);

function test_writeEgsnrcReferenceSpectrum
spectrum = matRad_PhotonSpectrumAliRogers(helper_primusParameters());
fileName = fullfile(helper_temporaryFolder('matRad_test_spectra'), 'primus.spectrum');
spectrum.writeEgsnrcSpectrum(fileName, 'reference');
data = matRad_readEgsnrcSpectrum(fileName);
assertElementsAlmostEqual(data.fluence, spectrum.getReferenceSpectrum().fluence, 'relative', 1e-8);
assertTrue(~isempty(strfind(data.title, 'reference disc'))); %#ok<STREMP>

function test_referenceAverageSpectrum
% a spectrum given as reference average is returned as reference, and the
% central axis is derived so that its reference average reproduces it
primus = matRad_PhotonSpectrumAliRogers(helper_primusParameters());
fineEdges = linspace(0.1, 6.2476, 481);
reference = primus.getReferenceSpectrum(fineEdges);
given = matRad_FluenceSpectrumHistogram(struct('energyEdges', fineEdges, 'fluence', reference.fluence, ...
                                               'offAxisSoftening', primus.offAxisSoftening, 'represents', 'referenceAverage'));
assertElementsAlmostEqual(given.getReferenceSpectrum().fluence, reference.fluence, 'relative', 1e-12);
assertEqual(given.getBinnedSpectrum('reference').offAxisAngle, 'reference');
edges = linspace(0.1, 6.2476, 61);
for radius = [0 50 100]
    theta = atand(radius / 1000);
    assertElementsAlmostEqual(given.getBinnedSpectrum(theta, edges).fluence, primus.getBinnedSpectrum(theta, edges).fluence, ...
                              'absolute', 1e-4);
    assertElementsAlmostEqual(given.meanEnergy(theta, edges), primus.meanEnergy(theta, edges), 'absolute', 1e-3);
end
% a fluence profile averages the derived central axis spectrum
profile = @(r) 1 + r / 50;
assertElementsAlmostEqual(given.getReferenceSpectrum(edges, profile).fluence, primus.getReferenceSpectrum(edges, profile).fluence, ...
                          'absolute', 1e-4);

% Ali-Rogers parameters of the reference average (refit of the disc
% average of the PRIMUS spectrum): the derived central axis is harder
parameters = helper_primusParameters();
parameters.c1 = 0.9020;
parameters.c2 = 5.0307;
parameters.c3 = -0.8918;
parameters.c4 = 0.0092;
parameters.represents = 'referenceAverage';
refit = matRad_PhotonSpectrumAliRogers(parameters);
centralAxis = matRad_PhotonSpectrumAliRogers(rmfield(parameters, {'offAxisSoftening', 'represents'}));
fineEdges = linspace(0.1, 6.2476, 241);
assertEqual(refit.getReferenceSpectrum(fineEdges).fluence, centralAxis.getBinnedSpectrum(0, fineEdges).fluence);
assertElementsAlmostEqual(refit.meanEnergy(0, fineEdges), primus.meanEnergy(0, fineEdges), 'absolute', 3e-3);
assertElementsAlmostEqual(refit.meanEnergy(atand(0.1), fineEdges), primus.meanEnergy(atand(0.1), fineEdges), 'absolute', 3e-3);
% the derived spectrum follows parameter changes; without off-axis model
% the central axis is the reference
refit.offAxisSoftening = struct('type', 'none');
assertEqual(refit.getBinnedSpectrum(0, fineEdges).fluence, centralAxis.getBinnedSpectrum(0, fineEdges).fluence);
copy = matRad_FluenceSpectrum.create(struct(given));
assertEqual(copy.represents, 'referenceAverage');
assertEqual(copy.getBinnedSpectrum(5, edges), given.getBinnedSpectrum(5, edges));
% the derived central axis keeps the metadata of the given spectrum
given.component = 'primary';
given.fieldSize = 100;
offAxis = given.getBinnedSpectrum(5, edges);
weighted = given.getReferenceSpectrum(edges, profile);
assertEqual({offAxis.component, offAxis.fieldSize}, {'primary', 100});
assertEqual({weighted.component, weighted.fieldSize}, {'primary', 100});

function test_referenceAverageNeedsFilterModel
fippel = helper_fippel();
fippel.represents = 'referenceAverage';
assertExceptionThrown(@() fippel.getBinnedSpectrum(5));
assertExceptionThrown(@() fippel.getReferenceSpectrum());
offAxisTable = matRad_PhotonSpectrumAliRogers(struct('electronEnergy', 6, 'c1', [1.2 2], 'c2', 5, 'c3', -1.2, ...
                                                     'offAxisAngles', [0 10], 'represents', 'referenceAverage'));
assertExceptionThrown(@() offAxisTable.getBinnedSpectrum(5));
assertExceptionThrown(@() helper_setProperty(fippel, 'represents', 'reference'));
fippel.offAxisSoftening = struct('type', 'none');
assertEqual(fippel.getBinnedSpectrum(5).fluence, fippel.getReferenceSpectrum().fluence);
