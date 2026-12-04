function test_suite = test_readEgsnrcSpectrum

test_functions = localfunctions();

initTestSuite;

function fileName = helper_writeSpectrum(name, lines)
fileName = fullfile(helper_temporaryFolder('matRad_test_spectrum'), name);
fid = fopen(fileName, 'w');
fprintf(fid, '%s\n', lines{:});
fclose(fid);

function test_countsPerBinWithCommas
fileName = helper_writeSpectrum('perBin.spectrum', {' test spectrum: cts/bin', '   3, 0.5, 0', '1.0, 2', '2.0, 1', '4.0, 1'});
spectrum = matRad_readEgsnrcSpectrum(fileName);
assertEqual(spectrum.title, 'test spectrum: cts/bin');
assertElementsAlmostEqual(spectrum.energyEdges, [0.5 1 2 4]);
assertElementsAlmostEqual(spectrum.energy, [0.75 1.5 3]);
assertElementsAlmostEqual(spectrum.fluence, [0.5 0.25 0.25]);

function test_countsPerMeVWithWhitespace
fileName = helper_writeSpectrum('perMeV.spectrum', {'test spectrum: cts/MeV', '   3 0.5 1', '1.0 2', '2.0 1', '4.0 1'});
spectrum = matRad_readEgsnrcSpectrum(fileName);
% counts per MeV times the bin widths 0.5, 1 and 2 MeV
assertElementsAlmostEqual(spectrum.fluence, [1 1 2] / 4);

function test_shippedOmpMCSpectrum
matRad_cfg = MatRad_Config.instance();
spectrum = matRad_readEgsnrcSpectrum(fullfile(matRad_cfg.matRadRoot, 'thirdParty', 'ompMC', 'spectra', 'mohan6.spectrum'));
assertEqual(numel(spectrum.energy), 24);
assertElementsAlmostEqual(spectrum.energyEdges([1 end]), [0 6]);
assertElementsAlmostEqual(sum(spectrum.fluence), 1, 'relative', 1e-12);

function test_invalidFile
assertExceptionThrown(@() matRad_readEgsnrcSpectrum(fullfile(tempdir(), 'matRad_noSuchSpectrum.spectrum')));
fileName = helper_writeSpectrum('broken.spectrum', {'broken', '   5, 0, 0', '1.0, 2'});
assertExceptionThrown(@() matRad_readEgsnrcSpectrum(fileName));
