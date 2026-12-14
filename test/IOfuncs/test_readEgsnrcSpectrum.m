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
fileName = helper_writeSpectrum('broken.spectrum', {'broken', '   5, 0, 0', '1.0'});
assertExceptionThrown(@() matRad_readEgsnrcSpectrum(fileName));

function test_extraLinesIgnored
% as in EGSnrc, empty lines are skipped and lines after the declared bins are ignored
fileName = helper_writeSpectrum('extra.spectrum', {'extra', '', '2, 0, 0', '1, 2', '', '2, 1', '3, 5', 'trailing text'});
[logEntries, spectrum] = helper_captureLog(@() matRad_readEgsnrcSpectrum(fileName));
assertTrue(helper_logContains(logEntries, 'WARNING', 'ignored'));
assertEqual(spectrum.energyEdges, [0 1 2]);
assertElementsAlmostEqual(spectrum.fluence, [2 1] / 3);

function test_unusableSpectraRejected
cases = {{'negative', '2,0,0', '1,-1', '2,-2'}, ...
         {'zero', '2,0,0', '1,0', '2,0'}, ...
         {'nonfinite', '2,0,0', '1,Inf', '2,1'}, ...
         {'reversed edges', '2,0,0', '2,1', '1,1'}, ...
         {'equal edges', '2,0,0', '1,1', '1,1'}, ...
         {'negative edge', '2,-1,0', '1,1', '2,1'}, ...
         {'truncated', '5,0,0', '1,2', '2,1'}, ...
         {'missing mode', '2,0', '1,1', '3,1'}, ...
         {'missing mode, equal bins', '2,0', '1,2', '2,1'}, ...
         {'extra header value', '2,0,0,1', '1,1', '2,1'}, ...
         {'three values in a bin', '2,0,0', '1,1,0.1', '2,1'}, ...
         {'unsupported mode', '2,0,2', '1,1', '3,1'}, ...
         {'bad bin count', '2.5,0,0', '1,1', '2,1'}, ...
         {'bad token', '2,0,0', '1,1 garbage', '2,1'}, ...
         {'no header'}};
for i = 1:numel(cases)
    fileName = helper_writeSpectrum('invalid.spectrum', cases{i});
    assertExceptionThrown(@() matRad_readEgsnrcSpectrum(fileName));
end

function test_largeCountsNormalizeWithoutOverflow
fileName = helper_writeSpectrum('large.spectrum', {'large', '2,0,1', '2,1e308', '6,1e308'});
spectrum = matRad_readEgsnrcSpectrum(fileName);
assertElementsAlmostEqual(spectrum.fluence, [1 2] / 3);
