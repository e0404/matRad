function test_suite = test_MCemittanceBaseData
% Tests for the Monte Carlo emittance / energy spectrum approximation in
% matRad_MCemittanceBaseData

test_functions = localfunctions();

initTestSuite;

function emittance = helper_emittanceForMachine(radiationMode)
% Builds the emittance object for the generic machine. A minimal stf with
% only the first energy keeps the construction fast; the tests then call
% fitPhaseSpaceForEnergy for the energies they need
machine = matRad_loadMachine(struct('radiationMode', radiationMode, 'machine', 'Generic'));
rangeShifter = struct('ID', 0, 'eqThickness', 0, 'sourceRashiDistance', 0);
stf = struct('ray', struct('energy', machine.data(1).energy, 'focusIx', 1, 'rangeShifter', rangeShifter));
emittance = matRad_MCemittanceBaseData(machine, stf);

function ix = helper_energyIndex(machine, energy)
[~, ix] = min(abs([machine.data.energy] - energy));

function test_ionEnergySpectrumRegression
% Fitted mean energies [MeV/u] and relative energy spreads [%] of the
% generic helium and carbon machines. The straggling constant scales with
% Z^2/A^2; with the proton constant the spreads were smaller (helium:
% 0.828 / 8e-9 / 5e-9 %, carbon: 1.785 / 0.540 / 0.397 %)
ref.helium = [71.2001,  68.33726211, 0.9931316597
              126.9056, 125.2167448, 0.3613632680
              205.2124, 203.1038810, 0.3092976607];
ref.carbon = [115.2300, 106.1961263, 1.8119617830
              233.7900, 230.9353391, 0.6053414787
              398.8400, 395.5806592, 0.4688619650];

modes = fieldnames(ref);
for m = 1:numel(modes)
    emittance = helper_emittanceForMachine(modes{m});
    for i = 1:size(ref.(modes{m}), 1)
        refRow = ref.(modes{m})(i, :);
        ix = helper_energyIndex(emittance.machine, refRow(1));
        fit = emittance.fitPhaseSpaceForEnergy(ix);
        assertElementsAlmostEqual(fit.MeanEnergy, refRow(2), 'relative', 1e-6);
        assertElementsAlmostEqual(fit.EnergySpread, refRow(3), 'relative', 1e-6);
    end
end

function test_heliumEnergySpreadNotMonoenergetic
% With the proton straggling constant, the range straggling alone exceeded
% the Bragg peak width for helium above ~100 MeV/u, and the fit fell back to
% a monoenergetic beam (spread 1e-8 MeV)
emittance = helper_emittanceForMachine('helium');
energies = [emittance.machine.data.energy];
for ix = find(energies >= 100)
    fit = emittance.fitPhaseSpaceForEnergy(ix);
    assertTrue(fit.EnergySpread > 0.1);
end

function test_oxygenMeanEnergyMatchesGenericMachine
% The provisional oxygen range-energy relation reproduces the TOPAS
% calibrated energy spectrum of the generic oxygen machine
emittance = helper_emittanceForMachine('oxygen');
machine = emittance.machine;
assertTrue(isfield(machine.data, 'energySpectrum'));

for ix = find([machine.data.peakPos] >= 30)
    fit = emittance.fitPhaseSpaceForEnergy(ix);
    relDiff = fit.MeanEnergy / machine.data(ix).energySpectrum.mean - 1;
    assertTrue(relDiff >= -0.025 && relDiff <= 0.005);
    assertTrue(fit.EnergySpread > 0);
end

function test_unsupportedRadiationModeThrows
emittance = helper_emittanceForMachine('carbon');
emittance.machine.meta.radiationMode = 'grbl';
assertExceptionThrown(@() emittance.fitPhaseSpaceForEnergy(1), 'matRad:Error');
