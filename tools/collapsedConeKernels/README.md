# Collapsed cone kernel generation

Scripts to generate the database of monoenergetic energy deposition kernels
in water used by `DoseEngines.matRad_PhotonCollapsedConeEngine` with
EGSnrc/EDKnrc.

The resulting data file is
`matRad/doseCalc/collapsedCone/matRad_collapsedConeKernelDatabase_water.mat`.
It contains only machine independent data. The beam quality enters through
the photon energy spectrum of the machine, with which the engine combines and
fits the kernels at run time. Raw EGSnrc output is not part of the
repository.

## Requirements

- EGSnrc configured, with the `edknrc` user code compiled
  (`cd $EGS_HOME/edknrc && make`)
- MATLAB or Octave with matRad on the path

## Steps

1. Generate the monoenergetic input files (18 energies from 0.1 to 25 MeV,
   water, `521icru.pegs4dat`, source 0, 48 cones of 3.75 deg, radii from
   0.05 to 60 cm). The optional arguments are the number of histories per
   energy (default 1e7) and the output folder (default `egsinp/`). The
   inputs are generated reproducibly and are not part of the repository:

   ```bash
   ./writeEdkInputs.sh 10000000
   ```

   All kernels of a database must share this geometry. New energies are
   appended to the energy list of the script, so that the random number
   seeds of the existing inputs stay the same.

2. Run all energies in parallel (one job per energy, `nice -n 19`), or only
   the given input files. Listings, logs and wall times (`walltime.txt`) are
   written to the given folder:

   ```bash
   ./runEdknrc.sh /path/outside/the/repository/edk_runs
   ./runEdknrc.sh /path/outside/the/repository/edk_runs 521icru egsinp/edk_water_18000keV.egsinp
   ```

   With 1e7 histories per energy the jobs take between 3 min (0.1 MeV),
   50 min (6 MeV) and 1.5 h (25 MeV) on a current desktop CPU, one core per
   energy. The 0.25 to 5 MeV kernels were computed on a slower machine
   (2.7 h for 6 MeV); the 6 MeV kernel was recomputed on the new machine and
   agrees within the statistical uncertainty.

3. Build the kernel database:

   ```matlab
   matRad_rc;
   addpath('tools/collapsedConeKernels');
   matRad_buildCollapsedConeKernelDatabase('/path/outside/the/repository/edk_runs');
   ```

   The database contains the monoenergetic kernels with their statistical
   uncertainties and the mass attenuation coefficients of water. Spectra
   with a relevant TERMA fraction above the highest simulated energy (6 MeV)
   need kernels for higher energies, which are added by running the steps
   above for these energies.

## Method

- `matRad_readEdkListing` reads the conical kernel table (total and primary
  energy fractions per cone and shell) from each `.egslst` file. The scatter
  component is total minus primary.
- At run time, `matRad_combineCollapsedConeKernel` (in
  `matRad/doseCalc/collapsedCone`) weights the monoenergetic kernels with the
  TERMA fraction `Phi(E) * E * mu/rho(E)` of water for the energy spectrum of
  the machine, interpolating linearly between the simulated energies.
- `matRad_fitCollapsedConeKernel` (in `matRad/doseCalc/collapsedCone`)
  collapses the cones into polar bins and fits, per bin,
  `dE/dr = A a exp(-a r) + B b exp(-b r)` (r in mm of water). `A` and `B` are
  the primary and scatter energy fractions of the bin from the Monte Carlo
  data; `a` and `b` are fitted to the normalized cumulative radial energy
  distribution of each component for r >= half the smallest voxel size of
  the dose grid. Energy deposited closer to the interaction point stays in
  the source voxel of the transport. The scatter is fitted by default only up
  to 200 mm (`scatterFitRadius`): EDKnrc scores inside a 60 cm sphere,
  so the normalized cumulative scatter of the data reaches 1 at 60 cm (the
  escaping energy is missing), which a single exponential cannot follow, and
  distances of patient size matter most for the dose. The scatter build-up
  near the origin cannot be represented by positive exponentials.
- No renormalization is applied: the energy escaping the 60 cm sphere is
  reported as missing fraction, `sum(A + B) = 1 - missing`. Absolute dose
  normalization is performed by the dose engine against the machine data.
- The fitted kernel is cached by `matRad_getCollapsedConeKernel` for
  identical database, spectrum and fit settings.
