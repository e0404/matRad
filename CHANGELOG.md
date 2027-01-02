# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Added elastic image registration for 4D CT scenarios: `matRad_DemonsImageRegistration` (based on `imregdemons`, requires the Image Processing Toolbox) computes pull or push deformation vector fields between a reference CT scenario and the remaining scenarios, stored in `ct.dvf` / `ct.dvfMetadata` in mm by default and compatible with `matRad_doseAcc`, and can propagate contours to the other scenarios using push fields. New registration algorithms can be added by subclassing `matRad_ImageRegistrationBase`. Also adds `matRad_checkEnvImageProcessingRequirements` to check availability of the Image Processing Toolbox (MATLAB) / image package (Octave)
- Added helper to create ring VOIs from margins around existing structures: `matRad_createRing`, optionally grown around the union of the base VOI over all CT scenarios (e.g. a ring around the full motion of a 4D target)
- `matRad_PhantomVOISphere` accepts an optional `innerRadius` to create spherical shells, exposed via the new `matRad_PhantomBuilder.addSphericalShellOAR`
- Support for VMAT (volumetric modulated arc therapy) planning of photon plans, enabled with `pln.propOpt.runVMAT`. The `PhotonVMAT` stf generator places a hierarchy of fluence-optimization angles, DAO control points and dose-calculation angles along one or more arcs (`pln.propStf.maxFMOGantryAngleSpacing` / `maxDAOGantryAngleSpacing` / `maxGantryAngleSpacing`, `minAperturesPerFMOBeam`, `arcIndex`); fluence optimization runs on the FMO angle subset; the siochi sequencer decomposes each fluence map and spreads the resulting apertures over that beam's DAO control points; and direct aperture optimization then optimizes aperture weights, leaf positions and gantry times subject to the machine's gantry rotation speed, leaf speed and monitor unit rate limits (`machine.constraints`), optionally with interpolated leaf positions between control points (`pln.propSeq.continuousAperture`) and Jacobi preconditioning (`pln.propSeq.preconditioner`). `matRad_calcDeliveryMetrics` reports the delivery of the resulting plan and `matRad_refineApertureArc` recalculates the dose on a finer gantry angle grid. Demonstrated in the new `matRad_example22_photonsVMAT` and described in the new *Sequencing, Direct Aperture Optimization & VMAT* section of the technical guide
- Fluence objectives, a family of optimization functions acting on the bixel weight vector directly instead of on a dose related quantity, so that they take no part in the backprojection. `matRad_OptimizationFunction` is the new common ancestor of the existing `matRad_DoseOptimizationFunction` (unchanged in name and API) and of the new `matRad_FluenceOptimizationFunction`. `FluenceObjectives.matRad_FluenceVariance` penalizes the fluence variance within each beam, which limits the modulation a plan may use and is what makes an arc sequenceable into few apertures; it needs only the bixel-to-beam mapping from the dij, so it works for photons and particles alike. Fluence objectives are given either in `pln.propOpt.fluenceObjectives` or alongside the dose objectives in `cst{i,6}`; direct aperture optimization warns and ignores them, since smoothing a sum of deliverable apertures has no well defined meaning
- VMC++ photon Monte Carlo is available as a regular dose engine (`matRad_PhotonVmcEngine`, short name `VMC`) instead of a standalone script, so it is selected and configured like every other engine through `pln.propDoseCalc`
- `matRad_visApertureInfo` gained a view-first API (`matRad_visApertureInfo(apertureInfo, view, ...)`) and additional views: `perBeam` (tabbed, one aperture grid per beam), `trajectory` (leaf trajectories over the arc, with leaf pairs labelled by index or drawn at their physical coordinates), `interactive` and `animate` (arc playback in delivery time, with the leaves and gantry moving between control points)
- `matRad_ScenarioModel.scenNum2scenIx` returns the full scenario index (index into `scenMask` and the dose influence cell arrays) of scenario numbers, and `matRad_ScenarioModel.sub2scenIx` accepts an optional fourth argument `'id'` (default) or `'position'` to address the CT scenario by its id or by its position in `ctScenProb`. The class docstring of `matRad_ScenarioModel` now documents the scenario indexing conventions
- `MatRad_Config.strictSelection` (default `false`): if enabled, an explicitly requested dose engine (`pln.propDoseCalc.engine`), stf generator (`pln.propStf.generator`), sequencer (`pln.propSeq.sequencer`), biological model or scenario model that cannot be used raises an error instead of falling back to the default, so that results are never silently computed with another engine or model than the requested one. The fallbacks are reported through the new `MatRad_Config.dispSelectionFallback`. The engine, generator and sequencer selections also accept a cell array of short names, of which the first one available for the plan is used, like the defaults in `MatRad_Config` (#943)
- DICOM RTPlan export of pencil beam scanning particle plans (protons, helium, carbon, oxygen) in `matRad_DicomExporter.matRad_exportDicomRTPlan`: the `IonBeamSequence` is written from `stf` and `resultGUI.w` with energy layers (energy, spot size, range shifter) in descending energy, range shifter definitions and settings, and spot metersets in number of particles or, with the new exporter property `rtPlanIonDosimeterUnit = 'MU'`, in monitor units (with the number of particles per MU of the stf or, if it does not provide it, of the machine). The photon and particle beam sequences are written by dedicated functions. Particle plans are written with the RT Ion Plan SOP class, and the exported RTPlans validate against the DICOM standard. `matRad_importDicomRTPlan` recognizes helium and oxygen plans, and plans exported by matRad can be imported again with identical spots and weights. The RTPlan can also be exported from the GUI's DICOM export dialog (`matRad_exportDicomWidget`), which shows when the export is locked
- `MatRad_Config.allowDicomRtPlanExport` (default `false`) unlocks the DICOM RTPlan export. It replaces the safeguard error that had to be commented out in the source code, and sets the default of `matRad_DicomExporter.enableRtPlanExport`
- The import of particle RTPlans (`matRad_importDicomSteeringParticles`) honors the primary dosimeter unit: meterset weights in MU are converted with the number of particles per MU of the machine (`machine.data(i).MUdata.numParticlesPerMU`, new `matRad_DicomImporter.convertIonMetersetToParticles`); if the machine does not provide it, matRad warns and imports them as number of particles, as before. The base data of the treatment machine named in the plan is used if matRad has it, instead of always asking for it in a dialog
- `matRad_DicomExporter.rtDoseLegacyEncoding` selects how RTDose cubes that are not a dose in Gy (LET, RBE, LQ model alpha/beta/effect) are written. With the legacy encoding (default) they are written as `EFFECTIVE` dose in `GY`; with `rtDoseLegacyEncoding = false` they use the coded Dose Units and Dose Type of recent DICOM editions (UCUM units such as `keV/um`, LET and RBE codes, matRad-specific codes for the LQ model quantities), written with explicit VR so that readers which do not know these attributes can still parse them. In both encodings the Dose Comment names the quantity and its unit (e.g. `LET [keV/um]: dose-averaged LET`). The encoding can also be chosen in the GUI's DICOM export dialog. The new `matRad_DicomExporter.extendDicomDictionary` temporarily adds the coded attributes to MATLAB dicom dictionaries that lack them (e.g. R2022b)
- `matRad_MCemittanceBaseData` supports oxygen ions. This is provisional: the mean energy uses the carbon range-energy relation scaled by the A/Z^2 ratio (0.75), and the energy spread uses the carbon w50-to-sigma factor. It agrees with the TOPAS-calibrated generic oxygen machine within -2.2/+0.4 % in energy for R80 >= 30 mm
- `matRad_TopasMCEngine` has new properties `emRangeMin` (default 100 eV), `emRangeMax` (default 9500 MeV) and `emBinsPerDecade` (default 20), which set the energy range and binning of the TOPAS EM tables (`Ph/Default/EMRangeMin`, `EMRangeMax`, `EMBinsPerDecade`). Leave a property empty to keep the TOPAS default
- Brachytherapy planning in the GUI: selecting `brachy` in the plan widget reuses the geometry fields for template grid distance, seed distance and number of seeds per needle (`pln.propStf.bixelWidth` / `pln.propStf.needle`), and disables options that do not apply (isocenter, beam angles, sequencing / DAO, 3D conformal, biological models, robust scenarios). With *visualize plan/beams* enabled, needles and seeds are shown in the slice viewer (new `matRad_plotBrachySeedsSlice`, also used in `matRad_example15_brachy`) and in the 3D view (`matRad_plotPlan3D`)
- Collapsed cone convolution photon dose engine `DoseEngines.matRad_PhotonCollapsedConeEngine` (short name `CCC`) for dose influence matrices and forward dose, more accurate than the SVD pencil beam engine in heterogeneous tissue such as lung. The transport runs as C++ mex file `matRad_collapsedConeMex` (compiled with `matRad_compileCollapsedConeMex`, optional OpenMP) or, if not compiled, as vectorized MATLAB/Octave implementation `matRad_collapsedConeTransport` (single precision and `gpuArray` support). The polyenergetic kernel is built at run time from a database of monoenergetic energy deposition kernels in water computed with EGSnrc/EDKnrc for 0.1 to 25 MeV (`matRad_collapsedConeKernelDatabase_water.mat`, generated with the scripts in `tools/collapsedConeKernels`) and the photon energy spectrum of the machine (`machine.data.energySpectrum`), and the fit is cached (`matRad_getCollapsedConeKernel`). The dose is normalized to the depth dose of the machine data. Forward doses are computed with one transport per beam (`beamForward`). New `pln.propDoseCalc` options: `kernelSettings` (struct with `database`, `numPolarAngles`, `numAzimuthalAngles`, `numScatterExponentials`, `scatterFitRadius` and `tilt`), `scatterCutOff`, `normalizationDepth`, `hardeningCorrection`, `energySpectrum`, `beamForward`, `useMex`, `numThreads`. EGSnrc spectrum files are read with the new `matRad_readEgsnrcSpectrum`. Validation script `tools/matRad_validatePhotonCollapsedCone.m`, new `matRad_example23_photonCollapsedCone`, and `matRad_example2_photons` recalculates its plan with the engine
- Fluence spectra are objects of the new class hierarchy `matRad_FluenceSpectrum` (tabulated `matRad_FluenceSpectrumHistogram` for any particle type, and the photon parameterizations `matRad_PhotonSpectrum`: `matRad_PhotonSpectrumFippel` after Fippel et al 2003 and `matRad_PhotonSpectrumAliRogers` after Ali and Rogers 2012 with their central and off-axis fits of nine clinical linac beams, with and without flattening filter, as presets), stored as structs with a `type` field (e.g. in `machine.data.spectra.<id>`, converted with `struct()` and `matRad_FluenceSpectrum.create`), with off-axis spectra (tabulated per off-axis angle or with the half-value layer softening model of Fippel et al) and export to EGSnrc spectrum files. Each spectrum states its `particle` (`'photon'`, `'electron'`, `'positron'`, `'neutron'` or `'proton'`), the `plane` in which it is defined (`'unspecified'`, `'target'`, `'preCollimator'` or `'phantomSurface'`), the `planeDistance` [mm] of that plane from the source, the `component` of the beam it holds (`'total'`, `'primary'`, `'extraFocal'` or `'contamination'`) and the `fieldSize` [mm] in which it was determined. The collapsed cone engine accepts photon spectra of any plane in `pln.propDoseCalc.energySpectrum`; as single-source model it warns about `'primary'` spectra and rejects `'extraFocal'` and `'contamination'` spectra. Photon spectra can be softened off axis with an effective aluminium or tungsten mass thickness on radial knots (`offAxisSoftening` type `'filter'`, exact for Ali-Rogers spectra, whose remaining thickness must stay non-negative), and every spectrum provides its reference spectrum (`getReferenceSpectrum`), the fluence-weighted average over a reference disc (`referenceRadius`, `referenceDistance`, default 100 cm² at 100 cm); spectra known only as reference average (`represents` `'referenceAverage'`) derive their central axis spectrum by inverting the average of the `'filter'` model. The collapsed cone engine builds its kernel from the reference spectrum, and `photons_Generic.mat` contains the Ali-Rogers spectrum of all photons (focal and head-scattered) of a Siemens PRIMUS 6 MV beam in a 20 x 20 cm² field with aluminium off-axis softening (fitted to 11 cm, extrapolated to 35 cm) in `machine.data.spectra.total`. Machines without spectrum get a generic spectrum of their nominal energy between 4 and 25 MV, interpolated from the Ali-Rogers fits (`matRad_PhotonSpectrumAliRogers.fromNominalEnergy`), with or without flattening filter according to the new optional field `machine.data.hasFlatteningFilter` (default true); this replaces the fallback to the Mohan 6 MV spectrum file of ompMC.
- `matRad_assignPropertiesFromStruct` has the name-value option `throwOnError`, which raises an error instead of a warning when a property cannot be assigned (e.g. a value rejected by a set method). Without it the behavior is unchanged
- Virtual source models of the treatment head: the class hierarchy `matRad_VirtualSourceModel` (`matRad/basedata/sourceModels`) with the single-source Tacke model `matRad_VirtualSourceModelTacke` (Gaussian focal spot, one spectrum of all photons, radial photon density table in a plane below the flattening filter, optional output correction) and the two-source model `matRad_VirtualSourceModelTwoSource` (type `twoSource`: a list of Gaussian photon sources with their own planes, weights and spectra, usually the focal spot and an extra-focal source at the flattening filter, after Fippel et al 2003; the visible source mass through both faces of the collimators gives the head scatter factor, `getPhotonFluence` with the field openings of `matRad_VirtualSourceModel.rectangularFieldApertures`; a tabulated or horn-shaped primary intensity; output correction over square fields or jaw openings; not inferable from pencil beam data and not yet used by a dose engine). Both models describe their optional electron contamination in the same way, as particle source of an electron spectrum and lateral parts (a disc or Gaussian source in a head plane aimed at the target plane or over the open field, or the field shape convolved with a Gaussian as in AAA / Acuros XB), read with `getElectronSpectrum`. `matRad_FluenceSpectrum.hasOffAxisModel` is public. Machines store their spectra once in `machine.data.spectra.<id>` (`matRad_FluenceSpectrum.fromMachine`; spectrum components `'extraFocal'` and `'contamination'` replace `'headScatter'`) and their source models in `machine.data.sourceModels.<type>`, which reference the spectra by id. Dose engines list the model types they can use in `supportedSourceModels` and take the model from the new option `pln.propDoseCalc.sourceModel` (default: the first supported model of the machine; models the machine lacks are inferred from `primaryFluence`, `penumbraFWHMatIso` and the spectrum, which reproduces the previous behavior). Engines query the models only through the interface of the base class (`getFluence`, `getFluenceProfile`, `getSpectrum`, `getBinnedSpectrum`, `getTermaSofteningFactor`, `getEdgePenumbraFWHM`, `getBeamletEdgeFWHM`, `getSourceFWHM`). The collapsed cone engine takes its penumbra (focal spot projected through the focused MLC leaf stack `machine.meta.headGeometry.mlc`, else the collimator at `machine.meta.SCD`, combined in quadrature with the Gaussian blur of the leaf shape in the new optional field `machine.meta.headGeometry.mlcEdgeBlurFWHM`, see `getBeamletEdgeFWHM`), its fluence (blurred by the focal spot) and its spectrum from the source model and scales the TERMA of each ray with the TERMA of the off-axis spectrum relative to the central axis spectrum (off-axis softening); the ompMC engine takes its focal spot and spectrum from the source model (instead of the penumbra and the Mohan 6 MV spectrum file) and weights each beamlet with the fluence of the model, which it previously ignored, times the softening factor at 100 mm depth. A Tacke fluence table is a photon density (`fluenceType` `'photon'`) or a dose-shaped profile (`'dose'`, e.g. inferred from `primaryFluence`), which is not softened again; an inferred model is reported with a warning. `matRad_FluenceSpectrum.massAttenuation` also provides water. `photons_Generic.mat` now describes the Siemens ARTISTE 6 MV with 160 MLC: `machine.meta.SCD` is 460 mm (lower edge of the leaves, previously 500 mm), the new `machine.meta.headGeometry` holds the distances of the head components and a blur of 3.5 mm at the curved leaf ends (fitted to the measured leaf-end penumbra), `machine.data.spectra` the total, primary and extra-focal photon and the contamination electron spectra of the PRIMUS 6 MV phase spaces, `machine.data.sourceModels.tacke` a Tacke model with a 1.75 mm focal spot and a photon density fitted to the measured profile, and `machine.data.sourceModels.twoSource` a two-source model with a 1.52 mm focal spot and an extra-focal source of 30.24 mm FWHM at 106 mm with weight 0.1325, fitted to the measured output factors. `writeEgsnrcSpectrum` accepts a separator for readers without comma support
- Beam limiting devices for photon fields: `matRad_BeamLimitingDevice` with the multileaf collimator `matRad_BeamLimitingDeviceMLC` (leaves of different widths, along x or y) and the jaws `matRad_BeamLimitingDeviceJaws`. The segments of a field are stored with their weight, collimator angle and devices in `stf.ray.shapes`; `matRad_FieldShape` collects the functions to combine, convert and check them
- Field-based dose calculation directly from a sequencing result: `matRad_calcDoseForward(ct, cst, stf, pln, resultGUI.sequencing)`
- `DoseEngines.matRad_PhotonCollapsedConeEngine` supports field shapes (`stf.bixelWidth = 'field'`), with the penumbra of each device (`matRad_VirtualSourceModel.getDeviceEdgeFWHM`)
- Net field shapes (`stf.ray.shape`) carry their pixel size in `stf.ray.shapeResolution`, and the flags `shapeIsConvolved` and `shapeIncludesPrimaryFluence` tell the dose engines that a map already contains the penumbra or the primary fluence
- Field shapes of arcs: devices with moving leaves or jaws hold their positions at the start and stop of a segment (`leafPositionsFinal`, `positionsFinal`), and the dose engines use the average over the motion. A field-based VMAT dose uses one beam per control point interval
- `DoseEngines.matRad_TopasMCEngine` simulates field shapes with rotated collimators, with jaws and with moving leaves
- Beam hardening of `DoseEngines.matRad_PhotonCollapsedConeEngine` from the energy spectrum of the source model: the TERMA is calculated from the spectrum at the depth and off-axis angle of each voxel, separately for the primary and the scatter part of the kernel (`matRad_calcCollapsedConeTerma`, after Hoban 1995). `pln.propDoseCalc.hardeningCorrection` selects `'spectrum'` (default), `'fit'` (attenuation fitted to the pencil beam data, as before) or `'none'` and no longer accepts `true` or `false`. `matRad_collapsedConeTransport` and `matRad_collapsedConeMex` accept one TERMA per kernel component; an existing mex file has to be compiled again with `matRad_compileCollapsedConeMex`
- The polar cones of `DoseEngines.matRad_PhotonCollapsedConeEngine` are narrower in forward direction (`pln.propDoseCalc.kernelSettings.polarBins = 'energy'`: about the same energy per cone, after Jacques et al. 2011), which increases the dose of small fields at depth (5 x 5 cm² by 1.6 % at 250 mm) at about the same calculation time. `'uniform'` restores the bins of the same width

### Fixed

- Progress display in the console no longer gets mangled when other log output is written in between updates: `matRad_progress` accepts an optional `linereset` argument, used by the pencil-beam dose engines to restart the progress display for each beam
- Removed a duplicated progress printout per beam during stf generation
- The debug visualization of external beam stf generation (`visMode > 0`) crashed on undefined variables since the class-based generator refactor and now works again; the LPS subplot also gets its own axis labels instead of relabeling the beam's eye view
- Direct aperture optimization: the constraint Jacobian was wrong for several entries and the VMAT leaf position bookkeeping was inconsistent between the aperture vector and the aperture info struct; both are now covered by finite-difference consistency tests (`test_daoGradientConsistency`)
- `matRad_recalcApertureInfo` populated `nextDAOBeamIx` from `lastDAOBeamIx`, so every recalculated beam believed its next DAO anchor was its previous one and the interpolation between control points was weighted against the wrong pair of apertures
- VMAT arc pruning and refinement produced invalid geometry for arcs traversed in decreasing gantry angle direction, and the refined apertures were written to the wrong shape fields
- `matRad_calcMaxLeafSpeed` computed the right-leaf speed from the left-leaf positions, so right-leaf motion never contributed to the reported maximum leaf speed
- VMC++ dose calculation did not run on Windows and used inconsistent coordinate conventions
- The MCsquare Windows binary is called with an explicit path prefix, so it is found regardless of the current directory
- `MatRad_Config.loadobj` merged saved structs using the wrong loop variable
- The Sphinx documentation now builds without warnings: the parameter tables of several docstrings were malformed reStructuredText and rendered as run-together prose, five functions had a comment banner in place of their summary line, and three `.rst` files had a broken cross reference, a short title underline and a misindented list
- Matlab's two-argument `round(x,n)` was used in VMAT steering information generation, the sampling report and the DVH band plot, which errors on Octave because its `round` takes the value alone. These now call the new `matRad_roundCompat`, and a test guards against reintroducing the two-argument form
- Classes living in `@` folders were missing from the API documentation and the MATLAB module index, since `automodule` does not descend into them: `matRad_OptimizationProblem` and its DAO and VMAT subclasses, `matRad_DoseEngineBase` and `matRad_ParticleFREDEngine` are now documented explicitly. The `FluenceObjectives` package was likewise missing and is now included
- `matRad_LinearScalingModel.getRBEminMax`: the LET threshold mask was written as a chained `a < b < c` comparison, which MATLAB evaluates as `(a < b) < c` and is therefore always true, so the interior branch silently covered every voxel; out-of-range LET values were then extrapolated with the raw (unclamped) LET instead of the threshold LET; and the final normalization divided by `vAlphaX` indexed with that always-true mask instead of the full vector, leaving clamped voxels unnormalized. Added a regression test (`test_getRBEminMax_LinearScalingModel`)
- `DoseEngines.matRad_ParticleFREDEngine`: the LETd cube loaded in forward dose calculation (`matRad_calcDoseForward`) was not converted from MeV/cm to keV/µm and was therefore ten times too large; the conversion was only applied to the dose influence matrix. Reading dose influence matrices in FRED `ijFormatVersion` 31 (the default since FRED 3.76) failed in `readSparseDataV3`, and a missing LETd cube in forward calculation raised an undefined-variable error instead of naming the file. Added test fixtures and regression tests for the ij file formats 20, 21 and 31 that compare forward and dij LETd (`test_FREDEngine`)
- `matRad_PhotonPencilBeamSVDEngine`: in bixel-based dose calculation every bixel lay half a convolution pixel beside its ray (0.25 mm in both lateral directions at 5 mm bixel width and 0.5 mm convolution resolution, 0.5 mm if the bixel width is an odd multiple of the resolution). Bixels are now centered on their rays, which slightly changes all bixel-based photon doses and dose influence matrices. Bixel widths that are an odd multiple of the convolution resolution no longer fail with `useCustomPrimaryPhotonFluence`. The photon test data (`photons_testData.mat`) was regenerated without dij sampling and with explicit lateral/kernel cutoffs so it can be shared with pyRadPlan; dij sampling is tested separately (`test_dijSamplingSVDPBphotons`)
- `matRad_PhotonPencilBeamSVDEngine` with `useCustomPrimaryPhotonFluence`: the primary fluence of a bixel was evaluated with the ray position in world coordinates instead of the beam's eye view and with the lateral offset mirrored through the ray center. For gantry angles other than 0 and 180 degrees (and for couch rotations) bixels therefore got the fluence of the wrong distance to the central axis, and the fluence tilt across each bixel was reversed. Added regression tests (`test_customPrimaryFluenceGantryInvariance`, `test_customPrimaryFluenceTiltDirection`)
- `matRad_PhotonPencilBeamSVDEngine` dij sampling: tail voxels in the deepest radiological depth cluster were never kept, so sampled photon dose influence matrices underestimated the dose (by about 0.3 % of the total dose in the photon test case), and if all tail voxels were shallower than two clusters (`dijSampling.deltaRadDepth`) the whole tail was dropped. Sampling is now unbiased. Added regression tests (`test_dijSamplingShallowRadDepths` and a total dose check in `test_dijSamplingSVDPBphotons`)
- `matRad_PhotonPencilBeamSVDEngine`: the Gaussian penumbra filter and the dose kernels were sampled on grids without their last positive sample, which made bixel doses slightly asymmetric when the kernel is cut off (1.4e-4 of the maximum dose at `kernelCutOff = 20` mm). Both grids are now symmetric around the ray (`test_bixelDoseMirrorSymmetricWithKernelCutOff`)
- `matRad_PhotonPencilBeamSVDEngine` field-based dose calculation (`bixelWidth = 'field'`): field shape pixels cover `[g, g + convResolution)` but were placed at `g`, which shifted every field by half a convolution pixel (0.25 mm in both lateral directions). Field shapes are now evaluated at their pixel centers. A field shape whose size does not match `collimation.fieldWidth` now raises a clear error. `matRad_aperture2collimation` / `aperture2collimation` of the photon leaf sequencers now builds the shapes on the grid the engine expects and stores `ray.rayPos` and `ray.targetPoint`, so sequenced apertures can be recalculated with the SVD engine (`test_fieldBasedDoseMirrorSymmetric`, `test_fieldBasedDoseMatchesSequencedBixelDose`, `test_fieldBasedShapeSizeMismatchErrors`)
- Scenario indexing with multiple CT scenarios (#935): `matRad_ScenarioModel.scenNum` returned the position of a scenario in `find(scenMask)` instead of its row in `linearMask` / `scenProb`. As a consequence the pencil beam engines (photons and particles) computed most scenarios of a multi-CT scenario model (e.g. 28 of 36 for `wcScen` with four CT scenarios) on the radiological depths of the wrong CT scenario and/or with the wrong range shift; at zero setup and range error, every CT scenario got the dose of the first one. Stochastic optimization (`STOCH`) and `matRad_calculateProbabilisticQuantities` likewise paired the dose influence of a scenario with the probability of another one, and `matRad_calculateProbabilisticQuantities` failed for more than one CT scenario in its default `'phase'` mode. `matRad_NominalScenario` and `matRad_RandomScenarios` now also store `linearMask` in the order of `scenForProb`
- Scenario models on a subset of the CT scenarios (`ctScenProb` with CT scenario ids that are not `1:n`, #905): `extractSingleScenario` selected the `ctScenProb` row by CT scenario id, and the pencil beam engines treated the position of a CT scenario as its id and therefore did not compute dose for such scenarios. `matRad_ScenarioModel.sub2scenIx` now consistently takes the CT scenario id (as stored in `linearMask(:,1)`) for all scenario models
- `matRad_fluenceOptimization` with multiple CT scenarios: if only a subset of the CT scenarios was optimized (`pln.propOpt.scen4D`, including the default of using only the first CT scenario), robust optimization used scenario indices relative to that subset as indices into the full dose influence, i.e., the dose of other CT scenarios and shifts. The bixel weight initialization, the nominal objectives (robustness `'none'`) and the returned nominal dose now use the CT scenarios that were actually computed, and without `pln.propOpt.scen4D` the first computed CT scenario is used instead of always CT scenario 1
- `matRad_interp1` and `matRad_RayTracer.traceCube` called `isgpuarray`, which belongs to the Parallel Computing Toolbox, so dose calculation and stf generation failed in MATLAB installations without the toolbox. They now use the new `matRad_isgpuarrayCompat`, which only checks the class of its input (#938)
- `matRad_electronDensitiesToHU` failed with "Not enough input arguments" whenever the ct did not contain an HLUT, because `matRad_loadHLUT` was called without the radiation mode. The function now takes an optional `radiationMode` (character array or `pln` struct, default `'photons'`) that is used to select the HLUT; for particle CTs it has to be passed explicitly, as the HLUT then maps to relative stopping power. HLUTs in which several HU values map to the same density (such as the air plateau of the default HLUT) are no longer rejected as not bijective: densities on such a plateau are mapped to its lowest HU value (with a warning), while densities above and below it are inverted exactly. Added regression tests (`test_electronDensitiesToHU`) (#941)
- `matRad_calcCubes` aggregated the uncertainty quantities of the dij (`_std`, `_batchStd`, `_MCvar`) linearly like the dose instead of using the error propagation of the weighted sum: standard deviations are now added quadratically with the squared weights, variances are scaled with the squared weights, and `NaN` values are set to zero for both (#940)
- `DoseEngines.matRad_PhotonOmpMCEngine`: forward dose calculation (`matRad_calcDoseForward` with `pln.propDoseCalc.engine = 'ompMC'`) failed with a reshape error as soon as a beam had more than one bixel, because the weighted beamlet doses (and their Monte Carlo variances with `outputMCvariance`) were not accumulated per beam. The engine now returns one dij column per beam like the other direct dose engines (#939)
- `DoseEngines.matRad_DoseEngineBase.getEngineFromPln`, `matRad_StfGeneratorBase.getGeneratorFromPln` and `matRad_SequencerBase.getSequencerFromPln` fell back to the default without saying why the requested class could not be used, and the fallback then warned that the plan asked for "inconsistent" engines, generators or sequencers. The warning now names the request and the reason (unknown name, unsupported radiation mode, or the message of the class's `isAvailable` check), using the new `matRad_resolveClassSelection`, and the misleading inconsistency warning is no longer issued, also not for requests that differ from the short name only in case. `matRad_BiologicalModel.create` and `matRad_ScenarioModel.create` name the requested and the available models when they fall back (#943)
- `matRad_DicomExporter` stored a `resultGUI` passed to the constructor in `pln`, so neither RTDoses nor the RTPlan were exported. The photon RTPlan export failed for plans imported from DICOM, for sequenced apertures carrying a source to collimator distance and when loading the machine to obtain it, and wrote the mean dose of the first beam as `BeamDose` of every beam (now omitted). The first control point now contains the beam limiting device and table top angles required by the standard, the patient setup uses the exporter's `PatientPosition`, and the RTStruct reference is only written if an RTStruct was exported
- Photon DICOM RTPlan export: the MLC leaf positions of fields that are not symmetric around the isocenter along the leaf travel normal were written to the wrong leaf pairs (shifted by the asymmetry), since the aperture rows were assigned to matRad's leaf pair indices, which run against IEC Y, while the leaf position boundaries were written in ascending order
- `matRad_exportDicomRTDoses`: the reference to the RTPlan lacked the fraction group and, for beam doses, the beam required by the DICOM standard, and used the RT Plan instead of the RT Ion Plan SOP class for particle plans. The RTDoses never referenced the exported RTPlan, since MATLAB's `dicomwrite` assigns a new SOP Instance UID when writing; `matRad_exportDicom` (and the GUI's export dialog) now exports the RTPlan before the RTDoses, which reference the UID of the written plan. The RTPlan no longer references the RTDoses (an optional attribute)
- `matRad_exportDicomRTPlan` wrote the identifiers of an imported plan (SOP Instance, Series and Frame of Reference UIDs, study, patient, dates) and its approval status into the exported plan. Only the plan label and name of an imported plan are kept now, the plan is otherwise identified like a new plan and exported as `UNAPPROVED`
- `matRad_importDicomSteeringParticles`: the weights and spot sizes of rays with several energies were not reordered with the energies, so they were assigned to the wrong energies whenever the energy layers in the plan were not in ascending order, and range shifters got an empty source to range shifter distance. `matRad_importDicomRTPlan` no longer warns about missing particle mass and atomic number for proton plans
- The exported DICOM RTStructs and RTDoses now validate against the DICOM standard: `matRad_exportDicomRTStruct` writes the Position Reference Indicator and the Referenced SOP Class UID of the referenced study, and no longer writes image plane attributes and the retired ROI Observation Label; `matRad_exportDicomRTDoses` writes the required Frame Increment Pointer of the multi-frame dose grid and no longer writes rescale attributes and Images in Acquisition, which are not part of the RT Dose IOD
- `matRad_importDicomRTDose` named every imported RTDose `physicalDose` or `RBExDose` (or `CODED`) according to its Dose Type, because the Dose Comment it uses to recognize matRad's quantities was not passed on by `matRad_interpDicomDoseCube`; quantities exported by matRad (LET, RBE, LQ model cubes, model-specific RBE-weighted doses) are now imported under their names. Beam doses got their beam number from a counter instead of the referenced beam in the plan, because the plan reference was read with a wrong field path
- `matRad_MCemittanceBaseData`: the range straggling of carbon and helium ions was computed with the proton straggling constant. The constant is now scaled by Z^2/A^2, so ion beams get less straggling and a larger fitted energy spread in Monte Carlo base data. For helium above about 100 MeV/u the fit previously fell back to a monoenergetic beam (`test_MCemittanceBaseData`)
- `matRad_TopasMCEngine`: helium beams above 125 MeV/u had ranges that were too short. TOPAS builds its EM tables only up to 500 MeV total kinetic energy by default, and the engine now extends them to 9500 MeV (`test_topasEMTableRange`)
- `matRad_MCemittanceBaseData` on Octave: depth dose curves starting at a depth > 0 (such as the generic helium machine) were interpolated to NA at the surface, so the Bragg peak width could not be determined and the fitted energy spread was far too large (e.g. 7.7 % instead of 1.0 % at 71 MeV/u). The curves are now extrapolated as in Matlab (`test_MCemittanceBaseData`)

- `matRad_identifyClassesByConstantProperties` uses deferred `feval` constructor wrappers on Octave, avoiding a constructor-handle bug that prevents discovered non-package classes from calling their own private or protected methods with dot syntax (including `matRad_StfGeneratorPhotonVMAT.setupArcAngles`)
- `matRad_PhotonPencilBeamSVDEngine`: the absolute dose depended on the kernel convolution resolution `intConvResolution`. The first entry of the tabulated kernels is the kernel integrated over the central disc of radius `kernelPos(2)` (0.5 mm), as written by the kernel fit, but it was sampled like a density, so it scaled with `intConvResolution^2`: open field doses were about 3 % higher at 0.25 mm and about 3 times higher at 1 mm than at the default 0.5 mm. The central disc is now added as a fixed weight on the central pixel (new static method `getKernelMatrix`), which leaves doses at 0.5 mm unchanged and keeps them within 1 % at 0.25 and 1 mm (`test_kernelMatrixIntegralResolutionInvariant`, `test_openFieldDoseResolutionInvariant`)
- Brachytherapy: `matRad_comparePlnStf` / `matRad_compareDijStf` failed on the missing beam fields of a brachy stf, which kept optimization disabled in the GUI; they now compare seeds per needle, seed distance, template grid distance and number of seeds
- Brachytherapy: forward dose calculation (`matRad_calcDoseForward`, GUI recalculation) failed because `matRad_TG43BrachyEngine` relied on the ray-based base implementation
- `matRad_TG43BrachyEngine` always used the 2D formalism and ignored `pln.propDoseCalc.TG43approximation = '1D'` (2D is now the explicit default); the 1D dose rate failed on an undefined `matRad_cfg` and on base data without `SourceStrengthImplanted`
- `matRad_TG43BrachyEngine` did not implement the static `isAvailable` check, so calling it raised the abstract base class error and engine discovery fell back to matching the radiation mode only; it now checks the brachy machine for the TG43 radial dose and 1D or 2D anisotropy data
- `matRad_StfGeneratorBrachy` failed on an undefined `matRad_cfg` when reporting an unsupported scenario model
- GUI: the *Recenter* button jumped to a stale isocenter for plans without isocenter (e.g. brachytherapy) and now uses the target center
- `matRad_PlanWidget`: helium and VHEE kept the enabled / disabled options of the previously selected radiation modality. Helium now offers the same options as the other particles; for VHEE, sequencing, DAO and 3D conformal planning are disabled and `pln.propOpt.conf3D` is reset
- Octave: isodose lines in the 3D view (`matRad_plotIsoDoseLines3D`) failed without precomputed contours because `contourslice` and `verLessThan('matlab',...)` are not available; contours are now computed with `matRad_computeIsoDoseContours` (no lines are drawn if no iso levels are given). `matRad_plotVois3D` no longer fails on VOI surfaces without faces (e.g. very small structures)
- `matRad_plotPlan3D` drew the beams at their world coordinates into the 3D view, which uses cube coordinates, so they were shifted against CT, contours and dose in the GUI. It takes the grid (e.g. `ct`) as optional fourth argument to transform isocenters and brachytherapy seeds; without it, the plan is plotted in world coordinates as before
- `matRad_TG43BrachyEngine`: the TG43 1D formalism strongly overestimated the dose rate closer to the seed than the first tabulated anisotropy factor (for the LDR machine by a factor of about 13 at 1 mm), because the extrapolation followed Eq. (2) of the TG-43U1S1 report, which contains a misprint. It now follows the equation as corrected in the 2010 erratum (solid angle average of the line source geometry function), which reproduces the values published in the report. The anisotropy factor is interpolated log-linearly as recommended there instead of with a polynomial fit, and the 1D dose rate no longer diverges at the seed position
- `matRad_TG43BrachyEngine`: 1D and 2D dose rates now follow the interpolation and extrapolation recommended in the TG-43U1S1 report, which changes calculated doses. The radial dose function is interpolated log-linearly and extrapolated exponentially instead of with a polynomial fit and a linear extrapolation (deviations from the tabulated values of up to 7 % and slightly negative doses at large distances for the LDR machine). The 2D anisotropy function uses the nearest tabulated distance outside of its table instead of 1, and tables for polar angles up to 90 degrees are mirrored, so that the anisotropy of the LDR machine is no longer ignored above 80 degrees. The line source geometry function was wrong for some points closer to the source than half its length, and the 2D dose rate inside the source capsule is now the one at its surface
- `matRad_TG43BrachyEngine`: missing base data fields of the TG43 1D formalism are now reported by name instead of with an undefined variable error
- `matRad_PhotonPencilBeamSVDEngine`: field-based dose calculation of a sequenced plan (`matRad_aperture2collimation`) failed with a matrix size error as soon as a beam had more than one segment
- The DICOM import of photon plans ignored the collimator angle, so that rotated fields were calculated at angle 0 (#962). It also assigned the isocenters of plans with several isocenters in the order of the beams in the plan although the beams were sorted by their angles, and could not import two beams with the same angles
- The DICOM import of photon arcs and sliding window fields used the leaf positions and the gantry angle at the start of each control point interval for the whole interval. It now imports the motion, with one beam per interval of an arc
- `matRad_DicomExporter`: photon RTPlans had one control point per aperture, which describes leaves that move continuously from one aperture to the next. Each aperture now has a control point at its start and its end
- `DoseEngines.matRad_TopasMCEngine`: the simulated photon MLC was rotated by 180 degrees around the beam axis, and its position depended on `machine.meta.SCD`, which only fitted the phase space for an SCD of 500 mm. The position now follows from the new property `photonPhaseSpaceDistance`

### Changed

- Consistency handling of gantry and couch angles in external beam stf generators was reworked: the property setters no longer silently pad or trim the respective other angle vector. Inconsistent numbers of gantry and couch angles now throw an error, both when set via `pln.propStf` and (on use) when set directly on the generator. As a documented convenience, a scalar couch angle is valid for any number of gantry angles and is applied to all beams
- Refactored leaf/spot sequencing into an object-oriented class hierarchy (`matRad_SequencerBase` with the photon MLC sequencers `matRad_PhotonLeafSequencerSiochi`/`matRad_PhotonLeafSequencerXia`/`matRad_PhotonLeafSequencerEngel` and the particle spot sequencer `matRad_ParticleScanningSequencerSpill`), mirroring the dose engine design. The sequencer is selected via `pln.propSeq.sequencer` and discovered automatically. VMAT (dynamic/arc) delivery is now also implemented in this hierarchy: `matRad_PhotonLeafSequencerVMATAbstract` holds the FMO-beam gating, arc spreading and leaf-speed/dose-rate post-processing shared by any VMAT-capable sequencer, and `matRad_PhotonLeafSequencerSiochi` (the only sequencer that ever supported VMAT) derives from it. The previous `matRad_siochiLeafSequencing`/`matRad_xiaLeafSequencing`/`matRad_engelLeafSequencing` functions have been removed; `pln.propSeq.sequencer`/`pln.propOpt.runVMAT` keep working exactly as before.
- Argument order of `matRad_sequencing` changed to `matRad_sequencing(resultGUI, stf, pln, dij)`; the previous order (with `dij` and `pln` swapped) is still accepted with a deprecation warning
- The arc bookkeeping in `stf` and `apertureInfo` was renamed for readability: the `propVMAT` sub-struct became `arc`, `lim_l`/`lim_r` became `limLeft`/`limRight`, the `_I`/`_F` leaf position suffixes became `Initial`/`Final`, and `apertureInfo.constraints` became `apertureInfo.deliveryConstraints`. `matRad_upgradeApertureInfo` converts aperture info saved by an older matRad version, so stored plans keep working
- The sequencer property `sequencingLevel` was renamed to `numLevels`; the old name still works as a deprecated alias. For VMAT it is only a starting value, since the sequencer re-stratifies at increasing level counts until every fluence-optimized beam yields at least as many apertures as it has DAO control points
- `matRad_doseRecalc` was replaced by `matRad_refineApertureArc`, which separates interpolating the apertures onto a finer gantry angle grid from the forward dose calculation, and can optionally reuse an existing dij instead of recomputing one
- `matRad_calcDeliveryMetrics` moved to `planAnalysis` and is now a side-effect-free calculation returning the metrics in `resultGUI.deliveryMetrics`, instead of printing them and modifying its input
- `matRad_fluenceOptimization` no longer needs the `stf`: the fluence-optimization beam bookkeeping of a VMAT plan travels in the dij (`dij.isFMOBeam`). Passing an stf in the 4th position is still accepted with a deprecation warning
- The post-DAO prescription scaling moved from the top-level `pln.scaleDRx`/`DRx`/`RxStruct` to `pln.propOpt.scaleToPrescription`/`prescribedDose`/`prescriptionStructIx`; the old locations are honored with a deprecation warning
- The DAO and VMAT optimization problems no longer keep near-duplicate copies of the objective, gradient and Jacobian code: `matRad_OptimizationProblemVMAT` derives from `matRad_OptimizationProblemDAO` and overrides only what differs. `matRad_bixWeightAndGrad` was renamed `matRad_calcBixelWeightAndGradient` and its contract aligned with the API names
- The VMAT gantry angle helper `matRad_VMATGantryAngles` was removed; the arc angle placement it performed is part of the `PhotonVMAT` stf generator
- The Gaussian fluence smoothing that VMAT sequencing applied to every fluence map before stratifying it is now selectable via `pln.propSeq.arcFluenceSmoothing` (`'gaussian'`, the default, or `'none'`), and how surplus apertures are discarded via `pln.propSeq.apertureSelection` (`'doseAreaProduct'`, the default, or `'leastSquares'`, which keeps the apertures that best reconstruct the optimized fluence and refits their weights to it). The loop that raises the stratification level count until enough apertures exist is now bounded and reports what to change, instead of spinning forever on a fluence that is flat over its whole field
- The promotion of cst objectives/constraints to objects and the rescaling of their dose parameters to the dose per fraction, previously duplicated in `matRad_fluenceOptimization` and `matRad_directApertureOptimization`, moved into `matRad_fractionateCstFunctions`
- The dose grid is now centered on the CT instead of being anchored at the first CT voxel (#937). It is created by the new `matRad_createDoseGridAxes` with the smallest number of voxels that covers the whole CT, whereas before it started at the first CT voxel center and ended short of the CT whenever the CT extent was not a multiple of the dose grid resolution, which shifted the dose grid towards the low end of the CT (e.g. by 1.5 mm for the TG119 phantom with a 5 mm dose grid). If the dose grid resolution equals the CT resolution, the dose grid still reproduces the CT grid exactly. Because the outermost dose voxel centers can now lie beyond the CT voxel centers, `matRad_interp3` accepts `'nearest'` as extrapolation mode (edge values are replicated instead of creating NaNs), which is used when resampling the CT, structures and radiological depths to the dose grid as well as when resampling the dose back to the CT grid in `matRad_calcCubes`. The MCsquare engine now derives the isocenter offset from the dose grid itself. Since a slightly coarser dose grid can now have the same dimensions as the CT, `matRad_calcCubes` (and the VMC++ dose grid check) compare the grids with the new `matRad_isSameGrid`, which also compares the voxel positions. Dose influence matrices and doses calculated on a resampled dose grid change slightly as a consequence (voxel positions and structure masks), while results on the CT grid are unchanged
- `matRad_exportDicomRTDoses` writes LET (previously `PHYSICAL`) and RBE (previously Dose Units `RELATIVE`, which denotes a dose relative to a reference dose) as `EFFECTIVE` dose in `GY` and describes the actual quantity and unit in the Dose Comment, which now starts with the cube's name followed by unit and description. `SqrtBetaDoseCube` cubes are exported as well
- `matRad_TG43BrachyEngine` evaluates the dose rate seed by seed only for dose points inside the structures of the `cst` (as the other dose engines do) and within `DistanceCutoff`, and stores the dose influence matrix sparse instead of building dense (dose points x seeds) distance and dose rate matrices (PROSTATE with 624 seeds on a 3 mm grid: at most 7.3 GB instead of ~45 GB)
- `matRad_TG43BrachyEngine` no longer overrides the dose grid resolution with 5 mm and uses the matRad default (`matRad_cfg.defaults.propDoseCalc.doseGrid`, 3 mm). Set `pln.propDoseCalc.doseGrid.resolution` to keep the coarser grid
- The lateral dij sampling of `DoseEngines.matRad_PhotonPencilBeamSVDEngine` moved to the standalone function `matRad_sampleDij`, shared with the collapsed cone engine; results are unchanged
- The DICOM import of photon plans stores the field segments with their devices in `stf.ray.shapes` instead of `pln.propStf.collimation`. `matRad_importFieldShapes` returns the segments, and `matRad_visPhotonFieldShapes` takes the `stf`
- `matRad_aperture2collimation` returns field shapes with an MLC instead of `pln.propStf.collimation` and a map per segment. The beams have one bixel instead of one per segment
- `DoseEngines.matRad_TopasMCEngine` reads the MLC from the field shapes, also with leaves of different widths. It stops with an error for shapes it cannot simulate (net maps, leaves along y)
- `DoseEngines.matRad_PhotonPencilBeamSVDEngine` weights each bixel with the mean primary fluence of the machine by default (new option `pln.propDoseCalc.bixelPrimaryFluence = 'weighted'`), so that a sequenced plan delivers the planned dose. This raises the dose of off-axis bixels of the Generic machine by 1.5 % at 25 mm and up to 8 % at 150 mm. `'uniform'` restores the previous dose. The dij stores the option in `dij.primaryFluence`, and `matRad_sequencing` warns if it is `'uniform'`
- The SVD pencil beam engine (`DoseEngines.matRad_PhotonPencilBeamSVDEngine`) adapts the lateral reach of the bixels to the size of each beam instead of always cutting off their scatter at `geometricLateralCutOff` (50 mm). The reach keeps the fraction `pln.propDoseCalc.dosimetricLateralCutOff` (0.995) of the dose in the middle of the beam. Existing plans with fields wider than about 10 cm get a higher dose from the dose influence matrix: on the axis of a 20 x 20 cm² field, it increases by 6 % at 50 mm depth and 16 % at 200 mm. The matrix also gets larger. `dosimetricLateralCutOff = 0` restores the previous cut-off, 1 includes all scatter. Voxels far from a bixel are thinned out before the dose calculation (`dijSampling.thinningFactor`, `dijSampling.thinningCutOff`)

### Deprecated

- `pln.propStf.collimation` is deprecated and will be removed in a future release. Field shapes that need it are converted with a warning when the dose is calculated
- `pln.propDoseCalc.useCustomPrimaryPhotonFluence` is deprecated in favor of `bixelPrimaryFluence` (`true` is `'convolved'`, `false` is `'uniform'`)

## 3.2.3 - 2026-07-11

### Added

- Support for oxygen ions, including `oxygen_Generic` base data, the MKM biological model (`matRad_MKM` / z*-based LQ models), and oxygen handling in the particle stf generators and pencil-beam engine
- Userfolders can now also be set via environment variable `MATRAD_USERDATA`
- Documentation: Documented the userfolder feature and its usage as well as other datastructures more clearly
- Range shifter lateral scattering (`matRad_calcSigmaRashi`) is now modeled for heavier ions (helium, carbon, oxygen) in addition to protons
- Precompiled IPOPT interface binaries for Octave 8.4.0 on Linux (`ipopt.mexoct840a64`) and Windows (`ipopt.mexoct840w64`), together with an updated MinGW compilation script
- CI: added dependabot configuration for monthly, grouped GitHub Actions updates
- Octave >= 10 mex file for ipopt linked against Octave's OpenBLAS and LAPACK.

### Fixed

- possible negative doses in finesampling engine due to extrapolation in kernel interpolation
- correct parsing of all optional arguments of the `traceCube` function for `matRad_RayTracer`
- corrected an inconsistency where analytical dose calculations used an RSP cube with `ignoreOutsideDensities` applied, while MC dose engines often converted materials directly from the HU cube without the same masking. Added the variables `ignoreOutsideDensities` and `useGivenEqDensityCube` to `pln.propStf` and `pln.propDoseCalc` to handle this consistently between STF generation and dose engines. Note that `ignoreOutsideDensities` now defaults to `false` (densities outside contours are kept), whereas dose calculation and STF generation previously masked outside densities by default, so results can differ unless the option is set explicitly.
- CheckGradients option for fmincon dropped due to change in Matlab 2026
- `dij.ax` and `dij.bx` are correctly handled as cell arrays in weight initialization
- `matRad_GriddedScenariosAbstract` now correctly allows single grid point (collapse to nominal value) for a specific error type
- Range shifter lateral scattering is now correctly applied to the lateral dose kernels of the analytical pencil-beam engines (HongPB, AnalyticalPB, SubsamplingPB); previously it was computed but never added, so range shifters produced no lateral broadening (#923)
- Fixed a unit bug in `matRad_calcSigmaRashi` where the base data range (in mm) was used directly in a cm-based formula, underestimating the range shifter scattering for protons
- Correct edge case in handling of empty bixels in `matRad_ParticlePencilBeamEngineAbstract`
- CI: pinned the Octave dicom package to 0.7.2 due to a build bug in newer releases

### Changed

- New version of photons_Generic.mat basedata file can now be provided, allowing a "version" field alongside "meta" and "data" files within the machine struct. Version 2 requires correct kernel normalization (without implying a spacing in the convolution integral). photons_Generic.mat has been updated to version 2 with correct kernel normalization.
- Photon dose calculation now does not rely on hardcoded convolution resolution integral normalization of machine kernels. Assumes that old kernels use hardcoded factor of 4 for 0.5 mm resolution (1/0.5^2).
- Improved matching of RTStruct contours to ct slices in DICOM import
- CI: Octave tests now run with Octave 8.4.0 on ubuntu-24.04 (previously Octave 6.4 on ubuntu-22.04)
- CI: updated GitHub Actions to current major versions (checkout v7, upload-artifact v7, download-artifact v8, and others)
- Octave now manages mex file versions differently. Since Octave 10, mex files only link against a dedicated mex library (instead of full octave and libinterp1). The mex file checker now checks for the latest available major version build, and tries to run it.

## [3.2.2] - 2026-03-26

### Fixed

- Fixed `matRad_version` in case of tagged releases.
- Fixed documentation: small documentation correction.

## [3.2.1] - 2026-03-25

### Added

- This patch fixes a multitude of issues with the new MATLAB Desktop from R2025 and reported minor issues in import/export, helper functions, and other utility functions. Apart from that, it introduces new flexibilities under the hood, such as single precision and raytracer vectorization, that do not intentionally change outward-facing behavior and can be tested before broader behavioral changes in a future major release. The license was also changed to BSD 3-Clause.
- Dose engines can now optionally run calculations in single precision while the default remains double. A new `precision` configuration property controls this.
- GPU acceleration is available as an opt-in property for optimization. Helper functions for translating matRad data structures to and from GPU arrays were added.
- The Siddon raytracer is now implemented as a class with vectorized ray processing and optional single-precision forcing.
- Pencil beam engines now expose a `traceOnDoseGrid` switch, defaulting to `false`, to optionally retain radiological depth cubes on the dose grid.
- Improvements to the phantom builder now also allow mm coordinates for phantom definition.
- The FRED interface was updated with new test data, improved version compatibility, and the ability to force `ijFormatVersion`.
- DICOM import now imports passively scattered proton beams, including gantry and couch angles.
- Documentation: added the full Sphinx and Read the Docs documentation build pipeline, including `readthedocs.yml`, a GitHub Actions workflow, the `docs/` folder, and the reStructuredText documentation structure.
- CI: added a standalone build step to GitHub Actions workflows with a matrix build for Windows, Linux, macOS Intel, and macOS Apple Silicon.
- CI: added preliminary pre-commit hook configuration with `miss_hit` and `codespell`, not yet enforced.
- CI: added a GitHub Actions workflow for documentation building triggered by changes to `docs/`.

### Changed

- Streamlined sequencing and 3D conformal calculations.
- Optimizer instantiation was reworked to allow more configuration options via `propOpt`.
- The `finalizeDose` call in dose engines was moved to `calcDoseForward` and `calcDoseInfluence`.
- The matRad license changed to BSD 3-Clause.
- Documentation: updated docstrings across many files to be Sphinx Napoleon compatible.
- Documentation: updated copyright notices to 2026.
- CI: made the coverage report workflow more tolerant to errors.
- CI: updated the MOcov submodule to include an md5 fix.

### Fixed

- Variance calculation from MC statistics can now be computed correctly.
- `matRad_plotSlice` input parsing was improved, including a fix for empty figure opening due to colormap array requests.
- TOPAS now correctly supports multiple alpha/beta values.
- Fixed range-shifter handling issues in MC dose calculation interfaces.
- Fixed a typo in the RBE model fallback load path.
- Fixed a typo in `addMUdataFromMachine`.
- Corrected the DICOM attribute for `SliceLocation`.
- Fixed a slight dimension interpretation issue in `cubeIndex2worldCoords`.
- Fixed scenario listing and the robustness field when serializing objectives to structs or displaying them in the CST.
- Multiple GUI fixes were added for MATLAB 2025 compatibility.
- GUI fixes include a missing plot handle, empty figure handles returned when the GUI is globally disabled, a `plotSlice` colormap issue, and scrolling in the viewing widget under Octave when `CurrentPoint` is empty.
- `numOfbeams` is no longer required because it can be inferred.

## [3.2.0] - 2025-10-30

### Added

- Added the FRED MC interface, if installed.
- Added VHEE planning with a generic unfocused beam and a focused beam. The generic beam can also be forwarded to TOPAS.
- Added a new `matRad_plotSlice` function with keyword/value syntax for more intuitive slice plotting.
- Added new examples for usage of FRED and VHEE and a workflow example for comparing dose calculation on synthetic CT to planning CT.
- CI: added a new `.gitlab-ci.yml` file to support GitLab CI/CD, including test and package stages, artifact handling, and configuration for MATLAB container images and licensing.
- CI: added more comprehensive dose calculation tests.
- Project: added a `.gitattributes` file to standardize line endings, treat certain file types as binary, and ensure `.m` files are not marked as executable.
- Project: added new contributors.

### Changed

- Updated examples to use `matRad_plotSlice`.
- The analytical functions from the Bortfeld Bragg Peak Model are now public and can be used to compute standard approximations such as range-energy relationships.
- CI: added `Global_Optimization_Toolbox` to the MATLAB products list in `.github/actions/test-matlab/action.yml`.
- CI: made the coverage PR comment step in `.github/workflows/coverage-report.yml` tolerant to errors to avoid workflow failures.

### Fixed

- The DICOM import widget now allows selection of multiple RTDose files.
- The DICOM import widget and importer now handle selected patients more consistently and robustly.
- The DICOM exporter writes quantities beyond dose, and the importer now tries to import them correctly.
- The DICOM exporter now always writes `ReferencedRTPlanSequence`, and the importer can now survive without it.
- The DVH widget no longer throws a warning during updates and handles scenarios and missing `xlabel` `axesHandle` parameters more robustly.
- GUI fixes were made for setting gantry angles and other parameters in the PlanningWidget.
- `EXTERNAL` contours are now recognized correctly.
- Improved performance when obtaining the Jacobian structure in optimization.
- Available classes such as dose engines are now cached for faster loading.
- GUI fixes were added for use in MATLAB Online.

## [3.1.0] - 2024-11-18

### Added

- Introduced a major file structure overhaul into organized subfolders such as `matRad`, `thirdParty`, and `examples` to improve clarity and maintainability.
- Introduced the `userdata` folder to maintain custom data.
- Introduced comprehensive scenario management, including support for 4D phase scenarios and automated scenario model instance tests.
- Added multiple robust optimization methods, including COWC, OWC, VWWC, and expected value.
- Transitioned dose calculation to object-oriented dose engines, improving structure and maintainability.
- Added a customizable TOPAS interface for ions and an experimental interface for photons.
- Reworked the workflow of existing Monte Carlo interfaces into the new engine format.
- Added a new coordinate system handling approach with separate world and cube systems and dedicated transformation functions.
- Recalculated the `proton_Generic` machine with stored phase space parameterization to facilitate consistent MC and PB calculations.
- Added a generic helium dataset including LET.
- Added a LET-based helium model.
- Added multiple variable RBE models for protons and helium with an object-oriented data model architecture.
- Added BED optimization.
- Replaced MATLAB GUIDE with a modern widget-based GUI.
- Added light and dark mode.
- Added a DICOM exporter for CTs, RTStruct, safeguarded RTPlan for photons, and RTDose.
- Refactored the DICOM importer for better use from scripts.
- Introduced MOxUnit and MOcov for automated unit tests, including example tests, as submodules.

### Changed

- Large parts of the GUI are now Octave compatible.
- Default configuration options are now stored in `MatRad_Config` under the `defaults` struct, with a compatibility layer for older access patterns.
- `matRad_calcCubes` was changed to accept a variety of Monte Carlo-related fields without changing typical current usage.
- Biological models are now defined in a fundamentally different way, and downward compatibility is not guaranteed.
- The object-oriented scenario models and biological models may cause issues in older scripts if matRad cannot infer the models.
- The old dose calculation functions remain in a compatibility and deprecation layer, but some configuration options may not work as intended.
- Unit tests are now run as GitHub Actions on MATLAB R2022b, the latest MATLAB release, and Octave 6.
- Compatibility is tested for Octave 6 through 9.
- Improved performance in interpolation.
- Improved performance in optimization.
- Cleaned up code for more consistent use of `MatRad_Config` error, warning, and logging mechanisms.
- Octave compatibility is tested for Octave 6 through 9, although IPOPT still needs to be compiled individually.
- The isocenter is now always given in world coordinates corresponding to the CT plane coordinates, whereas it previously used its own cube coordinate system based on voxel index times resolution.
- Other coordinate system bug fixes may induce changes when an existing script is rerun.
- Starting from major version `3.*`, matRad follows semantic versioning in `major.minor.patch` form.
- Major releases include major new features, such as a new modality, and may break top-level API compatibility.
- Minor releases include smaller new features, such as a new optimizer, objective, biomodel, or dose calculation algorithm, while preserving compatibility within the major release.
- Patch releases fix bugs and do not generally introduce new features, except for minimal configuration options that mitigate bugs in special cases.

### Fixed

- Resolved issues with `ompMC` mex file compilation and Octave compatibility warnings.
- Corrected path issues and file handling, especially for temporary directories and submodules.
- Fixed bugs in optimization objectives and constraints for special input cases.
- Fixed issues in DICOM import that expected non-standard tags.

### Deprecated

- The previous procedural dose calculation workflow has been superseded by object-oriented dose engines, although compatibility layers remain in place.

### Removed

- MATLAB GUIDE-based GUI usage as the primary GUI architecture.

## [2.10.1] - 2020-11-20

### Added

- Added blue/white/red difference maps to the available colormaps.
- Added the option `pln.propDoseCalc.useGivenEqDensityCube`, defaulting to `false`, to directly use the literal values from `ct.cube` and omit HU to WEQ conversion from `ct.cubeHU`.
- Added the option `pln.propDoseCalc.ignoreOutsideDensities`, defaulting to `true`, to disable or enable inclusion of WEPL outside the patient contour during ray tracing.

### Changed

- Release with small updates, cleanups, and bug fixes.
- Removed the hardcoded penumbra width in photon dose calculation so it can now be stored in the machine file as `machine.data.penumbraFWHMatIso`.
- Updated `ompMC` to use a virtual Gaussian source with measured penumbra values, including precompiled mex files.
- Updated Travis CI testing, speeding it up by using precompiled mex interfaces and including testing with MATLAB on Ubuntu, with Azure DevOps as fallback.
- Added GitHub automation such as Stalebot and issue and PR templates.
- Optimized Jacobian evaluation with a reported 10x to 100x speedup.
- Documentation: updated code documentation.

### Fixed

- Fixed a 3D view issue caused by inconsistent angles in `pln` and `stf`.
- Fixed incorrect DICOM UIDs and writing order in DICOM export.
- Fixed a colormap issue in plotting.
- Added new handling of environment checking with `matRad_cfg`, while retaining the old function.
- Removed unnecessary `global` statements before `matRad_cfg`.

## [2.10.0] - 2020-06-05

### Added

- Second release of matRad. Despite major incompatibilities with "Alan", the project kept the major version number `2` to preserve a more consistent versioning scheme going forward. The team thanks all new contributing authors listed in `AUTHORS.txt`.
- Added integration tests using Travis CI with Octave, excluding GUI functionality.
- Added the `matRad_rc` script to configure matRad paths.
- Added version printing through `matRad_version`, and the version is now shown in the GUI and when using `matRad_rc`.
- Added seven new MATLAB example scripts demonstrating matRad usage.
- Added basic interfaces to the open-source photon and proton MC engines `ompMC` and `MCsquare`.
- Overhauled the optimization interface using object-oriented programming and integrated the `fmincon` optimizer from the MATLAB Optimization Toolbox.
- Changed the `cst` variable and added a conversion script for old to new `cst` structures in the `tools` folder.
- Separated CT, optimization, and dose calculation grids to allow different resolutions.
- Added developer mode and simplified educational mode for the graphical user interface.
- Organized base data and default phantoms into subfolders.
- Added DICOM export. The `dicomImport` folder was renamed to `dicom`.
- Added a DICOM import GUI.
- Added binary import and export functionality in both script and GUI form.
- Overhauled the standalone project file.
- Added a standalone toolbox file for matRad.
- Dose calculation now uses generalized initialization scripts.
- Added `matRad_compareDose` to compare dose distributions with difference and gamma analysis.
- Added more tools for visualization and data analysis in the `tools` folder.
- Added support for defining a range shifter.
- Added quality indicator and DVH display wrapper scripts.
- Added a wrapper to allow 3D conformal planning using `dij` collapsing.
- Added new colormap handling to allow integration of custom colormaps.
- Modularized slice display through dedicated plotting functions, including generation of 3D views.
- Added the global configuration object `matRad_cfg` backed by `MatRad_Config` to store default values and provide a logging interface.

### Fixed

- Many bug fixes and many new bugs.

## [2.1.0] - 2016-05-23

### Added

- First official release of matRad.
- Added the IPOPT optimizer for constrained optimization.
- Added validated ray tracing.
- Added validated pencil beam particle dose calculation.
- Added validated singular value decomposed pencil beam photon dose calculation.
- Added DICOM import including dose and particle pencil beam scanning plan objects.
- Added a standalone matRad version.
- Improved the GUI workflow.

### Fixed

- Many bug fixes and many new bugs.

[Unreleased]: https://github.com/e0404/matRad/compare/v3.2.2...HEAD
[3.2.2]: https://github.com/e0404/matRad/compare/v3.2.1...v3.2.2
[3.2.1]: https://github.com/e0404/matRad/compare/v3.2.0...v3.2.1
[3.2.0]: https://github.com/e0404/matRad/compare/v3.1.0...v3.2.0
[3.1.0]: https://github.com/e0404/matRad/compare/v2.10.1...v3.1.0
[2.10.1]: https://github.com/e0404/matRad/compare/v2.10.0...v2.10.1
[2.10.0]: https://github.com/e0404/matRad/compare/2.1.0...2.10.0
[2.1.0]: https://github.com/e0404/matRad/compare/initial...2.1.0
