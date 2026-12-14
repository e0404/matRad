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
- Optimization quantities: every objective and constraint has a new `quantity` property (`physicalDose`, `LETxDose`, `LETd`, `RBExDose`, `effect`, `BED`, `alphaDose`, `sqrtBetaDose`), so a plan can mix quantities, e.g. `RBExDose` objectives together with an `LETxDose` objective. An empty `quantity` falls back to `pln.propOpt.quantityOpt`. The quantities are handle classes in `matRad/optimization/quantities` (`matRad_OptimizationQuantity` > `matRad_DistributionQuantity` > `matRad_DijQuantity`), discovered automatically by their constant `quantityName`. Each quantity lists the quantities it can depend on in `requiredSubquantities` and selects the ones it needs for a given dij (`getRequiredSubquantities(dij)`, overridable through `selectSubquantities`); `matRad_BackProjection.instantiateQuantities(cst, dij)` instantiates the quantities used in the cst together with the subquantities needed for the dij (all possible ones without dij), shared between quantities, loops over the scenarios and caches results on the bixel weights. Quantities that require each other in a cycle raise an error. `LETxDose` (`matRad_LETxDose`) is LET times dose (`dij.mLETDose * w`), and `LETd` (`matRad_LETd`) is the dose-averaged LET, `LETxDose ./ physicalDose` in voxels with dose and zero elsewhere (naming as `let_dose` / `let` in pyRadPlan); the dose-averaged LET does not depend on the number of fractions, so its prescription must not be scaled by the number of fractions. New voxel-wise quantities are added by subclassing `matRad_DijQuantity` or `matRad_DistributionQuantity`. The planning guide lists the quantities and their counterparts in pyRadPlan
- Probabilistic optimization (robustness `'PROB'`) on the quantity system: the new optimization quantities `expectedDose` (`matRad_ExpectedDose`, the expected physical dose `dij.physicalDoseExp * w`) and `doseVariance` (`matRad_DoseVariance`, the integral variance `w' * dij.physicalDoseOmega{i} * w` of each structure) are instantiated for PROB objectives and constraints and compute the probabilistic dij fields themselves if missing. A PROB objective is evaluated on the expected dose, and the integral variance of its structure, divided by the number of voxels, is added once per structure with the penalty of the first PROB objective of that structure; PROB constraints are evaluated on the expected dose. Expected dose and variance are accumulated over the setup / range error scenarios and exist once per CT scenario: they are only evaluated (and back-projected) on the nominal scenario of each CT scenario, also when PROB is combined with scenario based robustness (e.g. `STOCH`) on other objectives, and PROB objectives sum over all CT scenarios used for optimization (`pln.propOpt.scen4D`). PROB is only supported for `physicalDose`, other quantities raise an error. `doseVariance` is the first scalar (per structure) quantity, see the new base class `matRad_ScalarQuantity`
- `matRad_calculateProbabilisticQuantities` takes an optional fifth argument with the dij fields to compute the expected influence and covariance for. In `'all'` mode the covariance matrices use the union of the voxels of each structure over all CT scenarios
- `pln.propOpt.prob4D` selects how `PROB` optimization treats several CT scenarios: `'phase'` (default) computes expected dose and variance per CT scenario, `'all'` accumulates them over the scenarios of all CT scenarios and evaluates PROB objectives and constraints once on the union of the contours over the CT scenarios. Precomputed probabilistic dij fields of the other mode are recomputed
- New example `matRad_example23_optimizationQuantities` showing objectives on different quantities in one proton plan: a physical dose plan compared with a plan adding an LET x dose objective (`'LETxDose'`) in an organ at risk, with DVHs and LET volume histograms
- DICOM RTPlan export of pencil beam scanning particle plans (protons, helium, carbon, oxygen) in `matRad_DicomExporter.matRad_exportDicomRTPlan`: the `IonBeamSequence` is written from `stf` and `resultGUI.w` with energy layers (energy, spot size, range shifter) in descending energy, range shifter definitions and settings, and spot metersets in number of particles or, with the new exporter property `rtPlanIonDosimeterUnit = 'MU'`, in monitor units (with the number of particles per MU of the stf or, if it does not provide it, of the machine). The photon and particle beam sequences are written by dedicated functions. Particle plans are written with the RT Ion Plan SOP class, and the exported RTPlans validate against the DICOM standard. `matRad_importDicomRTPlan` recognizes helium and oxygen plans, and plans exported by matRad can be imported again with identical spots and weights. The RTPlan can also be exported from the GUI's DICOM export dialog (`matRad_exportDicomWidget`), which shows when the export is locked
- `MatRad_Config.allowDicomRtPlanExport` (default `false`) unlocks the DICOM RTPlan export. It replaces the safeguard error that had to be commented out in the source code, and sets the default of `matRad_DicomExporter.enableRtPlanExport`
- The import of particle RTPlans (`matRad_importDicomSteeringParticles`) honors the primary dosimeter unit: meterset weights in MU are converted with the number of particles per MU of the machine (`machine.data(i).MUdata.numParticlesPerMU`, new `matRad_DicomImporter.convertIonMetersetToParticles`); if the machine does not provide it, matRad warns and imports them as number of particles, as before. The base data of the treatment machine named in the plan is used if matRad has it, instead of always asking for it in a dialog
- `matRad_DicomExporter.rtDoseLegacyEncoding` selects how RTDose cubes that are not a dose in Gy (LET, RBE, LQ model alpha/beta/effect) are written. With the legacy encoding (default) they are written as `EFFECTIVE` dose in `GY`; with `rtDoseLegacyEncoding = false` they use the coded Dose Units and Dose Type of recent DICOM editions (UCUM units such as `keV/um`, LET and RBE codes, matRad-specific codes for the LQ model quantities), written with explicit VR so that readers which do not know these attributes can still parse them. In both encodings the Dose Comment names the quantity and its unit (e.g. `LET [keV/um]: dose-averaged LET`). The encoding can also be chosen in the GUI's DICOM export dialog. The new `matRad_DicomExporter.extendDicomDictionary` temporarily adds the coded attributes to MATLAB dicom dictionaries that lack them (e.g. R2022b)
- `matRad_MCemittanceBaseData` supports oxygen ions. This is provisional: the mean energy uses the carbon range-energy relation scaled by the A/Z^2 ratio (0.75), and the energy spread uses the carbon w50-to-sigma factor. It agrees with the TOPAS-calibrated generic oxygen machine within -2.2/+0.4 % in energy for R80 >= 30 mm
- `matRad_TopasMCEngine` has new properties `emRangeMin` (default 100 eV), `emRangeMax` (default 9500 MeV) and `emBinsPerDecade` (default 20), which set the energy range and binning of the TOPAS EM tables (`Ph/Default/EMRangeMin`, `EMRangeMax`, `EMBinsPerDecade`). Leave a property empty to keep the TOPAS default
- Prescriptions of objectives and constraints on optimization quantities: an empty `quantity` (automatic) keeps the established meaning, i.e. the dose parameters are a dose prescription for the whole treatment that is divided by `pln.numOfFractions` and then converted to the default quantity `pln.propOpt.quantityOpt` with the `alphaX` / `betaX` of the structure. With an explicit `quantity` the parameters are literal values of that quantity for the whole treatment: they are not converted and are divided by `pln.numOfFractions^p`, where `p` is the new constant property `fractionExponent` of the quantity (1 for `physicalDose`, `RBExDose`, `effect`, `BED`, `alphaDose`, `LETxDose`, `expectedDose`; 0.5 for `sqrtBetaDose`; 0 for `LETd`; 2 for `doseVariance`). `matRad_OptimizationQuantity.fractionatePrescription` applies the rule and raises an error for a quantity that does not declare `fractionExponent` if more than one fraction is used. `matRad_BackProjection.prepareCst` resolves quantity and parameters of all dose objectives / constraints once on a copy of the cst and is used by `matRad_initOptimization` and `matRad_directApertureOptimization`
- The optimization quantity `RBExDose` (`matRad_RBExDose`) chooses its computation from the dij, for objectives / constraints with an explicit `quantity = 'RBExDose'` in the same way as for the default quantity: with the dose influence of an LQ model (`dij.mAlphaDose` and `dij.mSqrtBetaDose`) it inverts the LQ `effect`, otherwise it applies a finite constant RBE `dij.RBE` (scalar or voxel-wise) to the shared `physicalDose`, and a dij with neither raises an error instead of silently optimizing an RBE of 1. For plans with a constant RBE model, `matRad_initOptimization` and `matRad_directApertureOptimization` select the constant RBE also for a dij with LQ dose influence (`matRad_BackProjection.setBiologicalModel`, which sets the property `calculationPath` of the quantity through `matRad_BackProjection.setQuantityProperties`); `matRad_RBExDose.getCalculationPath(dij)` returns the computation used
- `matRad_BackProjection.instantiateQuantities` warns if the cst contains dose objectives / constraints that were not prepared with `matRad_BackProjection.prepareCst`, since their parameters are then used as per-fraction values of their quantity without fractionation and conversion
- `matRad_FluenceDependentQuantity`, a new abstract class between `matRad_OptimizationQuantity` and `matRad_DistributionQuantity` / `matRad_ScalarQuantity`, holds everything specific to quantities computed from the bixel weights and the dij (`computeQuantity`, `projectGradient`, `getResult` and the result cache, `getResultSize`, `prepareDij`, the scenario flags), while `matRad_OptimizationQuantity` keeps the name, the subquantities, the prescription rules and the registry of the quantities. The hierarchy mirrors `RTQuantity` / `FluenceDependentQuantity` of pyRadPlan; existing quantities deriving from `matRad_DistributionQuantity`, `matRad_ScalarQuantity` or `matRad_DijQuantity` work unchanged
- Robustness operators, ported from pyRadPlan: the robust evaluation of objectives and constraints is done by handle classes in `matRad/optimization/robustness`, derived from the new abstract `matRad_RobustnessOperator` and discovered automatically (also in user folders) by their constant `shortName`, `aliases` and `scope`. An operator describes the quantity values it reads (`getInputs`), the robust value (`evaluate`) and its derivatives (`gradient`) and, if it supports constraints (`supportsConstraints`), the vector a constraint is evaluated on (`reduce`). The operators are `matRad_NoRobustness` (`'none'`), `matRad_ExpectedValueRobustness` (`'STOCH'`, alias `'expected_value'`), `matRad_ProbabilisticRobustness` (`'PROB'`), `matRad_ExpectedQuantityRobustness` (the new setting `'EXPQ'`, alias `'expected_quantity'`: the objective or constraint is evaluated on the mean of its quantity over the scenarios, weighted with the normalized scenario probabilities, for any quantity and without a variance term), `matRad_VoxelWorstCaseRobustness` (`'VWWC'`, alias `'voxel_worst_case'`), `matRad_InvertedVoxelWorstCaseRobustness` (`'VWWC_INV'`, alias `'voxel_worst_case_inverted'`), `matRad_ObjectiveWorstCaseRobustness` (`'OWC'`, alias `'objective_worst_case'`) and `matRad_CompositeWorstCaseRobustness` (`'COWC'`, alias `'composite_worst_case'`). The `robustness` property of objectives and constraints keeps the matRad settings; the pyRadPlan names are accepted on assignment and stored as the matRad setting. `matRad_RobustnessOperator.getAvailableOperators`, `resolveName`, `create` and `smoothMax` (the smooth maximum of the worst case operators) are static, and `matRad_OptimizationProblem` gained `getRobustnessOperator` and `getRobustTerms`. matRad's `'PROB'` (expected dose plus integral variance) has no counterpart in pyRadPlan. New operators are added by subclassing `matRad_RobustnessOperator`, the planning guide lists the settings and their correspondence with pyRadPlan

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
- Variable RBE optimization with `dij.mAlphaDose`: the gradient of the old `matRad_VariableRBEProjection` omitted the RBE scaling of the alpha term; `matRad_AlphaDose` computes it correctly
- Composite (`COWC`) and objective-wise (`OWC`) worst case optimization: the gradient applied the maximum approximation to the function values of all scenarios in the dij instead of the scenarios used for optimization, so it did not match the objective function when only a subset of scenarios was optimized
- Constraints without robustness were always evaluated in dij scenario 1 instead of the nominal scenario used for optimization, which failed if CT scenario 1 was not optimized
- `matRad_calculateProbabilisticQuantities`: the integral covariance `Omega` weighted every scenario with its squared probability (`p^2 * D'D` instead of `p * D'D`), so it was not a covariance and could even be negative, which turned the variance penalty of `PROB` optimization into a reward. Added a regression test (`test_omegaGivesIntegralVariance`)
- `PROB` optimization added the variance term of the first structure to every structure, and the objective function added it only for the first objective of a structure while the gradient added it for every PROB objective
- `matRad_calculateProbabilisticQuantities` in `'phase'` mode weighted the scenarios of each CT scenario with their joint probability (including the probability of the CT scenario), so the expected dose influence `Exp{ct}` was scaled down by the CT scenario probability and `Omega{voi,ct}` was no covariance. The scenarios are now weighted with their probability conditional on the CT scenario. Added regression tests (`test_phaseModeExpectationIsConditionalOnCtScenario`, `test_probabilisticOptimizationOnMultipleCtScenarios`)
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
- Optimization quantities in Octave: constraints on `effect`, `RBExDose`, `BED` (and `alphaDose` / `sqrtBetaDose` without `dij.mAlphaDose` / `dij.mSqrtBetaDose`) failed with `product: nonconformant arguments`, because the constraint Jacobian passes a sparse matrix to `projectGradient` and Octave does not broadcast `sparse .* vector`. The quantities now scale voxel gradients with the new `matRad_OptimizationQuantity.scaleVoxelGradient`
- An objective or constraint with an explicit `quantity = 'RBExDose'` in a plan with a constant RBE was evaluated through the LQ effect of the physical dose and therefore optimized the physical dose (an RBE of 1). It now uses the constant RBE like objectives on the default quantity, see the entry on `RBExDose` above
- The weight scaling `dij.scaleFactor` (preconditioner of the direct aperture optimization) was only applied to `physicalDose` and `expectedDose`. It is now applied by `matRad_DijQuantity` to all quantities linear in the bixel weights (`LETxDose`, `alphaDose`, `sqrtBetaDose`) and thereby to the quantities composed from them (`effect`, `RBExDose`, `BED`, `LETd`). `alphaDose` / `sqrtBetaDose` without `dij.mAlphaDose` / `dij.mSqrtBetaDose` are computed from the shared quantity `physicalDose` instead of multiplying the dose influence a second time
- Quantities composed from other quantities (`effect`, `RBExDose`, `BED`, `LETd`, and `alphaDose` / `sqrtBetaDose` from the physical dose) raise a clear error for a scenario without dose influence in the dij instead of failing with a size mismatch
- `matRad_calcQualityIndicators` derives the reference dose of the conformity and homogeneity index only from dose prescriptions, i.e. from target objectives without explicit `quantity` or on `physicalDose` / `RBExDose`; parameters of objectives on other optimization quantities (e.g. `effect`, `LETxDose`, `LETd`) are no longer read as doses. The number of fractions is also applied only once if a target has several objectives that penalize underdosing
- The weight initialization of `matRad_initOptimization` no longer compares target prescriptions of different optimization quantities: it uses the prescriptions of a single quantity, the default quantity `pln.propOpt.quantityOpt` if a target has one for it (dose prescriptions before explicit values of that quantity), otherwise the first of `physicalDose`, `RBExDose`, `effect` and `BED` with a target prescription
- Composite worst case optimization (`'COWC'`): the gradient now uses the exact maximum like the objective function as long as the summed objective of every scenario is not positive; it applied the maximum approximation before
- Voxel-wise worst case optimization (`'VWWC'`, `'VWWC_INV'`) in structures that are neither `TARGET` nor `OAR` (e.g. `EXTERNAL`): the objective and constraint were evaluated with the dose of the previous structure, giving a wrong gradient. These structures are now treated like organs at risk, with a warning
- Optimization with `'VWWC_INV'` over several CT scenarios (4D) now raises a clear error in objectives and constraints; it only warned in the objective function and then failed with an index error
- An unknown `useMaxApprox` of `matRad_OptimizationProblem` warns and uses the exact maximum instead of failing with an undefined variable, and the `'pnorm'` approximation uses the exact maximum instead of returning NaN if the maximum is not positive
- The jacobian of voxel-wise worst case constraints (`'VWWC'`, `'VWWC_INV'`) was computed with the dose influence of the nominal scenario only, although the worst case of each voxel comes from another scenario, and deviated from the finite difference derivative of the constraint by up to about 30% on a test problem. Each part of it is now projected with the scenario of its voxels, and `matRad_getJacobianStructure` uses the bixels influencing the voxels in these scenarios instead of those of dij scenario 1, which also covers CT scenarios where scenario 1 is not computed

- `matRad_identifyClassesByConstantProperties` uses deferred `feval` constructor wrappers on Octave, avoiding a constructor-handle bug that prevents discovered non-package classes from calling their own private or protected methods with dot syntax (including `matRad_StfGeneratorPhotonVMAT.setupArcAngles`)
- `matRad_PhotonPencilBeamSVDEngine`: the absolute dose depended on the kernel convolution resolution `intConvResolution`. The first entry of the tabulated kernels is the kernel integrated over the central disc of radius `kernelPos(2)` (0.5 mm), as written by the kernel fit, but it was sampled like a density, so it scaled with `intConvResolution^2`: open field doses were about 3 % higher at 0.25 mm and about 3 times higher at 1 mm than at the default 0.5 mm. The central disc is now added as a fixed weight on the central pixel (new static method `getKernelMatrix`), which leaves doses at 0.5 mm unchanged and keeps them within 1 % at 0.25 and 1 mm (`test_kernelMatrixIntegralResolutionInvariant`, `test_openFieldDoseResolutionInvariant`)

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

- The setup of fluence optimization (fractionation, resizing of the cst, scenario selection, biological model, quantities, initial weights and bounds) moved from `matRad_fluenceOptimization` into the new `matRad_initOptimization`, which returns the prepared `dij`, `cst`, `pln`, initial weights and `matRad_OptimizationProblem`
- `matRad_prepareBiologicalOptimizationDij` takes `(dij, cst, computeGamma)` instead of a projection object as third argument; `computeGamma` defaults to `false`
- Constraint bounds on `BED` are now scaled to BED like the constraint values (previously they were left unscaled)
- `PROB` objectives no longer restrict the optimization of all other objectives to the nominal scenarios, so `PROB` can be combined with scenario based robustness (e.g. `STOCH`, `COWC`) on other structures
- Optimizing `effect` or `BED` on a dij without `dij.mAlphaDose` / `dij.mSqrtBetaDose` no longer applies a constant RBE inside the effect. The old `matRad_EffectProjection` (and with it `matRad_BEDProjection` / `matRad_VariableRBEProjection`) scaled the physical dose with `dij.RBE` whenever that field was present and finite, as it is for a dij computed with a constant RBE model, i.e. it used `ax .* (RBE .* d) + bx .* (RBE .* d).^2`. The quantities `alphaDose` / `sqrtBetaDose` (`matRad_AlphaDose`, `matRad_SqrtBetaDose`) now always fall back to `ax .* d` and `sqrt(bx) .* d` on the physical dose `d` and ignore `dij.RBE`; a constant RBE is only applied by the quantity `RBExDose`, which is `dij.RBE .* d` for such a dij (as the old `matRad_VariableRBEProjection` effectively was). Without `dij.RBE` and without LQ dose influence, `RBExDose` now raises an error (previously the physical dose was optimized)
- `matRad_RBExDose` inverts the effect with the numerically stable `2 * effect ./ (sqrt(ax.^2 + 4 * bx .* effect) + ax)` instead of `sqrt(effect ./ bx + gamma.^2) - gamma`, which cancels for small `bx`. Voxels with `bx == 0` and `ax > 0` now get `effect / ax` instead of zero, in `RBExDose` and consistently in `BED` (`matRad_BED`), which is `effect / ax` wherever `ax > 0`. `dij.gamma` is no longer needed and no longer added to the dij during optimization; `matRad_prepareBiologicalOptimizationDij(dij, cst, true)` still computes it
- Objectives and constraints with an explicit `quantity` are no longer treated like dose prescriptions: their parameters were divided by `pln.numOfFractions` irrespective of the quantity (also for the dose-averaged `LETd`) and, for `effect` and `BED`, converted from a dose with the `alphaX` / `betaX` of the structure. They are now literal values of the quantity, see the entry on prescriptions above. Objectives and constraints without `quantity` behave as before
- `matRad_OptimizationProblem` no longer converts dose parameters to the optimization quantity in every evaluation of the objective, gradient, constraints, Jacobian and constraint bounds. It expects a cst prepared with `matRad_BackProjection.prepareCst` (as returned by `matRad_initOptimization`) and evaluates the functions of a cst handed over directly with their parameters as values of their quantity for a single fraction. The weight initialization in `matRad_initOptimization` uses the dose prescription of automatic and the value of literal `effect` / `BED` target prescriptions. `matRad_fractionateCstFunctions` is unchanged (it divides all dose parameters by the number of fractions) but no longer used by the optimization setup
- `matRad_directApertureOptimization` uses `pln.propOpt.quantityOpt` as the quantity of objectives and constraints without explicit `quantity`, like `matRad_fluenceOptimization` (it always used the physical dose before), and no longer requires `pln.propOpt.quantityOpt` to be set. The selection of the default quantity is shared in `matRad_BackProjection.getDefaultQuantityFromPln`
- `matRad_calcCubes` computes the cubes that correspond to an optimization quantity with the quantity classes instead of its own formulas: `physicalDose` (`matRad_PhysicalDose`), the LET x dose behind `LET` (`matRad_LETxDose`), `effect` (`matRad_Effect`), `RBExDose` (`matRad_RBExDose`, for a constant scalar `dij.RBE` and for the LQ model, also per RBE model in `dij.RBE_models`), `alphaDoseCube` / `alpha` (`matRad_AlphaDose`), `SqrtBetaDoseCube` / `beta` (`matRad_SqrtBetaDose`) and the `BED` of a dij with LQ dose influence (`matRad_BED`). `resultGUI` keeps its fields and masks (voxels without dose or below `dij.doseWeightingThreshold`, voxels with `bx = 0`), and `dij.scaleFactor` is still not applied. The values are unchanged up to round-off: `RBExDose` of the LQ model is now evaluated with the numerically stable form of the quantity (absolute differences below 1e-15 Gy), `RBE` and `BED` change in the last digits accordingly. A dij with LQ dose influence, tissue parameters `dij.ax` / `dij.bx` and a scalar `dij.RBE`, or with `dij.mAlphaDose` but without `dij.mSqrtBetaDose`, for which `matRad_calcCubes` raised an error, now yields cubes
- `matRad_objectiveFunction`, `matRad_objectiveGradient`, `matRad_constraintFunctions` and `matRad_constraintJacobian` of `matRad_OptimizationProblem` no longer contain a case distinction over the robustness settings; they evaluate the robustness operators. Values and gradients are unchanged (up to round-off) except for the cases listed under *Fixed*. The protected `logSumExp` and `pNorm` of the problem delegate to `matRad_RobustnessOperator.smoothMax`

### Deprecated

- `matRad_DoseProjection`, `matRad_ConstantRBEProjection`, `matRad_EffectProjection`, `matRad_VariableRBEProjection` and `matRad_BEDProjection` only set `defaultQuantity` of `matRad_BackProjection` and emit a deprecation warning. Use `matRad_BackProjection` with `defaultQuantity` or the `quantity` of the objectives instead. Likewise, `matRad_BackProjection.computeSingleScenario` / `projectSingleScenarioGradient` are deprecated in favor of `getQuantity(name).getResult` / `projectGradient`
- `matRad_exportDicomRTDoses` writes LET (previously `PHYSICAL`) and RBE (previously Dose Units `RELATIVE`, which denotes a dose relative to a reference dose) as `EFFECTIVE` dose in `GY` and describes the actual quantity and unit in the Dose Comment, which now starts with the cube's name followed by unit and description. `SqrtBetaDoseCube` cubes are exported as well
- The optimization quantity name `constantRBExDose` is deprecated. It is still accepted wherever a quantity name is (`pln.propOpt.quantityOpt`, the `quantity` of objectives and constraints, `matRad_BackProjection.defaultQuantity`, `matRad_OptimizationQuantity.create`) and resolves, with a deprecation warning, to `RBExDose` with the constant RBE (`calculationPath = 'constantRBE'`), which keeps the default RBE of 1.1 for a dij without `dij.RBE`. `matRad_ConstantRBEProjection` sets up `RBExDose` in the same way. Use `RBExDose`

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
