.. _pln:

======================
The pln Data Structure
======================

The ``pln`` struct holds the meta information about the radiation treatment plan.

Top-level properties stored in the ``pln`` struct
-------------------------------------------------

Information relevant for all parts of the treatment planning workflow is stored on the top-level of the struct.
These include the radiation modality, the machine information, the number of fractions, and scenario models as well as biological models.

**pln.radiationMode**

    Specifies the radiation modality. Can either be *photons*, *protons*, *helium*, *carbon*, *VHEE* or *brachy*.

**pln.machine**

    In order to load the appropriate base data, one can introduce the machine in which the treatment plan has been incorporated and the code will look for the file under ``{pln.radiationMode}_{pln.machine}.mat``. For example, setting ``pln.machine`` to 'Generic' for a photon treatment plan will load the already available ``photons_Generic.mat`` file.

**pln.numOfFractions**

    Specifies the number of fractions. Note that this parameter only needs to be set for biological treatment planning with variable RBE since the optimization process is based on the fraction dose and not based on the overall dose.

**pln.multScen**
    Specifies a scenario model for the treatment plan, see :mod:`matRad.scenarios`.

**pln.bioModel**
    Specifies a biological model for the treatment plan, see :mod:`matRad.bioModels`.

Workflow Step Configuration properties
--------------------------------------

Workflow step configuration properties can be stored in the ``pln`` struct.
The Syntax for accessing these properties is ``pln.prop{StepName}.{PropertyName}``.
This results in a nested structure, where the first level is the step name and the second level is the property name.

Current possible names are  ``propStf`` (steering information / geometry), ``propDoseCalc`` (dose calculation), ``propOpt`` (optimization), and ``propSeq`` (sequencing).


.. admonition:: Using the ``pln.prop{StepName}.{PropertyName}`` vs direct class instantiation.
   :class: note

   matRad distinguishes between a top-level API and low-level programming using the classes defining workflow steps.
   Using top-level functions like :func:`matRad_calcDoseInfluence` from the root :mod:`matRad` folder will take pln as an argument, instantiate the appropriate object (e.g. :class:`matRad_ParticleHongPencilBeamEngine`), and try to configure its properties from the ``pln.prop{StepName}.{PropertyName}`` structure.
   Alternatively, these classes can be directly used and properties can be explicitly set.

The class of a workflow step is selected by its short name in ``pln.propDoseCalc.engine``, ``pln.propStf.generator`` and ``pln.propSeq.sequencer`` (case-insensitive), or by a cell array of short names, of which the first one available for the plan is used.
If none of the requested classes can be used, matRad warns with the reason (unknown name, unsupported radiation mode, or the availability message of the class) and uses the default instead.
With ``MatRad_Config.instance().strictSelection = true``, an error is raised instead (see :ref:`MatRad_Config <config>`).
The same applies to the model names in ``pln.bioModel`` and ``pln.multScen``.

Here's an overview of the property mapping:

.. include:: ../includes/planapi.rst

pln.propStf
^^^^^^^^^^^

**pln.propStf.gantryAngles**

    Specifies the gantry angles as MATLAB vector according to the `matRad coordinate system <The-matRad-coordinate-system>`_.

**pln.propStf.couchAngles**

    Specifies the couch angles as MATLAB vector according to the `matRad coordinate system <The-matRad-coordinate-system>`_.

**pln.propStf.bixelWidth**

    Specifies the width (and height) of quadratic photon bixels (i.e. discrete fluence elements). For particles, this parameter specifies the lateral spot distance.

**pln.propStf.numOfBeams**

    Specifies the number of beam directions. During the matRad script, this parameter is automatically determined.

**pln.propStf.isocenter**

    Specifies the isocenter of the treatment plan in voxel coordinates within the ct.cube. By default, the isocenter is calculated as the center of gravity of all voxels belonging to structures that have been modeled as target volume in the `cst cell <The-cst-cell>`_.

pln.propOpt
-----------

**pln.propOpt.bioOptimization**

    Specifies the type of biological optimization. *none* corresponds to a conventional optimization based on the physical dose. *effect* corresponds to an effect based optimization according to `Wilkens & Oelfke <http://iopscience.iop.org/0031-9155/51/12/009>`_. *RBExD* corresponds to an optimization of the RBE weighted dose according to `Krämer & Scholz <http://iopscience.iop.org/0031-9155/51/8/001>`_.

**pln.propOpt.runDAO**

    Setting this value to ``true`` will enable Direct Aperture Optimization run allowing us to directly optimize aperture shapes and weights.

**pln.propOpt.runSequencing**

    Setting this value to ``true`` will enable sequencing algorithms run.

.. _pln_additional_properties:

Additional adjustable properties
--------------------------------


The following properties of the pln struct can additionally be adjusted. If they are not explicitly set, default values are used. The default values are handled by the `MatRad_Config class <https://github.com/e0404/matRad/blob/master/MatRad_Config.m>`_.

**pln.propStf.longitudinalSpotSpacing**

    Specifies the longitudinal spot spacing. Default: *3* mm. For particles this corresponds to the distance of Bragg peaks of neighboring energies.

**pln.propStf.addMargin**

    If this property is set to *true*, the target is expanded for beamlet finding. Default: *true*.

**pln.propStf.ignoreOutsideDensities**
    If this property is set to *true*, the stf generation will ignore densities outside of the patient, this is important for the selection of energies for the particles. Default: *false*.

**pln.propStf.useGivenEqDensityCube**
    If this property is set to *true*, the stf generation calculation will use the given equivalent density cube. Default: *false*.

**pln.propDoseCalc.ignoreOutsideDensities**
    If this property is set to *true*, the dose calculation will ignore densities outside of the patient. This should be the same as **pln.propStf.ignoreOutsideDensities**. Default: *false*.

**pln.propDoseCalc.useGivenEqDensityCube**
    If this property is set to *true*, the dose calculation will use the given equivalent density cube. This should be the same as **pln.propStf.useGivenEqDensityCube**. Default: *false*.

**pln.propDoseCalc.doseGrid.resolution**

    Specifies the resolution for the dose calculation. Default: x direction: *3* mm, y direction: *3* mm, z direction: *3* mm.
    The dose grid is centered on the CT and covers it completely: the number of dose voxels along each axis is the smallest one that spans the CT volume (``ceil(numel(ct.x) * ct.resolution.x / doseGrid.resolution.x)`` in x direction, analogously for y and z).
    If the extent of the CT is not a multiple of the dose grid resolution, the outermost dose voxels therefore reach slightly beyond the CT, and data is resampled between the grids using the nearest edge value outside of the voxel centers.
    If the dose grid resolution equals the CT resolution along an axis, the dose grid is identical to the CT grid along this axis.
    Instead of a resolution only, the voxel center coordinates ``pln.propDoseCalc.doseGrid.x``, ``.y`` and ``.z`` can be provided directly, in which case the dose grid is used as given.

**pln.propDoseCalc.geometricLateralCutOff**

    Specifies the geometric cutoff. Default: *50* mm.

**pln.propDoseCalc.dosimetricLateralCutOff**

    Fraction of the dose that is kept by the lateral cut-off, between 0 and 1. The SVD pencil beam engine uses it to adapt the reach of the bixels to the size of each beam, see :ref:`svd_scatter_cutoff`. Default: *0.995*.

**pln.propDoseCalc.enableDijSampling** / **pln.propDoseCalc.dijSampling** (SVD pencil beam engine)

    Lateral sampling of the dose influence matrix with the parameters ``relDoseThreshold``, ``latCutOff``, ``type`` and ``deltaRadDepth`` (see :func:`matRad_sampleDij`). ``thinningFactor`` and ``thinningCutOff`` thin out the voxels far from a bixel before the dose calculation, see :ref:`svd_scatter_cutoff`. Default: *true*.

**pln.propDoseCalc.TG43approximation**, **pln.propDoseCalc.DistanceCutoff**

    Specify the TG-43 formalism and the distance cutoff for brachytherapy. These and the needle and template properties in ``pln.propStf`` are described in the section on :ref:`brachytherapy dose calculation <brachy_dosecalc>`.

**pln.propDoseCalc.ssdDensityThreshold**

    Specifies the ssd density threshold. Default: *0.05* rel.

**pln.propDoseCalc.sourceModel**

    Virtual source model of the photon beam for the engines that use one (collapsed cone and ompMC, see :ref:`photon_source_models`): a model type such as ``'tacke'``, a model struct with the field ``type`` or a :class:`matRad_VirtualSourceModel` object. Default: empty, i.e. the first type of the engine's ``supportedSourceModels`` that the machine contains in ``machine.data.sourceModels``, else inferred from the pencil beam data.

The following fields configure the collapsed cone engine (``pln.propDoseCalc.engine = 'CCC'``, :class:`DoseEngines.matRad_PhotonCollapsedConeEngine`):

**pln.propDoseCalc.kernelSettings**

    Struct with the kernel and cone settings. Fields that are not given keep their default, unknown fields are ignored with a warning.

    * ``database``: database of monoenergetic energy deposition kernels, as file or struct (see :func:`matRad_getCollapsedConeKernel`). Default: the water kernels in ``matRad/doseCalc/collapsedCone/matRad_collapsedConeKernelDatabase_water.mat``.
    * ``numPolarAngles``: number of polar cone bins, at most 48 (a divisor of 48 if ``polarBins`` is ``'uniform'``). Default: *12*.
    * ``polarBins``: ``'energy'`` (bins that receive about the same energy, i.e. narrow bins in forward direction) or ``'uniform'`` (bins of the same width). Default: *'energy'*.
    * ``numAzimuthalAngles``: number of azimuthal cones per polar bin. Default: *8*.
    * ``numScatterExponentials``: number of exponential terms of the scatter kernel (1 or 2). Default: *1*.
    * ``scatterFitRadius``: largest radius included in the fit of the scatter kernel. Default: *200* mm.
    * ``tilt``: polar axis of the cones, ``'beam'`` (beam axis) or ``'ray'`` (ray of each bixel). Default: *'beam'*.

**pln.propDoseCalc.scatterCutOff**

    Lateral margin of the transport sub-volume around the TERMA of each bixel; dose is stored within the maximum of this value and the geometric lateral cut-off. Default: *150* mm.

**pln.propDoseCalc.normalizationDepth**

    Depth of the absolute dose normalization to the machine depth dose. Default: *100* mm.

**pln.propDoseCalc.hardeningCorrection**

    Attenuation and hardening of the beam with depth, see :ref:`ccc_hardening`. Default: *'spectrum'*.

    * ``'spectrum'``: TERMA of the energy spectrum, separately for the primary and scatter part of the kernel.
    * ``'fit'``: effective attenuation fitted to the depth dose of the pencil beam data.
    * ``'none'``: constant attenuation coefficient of the pencil beam data.

**pln.propDoseCalc.energySpectrum**

    Photon energy spectrum whose reference spectrum (average over the reference field) is used to combine the kernels: a photon spectrum object (:class:`matRad_FluenceSpectrum`), a struct as described for ``machine.data.spectra`` in the photon base data, or an EGSnrc spectrum file. Default: empty, i.e. the spectrum of the source model (``machine.data.spectra.total`` for ``photons_Generic.mat``). Machines without spectrum use the generic Ali-Rogers spectrum of their nominal energy (4 to 25 MV, with or without flattening filter according to ``machine.data.hasFlatteningFilter``), see :ref:`photon_energy_spectra`.

**pln.propDoseCalc.beamForward**

    Forward dose with a single transport of the weighted TERMA of all bixels of a beam (only with ``kernelSettings.tilt = 'beam'``). Default: *true*.

**pln.propDoseCalc.useMex** / **pln.propDoseCalc.numThreads**

    Use the compiled transport if available, and the number of OpenMP threads (*0*: default). Default: *true* / *0*.

**pln.propDoseCalc.enableDijSampling** / **pln.propDoseCalc.dijSampling**

    Lateral dij sampling as for the SVD pencil beam engine, see :func:`matRad_sampleDij`. Default: *true*.

**pln.propOpt.defaultMaxIter**

    Specifies the number of maximum iterations. Default: *500*.

**pln.disableGUI**

    If this value is set to *true*, matRadGUI is disabled. Default: *false*.
