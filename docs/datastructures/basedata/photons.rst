.. _basedata_photons:

======================
Photon Base Data File
======================

This page describes the format and the variables as part of the photon base data file `photons_Generic.mat <https://github.com/e0404/matRad/blob/master/matRad/basedata/photons_Generic.mat>`_.
The base data is stored using MATLAB's structure format.
The first sub level of the structure 'machine' contains the fields 'meta' and 'data' (and, since version 2, 'version') which are explained separately next.

machine.version
---------------
Specifies the version of the machine file. If not present, version 1 is assumed. Currently version 1 and 2 are supported.
Version 2 is the current standard used in matRad. It's main difference to version 1 is that kernel normalization does not imply a convolution grid of 0.5 mm.

machine.meta
------------
Stores relevant isolated meta information describing the actual base data file that does not fit into the machine.data structure.

machine.meta.name
^^^^^^^^^^^^^^^^^
Actual machine name as string to identify the base data set during runtime.

machine.meta.radiationMode
^^^^^^^^^^^^^^^^^^^^^^^^^^
The radiationMode stores the radiation modality the base data is describing. Logically, `photons_Generic.mat <https://github.com/e0404/matRad/blob/master/matRad/basedata/photons_Generic.mat>`_ models photons in water and the corresponding field machine.meta.radiationMode is set to 'photons'.

machine.meta.SAD
^^^^^^^^^^^^^^^^
This subfield holds the geometrical source to axis distance in millimeter. In case of the generic base data set, we use a value of 1000 [mm].

machine.meta.SCD
^^^^^^^^^^^^^^^^
This subfield holds the geometrical source to collimator distance in millimeter: the plane of the field-defining collimator, at which the beamlet corners are given (``stf.ray.rayCorners_SCD``) and through which the focal spot of a source model is projected into the penumbra. For ``photons_Generic.mat`` it is 460 mm, the lower edge of the leaves of the Siemens 160 MLC.

machine.meta.headGeometry
^^^^^^^^^^^^^^^^^^^^^^^^^
(optional) Distances [mm] of the components of the treatment head from the target, for source models and Monte Carlo engines: a scalar gives a plane (for the flattening filter its lower face), a pair ``[top bottom]`` the faces of a collimator, an empty field a component the machine does not have. ``photons_Generic.mat`` (Siemens ARTISTE 6 MV with 160 MLC; 160 MLC datasheet and Tacke et al. 2008) holds ``flatteningFilter`` 106, ``monitorChamber`` 150, ``jawsX`` empty (the leaves shape the field in x), ``jawsY`` [222.5 299], ``mlc`` [357 460] and ``accessorySlot`` 560. The optional ``mlcEdgeBlurFWHM`` ``[x y]`` [mm at the isocenter] is the Gaussian blur of the beamlet edges caused by the shape of the leaves, at the leaf ends (x) and the leaf sides (y), see :ref:`photon_source_models`; ``photons_Generic.mat`` holds [3.5 0]. The optional ``provenance`` states where the values come from; that of ``photons_Generic.mat`` records that the blur was fitted with the collapsed cone engine (an engine that transports through a real leaf profile would need another value, possibly 0).

machine.data
------------
This subfield contains the detailed dosimetric machine information. It is currently only storing decomposed pencil-beam kernels according to `Bortfeld et al. (1993) Medical Physics <https://doi.org/10.1118/1.597070>`_.

machine.data.energy
^^^^^^^^^^^^^^^^^^^
Maximum photon energy in MeV. Corresponds to the acceleration potential in MV.

machine.data.betas
^^^^^^^^^^^^^^^^^^
Beta factors for the individual kernels. Row array with length of number of kernels.

machine.data.m
^^^^^^^^^^^^^^
Attenuation factor (obtained from kernel fitting).

machine.data.primaryFluence
^^^^^^^^^^^^^^^^^^^^^^^^^^^
Radial fluence distribution of a photon beam, ``[r value]`` with the radius r [mm] in the isocenter plane. It was commissioned together with the kernels of the pencil beam engine and is a relative dose profile rather than a photon fluence; engines that transport photons themselves take the fluence from a source model (``machine.data.sourceModels``), which falls back to this profile if the machine has none.

machine.data.spectra
^^^^^^^^^^^^^^^^^^^^
(optional) The fluence spectra of the machine, one plain struct per id (e.g. ``total``, ``primary``, ``extraFocal``, ``electronContamination``), see :ref:`photon_energy_spectra` below. Source models reference them by id; ``matRad_FluenceSpectrum.fromMachine(machine, id)`` returns them. Machines without spectrum ``total`` use ``machine.data.energySpectrum`` or a generic spectrum of their nominal energy.

machine.data.energySpectrum
^^^^^^^^^^^^^^^^^^^^^^^^^^^
(optional) A single photon spectrum of all photons, used as spectrum ``total`` if ``machine.data.spectra`` has none.

machine.data.hasFlatteningFilter
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
(optional) ``true`` for a flattened beam, ``false`` for a flattening filter free (FFF) beam. Selects the generic spectrum of machines without spectrum ``total``. Default: ``true``. ``photons_Generic.mat`` describes a flattened beam.

machine.data.sourceModels
^^^^^^^^^^^^^^^^^^^^^^^^^
(optional) Virtual source models of the machine, one struct per model type, see :ref:`photon_source_models` below.

machine.data.kernelPos
^^^^^^^^^^^^^^^^^^^^^^
Lateral Kernel evaluation positions in [mm]. All kernels in machine.data.kernel are tabulated at these positions.

machine.data.penumbraFWHMatIso
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
Penumbra full width half maximum (FWHM) at isocenter in [mm].
This value is used by the pencil beam engine in the convolution of the kernels with the field function. Source models without a focal spot size infer it by projecting this penumbra back through the beamlet collimator (the MLC leaf stack ``machine.meta.headGeometry.mlc``, else the collimator at ``machine.meta.SCD``), per axis after removing the leaf edge blur ``machine.meta.headGeometry.mlcEdgeBlurFWHM`` in quadrature, which overestimates the spot, since the penumbra of the pencil beam data also holds the blur of the kernels.

machine.data.kernel
^^^^^^^^^^^^^^^^^^^
Structure Array with all kernels by SSD.
Each kernel struct contains the field ``SSD`` to tell the corresponding SSD for which the kernel components were fitted.
Further fields enumerate the kernels, i.e.: ``kernel1``, ``kernel2``, ``kernel3``, etc.
Each kernel is tabulated at the positions given in ``machine.data.kernelPos`` and has been fitted to the measured data.
Number of kernels must match the length of ``machine.data.betas``.

The kernels are densities in 1/mm^2 (version 2), except for the first entry if ``machine.data.kernelPos`` starts at 0: the kernel fit lumps the
whole central disc of radius ``kernelPos(2)`` into this entry, so it holds the kernel integrated over the disc, divided by ``kernelPos(2)^2``.
The SVD pencil beam engine puts this weight on the central pixel of the convolution grid, whatever ``intConvResolution``, and uses no
other kernel value inside the disc. On a convolution grid with the tabulation spacing (0.5 mm for ``photons_Generic.mat``), this equals
sampling the tabulated kernel directly.

.. _photon_energy_spectra:

Energy spectra
--------------
A fluence spectrum gives the relative number of particles per energy bin, optionally depending on the off-axis angle between a ray and the central axis. Spectra are objects of the class hierarchy :class:`matRad_FluenceSpectrum` (``matRad/basedata/fluenceSpectra``) and are stored in the machine data as plain structs, one per id in ``machine.data.spectra``.

Storage and reading
^^^^^^^^^^^^^^^^^^^
:func:`matRad_FluenceSpectrum.create` turns any of the following into a spectrum object, and ``struct(spectrum)`` converts an object back into the stored struct:

* a struct with the field ``type``, which selects the spectrum class by its short name; the remaining fields are the public properties of that class. Unknown fields are reported with a warning, invalid values raise an error.
* a struct without ``type`` with ``fluence`` and ``energy`` (bin centers) or ``energyEdges`` [MeV], read as histogram.
* the file name of an EGSnrc spectrum file (:func:`matRad_readEgsnrcSpectrum`), read as histogram. ``spectrum.writeEgsnrcSpectrum`` writes one.
* a spectrum object, which is used as is.

The types are:

* ``'histogram'`` (:class:`matRad_FluenceSpectrumHistogram`): ``fluence`` (relative fluence per bin) with ``energyEdges`` or ``energy`` [MeV]; optionally one row of ``fluence`` per entry of ``offAxisAngles`` [deg]. Rebinning assumes a constant fluence per unit energy within each bin.
* ``'fippel'`` (:class:`matRad_PhotonSpectrumFippel`): analytical photon spectrum :math:`E^l e^{-bE}` of `Fippel et al. (2003) Medical Physics <https://doi.org/10.1118/1.1543152>`_ with ``l``, ``b``, ``minEnergy`` and ``maxEnergy``.
* ``'aliRogers'`` (:class:`matRad_PhotonSpectrumAliRogers`): functional form for photon spectra of `Ali and Rogers (2012) Physics in Medicine and Biology <https://doi.org/10.1088/0031-9155/57/1/31>`_ with ``electronEnergy``, ``c1``, ``c2``, ``c3`` and optionally ``c4`` (511 keV line), ``energySpread`` and ``offAxisAngles``.

The fluence is always normalized when a spectrum is binned (``getBinnedSpectrum``), so the absolute scale of the stored fluence or parameters does not matter.

What a spectrum describes
^^^^^^^^^^^^^^^^^^^^^^^^^
All types accept five fields that state what the spectrum describes:

* ``particle``: ``'photon'`` (default), ``'electron'``, ``'positron'``, ``'neutron'`` or ``'proton'``, e.g. ``'electron'`` for the electron contamination of a source model. The analytical types (:class:`matRad_PhotonSpectrum`) describe photons only.
* ``plane``: where the spectrum is defined: ``'unspecified'`` (default), ``'target'`` (below the target, before the flattening filter), ``'preCollimator'`` (after the flattening filter, if any, and before the jaws and the MLC; close to the measurable spectrum of the open beam) or ``'phantomSurface'`` (in the collimated field at the phantom surface).
* ``planeDistance``: distance [mm] of that plane from the source along the central axis, empty if not given.
* ``component``: which particles of the beam the spectrum holds: ``'total'`` (default; every particle that leaves the treatment head), ``'primary'`` (particles that trace back to the target spot), ``'extraFocal'`` (particles scattered in the head, e.g. in the flattening filter, the primary collimator and the jaws) or ``'contamination'`` (charged particles from the head and the air, e.g. the contamination electrons of a photon beam). The plane alone does not say this: a spectrum after the flattening filter contains both the primary photons and those scattered in the filter. A model with a single photon source, such as the collapsed cone engine, needs a ``'total'`` spectrum; a source model with an extra-focal source holds a ``'primary'`` and an ``'extraFocal'`` spectrum.
* ``fieldSize``: side length [mm] of the square field, at ``referenceDistance``, in which the spectrum was determined, empty if not given. The share of head scatter grows with the field, so a ``'total'`` spectrum softens slightly with the field size (for the Siemens PRIMUS 6 MV beam below, the mean energy on the axis is 1.86 MeV in a 5 x 5 cm² field and 1.77 MeV in a 20 x 20 cm² field). The head scatter also changes the output with the field size (head scatter factor); a spectrum does not describe this.

Radial positions (the knots of the ``'filter'`` model and the reference disc) are always given in the plane ``referenceDistance`` [mm] from the source (default 1000 mm), independently of ``plane``.

Off-axis variation
^^^^^^^^^^^^^^^^^^
A spectrum varies off axis in one of two ways:

* **Off-axis table**: ``'histogram'`` and ``'aliRogers'`` spectra with several ``offAxisAngles`` give one spectrum per angle. The normalized spectra are interpolated linearly in the angle and held constant outside the table.
* **Off-axis model** of a single spectrum, ``offAxisSoftening``, a struct with the field ``type``:

  * ``'none'`` (default): no off-axis variation.
  * ``'hvl'``: the energies of the central axis spectrum are scaled with the off-axis angle according to the half-value layer model of Fippel et al. (2003), the default of the ``'fippel'`` type.
  * ``'filter'``: the central axis spectrum is filtered by an effective mass thickness :math:`t(r)` [g/cm²] of ``material`` (``'aluminium'``, default, or ``'tungsten'``; attenuation coefficients of Ali and Rogers 2012), :math:`p(E, r) = p(E, 0)\, e^{-\mu(E) t(r)}`. :math:`t` is given in ``massThickness`` on the radial knots ``radius`` [mm], both starting at zero, interpolated linearly and held constant beyond the last knot. A flattened beam softens off axis, :math:`t < 0`. For the ``'aliRogers'`` type an aluminium thickness is exact, :math:`c_2(r)^2 = c_2^2 + t(r)` (tungsten: :math:`c_1(r)^2 = c_1^2 + t(r)`), and the remaining thickness must not become negative. For other spectra the transmission is held at its 0.1 MeV value below 0.1 MeV.

  Both models are photon attenuation models and cannot be used for other particles.

Central axis and reference spectrum
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
Every spectrum provides its spectrum at any off-axis angle (``getBinnedSpectrum(angle)``) and its reference spectrum (``getReferenceSpectrum``, or ``getBinnedSpectrum('reference')``): the average of the spectra over the disc of radius ``referenceRadius`` [mm] (default 56.42 mm, i.e. 100 cm²) at ``referenceDistance`` (default 1000 mm), the region in which Ali and Rogers scored their central spectra. The average weights the disc uniformly, or with an in-air fluence profile passed as function handle. Without off-axis variation the reference spectrum is the central axis spectrum. A dose engine can thus use the spectrum at each off-axis angle or the reference spectrum for the whole field.

By default the parameters of a spectrum describe the central axis (``represents``: ``'centralAxis'``). If only the reference spectrum is known, e.g. a measured or published spectrum of the central 100 cm², set ``represents`` to ``'referenceAverage'``: the parameters then describe the reference spectrum, which is used as is, and the central axis spectrum is derived when it is first needed, as histogram whose reference average reproduces the given spectrum. This inversion is available for the ``'filter'`` model only; the ``'hvl'`` model and off-axis tables cannot be combined with ``'referenceAverage'`` (an off-axis table states the spectrum at its angles directly).

Published spectra and generic spectra by nominal energy
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
``matRad_PhotonSpectrumAliRogers.fromPreset`` provides the fits of `Ali and Rogers (2012) <https://doi.org/10.1088/0031-9155/57/1/31>`_ (function 13, parameters of table 1 of their report CLRP 11-01) to the spectra of nine linac beams: Varian Clinac 4, 6, 10, 15 and 18 MV, Elekta SL25 6 and 25 MV and Siemens KD 6 and 18 MV, each with flattening filter (e.g. ``'varian6'``) and without (``'varian6FFF'``). The spectra were scored at 100 cm SSD in a 40 x 40 cm² field, in the central 100 cm² and in the rim between 15 and 20 cm radius, so the presets are ``'total'`` ``'phantomSurface'`` spectra at 1000 mm with a ``fieldSize`` of 400 mm. A preset is an off-axis table of both fits: the central fit up to the edge of the 100 cm² disc (3.23°), so that it is also the reference spectrum, and the off-axis fit at the mean radius of the rim (17.6 cm, 9.99°). The spectrum on the central axis itself is harder than this disc average, so ``getBinnedSpectrum(0)`` of a preset is slightly too soft; the reference spectrum, which the collapsed cone engine uses, is exact. The flattening filter free spectra were simulated by removing the filter from the same beam models (with copper plates of 2 and 6 mm in the Varian and Elekta 6 MV beams), not taken from dedicated FFF linacs.

``matRad_PhotonSpectrumAliRogers.fromNominalEnergy(nominalEnergy, hasFlatteningFilter)`` returns a generic spectrum for nominal energies between 4 and 25 MV from the Varian beams (4, 6, 10, 15 and 18 MV) and the Elekta 25 MV beam: the preset itself at these energies, and in between the normalized spectra of the two neighbouring beams interpolated linearly in the nominal energy, on the energy axis scaled by the mean electron energy :math:`E_e` (interpolated likewise), with the 511 keV line kept in place. The fit parameters themselves are not interpolated, since apart from :math:`E_e` they are no physical quantities.

Use by the dose engines
^^^^^^^^^^^^^^^^^^^^^^^
The collapsed cone engine builds its polyenergetic kernel from the reference spectrum of ``pln.propDoseCalc.energySpectrum`` or, if not given, of its source model (see :ref:`photon_source_models`); the ompMC engine samples the reference spectrum of its source model. It accepts photon spectra defined in any plane, e.g. ``'preCollimator'`` or ``'phantomSurface'`` spectra. As it has a single photon source, the spectrum should hold all photons (``component`` ``'total'``): a ``'primary'`` spectrum is used with a warning, since the kernel then lacks the softer head scatter, and ``'extraFocal'`` and ``'contamination'`` spectra are rejected. Machines without spectrum use ``fromNominalEnergy`` with ``machine.data.energy`` and ``machine.data.hasFlatteningFilter``, with a message; outside 4 to 25 MV a spectrum has to be given.

``photons_Generic.mat`` contains as ``spectra.total`` an ``'aliRogers'`` spectrum of all photons (``'total'``: focal photons and photons scattered in the flattening filter, the primary collimator and the jaws) of a Siemens PRIMUS 6 MV beam in a 20 x 20 cm² field (``fieldSize`` 200 mm) at the isocenter (``'phantomSurface'`` at 1000 mm). It was fitted jointly within 11.5 cm of the axis to the IAEA phase space ``SIEMENS_PRIMUS_6mv_20x20`` (photons above 0.1 MeV): :math:`E_e` = 6.2476 MeV, :math:`c_1` = 0.9058, :math:`c_2` = 5.2310, :math:`c_3` = -0.8932 and :math:`c_4` = 0.0092 MeV on the central axis, with an aluminium ``'filter'`` softening to -9.54 g/cm² at 110 mm, the end of the phase space. Beyond, the softening is anchored to the Siemens 6 MV 40 x 40 cm² beam of Ali and Rogers, whose mean energy in the rim (150 to 200 mm, mean radius 176 mm) is 0.794 times that of its central disc of 100 cm². Applied to the 1.72 MeV of the reference disc given below, this is 1.37 MeV at 176 mm, or 0.769 of the central axis value; the table has nodes at 150 and 200 mm only, so that the interpolated softening gives 1.38 MeV (0.777) there. From 176 mm the ratio to the central axis falls by 0.006 per cm to 300 mm (-19.03 g/cm², 1.23 MeV) and is held beyond, so that it does not stop at the edge of the fitted region. Its mean energy above 0.1 MeV is 1.78 MeV on the central axis, 1.72 MeV over the reference disc and 1.54 MeV at 10 cm, as in the phase space; the primary photons alone would be about 0.1 MeV harder. The same phase spaces give ``spectra.primary`` (photons that trace back to within 3 mm of the target; :math:`E_e` = 6.3347 MeV, :math:`c_1` = 1.1611, :math:`c_2` = 5.2712, :math:`c_3` = -0.7856, :math:`c_4` = 0, with its own aluminium softening; 1.89 MeV on the axis), ``spectra.extraFocal`` (the other photons; :math:`E_e` = 6.0691 MeV, :math:`c_1` = 0.7494, :math:`c_2` = 3.8905, :math:`c_3` = -1.7906, :math:`c_4` = 0.0294, without off-axis model; 1.03 MeV) and ``spectra.electronContamination`` (a histogram of :math:`e^{-E / 1.7285\,\mathrm{MeV}}` from 0.1 to 7.98 MeV, mean 1.75 MeV). No PRIMUS data covers radii beyond about 11 cm: there the softening of ``spectra.total`` and ``spectra.primary`` follows the Ali-Rogers anchor and its extrapolation.

.. _photon_source_models:

Virtual source models
---------------------
A virtual source model describes the particles that leave the treatment head: the geometry of its sources, their fluence and the spectra of their particles. Source models are objects of the class hierarchy :class:`matRad_VirtualSourceModel` (``matRad/basedata/sourceModels``) and are stored as plain structs in ``machine.data.sourceModels.<type>``, one per model type (e.g. ``tacke``; ``twoSource``, into which Fippel and AAA / Acuros XB source models are converted). They reference the spectra of the machine by their id in ``machine.data.spectra``.

Dose engines that transport photons themselves list the model types they can use, in the order of their preference, in their constant ``supportedSourceModels`` (the collapsed cone and the ompMC engine: ``{'tacke'}``). ``pln.propDoseCalc.sourceModel`` selects the model: empty (default) takes the first supported type the machine contains; a type name, a model struct with the field ``type`` or a model object can be given instead. A type the machine does not contain is inferred from the other machine data where the model allows it, with a warning. The pencil beam engine uses no source model.

Engines query a model only through the methods of the base class, so that every model type they support works without changes to the engine:

* ``getFluence(x, y, distance)`` and ``getFluenceProfile(distance, spacing)``: the relative photon fluence at points of a plane at ``distance`` [mm] from the source, or as radial profile;
* ``getSpectrum()`` and ``getBinnedSpectrum(offAxisAngle, energyEdges)``: the photon spectrum object and the spectrum of the photons that ``getFluence`` counts at an off-axis angle [deg] (or ``'reference'``);
* ``getTermaSofteningFactor(offAxisAngles, depths)``: the TERMA in water per photon of the spectrum at the off-axis angles relative to the central axis spectrum, :math:`T(\theta, d) / T(0, d)` with :math:`T(d) = \sum_E E\, \phi(E)\, \mu(E)\, e^{-\mu(E) d}`, with which engines that transport a single spectrum account for the off-axis softening;
* ``getEdgePenumbraFWHM(collimatorPlanes, distance)``: the geometric penumbra of a collimator edge, a thin edge at one distance or a thick focused edge ``[top bottom]``;
* ``getBeamletEdgeFWHM(machine, distance)``: the penumbra of the beamlet edges of a machine, the focal spot projected through the MLC leaf stack combined with the blur of the leaf shape (see below);
* ``getSourceFWHM()``: the width of a single Gaussian source for Monte Carlo codes;
* ``getElectronSpectrum()``: the electron spectrum object of the contamination.

Every model type describes its contamination electrons in the same way, in the field ``electronContamination`` (empty: none), as a particle source:

* ``type``: ``'particleSource'``.
* ``spectrum``: id of the electron spectrum in ``machine.data.spectra`` (or a spectrum struct).
* ``particleRatio``: electrons per photon on the central axis in air, at ``referenceDistance`` [mm] from the target in a square field of side ``fieldSize`` [mm]. It sets the number of electrons; the weights of the lateral parts only share it among them.
* ``lateralParts``: struct array of lateral parts with the fields ``form``, ``planeDistance``, ``shape``, ``radius``, ``fwhm``, ``aim``, ``aimFWHM`` and ``weight`` (relative, with a positive sum); fields that the form of a part does not use are empty. A part of form ``'source'`` is a uniform disc (``shape`` ``'disc'``, ``radius`` [mm]) or a Gaussian (``'gaussian'``, ``fwhm`` [mm]) in the plane ``planeDistance`` [mm] from the target, whose electrons fly towards a Gaussian of aim points in the target plane (``aim`` ``'target'``, ``aimFWHM`` [mm]) or evenly over the open field (``'openField'``) and are collimated by the head geometry. A part of form ``'apertureConvolution'`` is the field shape at the isocenter convolved with a Gaussian of ``fwhm`` [mm] there, scaled with the distance from the target, with directions along the fan lines (the electron model of AAA / Acuros XB).

The depth dependence of the contamination dose follows from the spectrum. No dose engine uses the electron contamination yet.

The beamlets of the photon engines are shaped by the MLC leaf stack (``machine.meta.headGeometry.mlc``, else the collimator at ``machine.meta.SCD``; ``matRad_VirtualSourceModel.beamletCollimatorPlanes``): its leaf ends and leaf sides form the edges between beamlets. The jaws only shape the outer edges of a field, which a beamlet does not know, so their wider penumbra is not modeled.

Leaf ends are rarely focused: rounded or curved ends let part of the beam through near the edge, which widens the penumbra beyond the projected focal spot. Tacke et al. (2006) found the penumbra along the leaf motion to be "for the most part influenced by the design of the leaf tip"; they and Fippel (2003) model it by tracing rays from the source through the leaf geometry. Without the leaf profile, matRad approximates this transmission ramp by a Gaussian of ``machine.meta.headGeometry.mlcEdgeBlurFWHM`` ``[x y]`` [mm at the isocenter, scaled with the distance from the source], which is convolved with the projected focal spot, so the widths add in quadrature (``getBeamletEdgeFWHM``). Machines without the field have no such blur.

Tacke model
^^^^^^^^^^^
The Tacke model (:class:`matRad_VirtualSourceModelTacke`, after Tacke et al. 2006 and 2008) is the minimal single-source model: one Gaussian focal spot in the target plane emits all photons with one ``'total'`` spectrum. Their lateral distribution is a radial table of the photon density per unit area of a plane below the flattening filter; a photon starts at a point drawn from the table and flies along the line from a point drawn from the focal spot through it. The focal spot therefore blurs the table in every plane below it and shapes the geometric penumbra of the collimators. Its fields are:

* ``focalSpotFWHM``: FWHM [mm] of the focal spot, ``[x y]`` in the beam's eye view (x: direction of leaf motion).
* ``spectrum``: id of the photon spectrum (default ``'total'``), or a spectrum struct.
* ``fluencePlaneDistance``, ``fluenceRadius``, ``fluence``: distance [mm] of the plane of the table from the target, radii [mm] in that plane and the relative planar photon density, interpolated linearly and zero beyond the table. It is a density per unit area of the plane, not the fluence normal to the rays.
* ``fluenceType``: ``'photon'`` (default) if the table counts photons, whose spectrum softens off axis (``offAxisSoftening`` of the spectrum), or ``'dose'`` for a dose-shaped profile that already contains the effect of the softening, such as ``primaryFluence``; the spectrum of a ``'dose'`` table is the reference spectrum at every off-axis angle, so that the softening is not applied twice.
* ``fittedRadius``: radius [mm] in the fluence plane up to which the table was fitted.
* ``electronContamination``: empty or the particle source of the contamination electrons (see above). Tacke's contamination has two lateral parts of form ``'source'`` in the same plane: a main part, a uniform disc aimed at a Gaussian of aim points in the target plane, and a flat part, a small disc aimed evenly over the open field.
* ``outputCorrection``: ``fieldSize`` [mm] and ``factor``, the measured output factors divided by those of the model. A single source has no head scatter, so it overestimates the output of small and medium fields; the factor takes the role of the head scatter factor. It applies to the forward dose of a known field only: a dose influence matrix has no field size, so its error (up to 6 % for the Generic machine) remains in optimized plans until a model with an extra-focal source describes the head scatter.
* ``provenance``: where the parameters come from. A fluence table is only valid together with the spectrum (including its off-axis softening) it was fitted with.

The geometric penumbra of a collimator edge is the focal spot projected through it. Source points on the one side of the axis see the top of a thick focused edge, those on the other side its bottom, so the edge spread function is a split normal; ``getEdgePenumbraFWHM`` approximates it with a Gaussian of the mean of both magnifications :math:`(d - c) / c`. For ``photons_Generic.mat`` this gives 2.6 mm at the isocenter for the MLC leaf stack and 5.1 mm for the Y jaws (a thin edge at the SCD would give 2.05 mm). With the collapsed cone engine (10 x 10 cm², SSD 985 mm, depth 15 mm) the 2.6 mm give a 20-80 % penumbra of 3.2 mm at the leaf sides and the 5.1 mm one of 4.6 mm at the Y jaws, within the measurements of Tacke et al. (2008) (3.6 ± 0.6 and 4.7 ± 0.5 mm). The 160 MLC has single-focused leaves whose ends consist of curved upper and lower portions and a sinusoidal central portion (Tacke et al. 2008); their measured penumbra of 4.1 ± 0.5 mm in the central field region (4.9 ± 1.3 mm over all positions) needs an additional blur of 3.5 mm FWHM at the leaf ends, which ``photons_Generic.mat`` holds in ``mlcEdgeBlurFWHM`` (x 4.36 mm, y 2.60 mm in total; the collapsed cone engine then gives 4.2 mm at the leaf ends). The dependence on the position of the leaf end and the transmission through closed leaf ends (13.5 %) are not modeled.

Missing fields are inferred: the fluence from ``machine.data.primaryFluence`` in the isocenter plane (``fluenceType`` ``'dose'``), the focal spot per axis from ``penumbraFWHMatIso`` without the leaf edge blur (removed in quadrature, since the measured penumbra contains it) projected back through the beamlet collimator and the spectrum from ``machine.data.spectra``. For a machine without source model this reproduces the primary fluence and penumbra of the pencil beam data, without off-axis softening.

The collapsed cone engine blurs the bixel edges with the focal spot projected through the MLC leaf stack, combined with ``mlcEdgeBlurFWHM``, weights the TERMA with the fluence of the model in the isocenter plane, blurred by the focal spot, and calculates it from the spectrum at the off-axis angle and the radiological depth of each voxel, separately for the primary and scatter part of the kernel of the reference spectrum (see :ref:`ccc_hardening`). The ompMC engine starts its photons in the focal spot (its beamlets have no edge blur, so ``mlcEdgeBlurFWHM`` is not applied), samples the reference spectrum and weights each beamlet with the fluence at its center times the softening factor at 100 mm depth (a depth independent approximation, since ompMC reads one spectrum). Without the softening, the photon density of the Generic model would overdose off-axis targets by 5 % at 57 mm and 20 % at 226 mm from the axis. Neither engine simulates the electron contamination or applies the output correction yet.

``photons_Generic.mat`` contains the Tacke model of the Siemens ARTISTE 6 MV with 160 MLC: a focal spot of 1.75 mm FWHM, fitted to the 20-80 % penumbrae of the Y jaws and the leaf sides of Tacke et al. (2008) for a single source with the ``'total'`` spectrum (with an extra-focal source the spot would be about 1.45 mm; the leaf tips are no source measurement), and the photon density in the plane of the PRIMUS phase spaces at 186.3 mm, fitted to the measured diagonal profile of the 40 x 40 cm² field (SSD 985 mm, depth 15 mm) with the ``'total'`` spectrum and the electron contamination held at the PRIMUS values (particle ratio 0.00156; a main part, a disc of 40 mm radius at 106 mm aimed at a Gaussian of 23.5 mm FWHM in the target plane, and a flat part of weight 0.147; not fitted to the ARTISTE). The density rises by 32 % towards 17 cm off axis, where the measured dose rises by 8 %: off axis the spectrum is softer and deposits less dose per photon. Beyond 273 mm at the isocenter the table holds the measured dose shape, falling to zero at 350 mm. The output correction varies between 0.938 and 1.021.

Two-source model
^^^^^^^^^^^^^^^^
The two-source model (:class:`matRad_VirtualSourceModelTwoSource`, type ``twoSource``) holds a list of Gaussian photon sources, usually the focal spot in the target plane (``'primary'``) and an extra-focal source at the lower face of the flattening filter for the photons scattered in the head. Its geometry is the one of `Fippel et al. (2003) Medical Physics <https://doi.org/10.1118/1.1543152>`_, which the source model of AAA and Acuros XB (`Tillikainen et al. (2007) Physics in Medicine and Biology <https://doi.org/10.1088/0031-9155/52/5/015>`_) shares; their parameters are converted into this form rather than stored as separate types. The photon fluence (planar density) of source :math:`c` at a point :math:`P` at the distance :math:`z_P` from the target is

.. math::

   \phi_c(P) = w_c\, M_c(P)\, F_c(P) / (z_P - z_c)^2

with the plane :math:`z_c` and the weight :math:`w_c` of the source, the mass :math:`M_c(P)` of its normalized Gaussian that :math:`P` sees through the open collimators and its intensity profile :math:`F_c` at the isocenter radius :math:`r_P\, \mathrm{SAD} / z_P` of the ray from the target through :math:`P`. The visible mass is computed per axis: a ray from the source point :math:`s` crosses the collimator plane :math:`z_k` at :math:`s + (x_P - s)\, q_k` with :math:`q_k = (z_k - z_c) / (z_P - z_c)` and passes if this lies in the opening there; the visible source points are intersected over both faces of every collimator of ``machine.meta.headGeometry`` that bounds the axis (``matRad_VirtualSourceModel.rectangularFieldApertures`` builds the openings of a rectangular field: the MLC bounds both axes, the jaws their own). The model therefore computes the head scatter factor itself and needs no output correction.

* ``photonSources``: struct array with one entry per source and the fields ``name`` (one source must be ``'primary'``), ``planeDistance`` [mm from the target], ``fwhm`` (0 for a point, a scalar for a round, ``[x y]`` for an elliptical Gaussian, in the plane of the source), ``weight`` (relative to the primary, whose weight is 1), ``spectrum`` (id in ``machine.data.spectra``; only the primary spectrum may vary off axis, the spectra of the other sources must not) and ``intensity``.
* ``intensity``: empty (:math:`F = 1`), a ``'table'`` (``radius`` [mm at the isocenter] from 0 and ``value``, 1 on the central axis since the weights of the sources are relative to it, linear between the nodes) or Fippel's ``'horn'`` (``coefficients`` :math:`h_k` and ``cutoffRadius`` :math:`R`, :math:`F = 1 + \rho^2 \sum_k h_k \rho^k` with :math:`\rho = r / 100` mm), optionally with ``fittedRadius`` (provenance only). Beyond its end both forms continue in a straight line with their end slope until they reach zero, so a profile that does not end at zero must fall at its end. Like a Tacke ``'photon'`` table, a profile describes photon intensity, not dose: it is only valid together with the off-axis softening of the primary spectrum it was fitted with; a dose profile used as intensity softens twice.
* ``electronContamination``: empty or the particle source of the contamination electrons (see above).
* ``outputCorrection``: empty, square fields (``fieldSize``, ``factor``) or a table over the jaw openings at the isocenter (``jawX``, ``jawY`` and a ``numel(jawX) x numel(jawY)`` matrix ``factor``, such as the collimator backscatter factors of AAA; for an axis without jaws, such as x of the 160 MLC, the opening is the field width the MLC sets along it), read with ``getOutputCorrection``.
* ``provenance``: where the parameters come from.

Engines that transport a single source see the primary source through the methods of the base class (``getFluence`` is the primary intensity at the isocenter radius, ``getSpectrum`` the primary spectrum, ``getEdgePenumbraFWHM`` the primary spot projected through an edge); ``getPhotonFluence(x, y, distance, apertures)`` gives the fluence of every source relative to the primary on the central axis of an open beam, ``getVisibleSourceMass``, ``getSourceIntensity`` and ``getSourceSpectrum`` the parts of it. A two-source model cannot be inferred from pencil beam data, which hold no extra-focal source: for a machine without ``machine.data.sourceModels.twoSource`` an engine falls back to the next type in its ``supportedSourceModels``. No dose engine uses the two-source model yet; it needs an extra-focal TERMA per beamlet in the collapsed cone engine and one Monte Carlo run per source.

``photons_Generic.mat`` contains a two-source model of the ARTISTE 6 MV: a round focal spot of 1.52 mm FWHM with the ``'primary'`` spectrum and a tabulated intensity fitted to the measured diagonal profile (with the off-axis softening of that spectrum, up to 272.9 mm at the isocenter; beyond, the measured dose shape falling to zero at 350 mm), and an extra-focal Gaussian of 30.24 mm FWHM at 106 mm with the ``'extraFocal'`` spectrum and the weight 0.1325, i.e. 14.22 % of the photons on the axis of a large open field. The spot and the weight were fitted to the measured output factors from 10 to 400 mm (0.68 % RMS; the 5.7 mm field left out), with the extra-focal width held at the PRIMUS value; the electron contamination is the one of the Tacke model. In air on the central axis the model gives a head scatter factor of 0.911 for a 2 x 2 cm² and 1.053 for a 40 x 40 cm² field relative to 10 x 10 cm². Each model keeps its own spot: the single Tacke source needs a larger one (1.75 mm) to reproduce the blur of the missing extra-focal source.
