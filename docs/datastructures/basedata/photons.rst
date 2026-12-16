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
This subfield holds the geometrical source to collimator distance in millimeter. In case of the generic base data set, we use a value of 500 [mm].
This value is mainly used to convert between penumbra and source width.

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
Radial fluence distribution of a photon beam.

machine.data.energySpectrum
^^^^^^^^^^^^^^^^^^^^^^^^^^^
(optional) Photon energy spectrum of the beam, stored as plain struct, see :ref:`photon_energy_spectra` below. Used by the collapsed cone engine; machines without spectrum use a generic spectrum of their nominal energy.

machine.data.hasFlatteningFilter
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
(optional) ``true`` for a flattened beam, ``false`` for a flattening filter free (FFF) beam. Selects the generic spectrum of machines without ``energySpectrum``. Default: ``true``. ``photons_Generic.mat`` describes a flattened beam.

machine.data.kernelPos
^^^^^^^^^^^^^^^^^^^^^^
Lateral Kernel evaluation positions in [mm]. All kernels in machine.data.kernel are tabulated at these positions.

machine.data.penumbraFWHMatIso
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
Penumbra full width half maximum (FWHM) at isocenter in [mm].
This value is used to convert between penumbra and source width and in kernel convolution with the field function.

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
A fluence spectrum gives the relative number of particles per energy bin, optionally depending on the off-axis angle between a ray and the central axis. Spectra are objects of the class hierarchy :class:`matRad_FluenceSpectrum` (``matRad/basedata/fluenceSpectra``) and are stored in the machine data as plain structs.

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
All types accept three fields that state what the spectrum describes:

* ``particle``: ``'photon'`` (default), ``'electron'``, ``'positron'``, ``'neutron'`` or ``'proton'``, e.g. ``'electron'`` for the electron contamination of a source model. The analytical types (:class:`matRad_PhotonSpectrum`) describe photons only.
* ``plane``: where the spectrum is defined: ``'unspecified'`` (default), ``'target'`` (below the target, before the flattening filter), ``'preCollimator'`` (after the flattening filter, if any, and before the jaws and the MLC; close to the measurable spectrum of the open beam) or ``'phantomSurface'`` (in the collimated field at the phantom surface).
* ``planeDistance``: distance [mm] of that plane from the source along the central axis, empty if not given.

Radial positions (the knots of the ``'filter'`` model and the reference disc) are always given in the plane ``referenceDistance`` [mm] from the source (default 1000 mm), independently of ``plane``.

Off-axis variation
^^^^^^^^^^^^^^^^^^
A spectrum varies off axis in one of two ways:

* **Off-axis table**: ``'histogram'`` and ``'aliRogers'`` spectra with several ``offAxisAngles`` give one spectrum per angle. The normalized spectra are interpolated linearly in the angle and held constant outside the table.
* **Off-axis model** of a single spectrum, ``offAxisSoftening``, a struct with the field ``type``:

  * ``'none'`` (default): no off-axis variation.
  * ``'hvl'``: the energies of the central axis spectrum are scaled with the off-axis angle according to the half-value layer model of Fippel et al. (2003), the default of the ``'fippel'`` type.
  * ``'filter'``: the central axis spectrum is filtered by an effective mass thickness :math:`t(r)` [g/cm²] of ``material`` (``'aluminium'``, default, or ``'tungsten'``; attenuation coefficients of Ali and Rogers 2012), :math:`p(E, r) = p(E, 0)\, e^{-\mu(E) t(r)}`. :math:`t` is given in ``massThickness`` on the radial knots ``radius`` [mm], both starting at zero, interpolated linearly and held constant beyond the last knot. A flattened beam softens off axis, :math:`t < 0`. For the ``'aliRogers'`` type an aluminium thickness is exact, :math:`c_2(r)^2 = c_2^2 + t(r)`.

  Both models are photon attenuation models and cannot be used for other particles.

Central axis and reference spectrum
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
Every spectrum provides its spectrum at any off-axis angle (``getBinnedSpectrum(angle)``) and its reference spectrum (``getReferenceSpectrum``, or ``getBinnedSpectrum('reference')``): the average of the spectra over the disc of radius ``referenceRadius`` [mm] (default 56.42 mm, i.e. 100 cm²) at ``referenceDistance`` (default 1000 mm), the region in which Ali and Rogers scored their central spectra. The average weights the disc uniformly, or with an in-air fluence profile passed as function handle. Without off-axis variation the reference spectrum is the central axis spectrum. A dose engine can thus use the spectrum at each off-axis angle or the reference spectrum for the whole field.

By default the parameters of a spectrum describe the central axis (``represents``: ``'centralAxis'``). If only the reference spectrum is known, e.g. a measured or published spectrum of the central 100 cm², set ``represents`` to ``'referenceAverage'``: the parameters then describe the reference spectrum, which is used as is, and the central axis spectrum is derived when it is first needed, as histogram whose reference average reproduces the given spectrum. This inversion is available for the ``'filter'`` model only; the ``'hvl'`` model and off-axis tables cannot be combined with ``'referenceAverage'`` (an off-axis table states the spectrum at its angles directly).

Published spectra and generic spectra by nominal energy
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
``matRad_PhotonSpectrumAliRogers.fromPreset`` provides the fits of `Ali and Rogers (2012) <https://doi.org/10.1088/0031-9155/57/1/31>`_ (function 13, parameters of table 1 of their report CLRP 11-01) to the spectra of nine linac beams: Varian Clinac 4, 6, 10, 15 and 18 MV, Elekta SL25 6 and 25 MV and Siemens KD 6 and 18 MV, each with flattening filter (e.g. ``'varian6'``) and without (``'varian6FFF'``). The spectra were scored at 100 cm SSD in a 40 x 40 cm² field, in the central 100 cm² and in the rim between 15 and 20 cm radius, so the presets are ``'phantomSurface'`` spectra at 1000 mm. A preset is an off-axis table of both fits: the central fit up to the edge of the 100 cm² disc (3.23°), so that it is also the reference spectrum, and the off-axis fit at the mean radius of the rim (17.6 cm, 9.99°). The flattening filter free spectra were simulated by removing the filter from the same beam models (with copper plates of 2 and 6 mm in the Varian and Elekta 6 MV beams), not taken from dedicated FFF linacs.

``matRad_PhotonSpectrumAliRogers.fromNominalEnergy(nominalEnergy, hasFlatteningFilter)`` returns a generic spectrum for nominal energies between 4 and 25 MV from the Varian beams (4, 6, 10, 15 and 18 MV) and the Elekta 25 MV beam: the preset itself at these energies, and in between the normalized spectra of the two neighbouring beams interpolated linearly in the nominal energy, on the energy axis scaled by the mean electron energy :math:`E_e` (interpolated likewise), with the 511 keV line kept in place. The fit parameters themselves are not interpolated, since apart from :math:`E_e` they are no physical quantities.

Use by the dose engines
^^^^^^^^^^^^^^^^^^^^^^^
The collapsed cone engine builds its polyenergetic kernel from the reference spectrum of ``pln.propDoseCalc.energySpectrum`` or, if not given, of ``machine.data.energySpectrum``. It accepts photon spectra defined in any plane, e.g. ``'preCollimator'`` or ``'phantomSurface'`` spectra. Machines without spectrum use ``fromNominalEnergy`` with ``machine.data.energy`` and ``machine.data.hasFlatteningFilter``, with a message; outside 4 to 25 MV a spectrum has to be given.

``photons_Generic.mat`` contains an ``'aliRogers'`` ``'preCollimator'`` spectrum of the focal photons of a Siemens PRIMUS 6 MV beam after the flattening filter, fitted to the IAEA phase space ``SIEMENS_PRIMUS_6mv_20x20`` (:math:`E_e` = 6.2702 MeV, :math:`c_1` = 1.0647, :math:`c_2` = 5.3241, :math:`c_3` = -0.7384, :math:`c_4` = 0.01536 MeV on the central axis), with an aluminium ``'filter'`` softening to -11.6 g/cm² at 110 mm. Its mean energy is 1.88 MeV on the central axis and 1.81 MeV over the reference disc. Extra-focal photons and electron contamination are not included.
