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
(optional) Photon energy spectrum of the beam, used by the collapsed cone engine. It is stored as plain struct and converted to a spectrum object with :func:`matRad_PhotonSpectrum.create`.
The field ``type`` selects the spectrum class by its short name, the remaining fields are the parameters of that class:

* ``'histogram'`` (:class:`matRad_PhotonSpectrumHistogram`): ``fluence`` (relative photon fluence per bin) with ``energyEdges`` or ``energy`` (bin centers) [MeV]; optionally one row of ``fluence`` per entry of ``offAxisAngles`` [deg]. A struct without ``type`` with ``energy`` and ``fluence`` is read as histogram as well.
* ``'fippel'`` (:class:`matRad_PhotonSpectrumFippel`): analytical spectrum :math:`E^l e^{-bE}` of `Fippel et al. (2003) Medical Physics <https://doi.org/10.1118/1.1543152>`_ with ``l``, ``b``, ``minEnergy`` and ``maxEnergy``.
* ``'aliRogers'`` (:class:`matRad_PhotonSpectrumAliRogers`): functional form of `Ali and Rogers (2012) Physics in Medicine and Biology <https://doi.org/10.1088/0031-9155/57/1/31>`_ with ``electronEnergy``, ``c1``, ``c2``, ``c3`` and optionally ``c4`` (511 keV line), ``energySpread`` and ``offAxisAngles``. ``matRad_PhotonSpectrumAliRogers.fromPreset`` provides their fits of nine clinical linac beams.

All types accept ``offAxisSoftening``. With ``struct('type', 'hvl')`` the energies of the central axis spectrum are scaled with the off-axis angle according to the half-value layer model of Fippel et al. (2003), which is the default of the ``'fippel'`` type.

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
