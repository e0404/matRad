.. _stf:

======================
The stf Data Structure
======================

The stf struct holds all geometric information about the irradiation. The individual fields contain the following information.

Screenshot of the stf structure:

.. image:: /images/stfStructScreenshot.png
   :alt: stf structure screenshot

.. list-table::
    :header-rows: 1

    * - **Field**
      - **Description**
    * - **gantry angle**
      - Specification of the gantry angle for each beam in °. Range: 0° - 359°
    * - **couch angle**
      - Specification of the couch angle for each beam in °. Range: 0°- 359°
    * - **bixel width**
      - *Photons*: lateral width of each bixel. *Particles*: lateral spot spacing.
    * - **radiation mode**
      - Specification of the radiation mode. Options are: 'photons', 'protons' or 'carbon'.
    * - **number of Rays**
      - Number of rays for each beam
    * - **ray**
      - The :ref:`ray substructure <ray>` contains the information about the position and orientation of each ray / bixel for a single beam.
    * - **source point**
      - Position of the virtual radiation source in :ref:`LPS coordinates <coords>`.
    * - **number of bixels per ray**
      - *Photons*: each ray is a single bixel. *Particles*: :ref:`number of bixels / dose spots along each ray <numOfBixels>`.
    * - **total number of bixels**
      - Total number of bixels for each beam.
    * - **props**
      - Additional properties used during generation of the stf struct, used to check consistency to the dose calculation.
.. _ray:

stf.ray substructure
====================

The *stf.ray* substructure contains the information about the position and orientation of each ray/bixel for a single beam.

Screenshot of the stf.ray substructure:

.. image:: /images/stfStructRayScreenshot.png
   :alt: stf.ray substructure screenshot

.. list-table::
    :header-rows: 1

    * - **Field**
      - **Code**
      - **Description**
    * - **ray position** *(beam's eye view)*
      - ``rayPos_bev``
      - Point where the ray crosses the isocenter plane in the beam's eye view.
    * - **target point** *(beam's eye view)*
      - ``targetPoint_bev``
      - Target point of the ray from the beam's eye view. The target point extends the ray from source to rayPos_bev to behind the patient for use in rayTracing.
    * - **ray position** *(LPS-coordinates)*
      - ``rayPos``
      - rayPos_bev in the :ref:`LPS coordinate system <coords>`.
    * - **target point** *(LPS-coordinates)*
      - ``targetPoint``
      - targetPoint_bev in the :ref:`LPS coordinate system <coords>`.
    * - :ref:`energy <energy>`
      - ``energy``
      - *Photons*: Single value (max. LINAC energy). *Particles*: Energy values of the dose spots along the ray. The number of energies corresponds to the :ref:`number of bixels per ray <numOfBixels>`.

.. _energy:

stf.ray.energy field
====================

The *stf.ray.energy* field contains all energy values for the spots along the specified ray. If the radiation mode *'Photons'* was selected, it will be set to *NaN*.

Screenshot of the stf.ray.energy field:

.. image:: /images/stfStructRayEnergyScreenshot.png
   :alt: stf.ray.energy field screenshot

.. _numOfBixels:

stf.numOfBixelsPerRay field
===========================

The *stf.numOfBixelsPerRay* field contains the number of bixels / dose spots for every ray of the specified beam. This corresponds to the number of energy values per ray in the :ref:`stf.ray <ray>` substructure.

Screenshot of the stf.numOfBixelsPerRay field:

.. image:: /images/stfStructNumOfBixelsScreenshot.png
   :alt: stf.numOfBixelsPerRay field screenshot


.. _field_shapes:

Field shapes (stf.bixelWidth = 'field')
=======================================

A photon beam can hold the shape of its field instead of bixels, for example after the import of a DICOM plan or for the apertures of a sequenced plan. Such a beam has ``stf.bixelWidth = 'field'`` and a single ray through the isocenter with one bixel. The ray holds *either* segments with their beam limiting devices *or* a net map.

**Segments with devices** (``stf.ray.shapes``, struct array with one element per segment):

.. list-table::
    :header-rows: 1

    * - **Field**
      - **Description**
    * - ``weight``
      - weight of the segment
    * - ``collimatorAngle``
      - (optional) collimator angle in degrees after IEC 61217. Default: 0
    * - ``devices``
      - cell array of device structs. The transmissions of all devices of a segment are multiplied.

Each device is a struct with the field ``type`` and the parameters of its class:

.. code-block:: matlab

    mlc  = struct('type', 'mlc', 'orientation', 'X', ...
                  'leafBoundaries', [-10 -5 0 10], ...              % n + 1 edges of the n leaf pairs [mm]
                  'leafPositions', [-20 15; -20 20; -10 20]);       % n x 2 positions of the leaf ends [mm]
    jaws = struct('type', 'jaws', 'orientation', 'Y', 'positions', [-8 8]);
    stf.ray.shapes = struct('weight', 1, 'collimatorAngle', 30, 'devices', {{mlc, jaws}});

All positions are given in the isocenter plane. At collimator angle 0, the x axis of the devices is x and their y axis is z in beam's eye view. The ``orientation`` is the axis along which the leaves or jaws travel. The optional field ``leakage`` is the transmission through the closed device.

Devices that move while the segment is delivered hold their positions at its start in ``leafPositions`` or ``positions`` and the ones at its stop in ``leafPositionsFinal`` or ``positionsFinal``. For an arc, each beam is one control point interval: ``stf.gantryAngle`` is the angle the dose is calculated at, and ``stf.arc.doseAngleBorders`` holds the start and stop angle.

**Net map** (``stf.ray.shape``, matrix with rows along z and columns along x in beam's eye view, centered on the isocenter):

.. list-table::
    :header-rows: 1

    * - **Field**
      - **Description**
    * - ``shape``
      - relative fluence of the field in the isocenter plane
    * - ``shapeResolution``
      - pixel size in mm
    * - ``shapeIsConvolved``
      - (optional) ``true`` if the map already contains the penumbra. Default: ``false``
    * - ``shapeIncludesPrimaryFluence``
      - (optional) ``true`` if the map already contains the primary fluence. Default: ``false``

The devices and the net map describe the geometry without the penumbra, which belongs to the machine and is applied by the dose engine (see :ref:`field_dose`). For a map that already contains the penumbra or the primary fluence, for example a measured fluence, set the respective flag, so that they are not applied twice.

The functions for field shapes are collected in :class:`matRad_FieldShape`: ``fromApertures`` converts the apertures of a sequenced plan, ``getNetShape`` calculates the net map of the segments and ``reduceToNetShape`` replaces the segments by it. ``matRad_visPhotonFieldShapes(stf)`` plots the shapes.

.. note::

    The struct ``pln.propStf.collimation`` of matRad 3.2 and earlier is deprecated. Plans that use it are converted with a warning when the dose is calculated.

stf.props field
===========================

The *stf.props* field contains additional properties used during generation of the stf struct, used to check consistency to the dose calculation.
The parameters ignoreOutsideDensities and useGivenEqDensityCube are saved (:ref:`pln_additional_properties`)
