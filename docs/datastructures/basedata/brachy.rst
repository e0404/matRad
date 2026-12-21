.. _basedata_brachy:

============================
Brachytherapy Base Data File
============================

This page describes the format and the variables of the brachytherapy base data files ``brachy_HDR.mat`` and ``brachy_LDR.mat`` in the folder ``matRad/basedata``.
The data is stored in the structure ``machine`` with the fields ``meta`` and ``data`` and follows the TG-43 formalism (see :ref:`brachytherapy dose calculation <brachy_dosecalc>`).

.. important::

    All lengths in the brachytherapy base data are given in [cm] as in the TG-43 report, whereas matRad uses [mm] otherwise.

machine.meta
------------
Stores meta information, for example ``radiationMode`` (``'brachy'``), the name of the source model in ``machine`` and the isotope in ``SourceIsotopeName``.

machine.data
------------
This subfield contains the source parameters and the tabulated TG-43 functions.

Source parameters
^^^^^^^^^^^^^^^^^

=============================  ==============================================================  ==============  ==============
Field                          Description                                                     brachy_HDR.mat  brachy_LDR.mat
=============================  ==============================================================  ==============  ==============
``SourceIsotopeName``          isotope                                                         192-Ir          125-I
``SourceStrengthImplanted``    air-kerma strength in [U]                                       1               0.896
``lambda``                     dose-rate constant in water in [cGy/(h U)]                      1.116           0.965
``ActiveSourceLength``         active length of the line source in [cm]                        0.35            0.3
``SourceLength``               length of the source capsule in [cm]                            0.5             0.45
``SourceDiameter``             diameter of the source capsule in [cm]                          0.11            0.08
``SourceIsotopeHalfLife``      half-life in [days], not used in the dose calculation           73.81           59.4
=============================  ==============================================================  ==============  ==============

``SourceLength`` and ``SourceDiameter`` are optional. Without them, the source capsule is not considered, and the dose rate diverges at the seed position.

Tabulated functions
^^^^^^^^^^^^^^^^^^^

====================================  ===========================================================================================
Field                                 Description
====================================  ===========================================================================================
``RadialDoseDistance``                distances of the radial dose function in [cm]
``RadialDoseValue``                   values of the radial dose function
``AnisotropyRadialDistances``         distances of the 2D anisotropy function in [cm]
``AnisotropyPolarAngles``             polar angles of the 2D anisotropy function in [°]
``AnisotropyFunctionValue``           values of the 2D anisotropy function as vector, with the polar angle as the fastest index
``AnisotropyPolynomial``              (optional) function handle of distance and angle, replaces the table of the 2D function
``AnisotropyFactorRadialDistance``    distances of the 1D anisotropy function in [cm]
``AnisotropyFactorValue``             values of the 1D anisotropy function
====================================  ===========================================================================================

The fields for the 1D anisotropy function are only required for the 1D formalism. They are not available in ``brachy_HDR.mat``.
