.. _dicom:

#####
dicom
#####

.. contents::
   :local:

DICOM import and export functionality for reading and writing patient data in DICOM format.

.. automodule:: matRad.dicom
   :members:
   :undoc-members:
   :show-inheritance:
   :private-members:

DICOM Exporter
--------------

Class handling the export of matRad treatment plan data to DICOM format.

Every cube in ``resultGUI`` with a known quantity is exported as RTDose: physical dose (``PHYSICAL``), RBE-weighted dose and BED (``EFFECTIVE``),
as well as LET, RBE and the LQ model quantities (alpha, beta, effect), which are not a dose in Gy.
The property ``rtDoseLegacyEncoding`` (also selectable in the GUI's DICOM export dialog) chooses how the latter are written:

- ``true`` (default): as ``EFFECTIVE`` dose in ``GY``, which all DICOM readers understand.
- ``false``: with the coded Dose Units and Dose Type (``CODED``) of recent DICOM editions, i.e., a UCUM unit (``keV/um``, ``1``, ``/Gy``, ``/Gy2``),
  the codes for Linear Energy Transfer and Relative Biological Effectiveness, and matRad-specific codes (coding scheme ``99MATRAD``) for the LQ model quantities.
  These files are written with explicit VR transfer syntax. Many treatment planning systems and viewers do not support the coded encoding yet.
  MATLAB dicom dictionaries that do not contain the coded attributes (e.g. R2022b) are extended temporarily during the export
  (see ``matRad_DicomExporter.extendDicomDictionary`` to read them back with ``dicominfo``).

In both encodings, the Dose Comment starts with the name of the cube in ``resultGUI``, followed by unit and description (e.g. ``LET [keV/um]: dose-averaged LET``).

Besides CT, RTStruct and RTDose, the exporter can write the plan itself as RTPlan.
Photon plans are exported from the sequenced apertures (``resultGUI.apertureInfo``, step & shoot IMRT only).
Proton, helium, carbon and oxygen plans are exported as pencil beam scanning ``IonBeamSequence`` from ``stf`` and ``resultGUI.w``:
spots are grouped into energy layers (energy, spot size, range shifter) with descending energy, spots with zero weight are omitted, and the meterset is written as number of particles
(``rtPlanIonDosimeterUnit = 'NP'``, the default) or as monitor units (``'MU'``) computed with the ``numParticlesPerMU`` of the stf or, if not available (e.g. for imported plans), with the MU calibration of the machine (``machine.data(i).MUdata.numParticlesPerMU``).
Particle plans use the RT Ion Plan SOP class, photon plans the RT Plan SOP class.
``matRad_exportDicom`` writes the RTPlan before the RTDoses, which reference it. MATLAB assigns the SOP Instance UID of a file when writing it,
so RTDoses exported before the RTPlan can not reference it, and the RTPlan does not reference the RTDoses.
A re-exported imported plan keeps its label and name, but is otherwise identified as a new, unapproved plan.
The exported RTPlans validate against the IODs of the DICOM standard (checked with `dicom-validator <https://github.com/pydicom/dicom-validator>`_).

matRad's gantry and couch angles and its beam's eye view correspond to the IEC 61217 gantry and patient support angles
and the IEC GANTRY / BEAM LIMITING DEVICE coordinates (spot positions and MLC leaves at collimator angle 0) for head first supine (HFS) patients only;
the export warns for other patient positions.

The RTPlan can also be exported from the GUI's DICOM export dialog, which lists it if ``pln``, ``stf`` and ``resultGUI`` are available
and shows a note while the export is locked.

.. warning::
   Exported RTPlans MUST NOT be used clinically.
   The RTPlan export is therefore locked by default and has to be unlocked explicitly:

   .. code-block:: matlab

      matRad_cfg = MatRad_Config.instance();
      matRad_cfg.allowDicomRtPlanExport = true;

      dcmExport = matRad_DicomExporter(ct, cst, pln, stf, resultGUI);
      dcmExport.dicomDir = exportDir;
      dcmExport.matRad_exportDicom(); % includes the RTPlan, unless enableRtPlanExport is set to false

.. autoclass:: matRad.dicom.matRad_DicomExporter
   :members:
   :undoc-members:
   :show-inheritance:
   :private-members:

DICOM Importer
--------------

Class handling the import of patient data from DICOM files into matRad.

When importing the steering information of a particle plan, the matRad base data of the treatment machine named in the RTPlan is used if available;
otherwise, the base data is selected in a dialog (with ``MatRad_Config.instance().disableGUI = true`` an error is raised instead).
Spot meterset weights given in number of particles (``NP``) are imported directly.
Meterset weights in ``MU`` are converted with the number of particles per MU of the machine (``machine.data(i).MUdata.numParticlesPerMU``);
if the machine does not provide it, matRad warns and imports the meterset weights as number of particles.

RTDoses exported by matRad are imported under the name given at the start of their Dose Comment (``physicalDose``, ``RBExDose``, ``LET``, ``RBE``, ...);
other RTDoses are named ``physicalDose`` or ``RBExDose`` by their Dose Type.

.. autoclass:: matRad.dicom.matRad_DicomImporter
   :members:
   :undoc-members:
   :show-inheritance:
   :private-members:

..
