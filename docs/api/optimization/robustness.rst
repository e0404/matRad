.. _robustness:

==========
robustness
==========

Robustness operators derive from the abstract :class:`matRad_RobustnessOperator` (constant ``shortName``, ``aliases`` and ``scope``, the registry of the available operators and the smooth maximum used by the worst case operators). The ``robustness`` property of a dose objective or constraint selects the operator with that ``shortName``. The operator combines the values of the optimization quantity in the scenarios used for optimization (``getInputs``) into the robust objective value (``evaluate``) together with its derivatives with respect to these values (``gradient``), and reduces them to a single vector for constraints (``reduce``), so that :class:`matRad_OptimizationProblem` contains no case distinction over the robustness settings. The problem creates one operator per setting with ``getRobustnessOperator`` and assembles the objectives and constraints of the cst into terms with ``getRobustTerms``.

The voxel-wise worst case operators :class:`matRad_VoxelWorstCaseRobustness` and :class:`matRad_InvertedVoxelWorstCaseRobustness` share the abstract base class :class:`matRad_VoxelWorstCaseRobustnessBase`.

See :ref:`the planning guide <robustness_operators>` for the available settings, how to add an operator and the correspondence with pyRadPlan.

.. automodule:: matRad.optimization.robustness
   :members:
   :undoc-members:
   :show-inheritance:
   :private-members:
