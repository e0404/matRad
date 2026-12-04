.. _quantities:

==========
quantities
==========

Optimization quantities derive from the abstract :class:`matRad_OptimizationQuantity` (name, subquantities, prescription rules and the registry of the available quantities). All quantities of matRad are a :class:`matRad_FluenceDependentQuantity`: they compute a quantity from the bixel weights and the dij (one value per voxel for a :class:`matRad_DistributionQuantity`, one per structure for a :class:`matRad_ScalarQuantity`) and project gradients with respect to it back onto the weights. They are instantiated by :class:`matRad_BackProjection` from the ``quantity`` of the objectives and constraints in the cst, together with the subquantities they need for the dij (``getRequiredSubquantities``), and shared between all quantities that depend on them.

``RBExDose`` (:class:`matRad_RBExDose`) chooses its computation from the dij: the inversion of the linear-quadratic ``effect`` if the dij holds ``dij.mAlphaDose`` and ``dij.mSqrtBetaDose``, ``dij.RBE .* physicalDose`` for a constant RBE, and an error otherwise. The former quantity name ``constantRBExDose`` is a deprecated alias of ``RBExDose`` with the constant RBE.

See :ref:`the planning guide <optimization_quantities>` for the available quantities, automatic and literal prescriptions, how to add a quantity and the correspondence with pyRadPlan.

.. automodule:: matRad.optimization.quantities
   :members:
   :undoc-members:
   :show-inheritance:
   :private-members:
