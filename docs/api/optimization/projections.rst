.. _projections:

===========
projections
===========

:class:`matRad_BackProjection` manages the :ref:`optimization quantities <quantities>` used in the cst and the scenarios used during optimization. The other projection classes are deprecated and only set its ``defaultQuantity``.

.. automodule:: matRad.optimization.projections
   :members:
   :undoc-members:
   :show-inheritance:
   :private-members:

The deprecated projection classes are kept for backward compatibility with scripts that instantiate them. New code uses :class:`matRad_BackProjection` with ``defaultQuantity`` or the ``quantity`` of the objectives and constraints, see :ref:`the planning guide <optimization_quantities>`.
