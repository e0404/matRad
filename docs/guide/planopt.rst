.. _plan_opt:

====================
Fluence Optimization
====================

The goal of the fluence optimization is to find a set of bixel/spot weights that yield the best possible dose distribution according to the clinical objectives and constraints underlying the radiation treatment.

For mathematical optimization, these clinical objectives and constraints have to be translated into mathematical objectives and constraints. matRad supports the mathematical optimization of a weighted sum of objectives to help finding an optimal trade-off between adequate target coverage and normal tissue sparing for an individual patient as well as the formulation of constraints. The individual objectives and constraints are defined per structure, can be chosen by the user.

The overall fluence optimization process is coordinated by the top-level function :func:`matRad_fluenceOptimization`.

Since Version 2.10.0
--------------------

*Since version 2.10.0 objectives and constraints are implemented with an object oriented approach. For the old format, see further down below.*

At the moment, matRad allows for objectives and constraints based on dose. Each objective and constraint is defined in a class derived from :class:`matRad_DoseOptimizationFunction`. Objectives and Constraints are distinguished by the abstract subclasses :class:`DoseObjectives.matRad_DoseObjective` & :class:`DoseConstraints.matRad_DoseConstraint` within the respective package folders. This enables the easy implementation of new (dose-based) constraints & objectives by writing your own class, inheriting from those and implementing the therein declared interface, i.e. the parameter definition, and respective objective/constraint function and its gradient/jacobian.
New objectives/constraints are then automatically recognized also in the GUI.

Currently, the available objectives are found in the :mod:`matRad.optimization.+DoseObjectives` package and the available constraints in the :mod:`matRad.optimization.+DoseConstraints` package. The available objectives and constraints are listed in the following tables:

.. include:: ../includes/objtable.rst

.. include:: ../includes/constrtable.rst

This is extended to the implementation of optimization problems and :mod:`optimizers <matRad.optimization.optimizer>`. An optimization problem :class:`matRad_OptimizationProblem` combines the single objectives into an objective function and organizes the constraint structure to give a standard optimization problem to the optimizer. matRad implements optimizers as derived classes of :class:`matRad_Optimizer` and defaults to the `IPOPT <https://www.coin-or.org/Ipopt/>`_ package for large scale non-linear optimization which is included via a MEX file and interfaced in :class:`matRad_OptimizerIPOPT`. MATLAB's proprietary fmincon support is added in :class:`matRad_OptimizerFmincon`, other optimizers may be added as well. So far, only non-linear constrained optimization is supported by :class:`matRad_OptimizationProblem` and for optimizers.
Optimizers can be changed by setting ``pln.propOpt.optimizer``.
The :class:`matRad_OptimizationProblem` class also enables to implement advanced planning problems as subclasses, like direct aperture optimization as implemented in :class:`matRad_OptimizationProblemDAO`.

.. _optimization_quantities:

Optimization quantities
^^^^^^^^^^^^^^^^^^^^^^^

Each objective and constraint acts on an optimization quantity, selected by its ``quantity`` property. If it is empty, the default ``pln.propOpt.quantityOpt`` is used (or, if that is not set either, the default report quantity of the biological model). Quantities can be mixed within one plan, e.g. ``RBExDose`` objectives on the target together with an ``LETxDose`` objective on an organ at risk::

   cst{1,6}{2} = DoseObjectives.matRad_SquaredOverdosing(100, 5);
   cst{1,6}{2}.quantity = 'LETxDose';

The example ``examples/matRad_example23_optimizationQuantities.m`` compares a physical dose proton plan with a plan that adds such an ``LETxDose`` objective in an organ at risk, using dose and LET volume histograms.

Available quantities
~~~~~~~~~~~~~~~~~~~~

The quantities are handle classes in :mod:`matRad.optimization.quantities`, identified by their constant ``quantityName``:

.. list-table::
   :header-rows: 1
   :widths: 16 44 30 10

   * - ``quantityName``
     - Meaning
     - Computed from
     - :math:`p`
   * - ``physicalDose``
     - physical dose
     - ``dij.physicalDose``
     - 1
   * - ``RBExDose``
     - RBE-weighted dose, see below
     - ``effect`` or ``physicalDose``
     - 1
   * - ``effect``
     - effect of the linear-quadratic model, ``alphaDose + sqrtBetaDose.^2``
     - ``alphaDose``, ``sqrtBetaDose``
     - 1
   * - ``BED``
     - biologically effective dose, ``effect ./ ax`` in voxels with ``ax > 0``
     - ``effect``
     - 1
   * - ``alphaDose``
     - :math:`\alpha` times dose
     - ``dij.mAlphaDose``, else ``dij.ax`` and ``physicalDose``
     - 1
   * - ``sqrtBetaDose``
     - :math:`\sqrt{\beta}` times dose
     - ``dij.mSqrtBetaDose``, else ``dij.bx`` and ``physicalDose``
     - 0.5
   * - ``LETxDose``
     - LET times dose
     - ``dij.mLETDose``
     - 1
   * - ``LETd``
     - dose-averaged LET, ``LETxDose ./ physicalDose`` in voxels with dose and zero elsewhere
     - ``LETxDose``, ``physicalDose``
     - 0
   * - ``expectedDose``
     - expected physical dose over the scenario model
     - ``dij.physicalDoseExp``
     - 1
   * - ``doseVariance``
     - integral variance of the physical dose, one value per structure (a :class:`matRad_ScalarQuantity`)
     - ``dij.physicalDoseOmega``
     - 2

The last column is the fraction exponent :math:`p` of the quantity (see the next section). The quantities that are a dij matrix times the bixel weights (:class:`matRad_DijQuantity`) apply the weight scaling ``dij.scaleFactor`` of the direct aperture optimization, and with them all quantities composed from them.

``RBExDose`` chooses its computation from the dij:

- if the dij holds the dose influence of a linear-quadratic model (``dij.mAlphaDose`` and ``dij.mSqrtBetaDose``, i.e. it was computed with a variable RBE model), ``RBExDose`` is the photon dose with the same ``effect``, obtained by inverting the linear-quadratic model with the tissue parameters ``dij.ax`` / ``dij.bx``;
- otherwise, if the dij holds a finite constant RBE ``dij.RBE`` (a scalar or one value per voxel), it is ``dij.RBE .* physicalDose``;
- a dij with neither raises an error. There is no silent RBE of 1: use ``physicalDose`` for such a dij.

For a plan with a constant RBE model (``pln.bioModel`` is a :class:`matRad_ConstantRBE`), the setup of the optimization selects the constant RBE also if the dij holds linear-quadratic dose influence, and uses the default RBE of 1.1 if a dij of an older version has no ``dij.RBE``. Objectives with ``quantity = 'RBExDose'`` and objectives using the default quantity ``RBExDose`` always share the same computation. The former quantity name ``constantRBExDose`` is deprecated: it is still accepted wherever a quantity name is (``pln.propOpt.quantityOpt``, ``quantity``, ``matRad_BackProjection.defaultQuantity``), raises a deprecation warning and resolves to ``RBExDose`` with the constant RBE.

``effect`` and ``BED`` on a dij without ``dij.mAlphaDose`` / ``dij.mSqrtBetaDose`` are computed from the physical dose and the tissue parameters; ``dij.RBE`` is not applied to them.

The result cubes in ``resultGUI`` are computed by the same quantity classes: :func:`matRad_calcCubes` evaluates ``physicalDose``, ``LETxDose``, ``alphaDose``, ``sqrtBetaDose``, ``effect``, ``RBExDose`` and ``BED`` for the final weights (without ``dij.scaleFactor``) and applies the masks of ``resultGUI`` on top, i.e. the cubes ``LET``, ``RBE``, ``alpha``, ``beta`` and ``BED`` are zero in voxels without dose or below ``dij.doseWeightingThreshold``, and ``RBExDose`` is zero in voxels without dose or with ``bx = 0``, where the optimization quantity is ``effect ./ ax``. The ``BED`` cube of a dij without linear-quadratic dose influence is the BED of the RBE-weighted (or physical) dose with the tissue parameters, which differs from the optimization quantity ``BED`` for a constant RBE.

Automatic and literal prescriptions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The ``quantity`` property also decides how the dose parameters of the objective or constraint are understood. In both cases they refer to the whole treatment, while the optimization (and the result cubes in ``resultGUI``) refer to a single fraction:

- **Empty** ``quantity`` **(automatic):** the parameters are a dose prescription in Gy. They are first divided by ``pln.numOfFractions`` and then converted to the default quantity with the tissue parameters ``cst{i,5}.alphaX`` / ``betaX`` of the structure. With ``pln.propOpt.quantityOpt = 'effect'``, 60 Gy in 30 fractions become the effect :math:`\alpha_x \cdot 2 + \beta_x \cdot 2^2` of a 2 Gy fraction; for ``BED`` the dose per fraction :math:`d` becomes :math:`d \, (1 + d / (\alpha_x / \beta_x))`, and dose quantities keep it. This is the behavior of all plans that do not set ``quantity``.
- **Explicit** ``quantity`` **(literal):** the parameters are values of that quantity and are not converted, so a parameter of 6 with ``quantity = 'effect'`` is an effect of 6, also if ``effect`` is the default quantity. The value per fraction is obtained with the rule of the quantity, its constant property ``fractionExponent`` :math:`p`: the parameter is divided by ``pln.numOfFractions^p``.

The fraction exponent is 1 for quantities that add up over the fractions, 0.5 for ``sqrtBetaDose`` (so that the total effect ``alphaDose + sqrtBetaDose.^2`` stays consistent), 0 for the dose-averaged ``LETd``, which does not depend on the number of fractions, and 2 for ``doseVariance`` (the variance of a dose for errors that are the same in every fraction). A user-defined quantity that does not declare ``fractionExponent`` raises an error if it is used literally with more than one fraction. An objective with robustness ``'PROB'`` follows the rules of the quantity it requests (``physicalDose``), although it is evaluated on ``expectedDose``. In the example mentioned above, the ``LETxDose`` threshold is such a literal value for the whole treatment.

Quantity and parameters are resolved once, when the optimization is set up (``matRad_BackProjection.prepareCst``, called by :func:`matRad_initOptimization` and :func:`matRad_directApertureOptimization`), on an internal copy of the cst; the cst of the user is not changed. :class:`matRad_OptimizationProblem` evaluates the objectives and constraints of the cst it is given as they are, i.e., with parameters that are values of their quantity for a single fraction.

Probabilistic optimization
~~~~~~~~~~~~~~~~~~~~~~~~~~

Probabilistic optimization (robustness ``'PROB'``) is supported for the physical dose only. A PROB objective is evaluated on ``expectedDose``, and the integral variance of its structure divided by the number of voxels is added once per structure, with the penalty of the first PROB objective of that structure. PROB constraints act on the expected dose. Both quantities are accumulated over the setup and range error scenarios, so they exist once per CT scenario and are evaluated only on the nominal scenario of each CT scenario, also when other objectives use scenario based robustness such as ``'STOCH'``; with several CT scenarios (``pln.propOpt.scen4D``) a PROB objective sums over all of them. Alternatively, ``pln.propOpt.prob4D = 'all'`` (default ``'phase'``) accumulates expected dose and variance over the scenarios of all CT scenarios; they are then evaluated once, on the union of the contours of each structure over all CT scenarios. The expected dose influence and the covariance matrices (``dij.physicalDoseExp`` / ``dij.physicalDoseOmega``) are computed from the scenarios in ``pln.multScen`` by :func:`matRad_calculateProbabilisticQuantities` if they are not in the dij yet; note that each covariance matrix is a dense matrix of size number of bixels squared.

Subquantities and adding a quantity
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A quantity lists the names of all quantities it can be computed from in its constant property ``requiredSubquantities``. If the computation depends on the content of the dij, it overrides ``selectSubquantities(dij)`` to return the ones needed for that dij, as ``RBExDose`` (``effect`` or ``physicalDose``), ``alphaDose`` and ``sqrtBetaDose`` (``physicalDose`` only without their dij matrix) do. ``matRad_BackProjection.instantiateQuantities(cst, dij)`` creates one instance of every quantity used in the cst and of the subquantities they need for the dij; called without dij, it creates all possible subquantities. The instances are shared, so that e.g. ``effect`` is computed only once when both ``RBExDose`` and ``BED`` are optimized, and the physical dose only once for all quantities derived from it. Results are cached per scenario and recomputed only when the bixel weights change. Quantities that require each other in a cycle raise an error.

The quantity classes form a hierarchy: :class:`matRad_OptimizationQuantity` is the abstract top-level class with everything that does not depend on how a quantity is computed (name, subquantities, the rules for prescriptions and the registry of the available quantities). :class:`matRad_FluenceDependentQuantity` derives from it and adds the computation from the bixel weights and the dij (``computeQuantity``, ``projectGradient``, the result cache and ``prepareDij``). Its subclasses :class:`matRad_DistributionQuantity` (one value per voxel) and :class:`matRad_ScalarQuantity` (one value per structure) are the base classes of the concrete quantities.

A new voxel-wise quantity is a subclass of :class:`matRad_DijQuantity` if it is a dij matrix times the bixel weights (it only declares ``quantityName``, ``dijField``, ``requiredSubquantities = {}`` and ``fractionExponent``, see :class:`matRad_LETxDose`), or of :class:`matRad_DistributionQuantity` otherwise. The latter implements ``computeQuantity(dij, w, scen)`` and ``projectGradient(dij, fGrad, w, scen)``, which maps the gradient with respect to the quantity onto the gradient with respect to the bixel weights by the chain rule through its subquantities (``getSubResult`` evaluates a subquantity, ``scaleVoxelGradient`` scales a voxel gradient that may be a sparse matrix); ``prepareDij`` may add fields the quantity needs to the dij. :class:`matRad_LETd` is a compact example. Classes in the quantities folder or in a user folder are discovered automatically.

Correspondence with pyRadPlan
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The class hierarchy and the quantities are aligned with those of the Python sister project `pyRadPlan <https://github.com/e0404/pyRadPlan>`_:

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - matRad
     - pyRadPlan
   * - :class:`matRad_OptimizationQuantity` (class)
     - ``RTQuantity``
   * - :class:`matRad_FluenceDependentQuantity` (class)
     - ``FluenceDependentQuantity``
   * - ``physicalDose``
     - ``physical_dose``
   * - ``alphaDose``
     - ``alpha_dose``
   * - ``sqrtBetaDose``
     - ``sqrt_beta_dose``
   * - ``effect``
     - ``effect``
   * - ``RBExDose``
     - ``rbe_x_dose``
   * - ``LETxDose``
     - ``let_dose``
   * - ``LETd``
     - ``let``
   * - ``BED``
     - no counterpart yet
   * - empty ``quantity``
     - automatic dose prescription (pyRadPlan design name ``dose_auto``)
   * - robustness ``'PROB'`` with penalty :math:`p`
     - ``expected_quantity`` robustness on the objective plus a ``Variance`` objective with the same penalty

For ``'PROB'``, the integral variance of matRad divided by the number of voxels of the structure equals the mean voxel-wise variance. matRad implements it through the precomputed expected dose influence and the covariance (Omega) matrices instead of evaluating the scenarios.

The setup of the optimization problem (fractionation, scenario selection, quantities and initial weights) is done by :func:`matRad_initOptimization`, which :func:`matRad_fluenceOptimization` calls before running the optimizer.
The initial weights are scaled to the highest target prescription of a single quantity: the default quantity if a target has a prescription for it, otherwise the first of ``physicalDose``, ``RBExDose``, ``effect`` and ``BED`` with one. :func:`matRad_directApertureOptimization` uses the same default quantity ``pln.propOpt.quantityOpt`` for objectives and constraints without ``quantity``.

.. _robustness_operators:

Robustness operators
^^^^^^^^^^^^^^^^^^^^

The ``robustness`` property of a dose objective or constraint decides how the values of its optimization quantity in the scenarios of ``pln.multScen`` are combined. Each setting has a robustness operator, a handle class in :mod:`matRad.optimization.robustness` derived from :class:`matRad_RobustnessOperator` and identified by its constant ``shortName``. The operator lists the quantity values it reads for an objective (``getInputs``: quantity, scenario, voxels and the probability of the scenario), computes the robust value (``evaluate``, penalty included) and the derivative with respect to each of these values (``gradient``), and for constraints reduces them to the vector the constraint is evaluated on (``reduce``). :class:`matRad_OptimizationProblem` therefore contains no case distinction over the settings: ``getRobustTerms`` assembles the objectives or constraints of the cst into terms (one per function, one for all objectives of a composite operator) and ``getRobustnessOperator`` returns the operator of a setting, configured with the ``useMaxApprox`` and ``p`` of the problem.

.. list-table::
   :header-rows: 1
   :widths: 14 24 20 32 10

   * - ``robustness``
     - Class
     - pyRadPlan
     - Computes
     - Constraints
   * - ``'none'``
     - :class:`matRad_NoRobustness`
     - ``NoRobustness``
     - :math:`\sum_{ct} p\, f(d_{ct})` on the nominal scenario of each CT scenario used for optimization (without weights); constraints on the nominal scenario of the first of them
     - yes
   * - ``'STOCH'`` (``'expected_value'``)
     - :class:`matRad_ExpectedValueRobustness`
     - ``ExpectedValue``
     - :math:`\sum_s \pi_s\, p\, f(d_s)`, the expectation over the scenarios used for optimization with the scenario probabilities :math:`\pi_s`
     - no
   * - ``'PROB'``
     - :class:`matRad_ProbabilisticRobustness`
     - no counterpart
     - :math:`p\, f(E[d])` on the expected dose plus the integral variance of the structure divided by its number of voxels (see :ref:`above <optimization_quantities>`); constraints on the expected dose without variance
     - yes
   * - ``'EXPQ'`` (``'expected_quantity'``)
     - :class:`matRad_ExpectedQuantityRobustness`
     - ``ExpectedQuantity``
     - :math:`p\, f(\bar d)` on the scenario mean :math:`\bar d = \sum_s \pi_s d_s / \sum_s \pi_s` of the quantity, for any quantity and without a variance term
     - yes
   * - ``'VWWC'`` (``'voxel_worst_case'``)
     - :class:`matRad_VoxelWorstCaseRobustness`
     - ``VoxelWorstCase``
     - :math:`p\, f(\tilde d)` with the voxel-wise worst case :math:`\tilde d_i`: the minimum over the scenarios in targets, the maximum in all other structures
     - yes
   * - ``'VWWC_INV'`` (``'voxel_worst_case_inverted'``)
     - :class:`matRad_InvertedVoxelWorstCaseRobustness`
     - ``VoxelWorstCaseInverted``
     - as ``'VWWC'`` with the reductions swapped: maximum over the scenarios in targets, minimum in all other structures
     - yes
   * - ``'OWC'`` (``'objective_worst_case'``)
     - :class:`matRad_ObjectiveWorstCaseRobustness`
     - ``ObjectiveWorstCase``
     - :math:`\max_s\, p\, f(d_s)`, the (smooth) maximum of the objective over the scenarios
     - no
   * - ``'COWC'`` (``'composite_worst_case'``)
     - :class:`matRad_CompositeWorstCaseRobustness`
     - ``CompositeWorstCase``
     - :math:`\max_s \sum_j p_j\, f_j(d_s)`, the (smooth) maximum over the scenarios of the sum over all objectives with this setting
     - no

Here :math:`f` is the objective function, :math:`p` its penalty and :math:`d_s` the value of its quantity in scenario :math:`s`. The scenario probabilities of ``'STOCH'`` are used as they are, they are not normalized to sum to one (pyRadPlan normalizes them, so the objective differs by that constant). Constraints can only use the settings marked in the last column, which are also the ones listed in ``availableRobustness`` of :class:`DoseConstraints.matRad_DoseConstraint`; the others raise an error. The jacobian of a ``'VWWC'`` or ``'VWWC_INV'`` constraint is projected for each voxel with the scenario that is its worst case, and the structure of the jacobian covers the bixels influencing the voxels in these scenarios. Both voxel-wise worst case operators need the voxels of the scenarios to correspond to each other and therefore raise an error if the scenarios belong to different CT scenarios (4D optimization). Structures that are neither ``'TARGET'`` nor ``'OAR'`` (e.g. ``'EXTERNAL'``) are treated like organs at risk, with a warning.

The maximum of ``'OWC'`` and ``'COWC'`` is replaced by a smooth approximation, :func:`matRad_RobustnessOperator.smoothMax`, selected by the property ``useMaxApprox`` of the optimization problem: ``'logsumexp'`` (default), ``'pnorm'`` (with the exponent ``p`` of the problem, default 30) or ``'none'`` for the exact maximum. An unknown value warns and uses the exact maximum. The ``'pnorm'`` approximation uses the exact maximum if the maximum value is not positive, and ``'COWC'`` does so for both approximations as long as the summed objective of every scenario is not positive.

The robustness setting is stored with the matRad name. The pyRadPlan names in brackets are accepted on assignment (``matRad_RobustnessOperator.resolveName`` ignores the case if there is no exact match) and are converted, as long as the class of the objective or constraint lists the setting in ``availableRobustness``::

   cst{2,6}{1}.robustness = 'objective_worst_case';  % stored as 'OWC'

Adding a robustness operator
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A new operator is a subclass of :class:`matRad_RobustnessOperator` that defines the constant properties ``shortName``, ``aliases`` (a cell array, possibly empty) and ``scope`` (``'objective'`` if it acts on one function, ``'composite'`` for one term over all functions with this setting) and implements ``evaluate`` and ``gradient``. By default the inputs of the operator are the quantity of the function on all scenarios used for optimization, each on the contour of its CT scenario; operators that need other values override ``getInputs``. An operator that can be used for constraints also implements ``reduce`` and returns ``true`` from ``supportsConstraints``. The registry (``matRad_RobustnessOperator.getAvailableOperators``) searches the robustness folder, including its subfolders, and the user folders (``matRad_cfg.userfolders``), so a class in a user folder is found without further registration. To select the operator for a function, its ``shortName`` also has to be returned by the static method ``availableRobustness`` of the objective or constraint class (the dose objectives list all settings of the table above, the dose constraints the ones for constraints); a custom objective or constraint class can override it. :class:`matRad_ObjectiveWorstCaseRobustness` is a compact example of an operator for objectives and :class:`matRad_VoxelWorstCaseRobustness` one with a reduction for constraints.

Correspondence with pyRadPlan
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The operators follow the ``RobustnessOperator`` classes of `pyRadPlan <https://github.com/e0404/pyRadPlan>`_, as listed in the table above, with one difference that is not just naming:

matRad's ``'PROB'`` evaluates the objective on the expected dose and adds the integral variance computed from the covariance (Omega) matrices. pyRadPlan has no single operator for it; its closest counterpart is ``ExpectedQuantity`` (matRad's ``'EXPQ'``, which is not an alias of ``'PROB'``) together with a ``Variance`` objective, see the table in :ref:`optimization_quantities`.

DVH constraints and the adaptive logistic approximation
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The DVH constraint :class:`DoseConstraints.matRad_MinMaxDVH` constrains a DVH point :math:`V(d^{ref})` - the volume fraction of a structure receiving at least the reference dose :math:`d^{ref}` - to lie between :math:`V^{min}` and :math:`V^{max}`.

The constraint value itself is the *exact* DVH point, i.e. a count of voxels above the threshold,

.. math::

   c(\mathbf{d}) = \frac{1}{N} \sum_{i=1}^{N} H(d_i - d^{ref}),

where :math:`H` is the Heaviside step function and :math:`N` the number of voxels of the structure. Its exact derivative is a Dirac delta - zero for every voxel except those exactly at the threshold - and therefore provides no useful information to a gradient-based optimizer. For the Jacobian the Heaviside step is hence approximated by a logistic (sigmoid) function of steepness :math:`k`,

.. math::

   H(x) \approx \sigma(x) = \frac{1}{1 + e^{-2kx}}, \qquad
   \sigma'(x) = 2\,k\,\sigma(x)\,\bigl(1-\sigma(x)\bigr),

so that the per-voxel gradient becomes a smooth bump centered at the threshold. Only voxels whose dose lies close to :math:`d^{ref}` receive a meaningful gradient; voxels far away are "saturated" and contribute almost nothing.

Because the dose distribution within a structure changes during optimization, the steepness :math:`k` is re-derived in every iteration so that this sensitivity band keeps covering a useful set of voxels. Two (largely empirical) parameters control it:

``voxelScalingRatio`` (default ``1``)
   Sets the *width* of the sensitivity band. All voxels are sorted by the absolute distance of their dose from :math:`d^{ref}`, and the band half-width :math:`\Delta` (``deltaDoseMax`` in the code) is taken as the distance enclosing the closest ``voxelScalingRatio * N / 2`` voxels. With the default value this is the median distance, i.e. the closest half of all voxels. Reducing it narrows the band (sharper sigmoid, fewer contributing voxels), which can be useful for OARs where only few voxels violate the constraint.

``referenceScalingVal`` (default ``0.01``)
   Sets how *step-like* the sigmoid is at the edge of that band. The steepness is chosen so that at :math:`\pm\Delta` the sigmoid has reached within ``referenceScalingVal`` of its asymptote, i.e. :math:`\sigma(\Delta) = 1 - \texttt{referenceScalingVal}`, which gives

   .. math::

      k = \frac{\ln\!\left(1/\texttt{referenceScalingVal} - 1\right)}{2\,\Delta}.

   A smaller value makes the transition between "below" and "above" the reference dose crisper. It can make sense to reduce it as the optimization settles close to a constraint value.

In practice ``voxelScalingRatio = 1`` usually works well. Note that the constraint *value* uses the exact (Heaviside) DVH point while the *Jacobian* uses the smoothed surrogate - a deliberate choice that reports the true DVH point to the solver while still providing a smooth search direction.

Before Version 2.10.0
---------------------

The objectives and constraints are stored as a :ref:`dose objective struct <DoseParam>` within the :ref:`cst cell <cst>`. The objectives and constraints can be set including all necessary parameters via the :ref:`matRad GUI <run_gui>`. All functions involved in the optimization process are located in a subfolder called "optimization" within the matRad root folder. matRad relies on the `IPOPT <https://www.coin-or.org/Ipopt/>`_ package for large scale non-linear optimization which is included via a MEX file. IPOPT requires call back functions for objective function, gradient, constraint, and Jacobian evaluation. We use the wrapper functions ``matRad_objFuncWrapper.m``, ``matRad_gradFuncWrapper.m``, ``matRad_constFuncWrapper.m``, and ``matRad_jacobFuncWrapper.m`` to coordinate the evaluation of all defined objectives and constraints.

Optimization based on dose, effect, and RBE weighted dose
---------------------------------------------------------

All optimization functionalities work equally for optimization processes based on physical dose as well as biological effect `Wilkens & Oelfke (2006) <http://iopscience.iop.org/0031-9155/51/12/009>`_ and RBE-weighted dose according to `Krämer & Scholz (2006) <http://iopscience.iop.org/0031-9155/51/8/001>`_. The biological effect and the RBE-weighted dose are calculated with α and β base data that has been calculated according to the local effect model IV. α and β tables are available as part of the base data set `carbon_Generic <https://github.com/e0404/matRad/blob/master/matRad/basedata/carbon_Generic.mat>`_ which is provided with the matRad release.

Direct aperture optimization
----------------------------

For photons, the optimized fluence still has to be turned into deliverable multileaf collimator apertures, which can then be optimized themselves - as static fields, or along a rotating arc for VMAT.
See :ref:`Sequencing, direct aperture optimization and VMAT <sequencing_dao>`.
