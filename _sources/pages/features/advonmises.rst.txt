Von Mises model (Automatic Differentiation)
===========================================

An automatic differentiation implementation of classical J2 plasticity with isotropic hardening.

.. list-table::
   :header-rows: 1
   :align: left

   * - **Index**
     - **Model Parameter**
     - **Description**
   * - 0
     - :math:`E`
     - Young’s modulus
   * - 1
     - :math:`\nu`
     - Poisson’s ratio
   * - 2
     - :math:`f_\mathrm{y}^{0}`
     - Initial yield stress
   * - 3
     - :math:`H_\mathrm{iso,lin}`
     - First hardening parameter [#f1]_
   * - 4
     - :math:`\Delta f_\mathrm{y}^{0,\infty}`
     - Second hardening parameter [#f1]_
   * - 5
     - :math:`\delta`
     - Third hardening parameter [#f1]_

.. list-table::
   :header-rows: 1
   :align: left

   * - **State Variable**
     - **Name**
     - **Description**
   * - :math:`\kappa`
     - ``kappa``
     - Hardening variable [#f1]_

.. [#f1] see :ref:`vonMisesModel_hardening`.

Theory
------

See :ref:`vonMisesModel`.

Implementation
--------------

Implementation follows the :ref:`vonMisesModel`, however, automatic differentiation is used to compute the consistent algorithmic tangent operator.
The yield stress is floored at zero for softening laws, and the elastic energy density and the dissipation are the
closed forms of the :ref:`vonMisesModel`, :math:`\psi = \frac{1}{2}\,\boldsymbol{\sigma} : \mathbb{C}^{-1} : \boldsymbol{\sigma}` and
:math:`\Delta D = f_\mathrm{y}(\kappa^{n+1})\,\Delta\kappa`.

The return mapping uses the same Newton iteration and the same stopping rule, relative to the trial stress
(:math:`|g| \leq 10^{-12}\,\|\boldsymbol{s}^\mathrm{trial}\|`).

.. doxygenclass:: Marmot::Materials::ADVonMises
   :allow-dot-graphs:
