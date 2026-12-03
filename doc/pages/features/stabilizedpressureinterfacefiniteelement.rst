.. _stabilizedpressureinterfacefiniteelement:

Interface element with a mixed pressure (``YIQUAD4_STABP_MINI``)
================================================================

Why a mixed pressure
--------------------

With a vanishing hardening modulus a von Mises layer reaches the incompressible limit,
:math:`K / \mu_\mathrm{p} \sim 10^{7}`. A displacement formulation evaluates the pressure
:math:`p = K \operatorname{tr}\boldsymbol{\varepsilon}` from a trace that is driven to zero, and so multiplies the
discretisation error by :math:`K`. The result is an element-to-element checkerboard of the pressure while the
deviatoric stress is uniform.

Formulation
-----------

The pressure is an independent, :math:`C^0`-continuous field with one value per node of the midsurface, and the
equilibrium of the displacements uses

.. math::

   \tilde{\boldsymbol{\sigma}} = \operatorname{dev} \boldsymbol{\sigma}(\boldsymbol{\varepsilon}) - p_h \mathbf{I},
   \qquad p_h = \mathbf{N} \hat{\mathbf{p}} .

The volumetric law is enforced weakly,

.. math::

   R_u = \mathbf{N}_{\mathrm{jump}}^\mathsf{T} \mathbf{f} + \mathbf{B}_{+}^\mathsf{T} \mathbf{S}^{+}
     + \mathbf{B}_{-}^\mathsf{T} \mathbf{S}^{-}, \qquad
   R_p = h \, \mathbf{N}^{T} r_p ,

with :math:`r_p = \langle \operatorname{tr}\Delta\boldsymbol{\varepsilon} \rangle + \Delta p / K`. The unknowns of the
element are the 24 displacements and the 4 pressures.

The displacement of the midsurface is enriched with the bubble :math:`b = (1 - \xi^{2})(1 - \eta^{2})` and a vector
amplitude :math:`\boldsymbol{\beta}`, as in the MINI element. The bubble stabilizes the equal-order pairing of the
displacement and the pressure. The amplitude enters the surface gradient of both faces equally, and it is condensed at
every call by an inner Newton iteration with a backtracking line search, because it enters the return map. Like the
normal-gradient jump of the material, :math:`\boldsymbol{\beta}` is the increment in the current increment, and the
iteration starts from :math:`\boldsymbol{\beta} = \mathbf{0}`. It stops when no trial step reduces the residual of
the bubble. Once the residual is below the tolerance, one more Newton step takes it to round-off, as in the material,
and the condensation keeps the remaining residual consistent with the tangent.

The material state is committed by every evaluation of the material. The element therefore restarts every trial of the
bubble iteration from the state at the beginning of the increment, and undoes a rejected trial before the next one.

Material
--------

``StabilizedPressureInterfaceMaterialHypoElastic`` provides the generalized stress from :math:`\tilde{\boldsymbol{\sigma}}`,
the volumetric residual and the tangent, which has purely geometric blocks for the pressure. It shares the two faces,
the kinematics of the layer and the local solve with the
:ref:`equilibrated interface material <equilibratedinterfacematerialhypoelastic>`; its local solve brings the
deviators of the face stresses into equilibrium, because the term :math:`-p\,\mathbf{I}` cancels in the traction
mismatch. The element hands it the interpolated pressure :math:`p_h` and its increment; the material keeps no pressure
of its own.
Replacing the volumetric part is admissible only for a yield surface that is independent of the pressure, as the one
of von Mises. The bulk modulus :math:`K = E / (3(1 - 2\nu))` is fixed at construction.

Parameters
----------

The material properties are those of the :ref:`equilibrated interface material <equilibratedinterfacematerialhypoelastic>`.
The first (optional) element property is the thickness of the element.

State variables
---------------

Per quadrature point the element stores the generalized stress (``generalizedForce``, ``surfaceStressPlus``,
``surfaceStressMinus``) and the volumetric residual (``volumetricResidual``) of the last increment, and the increment
of the amplitude of the bubble in the last increment (``bubbleAmplitudeIncrement``), a quantity of the element that is
the same at every quadrature point. All of them are outputs. The state variables of the material follow, as for the
:ref:`equilibrated interface material <equilibratedinterfacematerialhypoelastic>`. The pressure is a nodal field and
is not stored at the quadrature points.

Usage
-----

As for ``YIQUAD4``, see :ref:`equilibratedinterfacematerialhypoelastic`, with the element name ``YIQUAD4_STABP_MINI``.
The midsurface has no nodes of its own. The pressure is interpolated with the shape functions of one face, which are
those of the midsurface, so the nodes of the face :math:`-` (bottom) carry the field ``interfacePressure`` in
addition to the displacement:

.. code-block:: cpp

   //                                E    nu   h     fy   H_lin  dfy  delta
   const double properties[] = { 4e5, 0.3, 0.01, 5.0, 0.1,   0.0, 0.0 };

   std::unique_ptr< Marmot::Discretizations::Elements::Element > element(
     Marmot::Registry::ElementFactory::createElement( "YIQUAD4_STABP_MINI", 1 ) );
   element->assignProperty( Marmot::Discretizations::MaterialSection( "VONMISES", properties, 7 ) );
   element->assignNodeCoordinates( coordinates ); // the 4 nodes of the face -, then the 4 of the face +
   element->initializeYourself();
   // 28 degrees of freedom: the 24 displacements, then the 4 pressures of the nodes of the face -

References
----------

- D. N. Arnold, F. Brezzi and M. Fortin, A stable finite element for the Stokes equations, *Calcolo* 21 (1984)
  337-344, `doi:10.1007/BF02576171 <https://doi.org/10.1007/BF02576171>`_. The bubble enrichment of the MINI element.
- A. Stathas and M. Neuner, *International Journal of Engineering Science* 225 (2026) 104553,
  `doi:10.1016/j.ijengsci.2026.104553 <https://doi.org/10.1016/j.ijengsci.2026.104553>`_. The interface model.

Implementation
--------------

.. doxygenstruct:: Marmot::Discretizations::Elements::StabilizedPressureFormulation
   :members:

.. doxygenclass:: Marmot::Materials::StabilizedPressureInterfaceMaterialHypoElastic
   :allow-dot-graphs:
