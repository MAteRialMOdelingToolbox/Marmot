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
every call by an inner Newton iteration with a backtracking line search, because it enters the return map.

The material state is committed by every evaluation of the material. The element therefore restarts every trial of the
bubble iteration from the state at the beginning of the increment, and undoes a rejected trial before the next one.

Material
--------

``StabilizedPressureInterfaceMaterialHypoElastic`` provides the generalized stress from :math:`\tilde{\boldsymbol{\sigma}}`,
the volumetric residual and the tangent, which has purely geometric blocks for the pressure. It shares the two faces
and the kinematics of the layer with the :ref:`equilibrated interface material <equilibratedinterfacematerialhypoelastic>`.
Replacing the volumetric part is admissible only for a yield surface that is independent of the pressure, as the one
of von Mises. The bulk modulus :math:`K = E / (3(1 - 2\nu))` is fixed at construction.

Parameters
----------

The material properties are those of the :ref:`equilibrated interface material <equilibratedinterfacematerialhypoelastic>`.
The first (optional) element property is the thickness of the element.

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
