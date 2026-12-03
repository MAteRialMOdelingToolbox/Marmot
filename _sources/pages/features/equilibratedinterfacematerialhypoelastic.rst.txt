.. _equilibratedinterfacematerialhypoelastic:

Equilibrated interface material (hypoelastic bulk material)
===========================================================

Theory
------

``EquilibratedInterfaceMaterialHypoElastic`` turns **any registered hypoelastic bulk material** into the
constitutive law of a thin interface layer of thickness :math:`h`, like the
:ref:`interface material <interfacematerialhypoelastic>`. Instead of one material that sees the average of the two
interface sides, the layer is made of **two faces of thickness** :math:`h/2`, each with its own bulk material,
its own state variables and its own surface gradient :math:`\mathbf{A}^{+}` and :math:`\mathbf{A}^{-}`. The face
:math:`+` is the top face of the element and the face :math:`-` the bottom face.

Normal-gradient jump
^^^^^^^^^^^^^^^^^^^^

With the displacement jump :math:`\mathbf{w} = \mathbf{u}^{+} - \mathbf{u}^{-}`, the average surface gradient
:math:`\bar{\mathbf{A}} = \tfrac{1}{2}(\mathbf{A}^{+} + \mathbf{A}^{-})` and the connector
:math:`\mathbf{d}` from the face :math:`-` to the face :math:`+`, split into its normal part :math:`\ell` and its
tangential part :math:`\mathbf{d}_\tau`, the shared average of the normal gradient is

.. math::

   \bar{\mathbf{g}} = \frac{1}{\ell} \left( \mathbf{w} - \bar{\mathbf{A}}\, \mathbf{d}_\tau \right).

The two faces do **not** get the same normal gradient. The jump

.. math::

   \mathbf{z} = \mathbf{g}^{+} - \mathbf{g}^{-}, \qquad
   \mathbf{g}^{\pm} = \bar{\mathbf{g}} \pm \tfrac{1}{2}\mathbf{z},

is an internal variable. The deformation gradient increment of a face is
:math:`\mathbf{A}^{\pm} + \mathbf{g}^{\pm} \otimes \mathbf{n}`, and the strain increment passed to its bulk
material is the symmetric part of it. For a layer without a connector, i.e. coincident faces, the material uses
:math:`\ell = h` and :math:`\mathbf{d}_\tau = \mathbf{0}`.

Traction equilibrium
^^^^^^^^^^^^^^^^^^^^

At every stress update :math:`\mathbf{z}` is determined by a local Newton iteration that enforces the continuity of
the traction,

.. math::

   \mathbf{r}(\mathbf{z}) = \sig^{+}(\mathbf{z})\, \mathbf{n} - \sig^{-}(\mathbf{z})\, \mathbf{n} = \mathbf{0}.

Every trial evaluation restarts from the committed state of the two bulk materials, so the state is never
accumulated over the local iterations. The Jacobian is the average one-sided acoustic tensor
:math:`\langle \mathbf{Q} \rangle = \tfrac{1}{2}(\mathbf{n}\,\mathbb{C}^{+}\mathbf{n} + \mathbf{n}\,\mathbb{C}^{-}\mathbf{n})`.
It stays invertible where the acoustic tensor of a single face degenerates, for instance at yield, so only the
average is ever inverted. The iteration follows one policy, shared with the
:ref:`stabilized-pressure material <stabilizedpressureinterfacefiniteelement>` through the base class:

- It starts from :math:`\mathbf{z} = \mathbf{0}` in every increment. :math:`\mathbf{z}` is an increment, like
  :math:`\bar{\mathbf{g}}`; the :math:`\mathbf{z}` of the last increment has the wrong sign at a load reversal, and
  applied to a zero increment it would move faces that should not move.
- Each step is shortened by a backtracking line search, because a full step can cross a kink of the yield surface.
  Past such a kink the residual need not decrease along the Newton direction, although the iteration converges, so
  if no trial step reduces it the smallest trial step is taken.
- Once the residual is below the tolerance, one more Newton step takes it to round-off. Since every evaluation starts
  from zero, the solution would otherwise vary within the tolerance between evaluations at nearly the same
  deformation, and the global Newton iteration would see this variation as noise.
- If the residual has not reached the tolerance, the best iterate is accepted. Near perfect plasticity both faces
  sit on the yield surface, their tractions stop responding to :math:`\mathbf{z}`, and the nonlinear condition may
  have no solution. The condensed tangent imposes the linearized condition, and the global Newton iteration carries
  the remaining imbalance.

Generalized stress and condensed tangent
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The external generalized strain is :math:`\mathbf{x} = (\mathbf{w}, \mathbf{A}^{+}, \mathbf{A}^{-})` and the
generalized stress :math:`\mathbf{p} = (\mathbf{f}, \mathbf{S}^{+}, \mathbf{S}^{-})`, where :math:`\mathbf{f}` is
conjugate to the jump and :math:`\mathbf{S}^{\pm}` to the surface gradients,

.. math::

   \mathbf{f} = \frac{h}{2\ell}\left(\sig^{+}\mathbf{n} + \sig^{-}\mathbf{n}\right), \qquad
   \mathbf{S}^{\pm} = \frac{h}{2}\,\sig^{\pm} - \tfrac{1}{2}\,\mathbf{f} \otimes \mathbf{d}_\tau .

The generalized stress therefore determines the stress of each face,
:math:`\sig^{\pm} = (\mathbf{S}^{\pm} + \tfrac{1}{2}\,\mathbf{f} \otimes \mathbf{d}_\tau)/(h/2)`.

The internal variable :math:`\mathbf{z}` is condensed statically. The resulting tangent is a full :math:`3 \times 3`
block tangent over :math:`\mathbf{x}`,

.. math::

   \frac{\partial \mathbf{p}}{\partial \mathbf{x}} =
   \begin{pmatrix}
     \mathbf{Q}_{ww}   & \mathbf{Q}_{wA^+}   & \mathbf{Q}_{wA^-}   \\
     \mathbf{Q}_{A^+w} & \mathbf{Q}_{A^+A^+} & \mathbf{Q}_{A^+A^-} \\
     \mathbf{Q}_{A^-w} & \mathbf{Q}_{A^-A^+} & \mathbf{Q}_{A^-A^-}
   \end{pmatrix},

in general without major symmetry. The cross blocks between :math:`\mathbf{A}^{+}` and :math:`\mathbf{A}^{-}` do not
vanish, because the equilibrium constraint couples the two faces.

Properties
----------

The material is created with the **name of the bulk material** and the property array

.. code-block:: text

   [ E, nu, h, <remaining properties of the bulk material> ]

as the :ref:`interface material <interfacematerialhypoelastic>`. Both faces receive the same properties. The
thickness :math:`h` has to be positive.

Usage
-----

The material is created by the elements ``YIQUAD4`` and ``YILINE2`` from their section: the name of the section is the
name of the bulk material. For a von Mises layer of thickness :math:`h = 0.01`, with the properties of the
:ref:`von Mises model <vonMisesModel>` after :math:`h`:

.. code-block:: cpp

   //                                E    nu   h     fy   H_lin  dfy  delta
   const double properties[] = { 4e5, 0.3, 0.01, 5.0, 0.1,   0.0, 0.0 };

   std::unique_ptr< Marmot::Discretizations::Elements::Element > element(
     Marmot::Registry::ElementFactory::createElement( "YIQUAD4", 1 ) );
   element->assignProperty( Marmot::Discretizations::MaterialSection( "VONMISES", properties, 7 ) );
   element->assignNodeCoordinates( coordinates ); // the 4 nodes of the face -, then the 4 of the face +
   element->initializeYourself();

The faces may coincide, then the layer has the thickness :math:`h`, or be separated by the meshed thickness of the
layer.

State variables
---------------

Per quadrature point the material stores the state variables of the bulk materials of the faces :math:`+` and
:math:`-` (``materialStateVarsPlus``, ``materialStateVarsMinus``), the increment of the normal-gradient jump of the
last increment (``normalGradientJumpIncrement``, an output only), and the committed stress of each face (``stressPlus``,
``stressMinus``) in Voigt notation, from which the bulk material of the face continues in the next increment. The
material keeps the stresses of the faces in its own state, so that it does not depend on the generalized stress the
element stores.

A state variable of a bulk material is requested with the suffix of its face: ``kappaPlus`` is the hardening
variable ``kappa`` of the von Mises material of the face :math:`+`.

References
----------

- A. Stathas and M. Neuner, A coordinate-free variational continuum interface model for thin interphases:
  Ellipticity and convergence analysis, *International Journal of Engineering Science* 225 (2026) 104553,
  `doi:10.1016/j.ijengsci.2026.104553 <https://doi.org/10.1016/j.ijengsci.2026.104553>`_. The reduction of the thin
  layer to the interface, on which the material builds.

Implementation
--------------

.. doxygenclass:: Marmot::Materials::EquilibratedInterfaceMaterialHypoElastic
   :allow-dot-graphs:

The two faces, the kinematics of the layer, the trial evaluation of the faces and the blocks of the condensation are
shared with the :ref:`stabilized-pressure material <stabilizedpressureinterfacefiniteelement>` through the base class

.. doxygenclass:: Marmot::Materials::TwoFaceInterfaceMaterialHypoElastic
   :allow-dot-graphs:
