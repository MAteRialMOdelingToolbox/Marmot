Meshfree Particles
==================

Overview
--------

In the reproducing kernel particle method (RKPM), a *particle* is the integration entity: it represents a piece of the
body, carries the material state, and evaluates the weak form on its piece. Its shape functions are those of a
reproducing kernel approximation built on the *kernel functions* of the nodes (see :doc:`meshfreeapproximation`).
Unlike a finite element, a particle has no fixed nodes: the host framework (e.g., EdelweissMeshfree) determines the
kernel functions whose support covers the particle and hands them over; their number, and hence the size of the
particle's residual vector and stiffness matrix, may change from increment to increment.

``MarmotMeshfreeCore`` provides the physics-independent part of the particles:

- :cpp:class:`Marmot::Discretizations::Meshfree::Particle`, the abstract interface called by the host framework;
- :cpp:class:`Marmot::Discretizations::Meshfree::ParticleDomain`, the geometry of a cell-shaped particle (quadrilateral or hexahedron)
  with its smoothing domain and its subdivision;
- :cpp:class:`Marmot::Discretizations::Meshfree::GenericParticle`, the base of the point particles, including the variationally
  consistent integration (VCI);
- :cpp:class:`Marmot::Discretizations::Meshfree::GenericSDIParticle`, the base of the particles with subdomain integration (SDI);
- :cpp:class:`Marmot::Registry::ParticleFactory`, the registry by which particles are created by name.

The concrete particles of a formulation live in the ``particles/`` module category, see :doc:`displacementparticle`
and :doc:`gradientenhancedfinitestrainparticle`; the overall architecture is described in :doc:`meshfree`.

Throughout, :math:`\boldsymbol{X}` denotes the undeformed configuration and :math:`\boldsymbol{Y}` the *reference
intermediate configuration*, i.e., the configuration of the last accepted (converged) increment. All particles work
in this updated Lagrangian setting: shape function gradients are taken with respect to :math:`\boldsymbol{Y}`, and at
the end of every increment the particle is moved to the new configuration.

The particle interface
----------------------

The following methods of :cpp:class:`Marmot::Discretizations::Meshfree::Particle` are called by the host framework, in this
order:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Method
     - Purpose
   * - ``Marmot::Registry::ParticleFactory::createParticle``
     - create the particle by name from its vertex coordinates (the center for point particles), its volume (point
       particles; zero for cell-shaped particles, whose volume follows from the vertices), the material and the
       meshfree approximation
   * - ``getPropertyNames``, ``setProperties``, ``setProperty``
     - particle properties, e.g., ``VCI order`` and the Newmark parameters ``newmark-beta beta``,
       ``newmark-beta gamma``; ``setProperties`` expects the values in the order of ``getPropertyNames``
   * - ``getNumberOfRequiredStateVars``, ``assignStateVars``, ``initializeYourself``
     - the host owns the state variable block; the particle maps its states into it
   * - ``assignMeshfreeKernelFunctions``
     - assign the nodes (kernel functions) and evaluate the trial functions :math:`N_A`, their (possibly smoothed)
       gradients :math:`\partial N_A/\partial Y_i` and the test functions :math:`T_A` (initially :math:`T_A = N_A`)
       with them, by ``updateShapeFunctions``
   * - ``updateShapeFunctions``
     - evaluate the same shape functions anew where the particle is now, with the kernel functions it holds: for a
       particle whose kernel functions did not change since the last assignment
   * - ``vci_...``
     - optional: local contributions to the VCI correction of the test function gradients (see below)
   * - ``computePhysicsKernels``
     - internal force vector and its derivative with respect to the dof increment :math:`\Delta\boldsymbol{q}` since
       the last accepted state
   * - ``computeBodyLoad``, ``computeDistributedLoad``
     - external loads and their derivatives; the load type is an integer from ``getSupportedBodyLoadTypes`` /
       ``getSupportedDistributedLoadTypes`` (maps from the upper-case name, e.g., ``PRESSURE``, ``CWFCORRECTION``)
   * - ``acceptStateAndPosition``
     - after convergence: accept the state and move the particle (position, volume, geometry, VCI basis) to the new
       reference intermediate configuration
   * - ``getStateView``
     - a view (pointer and size) on a named state for output
   * - geometry queries
     - ``getParticleShape`` (Ensight Gold name, e.g., ``point``, ``quad4``, ``hexa8``), ``getNumberOfVertices``,
       ``getVertexCoordinates``, ``getVisualizationVertexCoordinates``, ``getCenterCoordinates``,
       ``getFaceCoordinates``, ``getEvaluationCoordinates`` and ``getNumberOfEvaluationPoints`` (the points at which
       the shape functions are evaluated, e.g., for checking the coverage by kernel supports),
       ``getInterpolationVector``
   * - ``getInterpolationVectorLinearizedAboutCenter``
     - the shape functions linearized about the center, :math:`G_B`: the particle's own interpolation at its own points
       (its center, a vertex, a face center), for every field; ``getInterpolationVector`` gives the exact shape
       functions at an arbitrary location (see below)

**Assigning the kernel functions, or only updating the shape functions.** The shape functions of a particle belong to
its configuration :math:`\boldsymbol{Y}`, and ``acceptStateAndPosition`` moves the particle, so in every increment its
shape functions have to be evaluated anew. Which kernel functions cover the particle, however, changes only now and
then: most increments find the same ones as before. A host that has found the same kernel functions calls
``updateShapeFunctions``; a host that has found others calls ``assignMeshfreeKernelFunctions``, which stores them and
then calls ``updateShapeFunctions``. The two give the same shape functions to the last bit, because the evaluation is
one method: the bases of the particles (``GenericParticle``, ``GenericSDIParticle``,
``GradientEnhancedFiniteStrainParticle``) define ``assignMeshfreeKernelFunctions`` as ``final``, and a particle that
evaluates its shape functions differently, e.g., with the smoothed gradients of SQCNI, overrides
``updateShapeFunctions``. Only an assignment changes the nodes of the particle, and with them the layout of its
residual and stiffness.

For explicit dynamics, ``updatePhysicsExplicit``, ``computePhysicsKernelsExplicit``, ``computeBodyLoadExplicit`` and
``computeDistributedLoadExplicit`` are provided, together with ``computeLumpedInertia`` (the coefficients of the second
time derivatives), ``computeLumpedDamping`` (those of the first: the nonlocal viscosity of a gradient-enhanced field,
which integrates a first-order field on its own and damps a second-order one) and ``computeLumpedMomentum``.
The lumped damping defaults to no damping; ``updatePhysicsExplicit``, ``computePhysicsKernelsExplicit``, the explicit
loads, the lumped inertia and the momentum throw unless a particle overrides them, so that a force, a load or a mass is
never left out silently: a particle without the explicit path is refused by an explicit host, instead of being
integrated with its mass and without its force. All registered particles of the displacement and of the
gradient-enhanced family have the explicit path, but the SDI particles (``Displacement*xSDI/...``). EdelweissMeshfree
loads the particles of an explicit analysis through ``computeBodyLoad`` and ``computeDistributedLoad`` and discards
their tangent; it does not call the explicit loads. A particle gives no critical time step: the critical time step of a
particle discretization is a property of the assembled system (see
:doc:`gradientenhancedfinitestrainparticle`). What the host needs from a particle to bound it is its stiffness,
which the particle describes (``describeStiffness``, see below); the bound is a visitor of that
description, ``addBoundOfAbsoluteStiffnessTimes``. A particle that does not describe its stiffness throws. The order in
which a host calls the explicit methods, and what each may change, is in :ref:`explicit-life-cycle-of-a-particle`.

**Dof layout.** Since the number of nodes of a particle is not fixed, no field-blocked layout (no
``dofIndicesPermutationPattern``) is used: the residual and the stiffness matrix are stored node-wise, in the order in
which the kernel functions were assigned, e.g., ``[node_1_displacement, node_1_temperature, node_2_displacement, ...]``,
with ``getNBaseDof()`` dofs per node and the fields listed by ``getFields()``. The stiffness matrix is column-major.
Contributions are accumulated (``+=``) into the arrays passed by the host.

**Loads.** ``BODYFORCE`` is a dead load per unit undeformed volume, :math:`P_{Ai} \mathrel{-}= T_A\,b_i\,V_0`
(summed over the subdomains of the subdomain-integration particles), with the host's sign convention for external
loads, which is that of the cells. Distributed loads (``PRESSURE`` and, where available, ``CWFCORRECTION``) act on a
face of a cell-shaped particle; point particles have no faces, advertise no distributed loads and reject them.

**State views.** Particles with a single material point forward ``getStateView`` to it. Cell-shaped particles
additionally provide ``vertex displacements`` and ``smoothing vertex displacements`` (``nDim * nVertices`` values
each, the displacements of the vertices of the deformed geometry and of the smoothing domain with respect to the
undeformed geometry), and the subdomain-integration particles forward all other names to the material point of
subdomain ``qp``.

.. _explicit-life-cycle-of-a-particle:

The explicit life cycle of a particle
-------------------------------------

An explicit host (in EdelweissMeshfree, the explicit dynamic solver ``NED`` of EdelweissFE with the particles'
discrete system) advances the particles by one increment :math:`[t_n, t_{n+1}]` with the following calls, particle
by particle, in this order. Calls 1 to 3 advance the particle to :math:`t_{n+1}`, with the kernel functions of
:math:`t_n`; calls 4 to 7 evaluate it there, on the kernel functions it reaches.

#. ``updatePhysicsExplicit(dQ, timeNew, dT)``, with :math:`\Delta\boldsymbol{Q} = \boldsymbol{V}_{n+1/2}\,\Delta t`
   of the nodes. The host has restored the working copy of the state to the accepted one before (the state contract
   of :cpp:class:`Marmot::Discretizations::Meshfree::Particle`). It changes the state: the kinematics, the material
   state, the response the material point keeps, and the rates (velocity, acceleration, the rate of a nonlocal field).
   **A zero-length increment** (``dT == 0``, the zero increment at the start of a step) **leaves the rates alone**:
   they cannot be formed from it, and the motion of the step starts from them.
#. ``acceptStateAndPosition()``: the state becomes the accepted one, and the particle moves to the new configuration
   :math:`\boldsymbol{Y}` (position, volume, geometry), which is the reference of the next increment: there, the
   increment is the identity, :math:`\partial\boldsymbol{x}/\partial\boldsymbol{Y} = \boldsymbol{I}`.
#. ``acceptStateAndPosition()`` again, before the host searches the new kernel functions, and once more when a run
   is resumed. **An accept must be idempotent**: a second accept without an increment in between changes nothing.
   A particle whose material point does not reset its increment when it accepts resets it itself, as
   ``GradientEnhancedFiniteStrainParticle::acceptStateAndPosition`` does with ``prepareYourself``.
#. ``assignMeshfreeKernelFunctions``, for a particle whose kernel functions changed, ``updateShapeFunctions`` for every
   other particle: the shape functions and gradients of the new configuration.
#. ``computePhysicsKernelsExplicit(fInt)`` and ``computeLumpedMomentum(p)``: the internal force of the state of call
   1, in total form, and the momentum, both on the new kernel functions. They read the state and the response the
   material point keeps, and change neither.
#. ``computeLumpedInertia(m)``: the coefficients of the second time derivatives, a mass on the displacement field.
#. ``computeLumpedDamping(c)``: the coefficients of the first time derivatives.

``describeStiffness``, through which the host bounds the critical time step (not every increment), is not part of this
order: wherever it is called, it leaves the particle as it was found. What it describes is the stiffness of the
configuration of the last accept with the working copy of the state, which is the stiffness of an accepted state after
call 2 or 3, where ``NED`` asks for it; between calls 1 and 2 the working copy holds the advanced state.

**The tangent is required in an explicit analysis.** The particles call the material with its tangent
(``computeStress``), never ``computeStressExplicit``: the stiffness a particle describes, and with it the bound of the
critical time step, and the stabilization of an NSNI or V-NSNI particle are formed from the tangent. A material whose
tangent is inconsistent gives a bound of the critical time step that is too large, with no message.

A particle without the explicit path refuses calls 1 and 5 (the defaults throw), so the host stops at the first
increment instead of integrating a mass without a force.

A host may **deactivate** a particle at an accepted state (``deactivate()``), e.g. once its material is fully damaged:
it takes the same calls, keeps its mass, translates with its center and stays in the averaging of its nonlocal fields,
but computes no stress and describes no stiffness of its motion; see :doc:`particledeactivation`.

The tangent through the interpolated increment
----------------------------------------------

A particle with one material point sees the increments :math:`\Delta\boldsymbol{Q}_B` of its nodes only through the
increment it interpolates at its evaluation point: its value, its gradient and, for an NSNI particle, its second
gradient,

.. math::

   \Delta\boldsymbol{q} = \sum_B N_B\,\Delta\boldsymbol{Q}_B, \qquad
   \frac{\partial \Delta\boldsymbol{q}}{\partial Y_l} = \sum_B \frac{\partial N_B}{\partial Y_l}\,\Delta\boldsymbol{Q}_B,
   \qquad
   \frac{\partial^2 \Delta\boldsymbol{q}}{\partial Y_l \partial Y_m} = \sum_B \frac{\partial^2 N_B}{\partial Y_l
   \partial Y_m}\,\Delta\boldsymbol{Q}_B .

By the chain rule, the block of the tangent that couples the force :math:`\boldsymbol{f}_A` of node :math:`A` with node
:math:`B` is

.. math::

   \boldsymbol{K}_{AB} = \frac{\partial \boldsymbol{f}_A}{\partial \Delta\boldsymbol{q}}\,N_B
   + \sum_l \frac{\partial \boldsymbol{f}_A}{\partial (\partial \Delta\boldsymbol{q}/\partial Y_l)}\,
   \frac{\partial N_B}{\partial Y_l}
   + \sum_{l,m} \frac{\partial \boldsymbol{f}_A}{\partial (\partial^2 \Delta\boldsymbol{q}/\partial Y_l\partial Y_m)}\,
   \frac{\partial^2 N_B}{\partial Y_l\partial Y_m} .

The three derivatives belong to node :math:`A` alone (its test function and the state of the material point). The
particles compute them once per node (:cpp:struct:`Marmot::Discretizations::Meshfree::StiffnessOfNode`, in
``addStiffnessOfNode`` of :cpp:class:`Marmot::Discretizations::Meshfree::DisplacementParticle` and
:cpp:class:`Marmot::Discretizations::Meshfree::GradientEnhancedFiniteStrainParticle`, which
:cpp:class:`Marmot::Discretizations::Meshfree::ParticleSQCNIxNSNI` extends by the stabilization), and every block of the
node's rows follows from the shape functions of the other node (``addRowsOfNode``). The tangent of
``computePhysicsKernels`` is assembled this way, from the stiffness of each node and its inertia.

**The stiffness, described to a visitor.** The force of a node is the virtual work of the particle for the test function
of the node, so it is linear in the value, the gradient and the second gradient of the test function, just as the
interpolated increment is linear in those of the trial functions. With the components :math:`T_A^\alpha` and
:math:`N_B^\beta` of both, the nodes can be separated from the particle altogether:

.. math::

   \boldsymbol{K}_{AB} = \sum_{\alpha,\beta} T_A^\alpha\,\boldsymbol{D}^{\alpha\beta}\,N_B^\beta .

The matrix :math:`\boldsymbol{D}` belongs to the particle and is the same for all its nodes. In this form a particle
describes its stiffness, the tangent of a zero increment without the inertia (see above for the state it is of):
``describeStiffness`` hands a :cpp:class:`Marmot::Discretizations::Meshfree::StiffnessVisitor` the components of the test
and trial functions and the matrix :math:`\boldsymbol{D}`, whose rows are the stiffness (``addStiffnessOfNode``) of the
test functions with a single component of one. It evaluates the material point at a zero increment and puts back what that
evaluation changes, the state variables it was assigned and the response and the tangents the material point keeps
(:cpp:class:`Marmot::Discretizations::Meshfree::SavedMaterialPoint`), also if the evaluation or the visitor throws: the
particle is left as it was found. The density the material point keeps is taken once, when it is initialized. The
particle knows nothing of what the visitor does with its stiffness. The derivatives with respect to the
second gradient belong to the stabilization alone, and the particle tells the visitor beforehand what they are in which
rows of a node. For V-NSNI, the displacement rows are a damping over the time increment, :math:`\boldsymbol{C}/\Delta t`.
The rows of the nonlocal fields, and all rows of NSNI, are a stiffness. See :doc:`naturallystabilizednodalintegration`.

**The bound of the absolute stiffness.** An explicit host bounds the critical time step of the particles by the
Collatz-Wielandt bound of the mass-scaled stiffness, which needs the row sums :math:`|\boldsymbol{K}|\,\boldsymbol{w}`
only. The stiffness of a particle with :math:`n` nodes has :math:`n^2` blocks; they are linear in the shape
functions of the other node, so the sum over that node is taken from a few weighted moments of the shape functions,
computed once per particle, at a cost of :math:`O(n)`: a visitor of the stiffness,
:cpp:class:`Marmot::Discretizations::Meshfree::AbsoluteStiffnessBound`, which the host applies to a particle with
``addBoundOfAbsoluteStiffnessTimes``. It lives with the host's other visitor,
:cpp:class:`Marmot::Discretizations::Meshfree::StiffnessAssembler` (``assembleStiffness``, the stiffness itself, e.g. to
check the bound against), in ``MarmotParticleStiffnessVisitors.h``, which the particles do not include; both are compiled
in Marmot. For row :math:`i` of node :math:`A` and column component :math:`k`, with the
weights :math:`w_B` of component :math:`k` of the nodes, the value factor :math:`a`, the gradient factors
:math:`\boldsymbol{b}` and :math:`\boldsymbol{g}_B = \partial N_B/\partial\boldsymbol{Y}`:

.. math::

   \sum_B |K_{Ai,Bk}|\,w_B \le |a| \sum_B w_B |N_B|
   + \sqrt{\sum_B w_B \|\boldsymbol{g}_B\| \;\; \boldsymbol{b}^T \Big( \sum_B \frac{w_B}{\|\boldsymbol{g}_B\|}
   \boldsymbol{g}_B \boldsymbol{g}_B^T \Big) \boldsymbol{b}}
   + \ldots ,

and the same for the second gradients. The terms of the value and of the gradient bound the stiffness. The term of the
second gradient belongs to the stabilization; if that is a damping (:doc:`naturallystabilizednodalintegration`), its
bound, :math:`|\boldsymbol{C}|\,\boldsymbol{w}`, is returned apart from the one of the stiffness, because the two enter
the stability limit of an explicit scheme with different powers of the time increment. The value term is exact; the
gradient term is the Cauchy-Schwarz inequality over the nodes, which keeps the directions of the gradients: it is exact
for parallel gradients and
:math:`2/\sqrt{3}` of the exact sum for gradients spread evenly in 3D (:math:`\pi/(2\sqrt{2})` in 2D). The terms are
added by the triangle inequality, so the bounds never lie below the exact values, for symmetric and unsymmetric
stiffnesses alike. The factors of node :math:`A` are linear in its test function, :math:`b_\beta = \sum_\alpha T_A^\alpha
D^{\alpha\beta}_{ik}`, so with the weighted moment :math:`\boldsymbol{M}` of the gradients the square under the root is a
quadratic form,

.. math::

   \boldsymbol{b}^T\boldsymbol{M}\,\boldsymbol{b} = \boldsymbol{T}_A^T\,\big(\boldsymbol{D}_{ik}\,\boldsymbol{M}\,
   \boldsymbol{D}_{ik}^T\big)\,\boldsymbol{T}_A ,

whose matrix is computed once per particle; per node there is a root to take. A stiffness that is not a number gives a
bound that is not a number, for the host to notice.

The particle domain
-------------------

A cell-shaped particle is described by a :cpp:class:`Marmot::Discretizations::Meshfree::ParticleDomain`: a 4-node quadrilateral or an
8-node hexahedron (a ``Marmot::Discretizations::Meshfree::LagrangeCell``, see :doc:`meshfreecells`), with faces numbered from 1 in the Abaqus
convention. It is kept in three versions:

- the **undeformed geometry**, with vertices :math:`\boldsymbol{X}_v` and centroid :math:`\boldsymbol{X}_c`, which
  also gives the undeformed volume;
- the **deformed geometry**, the particle in the reference intermediate configuration, used for the particle
  position, and the face centers and boundary surface vectors :math:`\boldsymbol{N}\,dA_Y` of distributed loads;
- the **smoothing domain** :math:`\Omega_s`, over whose boundary the smoothed shape function gradients are
  integrated.

Both deformed versions are rebuilt from the undeformed geometry by a homogeneous deformation about the centroid plus
the center displacement :math:`\boldsymbol{u}_c`,

.. math::

   \boldsymbol{x}_v = \boldsymbol{X}_c + \boldsymbol{F}\,(\boldsymbol{X}_v - \boldsymbol{X}_c) + \boldsymbol{u}_c ,

with the total deformation gradient :math:`\boldsymbol{F}` of the particle for the deformed geometry, and a tensor
:math:`\boldsymbol{F}_s` chosen by the ``SmoothingDomainUpdateType`` for the smoothing domain:

.. list-table::
   :header-rows: 1
   :widths: 30 30 40

   * - ``SmoothingDomainUpdateType``
     - :math:`\boldsymbol{F}_s`
     - name tag
   * - ``DeformationGradient``
     - :math:`\boldsymbol{F}`
     - ``SQCNI``
   * - ``None``
     - :math:`\boldsymbol{I}` (translated only)
     - ``SNNI``
   * - ``RotationOnly``
     - :math:`\boldsymbol{R}` of :math:`\boldsymbol{F} = \boldsymbol{R}\boldsymbol{U}` (from an SVD)
     - ``SQCNI_R``, ``R-SNNI``
   * - ``RotationAndPrincipalStretch``
     - :math:`\boldsymbol{R}\,\mathrm{diag}(\boldsymbol{R}^T\boldsymbol{F})`, i.e., the rotation and the diagonal
       entries of :math:`\boldsymbol{U}` in the global basis
     - ``SQCNI_RU``, ``RS-SNNI``

**The points of a particle.** The particle moves as a whole: its center by :math:`\sum_B N_B\,\Delta\boldsymbol{Q}_B`
and its geometry with the deformation gradient increment
:math:`\Delta\boldsymbol{F} = \boldsymbol{I} + \sum_B \Delta\boldsymbol{Q}_B \otimes \partial N_B/\partial\boldsymbol{Y}`
about the center, with the shape functions at the center and the (smoothed) gradients that drive its kinematics. A
point :math:`\boldsymbol{Y}` of the geometry -- a vertex, a face center -- therefore moves by
:math:`\sum_B G_B\,\Delta\boldsymbol{Q}_B` with

.. math::

   G_B = N_B(\boldsymbol{Y}_c) + \frac{\partial N_B}{\partial \boldsymbol{Y}} \cdot (\boldsymbol{Y} - \boldsymbol{Y}_c) ,

which ``getInterpolationVectorLinearizedAboutCenter`` returns: the shape functions linearized about the center. A
particle knows every field it carries only by its value and its gradient at its center, so this is its own
interpolation at its own points for every field: for the displacement, the motion of the point; for a nonlocal field
or a temperature, the value the particle carries there. It sums to one, and it is not the vector of the shape functions
at the point, ``getInterpolationVector``, except at the center: that one is exact at an arbitrary location, and for a
nodal field that is not linear the two differ by a large fraction at a vertex. A constraint that measures a field at a
point of the particle and distributes its force there with :math:`G_B` has the symmetric penalty stiffness
:math:`k\,\boldsymbol{G}\boldsymbol{G}^\mathsf{T}` and is conservative. With the shape functions at the point for the
force, while the point moves with :math:`G_B`, the stiffness :math:`k\,\boldsymbol{N}\boldsymbol{G}^\mathsf{T}` does work
over a closed cycle of motion and can feed energy into a softened particle body (EdelweissMeshfree lets its
constraints on the points of particles choose). The vertices of every cell-shaped particle
(``getVertexCoordinates``) are those of its deformed geometry, which moves with :math:`\boldsymbol{F}`, not those of a
smoothing domain that follows only a part of it.

``ParticleDomain::uniformSubdivided`` splits the undeformed domain once in each direction (4 quadrilaterals or 8
hexahedra); every subdomain is again a ``ParticleDomain`` with the same update type. This is the basis of the subdomain
integration.

Integration schemes
-------------------

The particle type names combine the formulation with the integration scheme (see :doc:`meshfree` for the naming
pattern). The abbreviations denote what the code does:

.. list-table::
   :header-rows: 1
   :widths: 15 85

   * - Abbreviation
     - Meaning in Marmot
   * - (none), ``Point``
     - **Direct nodal integration** of a point particle (e.g., :cpp:class:`Marmot::Discretizations::Meshfree::GenericParticle`): shape
       functions and their gradients are evaluated at the particle center, which is the only integration point, with
       the particle volume as weight.
   * - SQCNI
     - **Stabilized quasi-conforming nodal integration**: one integration point at the particle center, with the
       gradients smoothed over the smoothing domain by the divergence theorem (one point per face, the face center),

       .. math::

          \frac{\partial N_A}{\partial Y_i} \approx \frac{1}{|\Omega_s|} \sum_f N_A(\boldsymbol{Y}_f)\, n_{f,i}\,dA_f ,

       where the smoothing domain deforms with the deformation gradient of the particle (``DeformationGradient``),
       so that neighboring smoothing domains remain (approximately) conforming. The suffixes ``_R`` and ``_RU``
       select the ``RotationOnly`` and ``RotationAndPrincipalStretch`` updates instead.
   * - SNNI
     - **Stabilized non-conforming nodal integration**: the same smoothed gradient, but the smoothing domain keeps its
       undeformed shape and is only translated with the particle (``None``). The prefixes ``R-`` and ``RS-`` select
       the ``RotationOnly`` and ``RotationAndPrincipalStretch`` updates.
   * - NSNI
     - **Naturally stabilized nodal integration**: the second-order term of an expansion of the integrand about the
       particle center stabilizes the nodal integration, with smoothed second derivatives of the shape functions.
       Combined with SQCNI or SNNI smoothing, e.g., ``SQCNIxNSNI``; see :doc:`naturallystabilizednodalintegration`.
   * - GENSNI
     - **Gradient-enhanced NSNI** (GE-NSNI): NSNI with the stress expanded in the nonlocal fields as well.
   * - DHNSNI
     - **Degraded-history NSNI** (DH-NSNI): NSNI that stores the gradient of the effective stress and applies the current
       damage to it, for materials that soften by damage; see :doc:`naturallystabilizednodalintegration`.
   * - VNSNI
     - **Viscous NSNI** (V-NSNI): NSNI with a stress gradient that is not stored but viscous, for softening materials
       and for impact or cyclic loading of materials that yield; see :doc:`naturallystabilizednodalintegration`.
   * - SDI
     - **Subdomain integration** (:cpp:class:`Marmot::Discretizations::Meshfree::GenericSDIParticle`): the particle domain is
       subdivided into :math:`2^{n_\text{dim}}` subdomains, each an integration point with its own material point
       and its own smoothed gradients; the weak form is the sum over the subdomains. Combined with SQCNI or SNNI
       smoothing, e.g., ``SQCNIxSDI``.
   * - VCI
     - **Variationally consistent integration** (Chen, Hillman and Rüter, 2013): a Petrov-Galerkin correction of
       the test function gradients such that the integration by parts holds exactly under the numerical integration
       for a monomial basis of the chosen order; enabled through the property ``VCI order`` and computed by the host
       framework with the particles' ``vci_...`` contributions (see below). It is not part of the type names.
   * - CWF
     - **Consistent weak form** correction: the distributed load type ``CWFCORRECTION`` of the SQCNI-type particles
       adds, on a particle face at an essential boundary, the boundary term of the weak form that is otherwise
       dropped (the RK test functions do not vanish on the boundary). It is evaluated with the current stress,
       :math:`\boldsymbol{f}^{ext}_A \mathrel{-}= T_A(\boldsymbol{Y}_f)\,
       \boldsymbol{\tau}\,\Delta\boldsymbol{F}^{-T}\boldsymbol{N}\,dA_Y / J_Y`, with the Kirchhoff stress
       :math:`\boldsymbol{\tau}`, the deformation gradient increment :math:`\Delta\boldsymbol{F}` and the Jacobian
       :math:`J_Y` of the reference intermediate configuration, including its linearization. See
       :doc:`displacementparticle` and :doc:`gradientenhancedfinitestrainparticle`.

**Where the smoothing lives.** The SQCNI, SNNI, NSNI and SDI particles of both families
(``DisplacementParticleSQCNI``, ``DisplacementParticleSQCNIxSDI``, ``GradientEnhancedFiniteStrainParticleSQCNI``, and
``ParticleSQCNIxNSNI`` over the first and the last) differ only in how their smoothing domain follows the
deformation, in whether second derivatives are needed and in how many smoothing domains a particle has (one, or one per
subdomain). They compute the smoothed gradients with one function,
``ParticleSectionIntegrals::smoothShapeFunctionGradients()`` (``MarmotParticleSectionIntegrals.h``), which also gives
the smoothed second derivatives of NSNI. Their evaluation points, ``getEvaluationCoordinates()``, are its quadrature
points, ``ParticleSectionIntegrals::faceQuadraturePoints()``. This matters because the host assigns to a particle the
kernel functions whose supports cover its evaluation points: a quadrature point that is not an evaluation point would be
evaluated with an incomplete set of kernel functions. An SDI particle takes as evaluation points only the quadrature
points of its subdomains on the faces of the particle, and assumes that the kernel functions which cover these also
cover the points on the inner faces. For the SQCNI and NSNI particles whose smoothing domain follows the deformation
gradient (the update ``DeformationGradient``, with which the smoothing domain is the particle), a load on a face of the
particle (``PRESSURE``) is integrated with the same rule, ``ParticleSectionIntegrals::faceQuadrature()`` and
``ParticleSectionIntegrals::addPressure()``, so that it balances the internal force of a uniform stress exactly. Two
keep a pressure rule of their own, which does not: the SDI particle (``DisplacementParticleSQCNIxSDI``) integrates a
pressure at the center of the face of the particle, while its smoothing integrates on the faces of its subdomains; and
the gradient-enhanced particle with another update of its smoothing domain (SNNI, ``None``, and the two rotations) maps
the undeformed face by Nanson's formula and integrates at its center. To change the face quadrature of the smoothing,
change ``ParticleSectionIntegrals`` only.
The form of the integrals depends on the section of the particle, the template parameter of
``ParticleSectionIntegrals``: the Cartesian section (plane strain, 3D) integrates with the face centers, as above; the
axisymmetric section weights every integral with the ring and integrates with two Gauss points per face
(:doc:`axisymmetricparticles`).

The complete list of registered names, with their shapes and dimensions, is given on the pages of the formulations,
:doc:`displacementparticle` and :doc:`gradientenhancedfinitestrainparticle`. The names are case-insensitive.

GenericParticle: point particles and VCI
----------------------------------------

:cpp:class:`Marmot::Discretizations::Meshfree::GenericParticle` implements the physics-independent part of a point particle: a single
vertex and evaluation point at the center :math:`\boldsymbol{Y}_c` (shape ``point``), the evaluation of
:math:`N_A` and :math:`\partial N_A/\partial Y_i` at the center in ``updateShapeFunctions`` (which also resets
the test functions to :math:`T_A = N_A`), and the property ``VCI order``. Derived classes (e.g., the displacement
particles) keep the center, the volume :math:`V_Y` in the reference intermediate configuration and the VCI basis up to
date in ``acceptStateAndPosition``; the SQCNI particles derived from it replace the gradient by the smoothed one.

**Variationally consistent integration.** Meshfree shape functions integrated by nodal or smoothed quadrature do not,
in general, satisfy the integration by parts that the Galerkin exactness of the method relies on. VCI corrects the test
function gradients,

.. math::

   \frac{\partial T_A}{\partial Y_i} = \frac{\partial N_A}{\partial Y_i} + \chi_A \sum_{C} \eta_{AiC}\, P_C ,

with the complete monomial basis :math:`\boldsymbol{P}(\boldsymbol{Y})` of degree :math:`\le k` (the ``VCI order``),
which has :math:`n_C = \binom{k + n_\text{dim}}{n_\text{dim}}` entries, and with :math:`\chi_A \in \{0,1\}` indicating
whether the particle center lies in the support of kernel function :math:`A`. The coefficients :math:`\eta_{AiC}` are
chosen such that, under the particle quadrature, for every node :math:`A`

.. math::

   \int_\Omega \frac{\partial T_A}{\partial Y_i} P_C\,dV + \int_\Omega T_A \frac{\partial P_C}{\partial Y_i}\,dV
   = \int_{\partial\Omega} T_A P_C\, n_i\,dA .

The correction needs global integrals over all particles and the boundary, so it is split between the particles and
the host framework:

- each particle accumulates its contributions, for a point particle with the weight :math:`V_Y` and the basis at the
  center: ``vci_compute_TestGradient_P_Integral`` adds :math:`\partial_i T_A\,P_C\,V_Y`,
  ``vci_compute_Test_PGradient_Integral`` adds :math:`T_A\,\partial_i P_C\,V_Y`, and ``vci_compute_MMatrix`` adds the
  moment matrix :math:`M_{ACD} = \chi_A\,P_C\,P_D\,V_Y`; the particles at the boundary add the boundary integral
  (``vci_compute_Test_P_BoundaryIntegral``, which depends on the kinematics of the physics and is therefore
  implemented by the derived classes; the generic versions throw);
- the host assembles these per node :math:`A` and solves

  .. math::

     \sum_D M_{ACD}\,\eta_{AiD} = R_{AiC}, \qquad
     R_{AiC} = \int_{\partial\Omega} T_A P_C n_i\,dA - \int_\Omega \partial_i T_A\,P_C\,dV
     - \int_\Omega T_A\,\partial_i P_C\,dV ;

- each particle receives its :math:`\eta_{AiC}` in ``vci_assignTestFunctionCorrectionTerms``.

All VCI arrays are row-major, of shape :math:`n_\text{nodes} \times n_\text{dim} \times n_C` (index :math:`AiC`) or
:math:`n_\text{nodes} \times n_C \times n_C` (index :math:`ACD`). ``setVCIOrder`` computes :math:`n_C` for the given
dimension and evaluates the basis at the current center right away, since the VCI may run before the first accepted
increment updates it. In ``GenericParticle`` the correction is *added* to the current test function gradients, so it
is meant to be applied once after ``updateShapeFunctions``.

GenericSDIParticle: subdomain integration
-----------------------------------------

:cpp:class:`Marmot::Discretizations::Meshfree::GenericSDIParticle` is the physics-independent base of the subdomain-integration
particles. It owns the main :cpp:class:`Marmot::Discretizations::Meshfree::ParticleDomain` and its :math:`2^{n_\text{dim}}`
subdomains. For every subdomain :math:`s`, ``updateShapeFunctions`` evaluates :math:`N_A` at the subdomain
center, the smoothed gradient over the subdomain's smoothing domain (formula above), the test functions and the VCI
basis at the subdomain center. The derived class attaches a material point to every subdomain and integrates the weak
form as a sum over the subdomains (``computePhysicsKernelsOnSubdomains``).

The particle as a whole moves with its center. ``computePhysicsKernels`` first evaluates the shape functions of the
main domain and updates the center kinematics,

.. math::

   \Delta\boldsymbol{u}_c = \sum_B N_B\,\Delta\boldsymbol{Q}_B, \qquad
   \Delta\boldsymbol{F}_c = \boldsymbol{I} + \sum_B \Delta\boldsymbol{Q}_B \otimes \frac{\partial N_B}{\partial
   \boldsymbol{Y}} ,

(:math:`\boldsymbol{u}_c \mathrel{+}= \Delta\boldsymbol{u}_c`, which relies on the host restoring the state block of
the last accepted state before every iteration, as EdelweissMeshfree does), and then calls the physics on the
subdomains. ``acceptStateAndPosition`` sets
:math:`\boldsymbol{F}_c \leftarrow \Delta\boldsymbol{F}_c\,\boldsymbol{F}_c`, resets the increment to identity and moves
the main domain and all subdomains with :math:`\boldsymbol{F}_c` and :math:`\boldsymbol{u}_c`.

The VCI contributions are sums over the subdomains, with the subdomain volume :math:`V_s` (``getSubdomainVolume``) as
weight and the basis at the subdomain centers; :math:`\chi_A` is evaluated at the center of the main domain. Unlike in
``GenericParticle``, ``vci_assignTestFunctionCorrectionTerms`` sets
:math:`\partial_i T_A|_s = \partial_i N_A|_s + \chi_A\sum_C\eta_{AiC}P_C|_s`, so repeated calls do not accumulate, and
``setVCIOrder`` only sets :math:`n_C`; the basis is evaluated in ``updateShapeFunctions``, which must
therefore follow the setting of the order.

**State variable layout.** The block passed to ``assignStateVars`` is

.. list-table::
   :header-rows: 1
   :widths: 35 25 40

   * - Offset
     - Size
     - Content
   * - 0
     - ``nDim``
     - center displacement :math:`\boldsymbol{u}_c`
   * - ``nDim``
     - ``nDim * nDim``
     - central deformation gradient :math:`\boldsymbol{F}_c` (column-major)
   * - ``nDim + nDim * nDim``
     - ``nDim * nDim``
     - its increment :math:`\Delta\boldsymbol{F}_c` (column-major)
   * - ``paddedStateVarSize(nStateVarsCenter)``
     - per subdomain ``paddedStateVarSize(n_s)``
     - the states of the subdomain material points, one block after the other

The center block has ``nStateVarsCenter = nDim + 2 nDim^2`` doubles (10 in 2D, 21 in 3D), padded to 16 and 24. Every
block is rounded up to a multiple of 8 doubles (64 bytes) by ``paddedStateVarSize``, so that the state of each
subdomain starts at the same alignment as the state of a stand-alone material point: Fastor may use aligned SIMD
stores on the tensor maps into it (without the padding, a block starting at an odd double caused a segmentation fault
with GCC 14.2 at ``-O3``). The offsets are relative to the start of the particle block, so the host framework must pass
a suitably aligned block for the absolute alignment to hold. ``getNumberOfRequiredStateVars`` includes the padding.

``GenericSDIParticle`` does not override the explicit-dynamics methods, so the SDI particles refuse an explicit
analysis with the defaults of ``Marmot::Discretizations::Meshfree::Particle``.

The particle factory
--------------------

:cpp:class:`Marmot::Registry::ParticleFactory` maps names to factory functions. Particle modules register their
types in ``*Registration.cpp`` files at static initialization (``registerParticle``); the host creates them with
``createParticle``, which throws ``std::invalid_argument`` for an unknown name. ``isRegistered`` says whether a name
is known, i.e. whether the module of the particle is part of the build: a host asks it first, to tell a particle that is
not built from one that fails to be created. Names are converted to upper case at registration, at creation and in
``isRegistered``, so they are case-insensitive. The factory function receives the particle number, the
vertex coordinates (the center coordinates for point particles), their number, the volume (zero for cell-shaped
particles, which compute it from the vertices), the material name and properties, and the meshfree approximation,
which must outlive the particle.

Implementation
--------------

.. doxygenclass:: Marmot::Discretizations::Meshfree::Particle
   :allow-dot-graphs:

.. doxygenclass:: Marmot::Discretizations::Meshfree::ParticleDomain
   :allow-dot-graphs:

.. doxygenclass:: Marmot::Discretizations::Meshfree::ParticleSectionIntegrals
   :allow-dot-graphs:

.. doxygenclass:: Marmot::Discretizations::Meshfree::GenericParticle
   :allow-dot-graphs:

.. doxygenclass:: Marmot::Discretizations::Meshfree::GenericSDIParticle
   :allow-dot-graphs:

.. doxygenclass:: Marmot::Registry::ParticleFactory
   :allow-dot-graphs:

.. doxygenclass:: Marmot::Discretizations::Meshfree::StiffnessVisitor
   :allow-dot-graphs:

.. doxygenstruct:: Marmot::Discretizations::Meshfree::StiffnessOfNode
   :allow-dot-graphs:

.. doxygenclass:: Marmot::Discretizations::Meshfree::AbsoluteStiffnessBound
   :allow-dot-graphs:

.. doxygenfunction:: Marmot::Discretizations::Meshfree::addBoundOfAbsoluteStiffnessTimes

.. doxygenclass:: Marmot::Discretizations::Meshfree::StiffnessAssembler
   :allow-dot-graphs:

.. doxygenfunction:: Marmot::Discretizations::Meshfree::assembleStiffness

.. doxygenclass:: Marmot::Discretizations::Meshfree::SavedMaterialPoint
   :allow-dot-graphs:
