Deactivated Particles
=====================

In an explicit analysis of a fracture or a perforation, a particle whose material is fully damaged carries no stress
any more, but it keeps its mass, which still resists what pushes it by inertia. Its material, evaluated in every
increment, adds nothing to the solution but cost, and its deformation is no longer resisted by anything: a crushed or
stretched particle may then turn inside out, or collapse the critical time step of the whole analysis. A host may
therefore **deactivate** such a particle: ``Marmot::Discretizations::Meshfree::Particle::deactivate()``. From then on,
the particle is a mass that translates with its center, without a stress; a gradient-enhanced particle stays in the
averaging of its nonlocal fields. The decision when to deactivate a particle is the host's (EdelweissMeshfree takes it
with a criterion on a state variable, e.g. the damage of the material); the particle knows only that it is deactivated.

This page is the one place where what a deactivated particle does is written down; the documentation of the methods
points here.

What a deactivated particle does
--------------------------------

A deactivated particle takes part in the explicit life cycle of a particle (:doc:`meshfreeparticles`, "The explicit
life cycle of a particle") with the same calls, and these do the following.

``updatePhysicsExplicit(dQ, timeNew, dT)``
   The particle takes the increment its shape functions interpolate at its center,

   .. math::

      \Delta\boldsymbol{u} = N_B(\boldsymbol{Y}_c)\,\Delta\boldsymbol{q}_B ,

   and the gradient of the increment is discarded: :math:`\Delta\boldsymbol{F} = \boldsymbol{I}`. Its deformation
   gradient :math:`\boldsymbol{F}_n` therefore stays as it was at the deactivation, and with it the orientation of the
   particle: it translates, it does not rotate. In an axisymmetric particle the hoop stretch, a part of
   :math:`\boldsymbol{F}`, stays as well, although the particle moves radially (:doc:`axisymmetricparticles`). The
   nonlocal fields of a gradient-enhanced particle and their gradients follow the nodes as those of an active
   particle. The material is not called: its state stays as it was at the deactivation, with it the local field
   :math:`L_K`, the source of the nonlocal field, and the state ``stress`` of the particle is zero (it carries none,
   e.g. in an output field). The velocity, the acceleration and the rate of a nonlocal field follow from the increment
   as for an active particle, :math:`\boldsymbol{v}_{n+1} = \Delta\boldsymbol{u}/\Delta t`.

``acceptStateAndPosition()``
   The particle translates: its center by :math:`\Delta\boldsymbol{u}`, its vertices by the same, since they are the
   undeformed vertices mapped with the unchanged :math:`\boldsymbol{F}_n` about the moved center. Its shape is kept, so
   it cannot turn inside out.

``computePhysicsKernelsExplicit(fInt)``
   Adds nothing on the displacement rows: no stress, no internal force, and for an NSNI particle no stabilization. On
   the rows of a nonlocal field it adds what an active particle adds, with the local field it had at the deactivation,

   .. math::

      f^N_{AK} = \left( T_A\,(\bar{N}_K - L_K) + c_K\,\nabla_X T_A \cdot \nabla_X \bar{N}_K \right) V_0 .

   The particle thus **stays in the nonlocal averaging**. If it left it, the average over the neighborhood would lose
   its largest source in the increment of the deactivation: the nonlocal field, and with it the damage of a model
   without a history of its own, would fall in the particles around it, which would heal. The source moves with the
   particle: one that flies past intact material raises the field there, as an active damaged particle does. The
   nonlocal radius :math:`R_K`, with :math:`c_K = R_K^2`, is a part of the state (``nonlocal radius``), so that the
   term is the same after a restart.

``computeBodyLoad(...)``
   As for an active particle: a body force acts on its mass, lumped to the nodes with :math:`T_A V_0`.

``computeDistributedLoad(type, face, ...)``
   A pressure on a face acts as on an active particle, on the face the particle has. The CWF correction
   (``CWFCORRECTION``, the traction of the particle's own stress on a face) adds nothing, neither force nor tangent: the
   particle has no stress, and its material point keeps the response of the last increment before the deactivation,
   which would otherwise act as a constant force.

``computeLumpedInertia(m)``, ``computeLumpedDamping(c)``
   As for an active particle: the particle keeps its mass :math:`\rho_0 V_0`, lumped to the nodes with its test
   functions :math:`T_A`, and the coefficients of the nonlocal fields, the micro-inertia :math:`m_K` and the viscosity
   :math:`\eta_K`, which belong to its part of the nonlocal averaging.

``computeLumpedMomentum(p)``
   As for an active particle, of its rates, without a stabilization term (the velocity gradient is zero). This holds
   from the first increment the particle takes while deactivated: in the increment in which the host deactivates it,
   after its update, the momentum still has the rates of that increment, which the particle took while active.

``describeStiffness(visitor, timeNew, dT)``
   Describes no stiffness on the displacement rows, so the bound of the critical time step of the explicit scheme
   (``addBoundOfAbsoluteStiffnessTimes()``) does not see a stiffness of its motion. On the rows of a nonlocal field it
   describes the stiffness of the averaging,
   :math:`\left( T_A N_B + c_K\,\nabla_X T_A \cdot \nabla_X N_B \right) V_0`.

   With it, a deactivated particle **can limit the time step** of its nonlocal fields, and there is no lower limit. The
   inertia and the damping of a nonlocal field are lumped with :math:`T_A` at the center of the particle, the gradients
   are smoothed over its faces. A strongly stretched particle reaches nodes with its faces at which :math:`T_A` at its
   center almost vanishes; if hardly any other particle covers such a node, it has a stiffness but almost no inertia
   and damping. The same holds for an active particle (:doc:`gradientenhancedfinitestrainparticle`), but a deactivated
   one keeps its shape for good.

``getInterpolationVectorLinearizedAboutCenter(vec, x)``
   The shape functions at the center, :math:`G_B = N_B(\boldsymbol{Y}_c)`, at every one of the particle's own points
   (its center, its vertices, its face centers): they translate with the center, as the particle does. A constraint on
   a vertex or on a face of the particle (a support, a contact on its faces) therefore still acts on it, and
   conservatively, since the motion it measures and the forces it distributes with :math:`G` are those of the particle;
   a point on a face stays on it.

``computePhysicsKernels(...)``
   Throws ``std::logic_error``: an implicit increment of a deactivated particle is refused. A stress-free particle would
   leave the nodes that only it reaches without a stiffness, so that the system of equations of the increment is
   singular; deactivation is for explicit analyses.

``vci_...``
   As for an active particle: the particle takes part in the variationally consistent integration with its geometry,
   which it keeps.

The state of the deactivation
-----------------------------

A gradient-enhanced particle is deactivated after at least one increment: before its first increment it has neither a
local field nor a nonlocal radius, and would pull the nonlocal fields around it to zero. ``deactivate()`` therefore
throws ``std::logic_error`` as long as its nonlocal radii are zero.

Whether a particle is deactivated is part of its state: the entry ``deactivated`` of its state variables, 1 for a
deactivated particle and 0 for an active one, which a host reads through ``getStateView("deactivated", 0)`` (e.g. for an
output field). ``isDeactivated()`` reads it. ``deactivate()`` writes it into the working copy of the state variables the
host has assigned. A host deactivates a particle at an accepted state, after its commit, and restores the working copy
from the committed state before the next increment (:doc:`meshfreeparticles`, the state contract); it therefore commits
the state variables of the particle once more after ``deactivate()``. From then on, a restored state (a cutback) or a
checkpoint restores the deactivation with them: it needs no record of its own in the host. A host finds the entry by
its name; its position in the state variables is the particle's.

Only the particles with the explicit path hold the entry, and can be deactivated:

.. list-table::
   :header-rows: 1
   :widths: 55 45

   * - Particles
     - Deactivation
   * - ``GradientEnhancedFiniteStrain...`` and ``GradientEnhanced6FiniteStrain...``: point, SQCNI and SQCNIxNSNI in
       plane strain and 3D, SQCNIxNSNI axisymmetric (:doc:`gradientenhancedfinitestrainparticle`)
     - yes
   * - ``Displacement...xNSNI`` (:doc:`displacementparticle`)
     - yes
   * - ``Displacement/.../Point``, ``DisplacementSQCNI...``, ``Displacement...xSDI``
     - no: they have no explicit path, and ``deactivate()`` throws ``std::logic_error``

What is shared, and what a particle family does
-----------------------------------------------

The particle interface, ``MarmotParticle.h``, holds what all particles share: ``deactivate()`` and ``isDeactivated()``,
the entry of the state (``numberOfStateVarsWithDeactivation()``, ``assignDeactivationStateVar()``,
``deactivationStateView()``, ``deactivationStateName``), the refusal of an implicit increment
(``refuseIfDeactivated()``) and the motion of the particle's own points with its center
(``interpolationVectorLinearizedAboutCenter()``). The rest belongs to the kinematics of each family, which is its own.
To let a new particle family be deactivated:

#. reserve the entry: return ``numberOfStateVarsWithDeactivation()`` from ``getNumberOfRequiredStateVars()``, call
   ``assignDeactivationStateVar()`` in ``assignStateVars()`` and assign the state variables it leaves to the rest
   of the particle, and answer ``getStateView()`` for ``deactivationStateName``;
#. interpolate the displacement increment at the center only: the interpolation of a deactivated particle keeps
   :math:`\Delta\boldsymbol{u}` and discards its gradient (:math:`\Delta\boldsymbol{F} = \boldsymbol{I}`), while the
   nonlocal fields and their gradients are interpolated as for an active particle (the second gradient of the
   displacement of an NSNI particle may stay, since only the stabilization reads it, which step 4 removes);
#. move the material point without calling the material (nor, in an axisymmetric particle, adding the hoop stretch
   increment), and zero its state ``stress``;
#. add nothing on the displacement rows in ``computePhysicsKernelsExplicit()``, ``describeStiffness()`` and a load of
   the particle's own stress (the CWF correction), and on the rows of a nonlocal field the averaging alone;
#. call ``refuseIfDeactivated()`` in ``computePhysicsKernels()``;
#. test it with ``Marmot::Testing::checkDeactivatedParticle()``.

Both families do steps 2 and 3 in methods of the same names, ``interpolateIncrement()`` and ``evaluateMaterialPoint()``
of ``GradientEnhancedFiniteStrainParticle`` and of ``DisplacementParticle``.

Tests
-----

``Marmot::Testing::checkDeactivatedParticle()`` (``MarmotParticleTesting.h``) deforms a particle in an explicit
increment, deactivates it, advances it by another increment and checks, step by step, what this page says: the state
``deactivated``, the motion of the particle's own points with its center, the zero stress (not zero before the
deactivation, so that a material called again would fail the check), the zero force, the zero CWF correction (of a
particle that supports it, whose correction is not zero before the deactivation), the unchanged lumped inertia and
damping, the momentum, the bound of the stiffness (zero on the displacement rows, not on those of a nonlocal field), the
translation of the center and the vertices by
:math:`\Delta\boldsymbol{u} = N_B \Delta\boldsymbol{q}_B` with the unchanged deformation gradient, and the refusal of an
implicit increment. It runs for every gradient-enhanced particle in the plane and in 3D, with one nonlocal field and
with six (``TestGradientEnhancedFiniteStrainParticle``), for the displacement NSNI particles
(``TestDisplacementParticle``, which also checks that the other displacement particles refuse the deactivation) and for
the axisymmetric gradient-enhanced particle, whose deformation gradient with the hoop stretch must stay as it was while
it moves outward (``TestAxisymmetricParticles``, which also checks that the axisymmetric displacement particle refuses
it). A new particle family is covered once its tests run the check. ``TestGradientEnhancedFiniteStrainParticle`` also
checks that a gradient-enhanced particle stays in the averaging, with the same residual as before its deactivation and
after a restart, and that it refuses the deactivation before its first increment.
