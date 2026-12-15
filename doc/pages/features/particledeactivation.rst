Deactivated Particles
=====================

In an explicit analysis of a fracture or a perforation, a particle whose material is fully damaged carries no stress
any more, but it keeps its mass, which still resists what pushes it by inertia. Its material, evaluated in every
increment, adds nothing to the solution but cost, and its deformation is no longer resisted by anything: a crushed or
stretched particle may then turn inside out, or collapse the critical time step of the whole analysis. A host may
therefore **deactivate** such a particle: ``Marmot::Discretizations::Meshfree::Particle::deactivate()``. From then on,
the particle is a mass that moves with the nodes, without a stress. The decision when to deactivate a particle is the
host's (EdelweissMeshfree takes it with a criterion on a state variable, e.g. the damage of the material); the particle
knows only that it is deactivated.

What a deactivated particle does
--------------------------------

A deactivated particle takes part in the explicit life cycle of a particle (:doc:`meshfreeparticles`, "The explicit
life cycle of a particle") with the same calls, and these do the following.

``updatePhysicsExplicit(dQ, timeNew, dT)``
   The particle takes the increment its shape functions interpolate at its center,

   .. math::

      \Delta\boldsymbol{u} = N_B(\boldsymbol{Y}_c)\,\Delta\boldsymbol{q}_B ,

   and nothing of its gradient: the increment of the deformation gradient is the identity, so that the deformation
   gradient :math:`\boldsymbol{F}_n` stays as it was at the deactivation (in an axisymmetric particle the hoop stretch
   as well, :doc:`axisymmetricparticles`), and so does every other field the particle carries (the nonlocal fields of
   a gradient-enhanced particle). The material is not called. The velocity and the acceleration follow from
   :math:`\Delta\boldsymbol{u}` as for an active particle, :math:`\boldsymbol{v}_{n+1} = \Delta\boldsymbol{u}/\Delta t`;
   the rate of a nonlocal field is zero.

``acceptStateAndPosition()``
   The particle moves rigidly: its center by :math:`\Delta\boldsymbol{u}`, its vertices by the same, since they are the
   undeformed vertices mapped with the unchanged :math:`\boldsymbol{F}_n` about the moved center. Its shape is kept, so
   it cannot turn inside out.

``computePhysicsKernelsExplicit(fInt)``
   Adds nothing: no stress, no internal force, and for an NSNI particle no stabilization.

``computeLumpedInertia(m)``, ``computeLumpedDamping(c)``
   As for an active particle: the particle keeps its mass :math:`\rho_0 V_0`, lumped to the nodes with its test
   functions, and the coefficients of the nonlocal fields, the micro-inertia :math:`m_K` and the viscosity
   :math:`\eta_K`. Since it adds no nonlocal reaction, the nonlocal field is at rest where the particle is,

   .. math::

      m_K\,\ddot{\bar{N}}_K + \eta_K\,\dot{\bar{N}}_K = 0 .

   At a node that the particle shares with active particles, the nonlocal field at rest is therefore that of the active
   particles alone; only its relaxation towards it is slower, by the share of the deactivated particles in the
   coefficients of the node. The coefficients are kept on purpose: a node that only deactivated particles reach would
   otherwise have no coefficient on its nonlocal rows, and the explicit update divides by them.

``computeLumpedMomentum(p)``
   As for an active particle, of its rates: :math:`\rho_0 T_A V_0 \boldsymbol{v}` on the displacement rows, zero on the
   rows of a nonlocal field, and no stabilization term (the velocity gradient is zero).

``computeDistributedLoad(type, face, ...)``
   A pressure on a face acts as on an active particle, on the face the particle has. The CWF correction
   (``CWFCORRECTION``, the traction of the particle's own stress on a face) adds nothing, neither force nor tangent: the
   particle has no stress, and its material point keeps the response of the last increment before the deactivation,
   which would otherwise act as a constant force.

``describeStiffness(visitor, timeNew, dT)``
   Describes nothing: a deactivated particle has no stiffness, so the bound of the critical time step of the explicit
   scheme does not see it (``addBoundOfAbsoluteStiffnessTimes()``). A node that only deactivated particles reach has a
   mass and no stiffness of its own, so it does not limit the time step, whatever the shape the particle had when it
   was deactivated.

``getInterpolationVectorLinearizedAboutCenter(vec, x)``
   The shape functions at the center, :math:`G_B = N_B(\boldsymbol{Y}_c)`, at every point of the particle: its own
   points move with its center, as the particle moves them. A constraint on a vertex or on a face of the particle (a
   support, a contact on its faces) therefore still acts on it, and conservatively, since the motion it measures and
   the forces it distributes with :math:`G` are those of the particle; a point on a face stays on it.

``computePhysicsKernels(...)``
   Throws ``std::logic_error``: an implicit increment of a deactivated particle is refused. A stress-free particle would
   leave the nodes that only it reaches without a stiffness, so that the system of equations of the increment is
   singular; deactivation is for explicit analyses.

The state of the deactivation
-----------------------------

Whether a particle is deactivated is part of its state: the entry ``deactivated`` of its state variables, 1 for a
deactivated particle and 0 for an active one, which a host reads through ``getStateView("deactivated", 0)`` (e.g. for an
output field). ``deactivate()`` writes it into the state variables the host has assigned, so the host commits it with
them, and a restored state (a cutback) or a checkpoint restores it: the deactivation needs no record of its own in the
host. ``isDeactivated()`` reads it. The particles append it to the state variables of their material point:

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - Particles
     - Deactivation
   * - ``GradientEnhancedFiniteStrain...`` and ``GradientEnhanced6FiniteStrain...`` (point, SQCNI, SQCNIxNSNI, plane
       strain, axisymmetric and 3D; :doc:`gradientenhancedfinitestrainparticle`)
     - yes, with the explicit path
   * - ``Displacement...xNSNI`` (:doc:`displacementparticle`)
     - yes, with the explicit path
   * - ``Displacement/.../Point``, ``DisplacementSQCNI...``
     - the state holds the entry; these particles have no explicit path
   * - ``Displacement...xSDI``
     - no: ``deactivate()`` throws ``std::logic_error``

The single place of the rule is the particle interface, ``MarmotParticle.h``: ``deactivate()``, ``isDeactivated()``,
the entry of the state (``assignTheStateOfTheDeactivation()``, ``stateViewOfTheDeactivation()``) and the motion of the
own points with the center (``interpolationVectorLinearizedAboutCenter()``). What each formulation does with it -- the
motion without the material, no force, no stiffness, no implicit increment -- is in its explicit methods, since the
kinematics of each formulation is its own.

Tests
-----

``Marmot::Testing::checkDeactivatedParticle()`` (``MarmotParticleTesting.h``) deforms a particle in an explicit
increment, deactivates it, advances it by an increment with a gradient and checks the state ``deactivated``, the zero
force, the zero bound of the stiffness, the zero CWF correction (of a particle that supports it, whose correction is
not zero before the deactivation), the unchanged lumped inertia and damping, the rigid motion of the center and the
vertices with :math:`\Delta\boldsymbol{u} = N_B \Delta\boldsymbol{q}_B`, the momentum, the motion of the own points
with the center and the refusal of an implicit increment. It runs for every gradient-enhanced particle in the plane and
in 3D
(``TestGradientEnhancedFiniteStrainParticle``), for the displacement NSNI particles (``TestDisplacementParticle``, which
also checks that an SDI particle refuses the deactivation) and for the axisymmetric gradient-enhanced particle, whose
deformation gradient with the hoop stretch must stay as it was while it moves outward (``TestAxisymmetricParticles``).
