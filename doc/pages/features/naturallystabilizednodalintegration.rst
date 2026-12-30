Naturally Stabilized Nodal Integration
======================================

A nodally integrated particle evaluates the stress at one point. As in an under-integrated finite element with its
hourglass modes, a deformation whose gradient vanishes at that point causes no stress and is not resisted, so it can
grow. The gradient does change within the particle, though. The naturally stabilized nodal integration (NSNI, Hillman and
Chen, *An accelerated, convergent, and stable nodal integration in Galerkin meshfree methods for linear and nonlinear
mechanics*, IJNME 107, 2016) takes this change into account and thereby resists such a deformation, without a parameter
to tune.

The momentum balance is stabilized by one implementation for all particle families,
:cpp:class:`Marmot::Discretizations::Meshfree::ParticleSQCNIxNSNI`. It extends a particle with a stabilized
quasi-conforming (SQCNI) or a stabilized non-conforming nodal integration (SNNI), see :doc:`meshfreeparticles`. For the
gradient-enhanced particles,
:cpp:class:`Marmot::Discretizations::Meshfree::GradientEnhancedFiniteStrainParticleSQCNIxNSNI` derives from it and adds
the stabilization of the nonlocal balance. The method is the template parameter of ``ParticleSQCNIxNSNI``:

.. list-table::
   :header-rows: 1
   :widths: 14 16 35 35

   * - Method
     - Particle names
     - Stress gradient
     - Use
   * - **NSNI**
     - ``...xNSNI/...``
     - stored from increment to increment, from the deformation
       (:cpp:type:`~Marmot::Discretizations::Meshfree::NSNI::SummedStressGradientOfDeformation`): a stiffness
     - elastic and hardening materials under monotonic loading
   * - **GE-NSNI**
     - ``...xGENSNI/...``
     - as NSNI, and from the nonlocal fields as well
       (:cpp:type:`~Marmot::Discretizations::Meshfree::NSNI::SummedStressGradientOfAllFields`): a stiffness
     - as NSNI, for materials that depend on a nonlocal field without softening
   * - **DH-NSNI**
     - ``...xDHNSNI/...``
     - stored for the effective stress, and degraded with the current damage
       (:cpp:class:`~Marmot::Discretizations::Meshfree::NSNI::DegradedStressGradient`): a stiffness
     - materials that soften by damage, with the damage as the state ``omega``
   * - **V-NSNI**
     - ``...xVNSNI/...``
     - viscous (:cpp:class:`~Marmot::Discretizations::Meshfree::NSNI::ViscousStressGradient`): a damping
     - softening materials, and impact or cyclic loading of materials that yield

NSNI is the name of the whole family of methods, and of its first member, the one in the first row.

Displacement particles are available with NSNI and V-NSNI, gradient-enhanced particles with all four. With a softening
material, NSNI and GE-NSNI fail once the deformation localizes (see below); they are available there to compare with.

The force
---------

The integrand of the internal force of node :math:`A` is a product of the gradient of the test function :math:`T_A` and
the Kirchhoff stress :math:`\boldsymbol\tau`. Both are expanded to first order about the center
:math:`\boldsymbol Y_c` of the particle, in the intermediate configuration :math:`\boldsymbol Y` (the last accepted
state):

.. math::

   \frac{\partial T_A}{\partial x_i}(\boldsymbol Y) \approx \frac{\partial T_A}{\partial x_i}
   + \frac{\partial^2 T_A}{\partial x_i\,\partial Y_L}\,(Y_L - Y_{c,L}) ,
   \qquad
   \tau_{ij}(\boldsymbol Y) \approx \tau_{ij} + g_{ijK}\,(Y_K - Y_{c,K}) ,
   \qquad g_{ijK} = \frac{\partial\tau_{ij}}{\partial Y_K} .

In the integral over the particle, the terms linear in :math:`\boldsymbol Y - \boldsymbol Y_c` vanish, since
:math:`\boldsymbol Y_c` is the centroid. The product of the two constant terms is the force of the SQCNI particle. The
product of the two linear terms is the **stabilization**,

.. math::

   f^\mathrm{stab}_{Aj} = D_{A,iK}\,g_{ijK} , \qquad
   D_{A,iK} = \frac{\partial Y_J}{\partial x_i}\,\frac{\partial^2 T_A}{\partial Y_J\,\partial Y_L}\,
   \frac{M^Y_{LK}}{J_Y} ,

with the second moments of the particle domain about its centroid, pushed forward from the undeformed particle,

.. math::

   \boldsymbol M^Y = \int (\boldsymbol Y - \boldsymbol Y_c)\otimes(\boldsymbol Y - \boldsymbol Y_c)\,dV_Y
   = J_Y\,\boldsymbol F_n\,\boldsymbol M_0\,\boldsymbol F_n^\mathsf{T} , \qquad J_Y = \det\boldsymbol F_n , \qquad
   \boldsymbol M_0 = \int (\boldsymbol X - \boldsymbol X_c)\otimes(\boldsymbol X - \boldsymbol X_c)\,dV_0 .

:math:`\boldsymbol M_0` is an integral over the undeformed particle and contains its volume. The stabilization therefore
has no factor :math:`V_0`, unlike the force of the SQCNI particle.

The second gradients of the shape functions are smoothed like the first ones, from the gradients at the faces of the
smoothing domain, and symmetrized,

.. math::

   \frac{\partial^2 N_B}{\partial Y_I\,\partial Y_J} \approx \mathrm{sym}\left[ \frac{1}{V_s} \sum_f
   \frac{\partial N_B}{\partial Y_I}(\boldsymbol Y_f)\,(n_J\,dA)_f \right] .

They vanish in the sum over a linear field, so the stabilization does not affect the patch test. VCI does not correct
them. In the explicit scheme, the expansion of the momentum adds
:math:`\rho_0\,(\partial v_i/\partial Y_J)\,(M^Y_{JK}/J_Y)\,(\partial T_A/\partial Y_K)` to the lumped momentum.

Where the stress depends on nonlocal fields :math:`\bar N_K` as well, its gradient has a part from each of them. GE-NSNI
and DH-NSNI include it; NSNI and V-NSNI expand the stress in the deformation gradient only.

The stress gradient
-------------------

What remains is the stress gradient :math:`\boldsymbol g` at the end of the increment. All methods take it from the
second gradient of the displacement increment,

.. math::

   H_{mMK} = \sum_B \Delta q_{Bm}\,\frac{\partial^2 N_B}{\partial Y_M\,\partial Y_K} .

**NSNI** integrates the stress gradient like a hypoelastic stress. It is stored, rotates with the particle and grows by
the material tangent,

.. math::

   g_{ijK} = \Delta R_{ik}\,g^n_{klK}\,\Delta R_{jl}
   + \frac{\partial\tau_{ij}}{\partial\Delta F_{mM}}\,H_{mMK} ,

with the rotation :math:`\Delta\boldsymbol R` of the polar decomposition of :math:`\Delta\boldsymbol F`. For a linear
material, it is the gradient of the stress itself, however the deformation is divided into increments.

The stored stress gradient does not follow the yield surface, though. If a second gradient builds up while the particle
is elastic and decays while it yields, it is stored with the elastic tangent :math:`\mathbb C^\mathrm{e}` and released
with the smaller elastoplastic one :math:`\mathbb C^\mathrm{ep}`. For small strains, the stabilization then returns

.. math::

   \frac{1}{2}\,\boldsymbol H : \left( \mathbb C^\mathrm{e} - \mathbb C^\mathrm{ep} \right) : \boldsymbol H

more work than was put in (the last indices of the two :math:`\boldsymbol H` are contracted with
:math:`\boldsymbol M^Y/J_Y`), with a hardening material as well as with a softening one. In the opposite order, the same
amount is lost. A monotonic loading has few such cycles, an impact has many. Watch the state ``NSNI work``: a negative
value means that the stabilization has created energy.

**GE-NSNI** adds the part of the nonlocal fields to the increment,

.. math::

   g_{ijL} = \Delta R_{ik}\,g^n_{klL}\,\Delta R_{jl}
   + \frac{\partial\tau_{ij}}{\partial\Delta F_{mM}}\,H_{mML}
   + \sum_K \frac{\partial\tau_{ij}}{\partial\bar N_K}\,\frac{\partial\Delta\bar N_K}{\partial Y_L} .

Now the increment is the complete derivative of the stress. The sum is still not the gradient of the stress once the
material is damaged. Take a uniform damage :math:`\omega` that grows in a particle with a stress gradient: the stress
gradient has to decrease with :math:`1 - \omega`, but neither term of the increment knows the stored one. Both NSNI and
GE-NSNI keep it. The stabilization then transmits forces across a crack, and a localized deformation is resisted too
much.

**DH-NSNI**, the *degraded history*, corrects this. The stress of a material that softens by damage is
:math:`\boldsymbol\tau = (1-\omega)\,\bar{\boldsymbol\tau}`, and the effective stress :math:`\bar{\boldsymbol\tau}` does
not soften. The gradient of the effective stress is stored, as in NSNI, and the product rule gives that of the stress,

.. math::

   \bar g_{ijL} = \Delta R_{ik}\,\bar g^n_{klL}\,\Delta R_{jl}
   + \frac{\partial\bar\tau_{ij}}{\partial\Delta F_{mM}}\,H_{mML} , \qquad
   g_{ijL} = (1-\omega)\,\bar g_{ijL}
   - \bar\tau_{ij} \sum_K \frac{\partial\omega}{\partial\bar N_K}\,\frac{\partial\bar N_K}{\partial Y_L} .

The damage has its current value, and the last term contains the gradient of the nonlocal field itself, not of its
increment. Nothing that depends on the damage is therefore added up, and the stress gradient vanishes with the stress.
The method has no parameter.

The material has to offer its damage as the state ``omega``, and the damage has to depend on the deformation through the
nonlocal fields only. The usual tangents of a gradient-enhanced material are then sufficient,

.. math::

   \frac{\partial\bar{\boldsymbol\tau}}{\partial\Delta\boldsymbol F} = \frac{1}{1-\omega}\,
   \frac{\partial\boldsymbol\tau}{\partial\Delta\boldsymbol F} , \qquad
   \frac{\partial\boldsymbol\tau}{\partial\bar N_K} = -r_K\,\boldsymbol\tau , \qquad
   r_K = \frac{1}{1-\omega}\,\frac{\partial\omega}{\partial\bar N_K} ,

and the last term of :math:`\boldsymbol g` is :math:`-\boldsymbol\tau \otimes \boldsymbol q` with
:math:`\boldsymbol q = \sum_K r_K\,\partial\bar N_K/\partial\boldsymbol Y`. While the damage does not grow, the material gives
:math:`r_K = 0`, and the gradient of the damage it has reached is omitted: the term vanishes, and the stress gradient
jumps where the damage starts or stops growing. A material without the state ``omega`` is refused. Plasticity is treated as in
NSNI, with the same limit for cyclic loading.

**V-NSNI** stores no stress gradient. It resists the *rate* of the second gradient, with the stiffness of the material
over a relaxation time :math:`\theta`,

.. math::

   g_{ijK} = \frac{\theta}{\Delta t}\,\mathbb C^+_{ijmM}\,H_{mMK} .

:math:`\mathbb C^+` is the positive part of the material tangent. To take it, the tangent is referred to the
configuration of its own state, written as a matrix of the pairs of indices and symmetrized; the negative eigenvalues of
this matrix are set to zero (``NSNI::positivePartOfCurrentTangent``). The stabilization therefore vanishes with the
stiffness of the material, holds no force in an open crack, and dissipates: its power is a quadratic form of
:math:`\boldsymbol H` without negative eigenvalues.

The tangent is that of the current state :math:`n+1` or that of the last accepted state :math:`n`, as the property
``NSNI current tangent`` says (see the next section):

- **1, the current state.** The positive part is taken in the current configuration :math:`\boldsymbol x` and rotates
  with the particle. Its last index is then referred to the configuration :math:`\boldsymbol Y` at the start of the
  increment, in which :math:`\boldsymbol H` is measured:

  .. math::

     \mathbb C^+_{ijmM} = \mathbb C^{+,n+1}_{ijml}\,\frac{\partial Y_M}{\partial x_l} .

  The stabilization is objective and dissipates, however large the increment is.
- **0, the last accepted state**:

  .. math::

     \mathbb C^+_{ijmM} = \mathbb C^{+,n}_{ijmM} .

  The force is linear in :math:`\boldsymbol H`, and its stiffness is exact. This tangent is not rotated with the
  increment. The stabilization is therefore objective, dissipates and does not depend on the size of the time increments
  only as long as the particle rotates and deforms little in each of them.

The relaxation time is a time scale, not a parameter to calibrate. In the explicit scheme, its default is the time a
longitudinal wave takes through the particle,

.. math::

   \theta = \frac{h}{c} , \qquad h^2 = \frac{12\,\mathrm{tr}\boldsymbol M_0}{n_\mathrm{dim}\,V_0} , \qquad
   \rho_0\,c^2 = \max_k \frac{\partial\tau_{kk}}{\partial\Delta F_{kk}} ,

with the tangent of the undeformed material; :math:`h` is the edge length of a square or a cube.

In the **implicit scheme**, :math:`\theta` has to be set with the property ``NSNI relaxation time``; a particle without
it is refused. The time of a wave is so short against the time in which a quasi-static loading grows that
:math:`(\theta/\Delta t)\,\mathbb C^+` would vanish and leave the particle without a stabilization. Time is a parameter
of the loading here, and :math:`\theta` is set relative to it,

.. math::

   \theta = \kappa\,\frac{f}{E}\,\frac{\ell}{v} , \qquad \kappa \approx 1 ,

with the strength :math:`f` and Young's modulus :math:`E` of the material, the velocity :math:`v` of the loading and the
width :math:`\ell` of the zone in which the deformation localizes. For a nonlocal material, :math:`\ell` is its length;
for a bar that necks, half the width of the bar. The localized deformation strains this zone at the rate :math:`v/\ell`,
and a pattern that grows at the same rate causes a stress of the order of :math:`f`: enough to suppress it. The width is
not the size of the particles, so :math:`\theta` does not change with it.

The implicit scheme with V-NSNI therefore needs a loading with a known velocity. With an arc length control, the
pseudo-time nearly stops after the peak load, and the damping acts like a stiff penalty.

The material tangent: current or last accepted
----------------------------------------------

Every stress gradient contains tangents of the material. They should be those of the current state, as the stress is:
a particle that loses its stiffness is then no longer stabilized with the stiffness it had before. In the explicit
scheme, nothing stands against it. In the implicit scheme, the current state is an iterate of Newton's method. A material
that yields or is damaged has different tangents in loading and in unloading. The stress is continuous where one changes
to the other, but the force of the stabilization jumps, and Newton's method can alternate between the two without finding
an equilibrium. The property ``NSNI current tangent`` chooses the state:

.. list-table::
   :header-rows: 1
   :widths: 24 38 38

   * - Scheme and property
     - NSNI, GE-NSNI, DH-NSNI
     - V-NSNI
   * - explicit, 1 (default)
     - current state
     - current state
   * - explicit, 0
     - refused
     - last accepted state
   * - implicit, 1
     - current state (default); in a softening material, solve in passes (see below)
     - current state, in every iterate: Newton's method may not converge
   * - implicit, 0
     - last accepted state; the error is of the order of the increments (see below)
     - last accepted state; the usual choice

Two cases are refused with a ``std::logic_error``. V-NSNI has no default in the implicit scheme: the property and the
relaxation time have to be set. A method that stores the stress gradient does not take the property 0 in the explicit
scheme, where it would have no effect on the forces: they are evaluated after the increment was accepted, with the stress
gradient that is stored, and this one always follows from the tangents of the current state.

The tangents of the last accepted state are taken as they are. They are not rotated with the increment, and their last
index refers to the configuration at the start of the increment before. As with V-NSNI, the stabilization is therefore
objective, and does not depend on the size of the increments, only as long as the particle rotates and deforms little in
each of them. The tangents of the current state have no such limit.

**Passes.** With NSNI, GE-NSNI and DH-NSNI, an implicit increment can be solved in passes. A solver that does this sets
the property ``NSNI held tangent`` of the particles, which then *hold* the tangents in the stress gradient, whatever the
current state is:

1. The first pass holds the tangents of the last accepted state (``NSNI held tangent`` = 1). The force is then a
   continuous function of the unknowns. Newton's method iterates until it converges.
   This pass only finds a state to start from; the tangents of the last accepted state do not enter the result.
2. The tangents of the state found are taken (``NSNI held tangent`` = 2), and Newton's method goes on with them. If the
   next iterate is converged at once, the state is in equilibrium with its own tangents, and the increment is accepted.
3. Otherwise, this iterate is the first one of the next pass.

Only the tangents in the stress gradient are held. The stress, the damage and the nonlocal fields are always the current
ones. A state in equilibrium with its own tangents need not exist, so the solver has to limit the number of passes. When
the increment is solved, or has failed, the solver sets the property back to 0. EdelweissMeshfree has such a solver. With
any other one, no tangents are held, and the particles take those that ``NSNI current tangent`` chooses in every
evaluation.

V-NSNI does without passes: its force has no history on which the error of the last accepted tangent could add up.

Nonlocal fields
---------------

The balance :math:`\bar N_K - c_K\nabla_X^2\bar N_K = L_K` of a nonlocal field, with the square :math:`c_K` of the
nonlocal radius, is integrated with a smoothed gradient, too, and this gradient does not see every field. In 1D, take
the nodal values :math:`+1, -1, +1, \dots` on a uniform grid and a particle centered on a node. The field is zero at both
faces of the particle, so its smoothed gradient is zero, and the gradient term of the balance does not smooth the field.
The slopes at the two faces have opposite signs, though, so the smoothed second gradient is not zero: this is what the
stabilization acts on.

The gradient-enhanced particles therefore stabilize the balance of each nonlocal field as well. The gradients of the
field and of the test function are expanded to first order, and the product of the two linear terms adds to the residual

.. math::

   r^{\bar N,\mathrm{stab}}_{AK} = c_K\,G^A_{IP}\,M^0_{PL}\,\Gamma^K_{IL} , \qquad
   G^A_{IP} = F_{n,jI}\,\frac{\partial^2 N_A}{\partial Y_j\,\partial Y_M}\,F_{n,MP} , \qquad
   \Delta\Gamma^K_{IL} = F_{n,jI}\,\frac{\partial^2 \Delta\bar N_K}{\partial Y_j\,\partial Y_M}\,F_{n,ML} .

Here, :math:`K` is the number of the nonlocal field, not a direction as in :math:`g_{ijK}`. :math:`\boldsymbol G^A` is
the second gradient of the test function and :math:`\boldsymbol\Gamma^K` that of the field, both along
:math:`\boldsymbol X`. The first index is the direction of the gradient, the second that of its expansion.
:math:`M^0_{PL}` are the components of :math:`\boldsymbol M_0`.

Like the stabilization of the momentum balance, the term takes the deformation gradient as constant in the particle: the
second gradients along :math:`\boldsymbol X` are those along :math:`\boldsymbol Y`, mapped, without the gradient of
:math:`\boldsymbol F_n`. It therefore does not act on a field that is linear in :math:`\boldsymbol Y`. The implicit scheme
takes the increment :math:`\Delta\boldsymbol\Gamma^K`, the explicit one the sum over the increments, like the rest of the
nonlocal balance. The value term and the source :math:`L_K` are not expanded. A deactivated particle stays in the
averaging, with this term.

**This stabilization is a stiffness for all methods**, also for V-NSNI. A stored stress gradient can create energy,
because the tangent of the material may change between storing and releasing it. The averaging has no such tangent: its
modulus is the coefficient :math:`c_K`. As long as the nonlocal radius is constant, the term is the derivative of the
quadratic form

.. math::

   \psi_K = \frac{1}{2}\,c_K\,\Gamma^K_{IP}\,M^0_{PL}\,\Gamma^K_{IL} \ge 0

with respect to the nodal values: what is stored is returned, never more. It is the linear NSNI, symmetric, positive
semi-definite and without a parameter. A damping would only delay the alternation, not remove it: it does not resist an
alternating field that no longer changes. The state variable of the term is the accumulated second gradient
:math:`\boldsymbol\Gamma^K`, a kinematic quantity; no history of the material is stored.

The material interface also allows a nonlocal radius that changes, e.g. with the damage. The term remains positive
semi-definite in every increment, but :math:`\psi_K` is then no longer returned exactly. If a second gradient builds up
with the coefficient :math:`c_1` and decays with :math:`c_2`, the difference between the work returned and the work put
in is

.. math::

   \frac{1}{2}\,(c_2 - c_1)\,\Gamma^K_{IP}\,M^0_{PL}\,\Gamma^K_{IL} \quad\text{(explicit scheme)} , \qquad
   \frac{1}{2}\,(c_1 - c_2)\,\Gamma^K_{IP}\,M^0_{PL}\,\Gamma^K_{IL} \quad\text{(implicit scheme)} .

The explicit scheme multiplies the total second gradient by the present coefficient, so a growing radius returns too
much; the implicit scheme sums increments, each with the coefficient of its own, so a shrinking radius does. The
gradient term of the balance itself has the same coefficient and behaves in the same way.

Tangent
-------

The stiffness of the stabilization with respect to the displacements is

.. math::

   \frac{\partial f^\mathrm{stab}_{Aj}}{\partial \Delta q_{Bm}} =
   D_{A,iK}\,\mathbb C_{ijmM}\,\frac{\partial^2 N_B}{\partial Y_M\,\partial Y_K}
   - \frac{\partial Y_L}{\partial x_i}\,\frac{\partial N_B}{\partial Y_L}\,D_{A,mK}\,g_{ijK}
   - D_{A,iK}\,q_K\,\frac{\partial\tau_{ij}}{\partial\Delta F_{mM}}\,\frac{\partial N_B}{\partial Y_M} ,

with the **modulus** :math:`\mathbb C` of the stress gradient,

.. math::

   \frac{\partial g_{ijK}}{\partial H_{mML}} = \mathbb C_{ijmM}\,\delta_{KL} .

The last term belongs to DH-NSNI, whose stress gradient contains the current stress :math:`\boldsymbol\tau` times the
relative gradient of the damage, :math:`\boldsymbol q = \sum_K r_K\,\partial\bar N_K/\partial\boldsymbol Y`. In an
axisymmetric particle, this stress also depends on the hoop stretch :math:`\Delta F_{\theta\theta} = 1 + \Delta u_r/\bar r`
at the radius :math:`\bar r` of the center, which adds

.. math::

   - D_{A,iK}\,q_K\,\frac{\partial\tau_{ij}}{\partial\Delta F_{\theta\theta}}\,\frac{N_B}{\bar r}

to the derivative with respect to the radial displacement. With respect to the nonlocal fields, the stiffness is

.. math::

   \frac{\partial f^\mathrm{stab}_{Aj}}{\partial \Delta\bar N_{BK}} =
   D_{A,iL}\,\frac{\partial g_{ijL}}{\partial\bar N_K}\,N_B + D_{A,iL}\,S^K_{ij}\,\frac{\partial N_B}{\partial Y_L} ,
   \qquad
   \frac{\partial g_{ijL}}{\partial(\partial\bar N_K/\partial Y_M)} = S^K_{ij}\,\delta_{LM} .

.. list-table::
   :header-rows: 1

   * - Method
     - :math:`\mathbb C`
     - :math:`S^K_{ij}`
     - :math:`\partial g_{ijL}/\partial\bar N_K`
   * - NSNI
     - :math:`\partial\boldsymbol\tau/\partial\Delta\boldsymbol F`
     - 0
     - 0
   * - GE-NSNI
     - :math:`\partial\boldsymbol\tau/\partial\Delta\boldsymbol F`
     - :math:`\partial\tau_{ij}/\partial\bar N_K`
     - 0
   * - DH-NSNI
     - :math:`(1-\omega)\,\partial\bar{\boldsymbol\tau}/\partial\Delta\boldsymbol F`
     - :math:`-r_K\,\tau_{ij}`
     - :math:`-r_K\,g_{ijL}`, with the current :math:`r_K`
   * - V-NSNI
     - :math:`(\theta/\Delta t)\,\mathbb C^+`
     - 0
     - 0

With fixed tangents, i.e. held ones or those of the last accepted state, the stiffness is complete, except for the
derivative of the rotation :math:`\Delta\boldsymbol R` of a stored stress gradient, which is omitted. With the current
tangents, their derivatives are omitted as well, since the material interface does not provide them.

Explicit dynamics
-----------------

The stored stress gradients add their stiffness to that of the particle, :math:`\boldsymbol K`; V-NSNI adds a damping
:math:`\boldsymbol C`. Both lower the critical time step, the damping the more, the larger the second gradients of the shape functions are: choose the support
wide enough that a stretched particle keeps its cover of kernel functions. The explicit scheme takes the damping at the
velocity of the last half step, and is stable for

.. math::

   \lambda_\mathrm{max}\left( \Delta t^2\,\boldsymbol M^{-1}\boldsymbol K
   + 2\,\Delta t\,\boldsymbol M^{-1}\boldsymbol C \right) \le 4 .

A particle tells the visitor of its stiffness in which rows its stabilization is a damping
(``StiffnessVisitor::setNumberOfDampedRowsPerNode``; it is always a stiffness in the rows of the nonlocal fields), and
``addBoundOfAbsoluteStiffnessTimes`` returns the bounds of :math:`\boldsymbol K` and :math:`\boldsymbol C` separately
(:doc:`meshfreeparticles`). They bound the stiffness of the section above, without the omitted derivatives.

Both bounds are taken before the increment, at a zero increment from the accepted state. The stiffness, and the damping
with the current tangent, take the material tangent of this zero increment, since that of the increment itself is not
known yet. For a material that yields, it is usually the elastic one. An increment may still be stiffer than this
estimate, for example where a crack closes or, in single directions, where a material with a non-associated flow rule or
with softening yields. The Courant number of the host has to provide the margin, for :math:`\boldsymbol K` as for
:math:`\boldsymbol C`.

Properties and state variables
------------------------------

.. list-table::
   :header-rows: 1

   * - Property
     - Meaning
     - Default
   * - ``NSNI relaxation time``
     - V-NSNI only: the relaxation time :math:`\theta`
     - :math:`h/c` in the explicit scheme; none in the implicit scheme, where it has to be set
   * - ``NSNI current tangent``
     - 1 for the material tangents of the current state, 0 for those of the last accepted state (not for a stored stress
       gradient in the explicit scheme)
     - 1; for V-NSNI in the implicit scheme none: it has to be set, usually to 0
   * - ``NSNI held tangent``
     - NSNI, GE-NSNI and DH-NSNI only, set by a solver that works in passes, not by the user: the material tangents that
       are held until the property is set again, 1 for those of the last accepted state, 2 for those of the state
       evaluated last, 0 for none
     - 0

The properties follow those of the SQCNI particle. ``setProperties()`` sets all of them, so that no default is left.
The state variables follow them as well:

.. list-table::
   :header-rows: 1

   * - State
     - Meaning
   * - ``NSNI stress gradient``
     - :math:`\partial\tau_{ij}/\partial x_k` at the index :math:`k + n_\mathrm{dim}\,(j + n_\mathrm{dim}\,i)`
   * - ``NSNI work``
     - the work of the stabilization forces of the momentum balance, summed over the increments, with the mean of the
       forces at both ends of an increment; the stabilization of the nonlocal fields is not included. For NSNI and
       GE-NSNI it is the energy stored in the stabilization as long as the particle is elastic; once it yields or
       softens, the energy lost or created by the change of its tangent is included. For DH-NSNI, the energy lost with
       the damage is included. For V-NSNI it is the energy dissipated by the stabilization. The mean of the forces is an approximation: the sum may decrease in a single increment in which
       the motion reverses, although the force at the end of every increment opposes that increment.
   * - ``NSNI tangent``
     - the material tangents of the last accepted state. NSNI: :math:`\partial\tau_{ij}/\partial\Delta F_{mM}` at the
       index :math:`M + n_\mathrm{dim}\,(m + n_\mathrm{dim}\,(j + n_\mathrm{dim}\,i))`. GE-NSNI: the same, followed by
       :math:`\partial\tau_{ij}/\partial\bar N_K` for each nonlocal field. DH-NSNI:
       :math:`\partial\bar\tau_{ij}/\partial\Delta F_{mM}`, followed by :math:`r_K` for each nonlocal field. V-NSNI: the
       positive part :math:`\mathbb C^{+,n}_{ijmM}`
   * - ``NSNI effective stress gradient``
     - DH-NSNI only: :math:`\partial\bar\tau_{ij}/\partial x_k`, with the index of ``NSNI stress gradient``
   * - ``NSNI nonlocal second gradient``
     - gradient-enhanced particles only: the accumulated second gradient :math:`\Gamma^K_{IL}` of the nonlocal field
       :math:`K` at the index :math:`L + n_\mathrm{dim}\,(I + n_\mathrm{dim}\,K)`

Adding another stress gradient
------------------------------

A method is a class template of the spatial dimension and of the number of nonlocal fields, with the members that the
concept ``NSNI::StressGradientMethod`` lists. ``NSNI::ViscousStressGradient`` is a short example without a history,
``NSNI::DegradedStressGradient`` one with a history, held tangents and the damage of the material.

1. Write the class in a header of its own, ``MarmotNSNI...StressGradient.h``. Derive it from ``NSNI::HeldTangents`` if
   an implicit increment is to be solved in passes with it.
2. Say what it is: ``isDamping`` tells to which of the two bounds of the time step its modulus belongs, ``needsDamage``
   whether the material has to have the state ``omega``.
3. Compute the stress gradient in ``evaluateIncrement()``. The particle calls it in every evaluated increment with
   ``NSNI::IncrementOfParticle``: the stress, its tangents, the gradients of the increment, the stored stress gradient,
   the time increment, the nonlocal fields and the damage.
4. Return ``NSNI::StressGradientOfIncrement``. Always set ``g`` and ``modulus``. Set the derivatives with respect to the
   nonlocal fields and ``relativeDamageGradient`` if the equation of the stress gradient contains them, and
   ``g_withCurrentTangents`` if the forces took other tangents than those of the current state.
5. Keep what a later increment needs in state variables: ``nStateVars`` is their number, ``initialize()`` sets them, and
   ``getStateView()`` makes them available by their names.
6. Name the properties in ``getPropertyNames()`` and take them in ``setProperty()``.
   ``checkPropertiesOfImplicitScheme()`` and ``checkPropertiesOfExplicitScheme()`` throw a ``std::logic_error`` if the
   method cannot be used in the scheme with them.
7. Register the particles with it under names of their own, e.g.
   ``ParticleSQCNIxNSNI< DisplacementParticleSQCNI< 2, 4 >, NSNI::MyStressGradient >``, in
   ``DisplacementParticleSQCNIxNSNIRegistration.cpp`` and
   ``GradientEnhancedFiniteStrainParticleSQCNIxNSNIRegistration.cpp``.
8. Test the class alone (``MarmotMeshfreeCore/test/test.cpp``) and the particles with it (the tests of the two particle
   modules), in particular the tangent. Add the method to the tables of this page and of the pages of the particles.

Implementation
--------------

.. doxygenclass:: Marmot::Discretizations::Meshfree::ParticleSQCNIxNSNI
   :allow-dot-graphs:

.. doxygenclass:: Marmot::Discretizations::Meshfree::GradientEnhancedFiniteStrainParticleSQCNIxNSNI
   :allow-dot-graphs:

.. doxygenstruct:: Marmot::Discretizations::Meshfree::NSNI::IncrementOfParticle
   :members:

.. doxygenstruct:: Marmot::Discretizations::Meshfree::NSNI::StressGradientOfIncrement
   :members:

.. doxygenconcept:: Marmot::Discretizations::Meshfree::NSNI::StressGradientMethod

.. doxygenclass:: Marmot::Discretizations::Meshfree::NSNI::SummedStressGradient
   :allow-dot-graphs:
   :members:

.. doxygentypedef:: Marmot::Discretizations::Meshfree::NSNI::SummedStressGradientOfDeformation

.. doxygentypedef:: Marmot::Discretizations::Meshfree::NSNI::SummedStressGradientOfAllFields

.. doxygenclass:: Marmot::Discretizations::Meshfree::NSNI::DegradedStressGradient
   :allow-dot-graphs:
   :members:

.. doxygenclass:: Marmot::Discretizations::Meshfree::NSNI::HeldTangents
   :members:

.. doxygenclass:: Marmot::Discretizations::Meshfree::NSNI::ViscousStressGradient
   :allow-dot-graphs:
   :members:
