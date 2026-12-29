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
:cpp:class:`Marmot::Discretizations::Meshfree::GradientEnhancedFiniteStrainParticleSQCNIxVNSNI` derives from it and adds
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
     - stored from increment to increment
       (:cpp:class:`Marmot::Discretizations::Meshfree::NSNI::StoredStressGradient`): a stiffness
     - elastic and hardening materials under monotonic loading; displacement particles
   * - **V-NSNI**
     - ``...xVNSNI/...``
     - viscous (:cpp:class:`Marmot::Discretizations::Meshfree::NSNI::ViscousStressGradient`): a damping
     - softening materials, and impact or cyclic loading of materials that yield; displacement and gradient-enhanced
       particles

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

The stress is expanded in the deformation gradient only: where it depends on a nonlocal field as well, the gradient of
this field is not included in :math:`\boldsymbol g`.

The stress gradient
-------------------

What remains is the stress gradient :math:`\boldsymbol g` at the end of the increment. Both methods have the form

.. math::

   g_{ijK} = \hat g_{ijK} + \mathbb C_{ijmM}\,H_{mMK} , \qquad
   H_{mMK} = \sum_B \Delta q_{Bm}\,\frac{\partial^2 N_B}{\partial Y_M\,\partial Y_K} ,

with the second gradient :math:`\boldsymbol H` of the displacement increment, a part :math:`\hat{\boldsymbol g}` that is
**carried over** from the last accepted state, and a **modulus** :math:`\mathbb C`.

**NSNI** integrates the stress gradient like a hypoelastic stress. It is stored, rotates with the particle and grows by
the material tangent,

.. math::

   \hat g_{ijK} = \Delta R_{ik}\,g^n_{klK}\,\Delta R_{jl} , \qquad
   \mathbb C = \frac{\partial\boldsymbol\tau}{\partial\Delta\boldsymbol F} ,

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

**V-NSNI** stores no stress gradient. It resists the *rate* of the second gradient, with the stiffness of the material
over a relaxation time :math:`\theta`,

.. math::

   \hat{\boldsymbol g} = \boldsymbol 0 , \qquad \mathbb C = \frac{\theta}{\Delta t}\,\mathbb C^+ .

:math:`\mathbb C^+` is the positive part of the material tangent. To take it, the tangent is referred to the
configuration of its own state, written as a matrix of the pairs of indices and symmetrized; the negative eigenvalues of
this matrix are set to zero (``NSNI::positivePartOfCurrentTangent``). The stabilization therefore vanishes with the
stiffness of the material, holds no force in an open crack, and dissipates: its power is a quadratic form of
:math:`\boldsymbol H` without negative eigenvalues.

The property ``NSNI current tangent`` sets the state of the material tangent:

- **1, the current state** :math:`n+1` (default). A damping should take the tangent of the state it acts in, as the
  stress does. The positive part is taken in the current configuration :math:`\boldsymbol x` and rotates with the
  particle. Its last index is then referred to the configuration :math:`\boldsymbol Y` at the start of the increment, in
  which :math:`\boldsymbol H` is measured:

  .. math::

     \mathbb C^+_{ijmM} = \mathbb C^{+,n+1}_{ijml}\,\frac{\partial Y_M}{\partial x_l} .

  The stabilization is objective and dissipates, however large the increment is. Use it in the **explicit scheme**:
  nothing is iterated there, so there is no reason to damp with an older tangent. A particle that loses its stiffness is
  no longer damped with the stiffness it had before, and where a crack closes, the damping returns at once.
- **0, the last accepted state** :math:`n`:

  .. math::

     \mathbb C^+_{ijmM} = \mathbb C^{+,n}_{ijmM} .

  Use it in the **implicit scheme**. There, the current state is an iterate of Newton's method. The tangent of a
  material that yields differs between loading and unloading, so with the current tangent the force jumps when an
  iterate changes from one to the other, and the method may find no equilibrium. The last accepted tangent does not
  change during the iteration: the force is linear in :math:`\boldsymbol H`, and its stiffness is exact. This tangent is
  not rotated with the increment. The stabilization is therefore objective, dissipates and does not depend on the size
  of the time increments only as long as the particle rotates and deforms little in each of them.

Both values are allowed in both schemes. The implicit scheme refuses a particle for which the property is not set.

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

**Why a stiffness here and a damping for the momentum balance.** The momentum balance needs a damping because the
tangent of the material may change between storing and releasing a stress gradient, which can create energy. The averaging
has no such tangent: its modulus is the coefficient :math:`c_K`. As long as the nonlocal radius is constant, the term is
the derivative of the quadratic form

.. math::

   \psi_K = \frac{1}{2}\,c_K\,\Gamma^K_{IP}\,M^0_{PL}\,\Gamma^K_{IL} \ge 0

with respect to the nodal values: what is stored is returned, never more, and a stiffness is safe. It is the linear NSNI,
symmetric, positive semi-definite and without a parameter. A damping would only delay the alternation, not remove it: it
does not resist an alternating field that no longer changes. The state variable of the term is the accumulated second
gradient :math:`\boldsymbol\Gamma^K`, a kinematic quantity; no history of the material is stored.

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

The stiffness of the stabilization is

.. math::

   \frac{\partial f^\mathrm{stab}_{Aj}}{\partial \Delta q_{Bm}} =
   D_{A,iK}\,\mathbb C_{ijmM}\,\frac{\partial^2 N_B}{\partial Y_M\,\partial Y_K}
   - \frac{\partial Y_L}{\partial x_i}\,\frac{\partial N_B}{\partial Y_L}\,D_{A,mK}\,g_{ijK} .

For V-NSNI with the last accepted tangent it is complete, since :math:`\mathbb C^{+,n}` does not change within the
increment. With the current tangent, the derivative of the modulus
:math:`\mathbb C^{+,n+1}_{ijml}\,\partial Y_M/\partial x_l` is omitted. For NSNI the stiffness is approximate as well: the derivatives of the material tangent, which the
material interface does not provide, and of the rotation :math:`\Delta\boldsymbol R` are omitted.

Explicit dynamics
-----------------

NSNI adds a stiffness :math:`\boldsymbol K^\mathrm{stab}` and V-NSNI a damping :math:`\boldsymbol C`. Both lower the
critical time step, the damping the more, the larger the second gradients of the shape functions are: choose the support
wide enough that a stretched particle keeps its cover of kernel functions. The explicit scheme takes the damping at the
velocity of the last half step, and is stable for

.. math::

   \lambda_\mathrm{max}\left( \Delta t^2\,\boldsymbol M^{-1}\boldsymbol K
   + 2\,\Delta t\,\boldsymbol M^{-1}\boldsymbol C \right) \le 4 .

A particle tells the visitor of its stiffness in which rows its stabilization is a damping
(``StiffnessVisitor::setNumberOfDampedRowsPerNode``; it is always a stiffness in the rows of the nonlocal fields), and
``addBoundOfAbsoluteStiffnessTimes`` returns the bounds of :math:`\boldsymbol K` and :math:`\boldsymbol C` separately
(:doc:`meshfreeparticles`). They bound the stiffness of the section above,
without the omitted derivatives.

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
     - V-NSNI only: 1 for the material tangent of the current state, 0 for that of the last accepted state
     - 1 in the explicit scheme; none in the implicit scheme, where it has to be set, usually to 0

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
       forces at both ends of an increment; the stabilization of the nonlocal fields is not included. For NSNI it is
       the energy stored in the stabilization as long as the particle is elastic; once it yields or softens, the energy
       lost or created by the change of its tangent is included. For V-NSNI it is the energy dissipated by the
       stabilization. The mean of the forces is an approximation: the sum may decrease in a single increment in which
       the motion reverses, although the force at the end of every increment opposes that increment.
   * - ``NSNI tangent``
     - V-NSNI only: the positive part of the material tangent of the last accepted state, :math:`\mathbb C^{+,n}_{ijmM}`
       at the index :math:`M + n_\mathrm{dim}\,(m + n_\mathrm{dim}\,(j + n_\mathrm{dim}\,i))`
   * - ``NSNI nonlocal second gradient``
     - gradient-enhanced particles only: the accumulated second gradient :math:`\Gamma^K_{IL}` of the nonlocal field
       :math:`K` at the index :math:`L + n_\mathrm{dim}\,(I + n_\mathrm{dim}\,K)`

Adding another stress gradient
------------------------------

A method is a class template of the spatial dimension with the members of ``NSNI::StoredStressGradient``. In every
evaluated increment, the particle calls ``evaluateIncrement()`` with the increment (``NSNI::IncrementOfParticle``: the
material tangent, the deformation gradient, the stored stress gradient and the time increment), and the method returns
the two terms of the stress gradient (``NSNI::TermsOfStressGradient``: the part carried over and the modulus).
``isDamping`` tells which of the two bounds of the time step the modulus belongs to. What a method needs in a later
increment belongs in state variables, ``nStateVars`` in number, available under the name ``stateName`` and set by
``initialize()`` (see ``NSNI::ViscousStressGradient``). ``checkPropertiesOfImplicitScheme()`` refuses a particle whose
properties are not set for the implicit scheme.
``ParticleSQCNIxNSNI< DisplacementParticleSQCNI< 2, 4 >, NSNI::MyStressGradient >`` is then a particle with it, to be
registered under a name of its own.

Implementation
--------------

.. doxygenclass:: Marmot::Discretizations::Meshfree::ParticleSQCNIxNSNI
   :allow-dot-graphs:

.. doxygenclass:: Marmot::Discretizations::Meshfree::GradientEnhancedFiniteStrainParticleSQCNIxVNSNI
   :allow-dot-graphs:

.. doxygenstruct:: Marmot::Discretizations::Meshfree::NSNI::IncrementOfParticle
   :members:

.. doxygenstruct:: Marmot::Discretizations::Meshfree::NSNI::TermsOfStressGradient
   :members:

.. doxygenclass:: Marmot::Discretizations::Meshfree::NSNI::StoredStressGradient
   :allow-dot-graphs:
   :members:

.. doxygenclass:: Marmot::Discretizations::Meshfree::NSNI::ViscousStressGradient
   :allow-dot-graphs:
   :members:
