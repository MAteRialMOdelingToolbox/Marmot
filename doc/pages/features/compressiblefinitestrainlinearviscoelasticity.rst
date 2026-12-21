Compressible Finite-Strain Linear Viscoelasticity
=================================================

A finite-strain viscoelastic material model based on a generalized Maxwell model.
The instantaneous hyperelastic response is provided by a selectable compressible
hyperelastic base potential, and the viscous contribution is formulated in terms of
the second Piola–Kirchhoff stress.

.. rubric:: Material parameters

The material parameters are provided as a flat vector with the following layout:

.. list-table::
   :header-rows: 1
   :align: left

   * - **Index**
     - **Model Parameter**
     - **Description**
   * - 0
     - hyperelasticBase
     - Hyperelastic base model selector: ``0`` = NeoHooke, ``1`` = Yeoh,
       ``2`` = MooneyRivlin, ``3`` = PenceGouNeoHooke (variant B), ``4`` = ArrudaBoyce
   * - 1
     - onlyShearCreep
     - Flag: ``1`` restricts viscoelastic creep to the isochoric / material-deviatoric part only,
       ``0`` applies creep to the full stress
   * - 2 … 2+n\ :sub:`e`\ −1
     - elastic properties
     - Elastic properties of the selected hyperelastic base model (see below)
   * - 2+n\ :sub:`e`
     - n\ :sub:`M`
     - Number of Maxwell elements
   * - 2+n\ :sub:`e`\ +1 … 2+n\ :sub:`e`\ +2n\ :sub:`M`
     - :math:`\gamma_i,\,\tau_i`
     - Pairs of relative stiffness weight :math:`\gamma_i` and relaxation time
       :math:`\tau_i` for each Maxwell element (:math:`i=1,\ldots,n_M`)
   * - 2+n\ :sub:`e`\ +1+2n\ :sub:`M` *(optional)*
     - :math:`\rho`
     - Density

.. rubric:: Elastic properties by base model

With ``onlyShearCreep = 1`` the initial compliance of the generalized Maxwell model is
:math:`\frac{1}{2G_0}\,\mathbb{I}` with the analytical initial shear modulus
:math:`G_0 = 2\left(\partial\Psi/\partial\bar I_1 + \partial\Psi/\partial\bar I_2\right)` at
:math:`\mathbf{C}=\mathbf{I}` of the selected base model.
With full creep (``onlyShearCreep = 0``) it is
:math:`\frac{1}{2G_0}\,\mathbb{I}^{\mathrm{dev}} + \frac{1}{9K_0}\,\mathbf{I}\otimes\mathbf{I}`, where the initial bulk
modulus :math:`K_0` is :math:`K` for NeoHooke and PenceGouNeoHooke and :math:`2/D_1` for the other base models.

.. list-table::
   :header-rows: 1
   :align: left

   * - **Base model**
     - **selector value**
     - **n**\ :sub:`e`
     - **Properties (in order)**
     - **Initial shear modulus** :math:`G_0`
   * - NeoHooke
     - 0
     - 2
     - :math:`K` (bulk modulus), :math:`G` (shear modulus)
     - :math:`G`
   * - Yeoh
     - 1
     - 4
     - :math:`C_{1}`, :math:`C_{2}`, :math:`C_{3}`, :math:`D_1` (volumetric compliance)
     - :math:`2C_1`
   * - MooneyRivlin
     - 2
     - 3
     - :math:`C_{1}`, :math:`C_{2}`, :math:`D_1` (volumetric compliance)
     - :math:`2(C_1+C_2)`
   * - PenceGouNeoHooke
     - 3
     - 2
     - :math:`K` (bulk modulus), :math:`G` (shear modulus)
     - :math:`G`
   * - ArrudaBoyce
     - 4
     - 3
     - :math:`\mu` (shear-modulus-like parameter), :math:`\lambda_L` (locking stretch),
       :math:`D_1` (volumetric compliance)
     - :math:`\mu\,\dfrac{3\lambda_L^2-1}{3(\lambda_L^2-1)}`

.. list-table::
   :header-rows: 1
   :align: left

   * - **State Variable**
     - **Description**
   * - ``S0_old`` (9 components)
     - Second Piola–Kirchhoff stress from the previous increment
   * - ``creepStateVars`` (9 × n\ :sub:`M` components)
     - Creep state tensors for each Maxwell element

Theory
------

The ``ArrudaBoyce`` base uses the compressible potential ``ArrudaBoyce8ChainPotential`` in
``MarmotEnergyDensityFunctions.h``: the isochoric 8-chain potential
:math:`\Psi_{\rm iso}(\bar I_1;\mu,\lambda_L)` (``Isochoric::ArrudaBoyce8ChainPotential``, see its API
documentation for the closed-form derivation and its stress-free/reduction properties) plus the volumetric term
:math:`\frac{1}{D_1}\left(\frac{J^2-1}{2}-\ln J\right)` shared with ``Yeoh`` and ``MooneyRivlin``.

The model is a finite-strain generalization of the linear viscoelastic model
described, e.g., in Liu et al. (2021). A generalized Maxwell model is employed
in which the long-term elastic part is provided by the chosen hyperelastic base
potential. When ``onlyShearCreep = 1``, the volumetric and isochoric (material-deviatoric)
contributions to the second Piola–Kirchhoff stress are separated in the deformed metric
:math:`\boldsymbol{C}`: for decoupled base potentials (``Yeoh``, ``MooneyRivlin``,
``PenceGouNeoHooke``, ``ArrudaBoyce``) the isochoric and volumetric energy potentials are
evaluated independently, and for the coupled ``NeoHooke`` base the exact material deviatoric
projection :math:`\mathrm{DEV}[\boldsymbol{S}_0] = \boldsymbol{S}_0 - \tfrac{1}{3}(\boldsymbol{S}_0 : \boldsymbol{C})\boldsymbol{C}^{-1}`
is used in closed form. Thus viscoelastic evolution acts exclusively on the shear response
without bulk-modulus pollution or spurious hydrostatic relaxation at finite strains.

The total second Piola–Kirchhoff stress reads

.. math::

   \boldsymbol{S} = \boldsymbol{S}_{\infty} + \sum_{i=1}^{n_M} \boldsymbol{h}_i,

where :math:`\boldsymbol{S}_{\infty}` is the long-term (hyperelastic) stress and
:math:`\boldsymbol{h}_i` are the non-equilibrium (viscous) overstresses of each
Maxwell element.

The evolution of each overstress is governed by

.. math::

   \dot{\boldsymbol{h}}_i + \frac{\boldsymbol{h}_i}{\tau_i}
   = \gamma_i\,\mathbb{C}_0^{-1} : \dot{\boldsymbol{S}}_0,

where :math:`\tau_i` is the relaxation time, :math:`\gamma_i` the relative
stiffness weight, :math:`\mathbb{C}_0` the instantaneous (reference) stiffness
tensor, and :math:`\boldsymbol{S}_0` the instantaneous stress.

The algorithmic update uses a mid-point rule (see Liu et al. 2021):

.. math::

   \boldsymbol{h}_i^{n+1}
   = e^{-\Delta t/\tau_i}\,\boldsymbol{h}_i^n
     + \gamma_i\,\mathbb{C}_0^{-1} :
       \frac{1 - e^{-\Delta t/\tau_i}}{\Delta t/\tau_i}\,\Delta\boldsymbol{S}_0.

Primary reference: Liu et al. 2021, *A continuum and computational framework for
viscoelastodynamics: I. Finite deformation linear models*, Comput. Meth. Appl.
Mech. Engrg. 385, 114059.

Implementation
--------------

.. doxygenclass:: Marmot::Materials::CompressibleFiniteStrainLinearViscoelasticity
   :allow-dot-graphs:
