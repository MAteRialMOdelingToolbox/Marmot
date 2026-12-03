/* ---------------------------------------------------------------------
 *                                       _
 *  _ __ ___   __ _ _ __ _ __ ___   ___ | |_
 * | '_ ` _ \ / _` | '__| '_ ` _ \ / _ \| __|
 * | | | | | | (_| | |  | | | | | | (_) | |_
 * |_| |_| |_|\__,_|_|  |_| |_| |_|\___/ \__|
 *
 * Unit of Strength of Materials and Structural Analysis
 * University of Innsbruck,
 * 2020 - today
 *
 * festigkeitslehre@uibk.ac.at
 *
 * Alexandros Stathas alexandros.stathas@boku.ac.at
 *
 * This file is part of the MAteRialMOdellingToolbox (marmot).
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 *
 * The full text of the license can be found in the file LICENSE.md at
 * the top level directory of marmot.
 * ---------------------------------------------------------------------
 */

/**
 * @file MarmotStabilizedPressureInterfaceMaterialHypoElastic.h
 * @brief Equilibrated two-face hypoelastic interface material with an independent pressure.
 */
#pragma once

#include "Marmot/MarmotTwoFaceInterfaceMaterialHypoElastic.h"

#include <string>

namespace Marmot::Materials {

  /**
   * @brief Equilibrated two-face hypoelastic interface material whose hydrostatic pressure is an independent field.
   *
   * The material has the kinematics of EquilibratedInterfaceMaterialHypoElastic. In the incompressible limit, which
   * a von Mises layer with a vanishing hardening modulus reaches (@f$K/\mu_\mathrm{p} \sim 10^7@f$), the pressure
   * @f$K \operatorname{tr}\varepsilon@f$ of a displacement formulation multiplies a trace that is driven to zero, and
   * amplifies the discretisation error into an element-to-element pressure checkerboard. Here the pressure @f$p@f$
   * is supplied by the element as a nodal field instead, and the stress used for equilibrium is
   * @f[
   *   \tilde\sigma = \operatorname{dev}\sigma(\varepsilon) - p \, I .
   * @f]
   * The volumetric law is returned as the residual
   * @f[
   *   r_p = \langle \operatorname{tr}\Delta\varepsilon \rangle + \Delta p / K ,
   * @f]
   * where @f$\langle\cdot\rangle@f$ is the mean of the two faces, to be enforced weakly by the element. The law is
   * incremental, as the hypoelastic base materials are, so that enforcing the increment at every step is equivalent
   * to the total relation @f$p = -K \operatorname{tr}\varepsilon@f$.
   *
   * @par Restriction
   * Replacing the volumetric part of the stress is admissible only because the yield surface of the base material
   * is independent of the pressure, as the one of von Mises is: the deviatoric return map is then unaffected by
   * @f$p@f$. The bulk modulus @f$K = E / (3 (1 - 2\nu))@f$ is fixed at construction, which is exact for elasticity
   * and von Mises plasticity, but not for a base material whose volumetric stiffness changes, such as a
   * viscoelastic one.
   *
   * @par Structure of the tangent
   * @f$\tilde\sigma@f$ is linear in the stress and in @f$p@f$, so @f$\partial\tilde\sigma/\partial G =
   * P_\mathrm{dev} C@f$ and @f$\partial\tilde\sigma/\partial p = -I@f$. The traction mismatch does not depend on
   * @f$p@f$, because the term @f$-pI@f$ cancels, so that @f$\partial z/\partial p = 0@f$. The mean volumetric strain
   * does not depend on @f$z@f$, because the volumetric parts of @f$g^+@f$ and @f$g^-@f$ cancel in the mean, so that
   * @f$\partial r_p/\partial z = 0@f$. The coupling to the pressure is therefore purely geometric.
   *
   * @par Local solve
   * The local solve of TwoFaceInterfaceMaterialHypoElastic, on the traction mismatch of the deviators.
   *
   * @par State
   * The pressure is a field of the element, which hands its total value and its increment to the material; the
   * material keeps no pressure of its own.
   */
  class StabilizedPressureInterfaceMaterialHypoElastic : public TwoFaceInterfaceMaterialHypoElastic {

  public:
    /**
     * @brief Construct the material from a registered hypoelastic material.
     *
     * E and nu also define the bulk modulus of the volumetric law.
     *
     * @param[in] materialName name of the base material, registered in the MaterialHypoElasticFactory
     * @param[in] matProperties_ material properties [E, nu, h, properties of the base material...]
     * @param[in] nMaterialProperties_ number of material properties, at least three
     * @param[in] materialNumber_ number of the material
     *
     * @throws std::invalid_argument if fewer than three properties are given, if h is not positive, if nu is 0.5, or
     * if the base material is not registered
     */
    StabilizedPressureInterfaceMaterialHypoElastic( const std::string& materialName,
                                                    const double*      matProperties_,
                                                    int                nMaterialProperties_,
                                                    int                materialNumber_ );

    /**
     * @brief Result of a stress update: the generalized stress, computed from @f$\tilde\sigma@f$, and the volumetric
     * residual.
     */
    struct State {
      Tensor3d  generalizedForce;   ///< output: generalized force, conjugate to the jump w = u+ - u-
      Tensor33d surfaceStressPlus;  ///< output: generalized surface resultant, conjugate to A+
      Tensor33d surfaceStressMinus; ///< output: generalized surface resultant, conjugate to A-
      double    volumetricResidual; ///< output: r_p = <tr dEps> + dp / K
      double*   stateVars;          ///< state variables, at the beginning of the increment on entry, updated on exit
    };

    /**
     * @brief Tangent after the static condensation of z, over the generalized strain x = (w, A+, A-) and the
     * pressure.
     *
     * The blocks over x are those of TwoFaceInterfaceMaterialHypoElastic::Tangents, built from @f$P_\mathrm{dev}
     * C@f$. The blocks of the pressure are purely geometric.
     */
    struct Tangents : TwoFaceInterfaceMaterialHypoElastic::Tangents {
      Tensor3d  Q_wp;  ///< d(f)/d(p), 3x1
      Tensor33d Q_App; ///< d(S+)/d(p), 9x1
      Tensor33d Q_Amp; ///< d(S-)/d(p), 9x1
      Tensor3d  Q_pw;  ///< d(r_p)/d(w), 1x3
      Tensor33d Q_pAp; ///< d(r_p)/d(A+), 1x9
      Tensor33d Q_pAm; ///< d(r_p)/d(A-), 1x9
      double    Q_pp;  ///< d(r_p)/d(p) = 1 / K
    };

    /// Increment of the interface kinematics, and the independent pressure.
    struct Deformation : TwoFaceInterfaceMaterialHypoElastic::Deformation {
      double pressure;  ///< independent pressure p at the end of the increment
      double dPressure; ///< increment of the independent pressure p
    };

    /**
     * @brief Compute the generalized stress, the volumetric residual and the condensed tangent for an increment.
     *
     * @param[in,out] state generalized stress, volumetric residual and state variables
     * @param[out] tangents condensed tangent
     * @param[in] deformation increment of the interface kinematics and of the pressure
     * @param[in] timeIncrement time and time increment
     *
     * @throws std::invalid_argument if the interface normal is zero, or if the connector between the faces has no
     * positive normal component
     */
    void computeStress( State&               state,
                        Tangents&            tangents,
                        const Deformation&   deformation,
                        const TimeIncrement& timeIncrement );

  protected:
    double bulkModulus; ///< bulk modulus K of the layer, from E and nu
  };

} // namespace Marmot::Materials
