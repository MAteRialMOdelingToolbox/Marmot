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
 * @file MarmotEquilibratedInterfaceMaterialHypoElastic.h
 * @brief Equilibrated two-face hypoelastic interface material.
 */
#pragma once

#include "Marmot/MarmotTwoFaceInterfaceMaterialHypoElastic.h"

#include <string>

namespace Marmot::Materials {

  /**
   * @brief Equilibrated two-face hypoelastic interface material.
   *
   * The normal-gradient jump @f$z = g^+ - g^-@f$ between the faces (see TwoFaceInterfaceMaterialHypoElastic) is
   * an internal variable, which is condensed at every stress update by a local Newton iteration that enforces the
   * traction equilibrium
   * @f[
   *   \sigma^+ n = \sigma^- n .
   * @f]
   * The Jacobian of the equilibrium residual @f$r(z) = t^+(z) - t^-(z)@f$ is the average one-sided acoustic tensor
   * @f$\langle Q \rangle = \tfrac{1}{2} ( n C^+ n + n C^- n )@f$. It stays invertible where @f$Q^+@f$ or @f$Q^-@f$
   * degenerates individually, for instance at yield, so only @f$\langle Q \rangle@f$ is ever inverted.
   *
   * After the local solve the generalized stress and the condensed tangent are returned. The tangent has nonzero
   * cross blocks between @f$A^+@f$ and @f$A^-@f$, which the equilibrium constraint introduces.
   */
  class EquilibratedInterfaceMaterialHypoElastic : public TwoFaceInterfaceMaterialHypoElastic {

  public:
    /**
     * @brief Construct an equilibrated interface material from a registered hypoelastic material.
     *
     * @param[in] materialName name of the base material, registered in the MaterialHypoElasticFactory
     * @param[in] matProperties_ material properties [E, nu, h, properties of the base material...]
     * @param[in] nMaterialProperties_ number of material properties, at least three
     * @param[in] materialNumber_ number of the material
     *
     * @throws std::invalid_argument if fewer than three properties are given, if h is not positive, or if the base
     * material is not registered
     */
    EquilibratedInterfaceMaterialHypoElastic( const std::string& materialName,
                                              const double*      matProperties_,
                                              int                nMaterialProperties_,
                                              int                materialNumber_ );

    /**
     * @brief Result of a stress update and the state variables of the quadrature point.
     *
     * The generalized stress is an output only: it is computed from the committed stresses of the faces, which
     * the state variables hold, and the values on entry are not read.
     */
    struct State {
      Tensor3d  generalizedForce;   ///< output: equilibrated generalized force, conjugate to the jump w = u+ - u-
      Tensor33d surfaceStressPlus;  ///< output: generalized surface resultant, conjugate to A+
      Tensor33d surfaceStressMinus; ///< output: generalized surface resultant, conjugate to A-
      double*   stateVars;          ///< state variables, at the beginning of the increment on entry, updated on exit
    };

    /**
     * @brief Compute the generalized stress and the condensed tangent for an increment.
     *
     * The local solve starts from the committed normal-gradient jump. Near perfect plasticity the nonlinear
     * condition @f$t^+(z) = t^-(z)@f$ may have no solution, so the best iterate is accepted and the global Newton
     * iteration carries the remaining imbalance.
     *
     * @param[in,out] state state variables on entry; generalized stress and updated state variables on exit
     * @param[out] tangents condensed tangent
     * @param[in] deformation increment of the interface kinematics
     * @param[in] timeIncrement time and time increment
     *
     * @throws std::invalid_argument if the interface normal is zero, or if the connector between the faces has no
     * positive normal component
     */
    void computeStress( State&               state,
                        Tangents&            tangents,
                        const Deformation&   deformation,
                        const TimeIncrement& timeIncrement );
  };

} // namespace Marmot::Materials
