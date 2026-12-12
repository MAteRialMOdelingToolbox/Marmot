/* ---------------------------------------------------------------------
 *                                       _
 *  _ __ ___   __ _ _ __ _ __ ___   ___ | |_
 * | '_ ` _ \ / _` | '__| '_ ` _ \ / _ \| __|
 * | | | | | | (_| | |  | | | | | | (_) | |_
 * |_| |_| |_|\__,_|_|  |_| |_| |_|\___/ \__|
 *
 * Unit of Strength of Materials and Structural Analysis
 * University of Innsbruck
 * 2020 - today
 *
 * festigkeitslehre@uibk.ac.at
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

#pragma once
#include "Marmot/MarmotConstants.h"
#include "Marmot/MarmotMaterialHypoElasticAD.h"
#include "Marmot/MarmotMath.h"
#include <Eigen/src/Core/Map.h>

namespace Marmot::Materials {
  /**
   * @brief Implementation of a isotropic J2-plasticity  material
   * for 3D stress states using automatic differentiation.
   */
  class ADVonMises : public Marmot::Materials::MaterialHypoElasticAD {
  public:
    /// @brief Numerical constants for the ADVonMises return-mapping algorithm.
    struct Constants {
      /// Convergence tolerance of the inner Newton iteration on \f$g(\Delta\kappa)\f$, relative to the norm of the
      /// deviatoric trial stress: \f$|g| \leq \mathrm{tol}\, \|\boldsymbol{s}^\mathrm{trial}\|\f$. \f$g\f$ is a
      /// difference of numbers of the size of \f$\|\boldsymbol{s}^\mathrm{trial}\|\f$, so its round-off is about
      /// \f$\varepsilon \|\boldsymbol{s}^\mathrm{trial}\|\f$; an absolute tolerance cannot be met for large increments.
      static constexpr double innerNewtonTol        = 1e-12;
      static constexpr int    nMaxInnerNewtonCycles = 15; ///< Maximum number of inner Newton iterations.
    };

  public:
    using Marmot::Materials::MaterialHypoElasticAD::MaterialHypoElasticAD;

    /// @brief Young’s modulus.
    const double& E;
    /// @brief Poisson’s ratio.
    const double& nu;
    /// @brief Initial yield stress.
    const double& yieldStress;
    /// @brief First hardening parameter.
    const double& HLin;
    /// @brief Second hardening parameter.
    const double& deltaYieldStress;
    /// @brief Third hardening parameter.
    const double& delta;
    /// @brief Shear modulus.
    const double G;

    ADVonMises( const double* materialProperties, int nMaterialProperties, int materialNumber );

    double getDensity( const double* stateVars ) const override;

  protected:
    void computeStressAD( state3DAD& state, const Vector6AD& dStrain, const timeInfo& timeInfo ) const override;

    /**
     * @brief Hardening function, with the yield stress floored at zero for softening laws.
     * @tparam T Scalar type (double or an automatic differentiation type).
     * @param[in] kappa_ Hardening variable.
     * @returns Current yield stress.
     */
    template < typename T >
    T fy( T kappa_ ) const
    {
      const T res = yieldStress + HLin * kappa_ + deltaYieldStress * ( 1. - exp( -delta * kappa_ ) );
      if ( Math::Tensors::makeReal( res ) < 0. )
        return T( 0. );
      return res;
    }

    /**
     * @brief Yield function.
     * @tparam T Scalar type (double or an automatic differentiation type).
     * @param[in] rho_ Deviatoric radius (\f$\rho = ||s||\f$).
     * @param[in] kappa_ Hardening variable.
     * @returns Value of the yield function.
     */
    template < typename T >
    T f( const T rho_, const double kappa_ ) const
    {
      return rho_ - Marmot::Math::Constants::sqrt2_3 * fy( kappa_ );
    }

    /**
     * @brief Objective function for stress update algorithm.
     * @tparam T Scalar type (double or an automatic differentiation type).
     * @param[in] rhoTrial Deviatoric radius.
     * @param[in] kappa Current value of the hardening variable.
     * @param[in] deltaKappa Increment of the hardening variable.
     * @returns Value of the yield function.
     */
    template < typename T >
    T g( const T rhoTrial, const double kappa, const T deltaKappa ) const
    {
      const T kappa_ = kappa + deltaKappa;
      return rhoTrial - Marmot::Math::Constants::sqrt6 * G * deltaKappa -
             Marmot::Math::Constants::sqrt2_3 * fy( kappa_ );
    }
  };
} // namespace Marmot::Materials
