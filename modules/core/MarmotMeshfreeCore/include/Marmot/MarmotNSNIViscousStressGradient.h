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

#include "Marmot/MarmotFastorTensorBasics.h"
#include "Marmot/MarmotNSNIStressGradient.h"
#include "Marmot/MarmotUtils.h"
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

/**
 * @file MarmotNSNIViscousStressGradient.h
 * @brief V-NSNI, the naturally stabilized nodal integration with a viscous stress gradient. See
 * MarmotNSNIStressGradient.h for what all methods share.
 */
namespace Marmot::Discretizations::Meshfree::NSNI {

  /**
   * @brief The positive part of the material tangent, in the current configuration: the part that dissipates.
   *
   * @details The material gives its tangent with respect to the increment @f$ \Delta\boldsymbol{F} @f$ from the last
   * accepted configuration. With respect to a further increment @f$ \Delta\boldsymbol{F}' @f$ from the current one, it
   * is @f$ \partial \tau_{ij} / \partial \Delta F'_{mL} = \partial \tau_{ij} / \partial \Delta F_{mM}\, \Delta F_{LM}
   * @f$. A damping with this modulus has the power @f$
   * \dot{H}_{jiK}\, M_{KL}\, \partial \tau_{ij} / \partial \Delta F'_{mM}\, \dot{H}_{mML} @f$, a quadratic form of the
   * second gradient of the velocity @f$ \dot{\boldsymbol{H}} @f$. It is not negative for the tangent whose symmetric
   * part, as a matrix of the pairs @f$ (j, i) @f$ and @f$ (m, M) @f$, has no negative eigenvalues: this function sets
   * them to zero. A softening material has some; a stable material with a symmetric tangent has none and keeps it.
   * @tparam nDim Spatial dimension.
   * @param[in] dTau_dDeltaF The tangent of the material in the current state.
   * @param[in] dx_dY The deformation gradient of the increment, @f$ \Delta\boldsymbol{F} @f$.
   * @return The positive part.
   */
  template < int nDim >
  Fastor::Tensor< double, nDim, nDim, nDim, nDim > positivePartOfCurrentTangent(
    const Fastor::Tensor< double, nDim, nDim, nDim, nDim >& dTau_dDeltaF,
    const Fastor::Tensor< double, nDim, nDim >&             dx_dY )
  {
    using namespace Marmot::Math::Tensors::FastorIndices;
    using Tensor4 = Fastor::Tensor< double, nDim, nDim, nDim, nDim >;
    using Matrix  = Eigen::Matrix< double, nDim * nDim, nDim * nDim, Eigen::RowMajor >;

    // d tau_ij / d Delta F'_mL with the indices in the order (j, i, m, L): its data is the matrix of the pairs
    const Tensor4 currentTangent = Fastor::einsum< ijmM, LM, to_jimL >( dTau_dDeltaF, dx_dY );
    const Matrix  A( currentTangent.data() );

    const Eigen::SelfAdjointEigenSolver< Matrix > eigen( 0.5 * ( A + A.transpose() ) );
    const Matrix positive = eigen.eigenvectors() * eigen.eigenvalues().cwiseMax( 0.0 ).asDiagonal() *
                            eigen.eigenvectors().transpose();

    return Fastor::permute< Fastor::Index< 1, 0, 2, 3 > >( Tensor4( positive.data() ) );
  }

  /**
   * @class Marmot::Discretizations::Meshfree::NSNI::ViscousStressGradient
   * @brief V-NSNI, a stress gradient that follows the rate of the deformation: the stabilization is a damping.
   *
   * @details
   * @f[
   *   \boldsymbol{g}_{n+1} = \frac{\theta}{\Delta t}\, \mathbb{C}^+ : \boldsymbol{H} ,
   * @f]
   * with the relaxation time @f$ \theta @f$ and the positive part @f$ \mathbb{C}^+ @f$ of the tangent of the material
   * (positivePartOfCurrentTangent()). Nothing is stored: the stabilization slows a zero-energy mode down, takes energy
   * from it and does not give it back, also when the material softens.
   *
   * **The material tangent.** The property "NSNI current tangent" sets the state it is taken of:
   *  - 1 (default), for the explicit scheme: the current state, @f$ \mathbb{C}^+_{ijmM} =
   *    \mathbb{C}^{+,n+1}_{ijml}\, \partial Y_M / \partial x_l @f$.
   *  - 0, for the implicit scheme: the last accepted state, @f$ \mathbb{C}^+ = \mathbb{C}^{+,n} @f$ (before the first
   *    increment, the undeformed particle). It does not change while Newton's method iterates.
   *
   * The reasons are on the page "Naturally Stabilized Nodal Integration". The implicit scheme has no default: the
   * property has to be set (checkPropertiesOfImplicitScheme()). The tangent is not held in passes (NoHeldTangents):
   * that of the last accepted state is the same in the whole increment, and that of the current state is taken in
   * every iterate.
   *
   * **The relaxation time.** In the explicit scheme, @f$ \theta = h / c @f$ unless it is set, the time a wave takes
   * through the particle: the periods of the zero-energy modes are of this order, so they decay within a few such times
   * for any particle size. The size @f$ h = \sqrt{12\, \mathrm{tr}\boldsymbol{M}_0 / (n_\mathrm{dim} V_0)} @f$ (the
   * edge of a square or a cube) follows from the second moments, the wave speed @f$ c = \sqrt{\max_k (\partial
   * \tau_{kk} / \partial \Delta F_{kk}) / \rho_0} @f$ from the undeformed tangent.
   *
   * The implicit scheme is for loadings that are slow against this time, and with @f$ \theta = h / c @f$ a particle
   * would hardly be stabilized. There, the relaxation time has to be set (checkPropertiesOfImplicitScheme()), in the
   * time unit of the analysis: @f$ \theta = \kappa\, (f / E)\, \ell / v @f$ with @f$ \kappa \approx 1 @f$, the
   * strength @f$ f @f$, Young's modulus @f$ E @f$, the velocity @f$ v @f$ of the loading and the width @f$ \ell @f$ of
   * the zone in which the deformation localizes. The localized deformation strains this zone at the rate @f$ v / \ell
   * @f$, and a pattern that grows at the same rate causes a stress of the order of @f$ f @f$.
   *
   * @tparam nDim Spatial dimension.
   * @tparam nNonlocal Number of nonlocal fields. The stress is expanded in the deformation gradient only.
   */
  template < int nDim, int nNonlocal = 0 >
  class ViscousStressGradient : public NoHeldTangents {
    using Tensor2 = Fastor::Tensor< double, nDim, nDim >;             ///< second-order tensor
    using Tensor4 = Fastor::Tensor< double, nDim, nDim, nDim, nDim >; ///< fourth-order tensor

  public:
    /// The stabilization is a damping (StiffnessVisitor::setNumberOfDampedRowsPerNode()).
    static constexpr bool isDamping = true;

    /// The damage of the material is not needed.
    static constexpr bool needsDamage = false;

    /// The number of own state variables: @f$ \mathbb{C}^{+,n} @f$, the positive part at the last accepted state.
    static constexpr int nStateVars = nDim * nDim * nDim * nDim;

    /// Name of the property that sets the relaxation time.
    inline static const std::string relaxationTimeName = "NSNI relaxation time";

    /// @brief Names of the properties. @return "NSNI relaxation time" and "NSNI current tangent".
    static std::vector< std::string > getPropertyNames() { return { relaxationTimeName, currentTangentName }; }

    /**
     * @brief The state variables by their name.
     * @param[in] state The nStateVars state variables.
     * @param[in] name #tangentsName, or another name.
     * @return The view, none for another name.
     */
    static std::optional< Marmot::Utilities::StateView > getStateView( double* state, const std::string& name )
    {
      if ( name == tangentsName )
        return Marmot::Utilities::StateView{ state, nStateVars };
      return std::nullopt;
    }

    /**
     * @brief Set a property.
     * @param[in] name The name of the property.
     * @param[in] value "NSNI relaxation time": the relaxation time @f$ \theta @f$; 0 switches the stabilization off,
     * and the time derived from the particle is not used any more. "NSNI current tangent": 1 for the material tangent
     * of the current state, 0 for that of the last accepted state.
     * @throws std::invalid_argument for a negative or not finite time, or a choice of the tangent that is neither 0 nor
     * 1.
     */
    void setProperty( const std::string& name, double value )
    {
      if ( name == currentTangentName ) {
        _takesCurrentTangent = choosesCurrentTangent( value );
        return;
      }
      if ( !( value >= 0.0 ) || !std::isfinite( value ) )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": the property \"" << name
                                     << "\" must be finite and not negative, but is " << value );
      _relaxationTime = value;
    }

    /**
     * @brief Check that the properties were set, before an evaluation in the implicit scheme: their defaults are made
     * for the explicit one (see the class).
     * @throws std::logic_error if one of the properties was not set.
     */
    void checkPropertiesOfImplicitScheme() const
    {
      if ( !_relaxationTime.has_value() )
        throw std::logic_error(
          Marmot::Utilities::MakeString()
          << "set the property \"" << relaxationTimeName
          << "\" of the V-NSNI particles, e.g. to ( strength / Young's modulus ) * width of the zone in which the "
             "deformation localizes / loading velocity. Its default, the time of a wave through the particle, is made "
             "for the explicit scheme: it is so short against the loading time of an implicit analysis that the "
             "particles would hardly be stabilized" );
      if ( !_takesCurrentTangent.has_value() )
        throw std::logic_error(
          Marmot::Utilities::MakeString()
          << "set the property \"" << currentTangentName
          << "\" of the V-NSNI particles, in an implicit analysis usually to 0, the material tangent of the last "
             "accepted state. Its default, that of the current state, is made for the explicit scheme: with it, the "
             "force jumps between loading and unloading, and Newton's method may not converge" );
    }

    /// @brief Check the properties before an evaluation in the explicit scheme: it takes both tangents.
    void checkPropertiesOfExplicitScheme() const {}

    /**
     * @brief Take the undeformed tangent as the one of the last accepted state, and derive the time @f$ h / c @f$; it
     * stays zero for a material without a density, which the explicit scheme cannot use.
     * @param[out] state The nStateVars state variables.
     * @param[in] undeformed The undeformed particle.
     */
    void initialize( double* state, const UndeformedParticle< nDim >& undeformed )
    {
      Tensor2 I;
      I.eye();
      const Tensor4 positive = positivePartOfCurrentTangent< nDim >( undeformed.dTau_dDeltaF, I );
      std::copy_n( positive.data(), nStateVars, state );

      double stiffness = 0.0;
      for ( int k = 0; k < nDim; k++ )
        stiffness = std::max( stiffness, undeformed.dTau_dDeltaF( k, k, k, k ) );
      const double trace = Fastor::trace( undeformed.secondMoments );
      if ( undeformed.density > 0.0 && stiffness > 0.0 )
        _timeOfWave = std::sqrt( 12.0 * trace / ( nDim * undeformed.volume ) * undeformed.density / stiffness );
    }

    /// @brief The relaxation time @f$ \theta @f$. @return The time that was set, otherwise @f$ h / c @f$.
    double relaxationTime() const { return _relaxationTime.value_or( _timeOfWave ); }

    /**
     * @brief The stress gradient @f$ \theta / \Delta t\; \mathbb{C}^+ : \boldsymbol{H} @f$, with the material tangent
     * that is set (see the class). An increment without time has no rate, and is not damped.
     * @param[in,out] state The nStateVars state variables: @f$ \mathbb{C}^{+,n} @f$, replaced by @f$
     * \mathbb{C}^{+,n+1} @f$.
     * @param[in] increment The increment.
     * @return The stress gradient and its modulus.
     */
    StressGradientOfIncrement< nDim, nNonlocal > evaluateIncrement(
      double*                                       state,
      const IncrementOfParticle< nDim, nNonlocal >& increment ) const
    {
      using namespace Marmot::Math::Tensors::FastorIndices;

      const Tensor4 positivePart_n( static_cast< const double* >( state ) );
      const Tensor4 positivePart_np = positivePartOfCurrentTangent< nDim >( increment.dTau_dDeltaF, increment.dx_dY );
      std::copy_n( positivePart_np.data(), nStateVars, state ); // for the next increment

      StressGradientOfIncrement< nDim, nNonlocal > result;
      if ( increment.dT <= 0.0 )
        return result;

      const double theta_dT = relaxationTime() / increment.dT;
      if ( _takesCurrentTangent.value_or( true ) )
        // C_ijmM = theta / dT C^{+,n+1}_ijml dY_M / dx_l
        result.modulus = theta_dT * Fastor::einsum< ijml, Ml, to_ijmM >( positivePart_np, increment.dY_dx );
      else
        // C_ijmM = theta / dT C^{+,n}_ijmM
        result.modulus = theta_dT * positivePart_n;
      result.g = Fastor::einsum< ijmM, mMK >( result.modulus, increment.H );
      return result;
    }

  private:
    std::optional< double > _relaxationTime;      ///< the relaxation time, if it was set
    std::optional< bool >   _takesCurrentTangent; ///< the state of the material tangent, if it was set
    double                  _timeOfWave = 0.0;    ///< @f$ h / c @f$, from initialize()
  };

} // namespace Marmot::Discretizations::Meshfree::NSNI
