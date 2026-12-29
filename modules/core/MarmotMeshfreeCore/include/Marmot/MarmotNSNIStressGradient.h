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
#include "Marmot/MarmotJournal.h"
#include "Marmot/MarmotUtils.h"
#include <Eigen/Eigenvalues>
#include <Eigen/SVD>
#include <algorithm>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>
/* Fastor/Fastor.h ends with `#pragma warning( default : ... )`; scope it so it neither overrides the build's warning
 * flags nor leaks into consumers. */
#ifdef _MSC_VER
#  pragma warning( push )
#endif
#include <Fastor/Fastor.h>
#ifdef _MSC_VER
#  pragma warning( pop )
#endif

/**
 * @file MarmotNSNIStressGradient.h
 * @brief The stress gradient of the naturally stabilized nodal integration (NSNI): one class per method.
 *
 * @details NSNI adds to the force of a node the second-order term of a Taylor expansion about the particle center,
 * which needs the gradient of the Kirchhoff stress in the particle (ParticleSQCNIxNSNI). All methods write the one at
 * the end of an increment as
 * @f[
 *   \boldsymbol{g}_{n+1} = \underbrace{\hat{\boldsymbol{g}}( \boldsymbol{g}_n )}_{\text{carriedOver}} +
 *   \underbrace{\mathbb{C}}_{\text{modulus}} : \boldsymbol{H} , \qquad
 *   g_{ijK} = \frac{\partial \tau_{ij}}{\partial Y_K} , \qquad
 *   H_{mMK} = \frac{\partial^2 \Delta u_m}{\partial Y_M\, \partial Y_K} ,
 * @f]
 * with the second gradient @f$ \boldsymbol{H} @f$ of the displacement increment and @f$ ( \mathbb{C} : \boldsymbol{H}
 * )_{ijK} = \mathbb{C}_{ijmM}\, H_{mMK} @f$. They differ in these two terms only:
 *  - StoredStressGradient (NSNI) carries @f$ \boldsymbol{g}_n @f$ over, rotated with the increment. Its modulus is the
 *    tangent of the material.
 *  - ViscousStressGradient (V-NSNI) carries nothing over. Its modulus is @f$ \theta / \Delta t @f$ times the positive
 *    part of the tangent of the material.
 *
 * The stress is expanded in the deformation gradient only. In a gradient-enhanced particle it depends on a nonlocal
 * field as well; the gradient of this field is not included in @f$ \boldsymbol{g} @f$.
 *
 * A further method is a further class with the same members. Its evaluateIncrement() takes the increment of the
 * particle (IncrementOfParticle) and returns the two terms (TermsOfStressGradient). A method keeps what it needs in a
 * later increment in its state variables only: the particle puts them back after a zero increment that describes its
 * stiffness, and a host saves them and restarts from them.
 */
namespace Marmot::Discretizations::Meshfree::NSNI {

  /**
   * @brief What a stress gradient may take from the undeformed particle.
   * @tparam nDim Spatial dimension.
   */
  template < int nDim >
  struct UndeformedParticle {
    /// The tangent of the undeformed material, @f$ \partial \tau_{ij} / \partial \Delta F_{kL} @f$.
    Fastor::Tensor< double, nDim, nDim, nDim, nDim > dTau_dDeltaF;
    /// The second moments @f$ \boldsymbol{M}_0 @f$ of the undeformed domain about its centroid.
    Fastor::Tensor< double, nDim, nDim > secondMoments;
    double                               density; ///< the density @f$ \rho_0 @f$
    double                               volume;  ///< the volume @f$ V_0 @f$ of the domain
  };

  /**
   * @brief What a stress gradient may take from an increment of the particle, from the last accepted configuration @f$
   * \boldsymbol{Y} @f$ to the current one @f$ \boldsymbol{x} @f$.
   * @tparam nDim Spatial dimension.
   */
  template < int nDim >
  struct IncrementOfParticle {
    /// The tangent of the material in the current state, @f$ \partial \tau_{ij} / \partial \Delta F_{mM} @f$.
    const Fastor::Tensor< double, nDim, nDim, nDim, nDim >& dTau_dDeltaF;
    /// The deformation gradient of the increment, @f$ \Delta\boldsymbol{F} = \partial \boldsymbol{x} / \partial
    /// \boldsymbol{Y} @f$.
    const Fastor::Tensor< double, nDim, nDim >& dx_dY;
    /// Its inverse, @f$ \partial \boldsymbol{Y} / \partial \boldsymbol{x} @f$.
    const Fastor::Tensor< double, nDim, nDim >& dY_dx;
    /// The stress gradient of the last accepted state, @f$ \boldsymbol{g}_n @f$.
    const Fastor::Tensor< double, nDim, nDim, nDim >& g_n;
    double                                            dT; ///< the time increment @f$ \Delta t @f$
  };

  /**
   * @brief The two terms of the stress gradient at the end of an increment, @f$ \boldsymbol{g}_{n+1} =
   * \hat{\boldsymbol{g}} + \mathbb{C} : \boldsymbol{H} @f$.
   * @tparam nDim Spatial dimension.
   */
  template < int nDim >
  struct TermsOfStressGradient {
    /// @f$ \hat{\boldsymbol{g}} @f$, what is left of the stress gradient of the last accepted state.
    Fastor::Tensor< double, nDim, nDim, nDim > carriedOver;
    /// @f$ \mathbb{C} @f$, the derivative of the stress gradient with respect to the second gradient @f$ \boldsymbol{H}
    /// @f$ of the displacement increment.
    Fastor::Tensor< double, nDim, nDim, nDim, nDim > modulus;
  };

  /**
   * @brief The rotation of the polar decomposition, @f$ \boldsymbol{F} = \boldsymbol{R}\,\boldsymbol{U} @f$.
   * @tparam nDim Spatial dimension.
   * @param[in] F The gradient of a motion, with a positive determinant.
   * @return @f$ \boldsymbol{R} @f$.
   */
  template < int nDim >
  Fastor::Tensor< double, nDim, nDim > rotationOf( const Fastor::Tensor< double, nDim, nDim >& F )
  {
    using Matrix = Eigen::Matrix< double, nDim, nDim, Eigen::RowMajor >;
    const Eigen::JacobiSVD< Matrix, Eigen::ComputeFullU | Eigen::ComputeFullV > svd( Matrix( F.data() ) );
    const Matrix R = svd.matrixU() * svd.matrixV().transpose();
    return Fastor::Tensor< double, nDim, nDim >( R.data() );
  }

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
   * @class Marmot::Discretizations::Meshfree::NSNI::StoredStressGradient
   * @brief NSNI, the stress gradient of Hillman and Chen (IJNME 107, 2016): a state that follows the material.
   *
   * @details
   * @f[
   *   \boldsymbol{g}_{n+1} = \Delta\boldsymbol{R}\, \boldsymbol{g}_n\, \Delta\boldsymbol{R}^\mathsf{T} +
   *   \frac{\partial \boldsymbol{\tau}}{\partial \Delta\boldsymbol{F}} : \boldsymbol{H} ,
   * @f]
   * with the rotation @f$ \Delta\boldsymbol{R} @f$ of the increment (rotationOf()). The stabilization is a stiffness:
   * it stores energy and pushes a zero-energy mode back. The method is made for elastic and hardening materials under
   * monotonic loading. The stored stress gradient does not follow the yield surface: what was stored with the elastic
   * tangent @f$ \mathbb{C}^\mathrm{e} @f$ and is released with the elastoplastic one @f$ \mathbb{C}^\mathrm{ep} @f$
   * returns @f$ \frac{1}{2} \boldsymbol{H} : (\mathbb{C}^\mathrm{e} - \mathbb{C}^\mathrm{ep}) : \boldsymbol{H} @f$
   * more work than was put in. For softening materials, and for impact or cyclic loading of materials that yield, use
   * ViscousStressGradient, which stores nothing.
   *
   * @tparam nDim Spatial dimension.
   */
  template < int nDim >
  class StoredStressGradient {
    using Tensor2 = Fastor::Tensor< double, nDim, nDim >;             ///< second-order tensor
    using Tensor3 = Fastor::Tensor< double, nDim, nDim, nDim >;       ///< third-order tensor
    using Tensor4 = Fastor::Tensor< double, nDim, nDim, nDim, nDim >; ///< fourth-order tensor

  public:
    /// The stabilization is a stiffness, not a damping (StiffnessVisitor::setNumberOfDampedRowsPerNode()).
    static constexpr bool isDamping = false;

    /// The number of own state variables: none, the particle keeps the stress gradient.
    static constexpr int nStateVars = 0;

    /// @brief Names of the properties. @return None.
    static std::vector< std::string > getPropertyNames() { return {}; }

    /// @brief Set a property: there is none, the particle does not call it.
    void setProperty( const std::string&, double ) {}

    /// @brief Check the properties before an evaluation in the implicit scheme: there are none.
    void checkPropertiesOfImplicitScheme() const {}

    /**
     * @brief The terms of the stress gradient: the stored one, rotated with the increment, @f$ \Delta R_{ik}\, \Delta
     * R_{jl}\, g_{klK} @f$, and the tangent of the material as the modulus.
     * @param[in] state Not used: the method has no state variables of its own.
     * @param[in] increment The increment.
     * @return The two terms.
     */
    TermsOfStressGradient< nDim > evaluateIncrement( [[maybe_unused]] double*           state,
                                                     const IncrementOfParticle< nDim >& increment ) const
    {
      using namespace Marmot::Math::Tensors::FastorIndices;
      const Tensor2 R     = rotationOf< nDim >( increment.dx_dY );
      const Tensor3 R_x_g = Fastor::einsum< ik, klK >( R, increment.g_n );
      return { Fastor::einsum< jl, ilK, to_ijK >( R, R_x_g ), increment.dTau_dDeltaF };
    }
  };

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
   * property has to be set (checkPropertiesOfImplicitScheme()).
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
   */
  template < int nDim >
  class ViscousStressGradient {
    using Tensor2 = Fastor::Tensor< double, nDim, nDim >;             ///< second-order tensor
    using Tensor3 = Fastor::Tensor< double, nDim, nDim, nDim >;       ///< third-order tensor
    using Tensor4 = Fastor::Tensor< double, nDim, nDim, nDim, nDim >; ///< fourth-order tensor

  public:
    /// The stabilization is a damping (StiffnessVisitor::setNumberOfDampedRowsPerNode()).
    static constexpr bool isDamping = true;

    /// The number of own state variables: @f$ \mathbb{C}^{+,n} @f$, the positive part at the last accepted state.
    static constexpr int nStateVars = nDim * nDim * nDim * nDim;

    /// Name of this state (Particle::getStateView()).
    inline static const std::string stateName = "NSNI tangent";

    /// Name of the property that sets the relaxation time.
    inline static const std::string relaxationTimeName = "NSNI relaxation time";

    /// Name of the property that chooses the material tangent.
    inline static const std::string currentTangentName = "NSNI current tangent";

    /// @brief Names of the properties. @return "NSNI relaxation time" and "NSNI current tangent".
    static std::vector< std::string > getPropertyNames() { return { relaxationTimeName, currentTangentName }; }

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
        if ( value != 0.0 && value != 1.0 )
          throw std::invalid_argument( Marmot::Utilities::MakeString()
                                       << __PRETTY_FUNCTION__ << ": the property \"" << name
                                       << "\" must be 0 or 1, but is " << value );
        _takesCurrentTangent = value == 1.0;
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
     * @brief The terms of the stress gradient: nothing is carried over, and the modulus is @f$ \theta / \Delta t\;
     * \mathbb{C}^+ @f$, with the material tangent that is set (see the class). An increment without time has no rate,
     * and is not damped.
     * @param[in,out] state The nStateVars state variables: @f$ \mathbb{C}^{+,n} @f$, replaced by @f$
     * \mathbb{C}^{+,n+1} @f$.
     * @param[in] increment The increment.
     * @return The two terms.
     */
    TermsOfStressGradient< nDim > evaluateIncrement( double* state, const IncrementOfParticle< nDim >& increment ) const
    {
      using namespace Marmot::Math::Tensors::FastorIndices;

      const Tensor4 positivePart_n( static_cast< const double* >( state ) );
      const Tensor4 positivePart_np = positivePartOfCurrentTangent< nDim >( increment.dTau_dDeltaF, increment.dx_dY );
      std::copy_n( positivePart_np.data(), nStateVars, state ); // for the next increment

      if ( increment.dT <= 0.0 )
        return { Tensor3( 0.0 ), Tensor4( 0.0 ) };

      const double theta_dT = relaxationTime() / increment.dT;
      if ( _takesCurrentTangent.value_or( true ) )
        // C_ijmM = theta / dT C^{+,n+1}_ijml dY_M / dx_l
        return { Tensor3( 0.0 ), theta_dT * Fastor::einsum< ijml, Ml, to_ijmM >( positivePart_np, increment.dY_dx ) };
      // C_ijmM = theta / dT C^{+,n}_ijmM
      return { Tensor3( 0.0 ), theta_dT * positivePart_n };
    }

  private:
    std::optional< double > _relaxationTime;      ///< the relaxation time, if it was set
    std::optional< bool >   _takesCurrentTangent; ///< the state of the material tangent, if it was set
    double                  _timeOfWave = 0.0;    ///< @f$ h / c @f$, from initialize()
  };

} // namespace Marmot::Discretizations::Meshfree::NSNI
