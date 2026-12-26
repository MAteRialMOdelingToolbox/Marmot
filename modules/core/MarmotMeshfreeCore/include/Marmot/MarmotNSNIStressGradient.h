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
 *   \boldsymbol{g}_{n+1} = \underbrace{\hat{\boldsymbol{g}}( \boldsymbol{g}_n )}_{\text{carriedOver()}} +
 *   \underbrace{\mathbb{A}}_{\text{modulus()}} : \nabla\nabla \Delta\boldsymbol{x} , \qquad
 *   g_{ijK} = \frac{\partial \tau_{ij}}{\partial Y_K} ,
 * @f]
 * and differ in these two terms only:
 *  - StoredStressGradient (NSNI) carries @f$ \boldsymbol{g}_n @f$ over, rotated with the increment. Its modulus is the
 *    tangent of the material.
 *  - ViscousStressGradient (V-NSNI) carries nothing over. Its modulus is @f$ \theta / \Delta t @f$ times the positive
 *    part of the tangent of the last accepted state.
 *
 * The stress is expanded in the deformation gradient only. In a gradient-enhanced particle it depends on a nonlocal
 * field as well; the gradient of this field is not included in @f$ \boldsymbol{g} @f$.
 *
 * A further method is a further class with the same members. A particle calls them in every evaluated increment in this
 * order: startIncrement(), carriedOver() and modulus(), finishIncrement().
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
   * @brief The tangent with respect to the next increment, and of it the part that dissipates.
   *
   * @details The next increment starts from the configuration at the end of this one, @f$ \Delta\boldsymbol{F}' =
   * \boldsymbol{I} @f$: with respect to it, the tangent is @f$ \partial \tau_{ij} / \partial \Delta F'_{mL} = \partial
   * \tau_{ij} / \partial \Delta F_{mM}\, \Delta F_{LM} @f$. A damping with this modulus has the power @f$
   * \dot{H}_{jiK}\, M_{KL}\, \partial \tau_{ij} / \partial \Delta F'_{mM}\, \dot{H}_{mML} @f$, a quadratic form of the
   * second gradient of the velocity @f$ \dot{\boldsymbol{H}} @f$. It is not negative for the tangent whose symmetric
   * part, as a matrix of the pairs @f$ (j, i) @f$ and @f$ (m, M) @f$, has no negative eigenvalues: this function sets
   * them to zero. A softening material has some; a stable material with a symmetric tangent has none and keeps it.
   * @tparam nDim Spatial dimension.
   * @param[in] dTau_dDeltaF The tangent of the material in this increment.
   * @param[in] dx_dY The motion of the particle in this increment, @f$ \Delta\boldsymbol{F} @f$.
   * @return The positive part.
   */
  template < int nDim >
  Fastor::Tensor< double, nDim, nDim, nDim, nDim > positivePartOfNextTangent(
    const Fastor::Tensor< double, nDim, nDim, nDim, nDim >& dTau_dDeltaF,
    const Fastor::Tensor< double, nDim, nDim >&             dx_dY )
  {
    using Matrix = Eigen::Matrix< double, nDim * nDim, nDim * nDim >;
    Matrix A     = Matrix::Zero();
    for ( int i = 0; i < nDim; i++ )
      for ( int j = 0; j < nDim; j++ )
        for ( int m = 0; m < nDim; m++ )
          for ( int L = 0; L < nDim; L++ )
            for ( int M = 0; M < nDim; M++ )
              A( j * nDim + i, m * nDim + L ) += dTau_dDeltaF( i, j, m, M ) * dx_dY( L, M );

    const Eigen::SelfAdjointEigenSolver< Matrix > eigen( 0.5 * ( A + A.transpose() ) );
    const Matrix positive = eigen.eigenvectors() * eigen.eigenvalues().cwiseMax( 0.0 ).asDiagonal() *
                            eigen.eigenvectors().transpose();

    Fastor::Tensor< double, nDim, nDim, nDim, nDim > result;
    for ( int i = 0; i < nDim; i++ )
      for ( int j = 0; j < nDim; j++ )
        for ( int m = 0; m < nDim; m++ )
          for ( int L = 0; L < nDim; L++ )
            result( i, j, m, L ) = positive( j * nDim + i, m * nDim + L );
    return result;
  }

  /**
   * @class Marmot::Discretizations::Meshfree::NSNI::StoredStressGradient
   * @brief NSNI, the stress gradient of Hillman and Chen (IJNME 107, 2016): a state that follows the material.
   *
   * @details
   * @f[
   *   \boldsymbol{g}_{n+1} = \Delta\boldsymbol{R}\, \boldsymbol{g}_n\, \Delta\boldsymbol{R}^\mathsf{T} +
   *   \frac{\partial \boldsymbol{\tau}}{\partial \Delta\boldsymbol{F}} : \nabla\nabla \Delta\boldsymbol{x} ,
   * @f]
   * with the rotation @f$ \Delta\boldsymbol{R} @f$ of the increment (rotationOf()). The stabilization is a stiffness:
   * it stores energy and pushes a zero-energy mode back. The method is made for elastic and hardening materials under
   * monotonic loading. The stored stress gradient does not follow the yield surface: what was stored with the elastic
   * tangent @f$ \mathbb{C}^\mathrm{e} @f$ and is released with the elastoplastic one @f$ \mathbb{C}^\mathrm{ep} @f$
   * returns @f$ \frac{1}{2} \boldsymbol{H} : (\mathbb{C}^\mathrm{e} - \mathbb{C}^\mathrm{ep}) : \boldsymbol{H} @f$
   * more work than was put in, with @f$ \boldsymbol{H} = \nabla\nabla \Delta\boldsymbol{x} @f$. For softening
   * materials, and for impact or cyclic loading of materials that yield, use ViscousStressGradient, which stores
   * nothing.
   *
   * @tparam nDim Spatial dimension.
   */
  template < int nDim >
  class StoredStressGradient {
    using Tensor2 = Fastor::Tensor< double, nDim, nDim >;             ///< second-order tensor
    using Tensor3 = Fastor::Tensor< double, nDim, nDim, nDim >;       ///< third-order tensor
    using Tensor4 = Fastor::Tensor< double, nDim, nDim, nDim, nDim >; ///< fourth-order tensor

  public:
    /// The stabilization is a stiffness, not a damping (StiffnessVisitor::setSecondGradientsAreDamping()).
    static constexpr bool isDamping = false;

    /// The number of own state variables: none, the particle keeps the stress gradient.
    static constexpr int nStateVars = 0;

    /// @brief Names of the properties. @return None.
    static std::vector< std::string > getPropertyNames() { return {}; }

    /// @brief Set a property: there is none, the particle does not call it.
    void setProperty( const std::string&, double ) {}

    /// @brief Check the properties before an evaluation in the implicit scheme: there are none.
    void checkPropertiesOfImplicitScheme() const {}

    /// @brief Start an increment: nothing to do.
    void startIncrement( const double*, double ) {}

    /**
     * @brief The part of the stress gradient of the last accepted state that is still there: all of it, rotated.
     * @param[in] g_n The stress gradient of the last accepted state.
     * @param[in] dx_dY The motion of the particle in the increment, @f$ \Delta\boldsymbol{F} @f$.
     * @return @f$ \Delta R_{ia}\, \Delta R_{jb}\, g_{abK} @f$.
     */
    Tensor3 carriedOver( const Tensor3& g_n, const Tensor2& dx_dY ) const
    {
      const Tensor2 R = rotationOf< nDim >( dx_dY );
      Tensor3       rotated( 0.0 );
      for ( int i = 0; i < nDim; i++ )
        for ( int j = 0; j < nDim; j++ )
          for ( int a = 0; a < nDim; a++ )
            for ( int b = 0; b < nDim; b++ )
              for ( int K = 0; K < nDim; K++ )
                rotated( i, j, K ) += R( i, a ) * R( j, b ) * g_n( a, b, K );
      return rotated;
    }

    /**
     * @brief The derivative of the stress gradient with respect to the second gradient of the increment.
     * @param[in] dTau_dDeltaF The tangent of the material in the increment.
     * @return The tangent itself.
     */
    const Tensor4& modulus( const Tensor4& dTau_dDeltaF ) const { return dTau_dDeltaF; }

    /// @brief Finish an increment: nothing to do.
    void finishIncrement( double*, const Tensor4&, const Tensor2& ) const {}
  };

  /**
   * @class Marmot::Discretizations::Meshfree::NSNI::ViscousStressGradient
   * @brief V-NSNI, a stress gradient that follows the rate of the deformation: the stabilization is a damping.
   *
   * @details
   * @f[
   *   \boldsymbol{g}_{n+1} = \frac{\theta}{\Delta t}\, \mathbb{C}^+_n : \nabla\nabla \Delta\boldsymbol{x} ,
   * @f]
   * with the relaxation time @f$ \theta @f$ and the positive part @f$ \mathbb{C}^+_n @f$ of the tangent of the last
   * accepted state (positivePartOfNextTangent(); before the first increment, of the undeformed material). Nothing is
   * stored: the stabilization slows a zero-energy mode down, takes energy from it and does not give it back, also when
   * the material softens. @f$ \mathbb{C}^+_n @f$ is fixed during an increment, so the force is linear in the second
   * gradient of the increment. It also keeps the orientation of the last accepted state: the stabilization is objective
   * and independent of the size of the increments as long as the particle rotates little in each of them.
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
    /// The stabilization is a damping (StiffnessVisitor::setSecondGradientsAreDamping()).
    static constexpr bool isDamping = true;

    /// The number of own state variables: @f$ \mathbb{C}^+_n @f$.
    static constexpr int nStateVars = nDim * nDim * nDim * nDim;

    /// Name of the property that sets the relaxation time.
    inline static const std::string relaxationTimeName = "NSNI relaxation time";

    /// @brief Names of the properties. @return "NSNI relaxation time".
    static std::vector< std::string > getPropertyNames() { return { relaxationTimeName }; }

    /**
     * @brief Set the relaxation time; from then on, the one derived from the particle is not used.
     * @param[in] name The name of the property.
     * @param[in] relaxationTime The relaxation time @f$ \theta @f$; 0 switches the stabilization off.
     * @throws std::invalid_argument for a negative or not finite time.
     */
    void setProperty( const std::string& name, double relaxationTime )
    {
      if ( !( relaxationTime >= 0.0 ) || !std::isfinite( relaxationTime ) )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": the property \"" << name
                                     << "\" must be finite and not negative, but is " << relaxationTime );
      _relaxationTime = relaxationTime;
    }

    /**
     * @brief Check the properties before an evaluation in the implicit scheme, which needs a relaxation time on the
     * time scale of the loading (see the class).
     * @throws std::logic_error if the relaxation time was not set.
     */
    void checkPropertiesOfImplicitScheme() const
    {
      if ( !_relaxationTime )
        throw std::logic_error(
          Marmot::Utilities::MakeString()
          << "set the property \"" << relaxationTimeName
          << "\" of the V-NSNI particles, e.g. to ( strength / Young's modulus ) * width of the zone in which the "
             "deformation localizes / loading velocity. Its default, the time of a wave through the particle, is made "
             "for the explicit scheme: it is so short against the loading time of an implicit analysis that the "
             "particles would hardly be stabilized" );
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
      finishIncrement( state, undeformed.dTau_dDeltaF, I );

      double stiffness = 0.0, trace = 0.0;
      for ( int k = 0; k < nDim; k++ ) {
        stiffness = std::max( stiffness, undeformed.dTau_dDeltaF( k, k, k, k ) );
        trace += undeformed.secondMoments( k, k );
      }
      if ( undeformed.density > 0.0 && stiffness > 0.0 )
        _timeOfWave = std::sqrt( 12.0 * trace / ( nDim * undeformed.volume ) * undeformed.density / stiffness );
    }

    /// @brief The relaxation time @f$ \theta @f$. @return The time that was set, otherwise @f$ h / c @f$.
    double relaxationTime() const { return _relaxationTime.value_or( _timeOfWave ); }

    /**
     * @brief Start an increment: form its modulus @f$ \theta / \Delta t\; \mathbb{C}^+_n @f$, zero for an increment
     * without time, which has no rate.
     * @param[in] state The nStateVars state variables of the last accepted state.
     * @param[in] dT The time increment.
     */
    void startIncrement( const double* state, double dT )
    {
      _modulus = dT > 0.0 ? Tensor4( relaxationTime() / dT * Tensor4( state ) ) : Tensor4( 0.0 );
    }

    /// @brief The part of the stress gradient of the last accepted state that is still there. @return None of it.
    Tensor3 carriedOver( const Tensor3&, const Tensor2& ) const { return Tensor3( 0.0 ); }

    /// @brief The derivative of the stress gradient with respect to the second gradient of the increment.
    /// @return @f$ \theta / \Delta t\; \mathbb{C}^+_n @f$, whatever the tangent of the material in the increment is.
    const Tensor4& modulus( const Tensor4& ) const { return _modulus; }

    /**
     * @brief Finish an increment: keep the positive part of its tangent for the next one.
     * @param[out] state The nStateVars state variables.
     * @param[in] dTau_dDeltaF The tangent of the material in the increment.
     * @param[in] dx_dY The motion of the particle in the increment.
     */
    void finishIncrement( double* state, const Tensor4& dTau_dDeltaF, const Tensor2& dx_dY ) const
    {
      const Tensor4 positive = positivePartOfNextTangent< nDim >( dTau_dDeltaF, dx_dY );
      std::copy_n( positive.data(), nStateVars, state );
    }

  private:
    std::optional< double > _relaxationTime;              ///< the relaxation time, if it was set
    double                  _timeOfWave = 0.0;            ///< @f$ h / c @f$, from initialize()
    Tensor4                 _modulus    = Tensor4( 0.0 ); ///< the modulus of the increment
  };

} // namespace Marmot::Discretizations::Meshfree::NSNI
