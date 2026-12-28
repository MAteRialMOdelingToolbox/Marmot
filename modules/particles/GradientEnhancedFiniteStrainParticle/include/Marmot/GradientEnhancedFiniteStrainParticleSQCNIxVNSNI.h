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

#include "Marmot/GradientEnhancedFiniteStrainParticleSQCNI.h"
#include "Marmot/MarmotParticleSQCNIxNSNI.h"
#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <functional>
#include <string>

namespace Marmot::Discretizations::Meshfree {

  /**
   * @class Marmot::Discretizations::Meshfree::GradientEnhancedFiniteStrainParticleSQCNIxVNSNI
   * @brief The V-NSNI particle for gradient-enhanced finite-strain materials: a stabilized nodal integration of the
   * momentum balance and of the averaging of the nonlocal fields.
   *
   * @details The momentum balance is stabilized by ParticleSQCNIxNSNI with NSNI::ViscousStressGradient, since the
   * materials of these particles soften.
   *
   * **The averaging of the nonlocal fields.** The smoothed gradient of a nonlocal field that alternates from particle
   * to particle vanishes, so the gradient term of its balance does not see it. As in the linear NSNI of Hillman and
   * Chen (2016), the gradients of the field and of the test function are expanded to first order about the particle
   * center, and the second-order term of the integral over the particle is kept. It adds to the residual of the
   * nonlocal field @f$ K @f$ of node @f$ A @f$
   * @f[
   *   r^{\bar{N},\mathrm{stab}}_{AK} = c_K\, G^A_{IP}\, M^0_{PL}\, H^K_{IL} , \qquad
   *   G^A_{IP} = F_{jI}\, \frac{\partial^2 N_A}{\partial Y_j\, \partial Y_M}\, F_{MP} , \qquad
   *   \Delta H^K_{IL} = F_{jI}\, \frac{\partial^2 \Delta\bar{N}_K}{\partial Y_j\, \partial Y_M}\, F_{ML} ,
   * @f]
   * with the square @f$ c_K @f$ of the nonlocal radius, @f$ \boldsymbol{F} = \partial\boldsymbol{Y} /
   * \partial\boldsymbol{X} @f$ and the second moments @f$ \boldsymbol{M}^0 @f$ of the undeformed domain. The first
   * index is the direction of the gradient, the second one that of its expansion. The term is linear in the nonlocal
   * field, symmetric and positive semi-definite: it has no parameter and no history of the material, and it is a
   * stiffness, not a damping. The value term and the local driving force of the balance are not expanded. A linear
   * field is not affected.
   *
   * As the rest of the nonlocal balance, the term is written for the increment in the implicit scheme, @f$
   * \Delta\boldsymbol{H}^K @f$, and in total form in the explicit one: @f$ \boldsymbol{H}^K @f$ is the state variable
   * `NSNI nonlocal second gradient`, which adds up over the increments. A deactivated particle (Particle::deactivate())
   * stays in the averaging, with this term.
   *
   * @tparam nDim      Spatial dimension.
   * @tparam nVertices Number of vertices of the particle.
   * @tparam nNonlocal Number of nonlocal variables.
   * @tparam section   The section.
   */
  template < int nDim, int nVertices, int nNonlocal, Section section = Section::Cartesian >
  class GradientEnhancedFiniteStrainParticleSQCNIxVNSNI
    : public ParticleSQCNIxNSNI< GradientEnhancedFiniteStrainParticleSQCNI< nDim, nVertices, nNonlocal, section >,
                                 NSNI::ViscousStressGradient > {

    using Parent = ParticleSQCNIxNSNI< GradientEnhancedFiniteStrainParticleSQCNI< nDim, nVertices, nNonlocal, section >,
                                       NSNI::ViscousStressGradient >; ///< the particle without the additional term
    using Tensor2         = Fastor::Tensor< double, nDim, nDim >;     ///< second-order tensor
    using SecondGradients = std::array< Tensor2, nNonlocal >;         ///< a second gradient per nonlocal field

    static constexpr int nDofPerNode      = nDim + nNonlocal;         ///< dofs per node of all fields
    static constexpr int nSecondGradients = nNonlocal * nDim * nDim;  ///< components of the second gradients

    /// the name of the state of the second gradients @f$ \boldsymbol{H}^K @f$ of the nonlocal fields
    static constexpr const char* secondGradientsStateName = "NSNI nonlocal second gradient";

    double* _secondGradients = nullptr; ///< @f$ H^K_{IL} @f$ at the index @f$ L + n_\mathrm{dim} (I + n_\mathrm{dim} K)
                                        ///< @f$

    /**
     * @brief A second gradient along @f$ \boldsymbol{Y} @f$ mapped to the undeformed configuration, @f$ F_{jI}\,
     * h_{jM}\, F_{ML} @f$ (see the class).
     * @param[in] h The symmetric second gradient along @f$ \boldsymbol{Y} @f$.
     * @return The mapped one.
     */
    Tensor2 secondGradientAlongX( const Tensor2& h ) const
    {
      const Tensor2 F = this->_mp->dY_dX();
      return Tensor2( Fastor::transpose( F ) % h % F );
    }

    /**
     * @brief The second gradients of the increments of the nonlocal fields, @f$ \Delta\boldsymbol{H}^K @f$.
     * @param[in] dQ Increment of the nodal dofs, node by node.
     * @return One per nonlocal field.
     */
    SecondGradients interpolateSecondGradientsOfNonlocalIncrements( const double* dQ ) const
    {
      SecondGradients dH;
      dH.fill( Tensor2( 0.0 ) );
      for ( int B = 0; B < this->_nNodes; B++ ) {
        const Tensor2 d2N_B = this->secondGradientOfTrialFunction( B );
        for ( int K = 0; K < nNonlocal; K++ )
          dH[K] += dQ[nDofPerNode * B + nDim + K] * d2N_B;
      }
      for ( Tensor2& dH_K : dH )
        dH_K = secondGradientAlongX( dH_K );
      return dH;
    }

    /**
     * @brief Add the second gradients of an increment to the state variable.
     * @param[in] dH @f$ \Delta\boldsymbol{H}^K @f$.
     */
    void addToState( const SecondGradients& dH )
    {
      for ( int K = 0; K < nNonlocal; K++ )
        std::transform( dH[K].data(),
                        dH[K].data() + nDim * nDim,
                        _secondGradients + K * nDim * nDim,
                        _secondGradients + K * nDim * nDim,
                        std::plus<>() );
    }

    /**
     * @brief Add the term @f$ c_K\, \boldsymbol{G}^A \boldsymbol{M}^0 : \boldsymbol{H}^K @f$ to the residual of every
     * node.
     * @param[in] H The second gradients: of the increment (implicit) or the total ones (explicit).
     * @param[in,out] fInt The residual, node by node.
     */
    void addForces( const SecondGradients& H, double* fInt ) const
    {
      const auto R = this->_mp->getNonlocalRadius();
      for ( int A = 0; A < this->_nNodes; A++ ) {
        const Tensor2 G_x_M0 = secondGradientAlongX( this->secondGradientOfTrialFunction( A ) ) %
                               this->_secondMoments_Undeformed;
        for ( int K = 0; K < nNonlocal; K++ )
          fInt[nDofPerNode * A + nDim + K] += R( K ) * R( K ) * Fastor::inner( G_x_M0, H[K] );
      }
    }

  protected:
    /**
     * @brief Add the stiffness of the averaging: that of the base class and of the additional term,
     * @f$ \partial r_{AK} / \partial (\partial^2 \Delta\bar{N}_K / \partial Y_l\, \partial Y_m) = c_K\, F_{lI}\,
     * G^A_{IP}\, M^0_{PL}\, F_{mL} @f$, which is exact.
     * @param[in] A The node.
     * @param[in,out] ofNode The derivatives; the terms are added.
     */
    void addStiffnessOfTheNonlocalAveragingOfNode( int A, StiffnessOfNode< nDim, nDofPerNode >& ofNode ) const override
    {
      Parent::addStiffnessOfTheNonlocalAveragingOfNode( A, ofNode );
      const auto    R      = this->_mp->getNonlocalRadius();
      const Tensor2 F      = this->_mp->dY_dX();
      const Tensor2 G_x_M0 = secondGradientAlongX( this->secondGradientOfTrialFunction( A ) ) %
                             this->_secondMoments_Undeformed;
      const Tensor2 dr_dH = F % G_x_M0 % Fastor::transpose( F );
      for ( int K = 0; K < nNonlocal; K++ )
        for ( int l = 0; l < nDim; l++ )
          for ( int m = 0; m < nDim; m++ )
            ofNode.secondGradientBlock( l * nDim + m )( nDim + K, nDim + K ) += R( K ) * R( K ) * dr_dH( l, m );
    }

  public:
    using Parent::Parent;

    /**
     * @brief Number of state variables: those of the base class and the second gradients of the nonlocal fields.
     * @return The number of state variables.
     */
    int getNumberOfRequiredStateVars() const override
    {
      return Parent::getNumberOfRequiredStateVars() + nSecondGradients;
    }

    /**
     * @brief Assign the state variables: the second gradients of the nonlocal fields are the last ones.
     * @param[in,out] stateVars State variable vector, owned by the host.
     * @param[in] nStateVars Its size.
     */
    void assignStateVars( double* stateVars, int nStateVars ) override
    {
      const int nOfBase = nStateVars - nSecondGradients;
      _secondGradients  = stateVars + nOfBase;
      Parent::assignStateVars( stateVars, nOfBase );
    }

    /**
     * @brief States: `NSNI nonlocal second gradient`, otherwise those of the base class.
     * @param[in] stateName Name of the state.
     * @param[in] qp Evaluation point (not used).
     * @return The view on the state.
     */
    Marmot::Utilities::StateView getStateView( const std::string& stateName, int qp ) const override
    {
      if ( stateName == secondGradientsStateName )
        return { _secondGradients, nSecondGradients };
      return Parent::getStateView( stateName, qp );
    }

    /// @brief Initialize the state as the base class does, with nonlocal fields without second gradients.
    void initializeYourself() override
    {
      Parent::initializeYourself();
      std::fill_n( _secondGradients, nSecondGradients, 0.0 );
    }

    /**
     * @brief Implicit scheme: the residual and the tangent of the base class, whose tangent has the additional term
     * (addStiffnessOfTheNonlocalAveragingOfNode()), and its residual.
     * @param[in] dQ Increment of the nodal dofs, node by node.
     * @param[in,out] fInt Residual; the contribution is added.
     * @param[in,out] dFInt_ddQ Tangent; the contribution is added.
     * @param[in] timeNew Time at the end of the increment.
     * @param[in] dT Time increment.
     */
    void computePhysicsKernels( const double* dQ, double* fInt, double* dFInt_ddQ, double timeNew, double dT ) override
    {
      Parent::computePhysicsKernels( dQ, fInt, dFInt_ddQ, timeNew, dT );
      const SecondGradients dH = interpolateSecondGradientsOfNonlocalIncrements( dQ );
      addForces( dH, fInt );
      addToState( dH );
    }

    /**
     * @brief Explicit scheme: as the base class, and add the second gradients of the increment to the state variable.
     * @param[in] dQ Increment of the nodal dofs, node by node.
     * @param[in] timeNew Time at the end of the increment.
     * @param[in] dT Time increment.
     */
    void updatePhysicsExplicit( const double* dQ, double timeNew, double dT ) override
    {
      Parent::updatePhysicsExplicit( dQ, timeNew, dT );
      addToState( interpolateSecondGradientsOfNonlocalIncrements( dQ ) );
    }

    /**
     * @brief Explicit scheme: the internal force of the base class and the additional term in total form.
     * @param[in,out] fInt Internal force, node by node; the contribution is added.
     */
    void computePhysicsKernelsExplicit( double* fInt ) override
    {
      Parent::computePhysicsKernelsExplicit( fInt );
      SecondGradients H;
      for ( int K = 0; K < nNonlocal; K++ )
        H[K] = Tensor2( static_cast< const double* >( _secondGradients + K * nDim * nDim ) );
      addForces( H, fInt );
    }
  };

} // namespace Marmot::Discretizations::Meshfree
