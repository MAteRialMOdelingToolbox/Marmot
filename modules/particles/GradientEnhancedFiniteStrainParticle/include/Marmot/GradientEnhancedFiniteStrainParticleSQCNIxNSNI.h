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
#include <string>

namespace Marmot::Discretizations::Meshfree {

  /**
   * @class Marmot::Discretizations::Meshfree::GradientEnhancedFiniteStrainParticleSQCNIxNSNI
   * @brief A particle for gradient-enhanced finite-strain materials with a naturally stabilized nodal integration of
   * the momentum balance and of the averaging of the nonlocal fields.
   *
   * @details The momentum balance is stabilized by ParticleSQCNIxNSNI with the method @p StressGradient. The materials
   * of these particles soften: NSNI::DegradedStressGradient (DH-NSNI) and NSNI::ViscousStressGradient (V-NSNI) are made
   * for them. NSNI::SummedStressGradientOfDeformation (NSNI) and NSNI::SummedStressGradientOfAllFields (GE-NSNI) are
   * not, and fail once the damage localizes; they are here to compare with.
   *
   * **The averaging of the nonlocal fields.** The smoothed gradient of a nonlocal field that alternates from particle
   * to particle vanishes, so the gradient term of its balance does not see it. As in the linear NSNI of Hillman and
   * Chen (2016), the gradients of the field and of the test function are expanded to first order about the particle
   * center, and the second-order term of the integral over the particle is kept. It adds to the residual of the
   * nonlocal field @f$ K @f$ of node @f$ A @f$
   * @f[
   *   r^{\bar{N},\mathrm{stab}}_{AK} = c_K\, G^A_{IP}\, M^0_{PL}\, \Gamma^K_{IL} , \qquad
   *   G^A_{IP} = F_{n,jI}\, \frac{\partial^2 N_A}{\partial Y_j\, \partial Y_M}\, F_{n,MP} , \qquad
   *   \Delta \Gamma^K_{IL} = F_{n,jI}\, \frac{\partial^2 \Delta\bar{N}_K}{\partial Y_j\, \partial Y_M}\, F_{n,ML} ,
   * @f]
   * with the square @f$ c_K @f$ of the nonlocal radius, @f$ \boldsymbol{F}_n = \partial\boldsymbol{Y} /
   * \partial\boldsymbol{X} @f$ and the second moments @f$ \boldsymbol{M}^0 @f$ of the undeformed domain. The first
   * index is the direction of the gradient, the second one that of its expansion. The term is linear in the nonlocal
   * field, symmetric and positive semi-definite, and has no parameter. The value term and the local driving force of
   * the balance are not expanded. A linear field is not affected.
   *
   * The term is a stiffness, not a damping: as long as the nonlocal radius is constant, it returns what it has stored
   * and never more. The page "Naturally Stabilized Nodal Integration" of the documentation shows this, and what
   * happens if a material changes its nonlocal radius.
   *
   * As the rest of the nonlocal balance, the term is written for the increment in the implicit scheme, @f$
   * \Delta\boldsymbol{\Gamma}^K @f$, and in total form in the explicit one: @f$ \boldsymbol{\Gamma}^K @f$ is the state
   * variable `NSNI nonlocal second gradient`, which adds up over the increments. A deactivated particle
   * (Particle::deactivate()) stays in the averaging, with this term.
   *
   * @tparam nDim      Spatial dimension.
   * @tparam nVertices Number of vertices of the particle.
   * @tparam nNonlocal Number of nonlocal variables.
   * @tparam StressGradient The method, a class template of the spatial dimension and of the number of nonlocal fields.
   * @tparam section   The section.
   */
  template < int nDim,
             int nVertices,
             int nNonlocal,
             template < int, int >
             class StressGradient,
             Section section = Section::Cartesian >
  class GradientEnhancedFiniteStrainParticleSQCNIxNSNI
    : public ParticleSQCNIxNSNI< GradientEnhancedFiniteStrainParticleSQCNI< nDim, nVertices, nNonlocal, section >,
                                 StressGradient > {

    using Parent = ParticleSQCNIxNSNI< GradientEnhancedFiniteStrainParticleSQCNI< nDim, nVertices, nNonlocal, section >,
                                       StressGradient >;                     ///< stabilizes the momentum balance
    using Tensor2         = Fastor::Tensor< double, nDim, nDim >;            ///< second-order tensor
    using SecondGradients = Fastor::Tensor< double, nNonlocal, nDim, nDim >; ///< @f$ \Gamma^K_{IL} @f$ at `(K, I, L)`

    static constexpr int nDofPerNode      = nDim + nNonlocal;                ///< dofs per node of all fields
    static constexpr int nSecondGradients = nNonlocal * nDim * nDim;         ///< components of the second gradients

    /// the name of the state of the second gradients @f$ \boldsymbol{\Gamma}^K @f$ of the nonlocal fields
    static constexpr const char* secondGradientsStateName = "NSNI nonlocal second gradient";

    double* _secondGradients = nullptr; ///< @f$ \Gamma^K_{IL} @f$ at the index
                                        ///< @f$ L + n_\mathrm{dim} (I + n_\mathrm{dim} K) @f$, as in SecondGradients

    /**
     * @brief A second gradient along @f$ \boldsymbol{Y} @f$ mapped to the undeformed configuration, @f$ F_{n,jI}\,
     * h_{jM}\, F_{n,ML} @f$ (see the class).
     * @param[in] h The symmetric second gradient along @f$ \boldsymbol{Y} @f$.
     * @return The mapped one.
     */
    Tensor2 secondGradientAlongX( const Tensor2& h ) const
    {
      using namespace Marmot::Math::Tensors::FastorIndices;
      const Tensor2 F_n    = this->_mp->dY_dX();
      const Tensor2 Ft_x_h = Fastor::einsum< jI, jM >( F_n, h );
      return Fastor::einsum< IM, ML >( Ft_x_h, F_n );
    }

    /**
     * @brief The second gradient of a test function, weighted with the second moments,
     * @f$ G^A_{IP}\, M^0_{PL} @f$.
     * @param[in] d2T_dYdY The second gradient along @f$ \boldsymbol{Y} @f$.
     * @return The product, which is common to the residual and to the stiffness.
     */
    Tensor2 momentWeightedSecondGradientAlongX( const Tensor2& d2T_dYdY ) const
    {
      using namespace Marmot::Math::Tensors::FastorIndices;
      const Tensor2 G = secondGradientAlongX( d2T_dYdY );
      return Fastor::einsum< IP, PL >( G, this->_secondMoments_Undeformed );
    }

    /**
     * @brief The second gradients of the increments of the nonlocal fields, @f$ \Delta\boldsymbol{\Gamma}^K @f$.
     * @param[in] dQ Increment of the nodal dofs, node by node.
     * @return The second gradients of all nonlocal fields.
     */
    SecondGradients interpolateSecondGradientsOfNonlocalIncrements( const double* dQ ) const
    {
      using namespace Marmot::Math::Tensors::FastorIndices;
      SecondGradients dGamma( 0.0 );
      for ( int B = 0; B < this->_nNodes; B++ )
        dGamma += Fastor::einsum< i, jk >( Fastor::Tensor< double, nNonlocal >( dQ + nDofPerNode * B + nDim ),
                                           secondGradientAlongX( this->secondGradientOfTrialFunction( B ) ) );
      return dGamma;
    }

    /**
     * @brief Add the second gradients of an increment to the state variable.
     * @param[in] dGamma @f$ \Delta\boldsymbol{\Gamma}^K @f$.
     */
    void accumulateSecondGradients( const SecondGradients& dGamma )
    {
      Fastor::TensorMap< double, nNonlocal, nDim, nDim > Gamma( _secondGradients );
      Gamma += dGamma;
    }

    /**
     * @brief Add the stabilization @f$ c_K\, G^A_{IP}\, M^0_{PL}\, \Gamma^K_{IL} @f$ to the residual of the balance of
     * every nonlocal field at every node.
     * @param[in] Gamma The second gradients: of the increment (implicit) or the total ones (explicit).
     * @param[in,out] fInt The residual, node by node.
     */
    void addStabilizationOfNonlocalResidual( const SecondGradients& Gamma, double* fInt ) const
    {
      using namespace Marmot::Math::Tensors::FastorIndices;
      const auto R = this->_mp->getNonlocalRadius();
      for ( int A = 0; A < this->_nNodes; A++ ) {
        const Tensor2 G_x_M0 = momentWeightedSecondGradientAlongX( this->secondGradientOfTrialFunction( A ) );
        const Fastor::Tensor< double, nNonlocal > r_A = Fastor::einsum< IL, KIL >( G_x_M0, Gamma ); // without c_K
        for ( int K = 0; K < nNonlocal; K++ ) {
          const double c_K = R( K ) * R( K );
          fInt[nDofPerNode * A + nDim + K] += c_K * r_A( K );
        }
      }
    }

  protected:
    /**
     * @brief Add the stiffness of the averaging: that of the base class and that of the stabilization,
     * @f$ \partial r_{AK} / \partial (\partial^2 \Delta\bar{N}_K / \partial Y_l\, \partial Y_m) = c_K\, F_{n,lI}\,
     * G^A_{IP}\, M^0_{PL}\, F_{n,mL} @f$. It is exact for a nonlocal radius that does not change in the increment; the
     * material interface provides no derivative of the radius.
     * @param[in] test The test function: that of a node (testFunctionOfNode()), or one with a single component of one
     * (describeStiffness()).
     * @param[in,out] ofNode The derivatives; the terms are added.
     */
    void addStiffnessOfTheNonlocalAveragingOfNode( const TestFunction< nDim >&           test,
                                                   StiffnessOfNode< nDim, nDofPerNode >& ofNode ) const override
    {
      using namespace Marmot::Math::Tensors::FastorIndices;
      Parent::addStiffnessOfTheNonlocalAveragingOfNode( test, ofNode );
      const auto    R      = this->_mp->getNonlocalRadius();
      const Tensor2 F_n    = this->_mp->dY_dX();
      const Tensor2 G_x_M0 = momentWeightedSecondGradientAlongX( test.d2T_dYdY );
      // with respect to the second gradient along Y, not to Gamma, which is the one along X; still without c_K
      const Tensor2 F_x_G_x_M0   = Fastor::einsum< lI, IL >( F_n, G_x_M0 );
      const Tensor2 dr_dd2N_dYdY = Fastor::einsum< lL, mL >( F_x_G_x_M0, F_n );
      for ( int K = 0; K < nNonlocal; K++ ) {
        const double c_K = R( K ) * R( K );
        for ( int l = 0; l < nDim; l++ )
          for ( int m = 0; m < nDim; m++ )
            ofNode.secondGradientBlock( l * nDim + m )( nDim + K, nDim + K ) += c_K * dr_dd2N_dYdY( l, m );
      }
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
     * @brief Implicit scheme: the residual and the tangent of the base class, and the stabilization of the nonlocal
     * residual. Its stiffness is in the tangent already, by addStiffnessOfTheNonlocalAveragingOfNode().
     * @param[in] dQ Increment of the nodal dofs, node by node.
     * @param[in,out] fInt Residual; the contribution is added.
     * @param[in,out] dFInt_ddQ Tangent; the contribution is added.
     * @param[in] timeNew Time at the end of the increment.
     * @param[in] dT Time increment.
     */
    void computePhysicsKernels( const double* dQ, double* fInt, double* dFInt_ddQ, double timeNew, double dT ) override
    {
      Parent::computePhysicsKernels( dQ, fInt, dFInt_ddQ, timeNew, dT );
      const SecondGradients dGamma = interpolateSecondGradientsOfNonlocalIncrements( dQ );
      addStabilizationOfNonlocalResidual( dGamma, fInt );
      accumulateSecondGradients( dGamma );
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
      accumulateSecondGradients( interpolateSecondGradientsOfNonlocalIncrements( dQ ) );
    }

    /**
     * @brief Explicit scheme: the internal force of the base class and the stabilization of the nonlocal residual in
     * total form.
     * @param[in,out] fInt Internal force, node by node; the contribution is added.
     */
    void computePhysicsKernelsExplicit( double* fInt ) override
    {
      Parent::computePhysicsKernelsExplicit( fInt );
      addStabilizationOfNonlocalResidual( SecondGradients( static_cast< const double* >( _secondGradients ) ), fInt );
    }
  };

} // namespace Marmot::Discretizations::Meshfree
