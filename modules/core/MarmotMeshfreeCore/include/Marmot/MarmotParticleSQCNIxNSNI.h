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
#include "Marmot/MarmotParticle.h"
#include "Marmot/MarmotParticleStiffness.h"
#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <stdexcept>
#include <string>
#include <vector>

namespace Marmot::Discretizations::Meshfree {

  /**
   * @class Marmot::Discretizations::Meshfree::ParticleSQCNIxNSNI
   * @brief An SQCNI (or SNNI) particle with a naturally stabilized nodal integration of its momentum balance.
   *
   * @details Nodal integration evaluates the stress at one point per particle and does not see deformations whose
   * gradient vanishes there. The stabilization expands the integrand of the internal force about the particle center,
   * and keeps the second-order term of the integral over the particle. It adds to the internal force of node @f$ A @f$
   * of the SQCNI particle
   * @f[
   *   f^\mathrm{stab}_{Aj} = \frac{\partial^2 T_A}{\partial x_i\, \partial Y_L}\, \frac{M^Y_{LK}}{J_Y}\, g_{ijK} ,
   *   \qquad g_{ijK} = \frac{\partial \tau_{ij}}{\partial Y_K} ,
   * @f]
   * with the second moments @f$ \boldsymbol{M}^Y = J_Y\, \boldsymbol{F}_n\, \boldsymbol{M}_0\,
   * \boldsymbol{F}_n^\mathsf{T}
   * @f$ of the particle domain about its center and @f$ J_Y = \det\boldsymbol{F}_n @f$. The second gradients of the
   * shape functions are smoothed like the first ones, from the gradients at the faces of the smoothing domain
   * (ParticleSectionIntegrals::smoothShapeFunctionGradients()), and symmetrized. The test functions take the second
   * gradients of the trial functions, which VCI does not correct.
   *
   * **The method is the stress gradient** @f$ \boldsymbol{g} @f$, the template parameter @p StressGradient:
   * NSNI::SummedStressGradientOfDeformation (NSNI), NSNI::SummedStressGradientOfAllFields (GE-NSNI),
   * NSNI::DegradedStressGradient (DH-NSNI) or NSNI::ViscousStressGradient (V-NSNI), see MarmotNSNIStressGradient.h.
   * This class integrates it, for every particle family alike: the base class @p SQCNIParticle interpolates the
   * increment, evaluates its material point and assembles the nodes, and calls evaluateStabilization(),
   * internalForceOfNode() and addStiffnessOfNode() in between. This class stabilizes the displacement only; the rows of
   * other fields are those of the base class. A derived particle may stabilize them as well
   * (GradientEnhancedFiniteStrainParticleSQCNIxNSNI).
   *
   * **Tangent.** It contains the derivatives of the stabilization with respect to the second gradient of the increment,
   * through @f$ \partial\boldsymbol{Y}/\partial\boldsymbol{x} @f$, and those the stress gradient gives for the nonlocal
   * fields. The derivatives of the tangents of the material in the stress gradient are omitted, since the material
   * interface does not provide them. Nothing is omitted there if these tangents are fixed: those of the last accepted
   * state, or held ones (NSNI::HeldTangents). The derivative of the rotation of a stored stress gradient is always
   * omitted.
   *
   * **Lumped momentum** (explicit scheme). The expansion adds @f$ \rho_0\, \partial v_i/\partial Y_J\, M^Y_{JK}\,
   * \partial T_A/\partial Y_K / J_Y @f$.
   *
   * **State variables**, after those of the base class: `NSNI stress gradient`, @f$ \partial \tau_{ij} / \partial x_k
   * @f$ at the index @f$ k + n_\mathrm{dim} (j + n_\mathrm{dim} i) @f$; `NSNI work`, the work of the stabilization
   * forces summed over the increments, with the mean of the forces at both ends of an increment; those of the stress
   * gradient, see its class.
   *
   * @tparam SQCNIParticle The particle to stabilize, e.g. DisplacementParticleSQCNI< 2, 4 >. The displacement comes
   * first in the dofs of its nodes.
   * @tparam StressGradient The stress gradient, a class template of the spatial dimension and of the number of nonlocal
   * fields.
   */
  template < typename SQCNIParticle, template < int, int > class StressGradient >
  class ParticleSQCNIxNSNI : public SQCNIParticle {

    static constexpr int nDim        = SQCNIParticle::nDofPerNodeU; ///< spatial dimension
    static constexpr int nDofPerNode = SQCNIParticle::nDofPerNode;  ///< dofs per node of all fields
    static constexpr int nNonlocal   = nDofPerNode - nDim;          ///< number of nonlocal fields

    using Method = StressGradient< nDim, nNonlocal >;               ///< the method
    static_assert( NSNI::StressGradientMethod< Method, nDim, nNonlocal > );

    using Tensor2 = Fastor::Tensor< double, nDim, nDim >;       ///< second-order tensor
    using Tensor3 = Fastor::Tensor< double, nDim, nDim, nDim >; ///< third-order tensor

    static constexpr int nStressGradient = nDim * nDim * nDim;  ///< components of the stress gradient
    /// number of state variables of the stabilization: the stress gradient, the work and those of the method
    static constexpr int nStateVarsOfStabilization = nStressGradient + 1 + Method::nStateVars;

    Method  _method;              ///< the method
    double* _stateVars = nullptr; ///< the nStateVarsOfStabilization state variables
    NSNI::StressGradientOfIncrement< nDim, nNonlocal > _stressGradient; ///< that at the end of the increment
    Tensor2 _dv_dY = Tensor2( 0.0 );               ///< velocity gradient of the last explicit increment

    std::array< Eigen::MatrixXd, nDim > _d2N_dYdY; ///< `_d2N_dYdY[J](I, B)`, not symmetrized

  protected:
    const Tensor2 _secondMoments_Undeformed = secondMomentsOfUndeformedGeometry(); ///< @f$ \boldsymbol{M}_0 @f$

    /**
     * @brief The symmetrized second gradient of the trial function of node @p B (NSNI::secondGradientOfNode()).
     * @param[in] B The node.
     * @return @f$ \partial^2 N_B / \partial Y_I\, \partial Y_J @f$.
     */
    Tensor2 secondGradientOfTrialFunction( int B ) const { return NSNI::secondGradientOfNode< nDim >( _d2N_dYdY, B ); }

  private:
    /// @f$ \boldsymbol{M}^Y / J_Y @f$; the intermediate configuration starts as the undeformed one
    Tensor2 _secondMomentsPerJ = _secondMoments_Undeformed;

    /// @brief The second moments of the undeformed domain about its center, in the section. @return The moments.
    Tensor2 secondMomentsOfUndeformedGeometry() const
    {
      const Eigen::Matrix< double, nDim, nDim > M = SQCNIParticle::SectionIntegrals::secondMoments(
        this->geometryUndeformed() );
      return Tensor2( M.data() ); // symmetric: the storage order does not matter
    }

    /// @brief The state variable `NSNI stress gradient`. @return Its first entry.
    double* stressGradientState() const { return _stateVars; }

    /// @brief The state variable `NSNI work`. @return The entry.
    double& work() const { return _stateVars[nStressGradient]; }

    /// @brief The state variables of the method. @return The first one.
    double* stateOfMethod() const { return _stateVars + nStressGradient + 1; }

    /**
     * @brief The moment-weighted second gradient @f$ D_{iK} = \partial^2 T_A / \partial x_i \partial Y_L\; M^Y_{LK} /
     * J_Y
     * @f$ of a test function: its force is @f$ D_{iK}\, g_{ijK} @f$.
     * @param[in] d2T_dYdY The second gradient of the test function.
     * @param[in] dY_dx @f$ \partial Y / \partial x @f$.
     * @return @f$ \boldsymbol{D} @f$.
     */
    Tensor2 momentWeightedSecondGradientOfTestFunction( const Tensor2& d2T_dYdY, const Tensor2& dY_dx ) const
    {
      return NSNI::momentWeightedSecondGradient< nDim >( dY_dx, d2T_dYdY, _secondMomentsPerJ );
    }

    /**
     * @brief The second gradient of the displacement increment, @f$ H_{iJK} = \Delta q_{Bi}\, \partial^2 N_B / \partial
     * Y_J \partial Y_K @f$.
     * @param[in] dQ Increment of the nodal dofs, node by node.
     * @return @f$ \boldsymbol{H} @f$.
     */
    Tensor3 interpolateSecondGradientOfIncrement( const double* dQ ) const
    {
      using namespace Marmot::Math::Tensors::FastorIndices;
      Tensor3 H( 0.0 );
      for ( int B = 0; B < this->_nNodes; B++ )
        H += Fastor::einsum< i, jk >( Fastor::Tensor< double, nDim >( dQ + nDofPerNode * B ),
                                      secondGradientOfTrialFunction( B ) );
      return H;
    }

    /**
     * @brief The state variables and the stress gradient of the stabilization, saved, and put back when this goes out
     * of scope (as SavedMaterialPoint for the material point).
     */
    class SavedStabilization {
    public:
      /// @brief Save. @param[in,out] particle The particle; it is put back on destruction.
      explicit SavedStabilization( ParticleSQCNIxNSNI& particle )
        : _particle( particle ),
          _stressGradient( particle._stressGradient ),
          _stateVars( particle._stateVars, particle._stateVars + nStateVarsOfStabilization )
      {
      }

      /// @brief Put back.
      ~SavedStabilization()
      {
        _particle._stressGradient = _stressGradient;
        std::copy( _stateVars.begin(), _stateVars.end(), _particle._stateVars );
      }

      SavedStabilization( const SavedStabilization& )            = delete; ///< not copyable: it puts back once
      SavedStabilization& operator=( const SavedStabilization& ) = delete; ///< not copyable: it puts back once

    private:
      ParticleSQCNIxNSNI&                                      _particle;       ///< the particle
      const NSNI::StressGradientOfIncrement< nDim, nNonlocal > _stressGradient; ///< its saved stress gradient
      const std::vector< double >                              _stateVars;      ///< its saved state variables
    };

    /// @brief The damage of the material in the current state, its state `omega`. @return @f$ \omega @f$.
    double damageOfMaterial() const { return *SQCNIParticle::getStateView( "omega", 0 ).stateLocation; }

    /**
     * @brief Check that the material has a damage (damageOfMaterial()).
     * @throws std::invalid_argument if it has none.
     */
    void checkMaterialHasDamage() const
    {
      try {
        damageOfMaterial();
      }
      catch ( const std::exception& ) {
        throw std::invalid_argument(
          "the stabilization of this particle takes the damage of the material from its state "
          "\"omega\", which this material does not have" );
      }
    }

    /**
     * @brief The increment as the method takes it, from the evaluated material point.
     * @param[in] dQ Increment of the nodal dofs, node by node.
     * @param[in] dT Time increment.
     * @param[in] dx_dY @f$ \Delta\boldsymbol{F} @f$.
     * @param[in] dY_dx Its inverse.
     * @param[in] H The second gradient of the displacement increment.
     * @param[in] g_n The stress gradient of the last accepted state.
     * @return The increment. It refers to the arguments and to the material point.
     */
    NSNI::IncrementOfParticle< nDim, nNonlocal > incrementForMethod( [[maybe_unused]] const double* dQ,
                                                                     double                         dT,
                                                                     const Tensor2&                 dx_dY,
                                                                     const Tensor2&                 dY_dx,
                                                                     const Tensor3&                 H,
                                                                     const Tensor3&                 g_n ) const
    {
      NSNI::IncrementOfParticle< nDim, nNonlocal > increment{ .tau          = this->_mp->response.S,
                                                              .dTau_dDeltaF = this->_mp->tangents.dS_dDeltaF,
                                                              .dx_dY        = dx_dY,
                                                              .dY_dx        = dY_dx,
                                                              .H            = H,
                                                              .g_n          = g_n,
                                                              .dT           = dT };
      if constexpr ( nNonlocal > 0 ) {
        using namespace Marmot::Math::Tensors::FastorIndices;
        using Tensor1       = Fastor::Tensor< double, nDim >;
        const Tensor2 dX_dY = Fastor::inverse( this->_mp->dY_dX() );
        const auto    dN_dX = this->_mp->getNonlocalFieldGradient();
        for ( int K = 0; K < nNonlocal; K++ ) {
          increment.dTau_dN[K] = this->_mp->tangents.dS_dN[K];
          increment.dN_dY[K]   = Fastor::einsum< L, LM >( dN_dX[K], dX_dY );
          for ( int B = 0; B < this->_nNodes; B++ )
            increment.dDeltaN_dY[K] += dQ[nDofPerNode * B + nDim + K] * Tensor1( this->_dN_dY.col( B ).data() );
        }
      }
      if constexpr ( Method::needsDamage )
        increment.damage = damageOfMaterial();
      return increment;
    }

  protected:
    /**
     * @brief The stress gradient at the end of the increment, @f$ \boldsymbol{g}_{n+1} @f$, and the work of the
     * stabilization, from the state variables of the last accepted state; they are replaced by those at the end.
     * @param[in] dQ Increment of the nodal dofs, node by node.
     * @param[in] dT Time increment.
     */
    void evaluateStabilization( const double* dQ, double dT ) override
    {
      using namespace Marmot::Math::Tensors::FastorIndices;

      const Tensor2 dx_dY = this->_mp->dx_dY();
      const Tensor2 dY_dx = Fastor::inverse( dx_dY );
      const Tensor3 H     = interpolateSecondGradientOfIncrement( dQ );
      Tensor2       I;
      I.eye();

      // the state is d tau / d x of the last accepted state, whose x is the Y of this increment
      const Tensor3 g_n( static_cast< const double* >( stressGradientState() ) );

      _stressGradient = _method.evaluateIncrement( stateOfMethod(),
                                                   incrementForMethod( dQ, dT, dx_dY, dY_dx, H, g_n ) );

      work() += 0.5 * ( NSNI::workOfStabilization< nDim >( g_n, H, I, _secondMomentsPerJ ) +
                        NSNI::workOfStabilization< nDim >( _stressGradient.g, H, dY_dx, _secondMomentsPerJ ) );

      const Tensor3 dTau_dx = Fastor::einsum< ijK, Kk >( _stressGradient.g_withCurrentTangents.value_or(
                                                           _stressGradient.g ),
                                                         dY_dx );
      std::copy_n( dTau_dx.data(), nStressGradient, stressGradientState() );
    }

    /**
     * @brief The internal force of node @p A: that of the base class and @f$ D_{iK}\, g_{ijK} @f$.
     * @param[in] A The node.
     * @param[in] dY_dx @f$ \partial Y / \partial x @f$.
     * @return The force.
     */
    Fastor::Tensor< double, nDim > internalForceOfNode( int A, const Tensor2& dY_dx ) const override
    {
      using namespace Marmot::Math::Tensors::FastorIndices;
      return SQCNIParticle::internalForceOfNode( A, dY_dx ) +
             Fastor::einsum< iK, ijK >( momentWeightedSecondGradientOfTestFunction( secondGradientOfTrialFunction( A ),
                                                                                    dY_dx ),
                                        _stressGradient.g );
    }

    /**
     * @brief The stiffness of a test function: that of the base class and the derivatives of the stabilization with
     * respect to the second gradient (NSNI::addSecondGradientRows()) and the gradient (NSNI::addStressGradientRows())
     * of the displacement increment, to the nonlocal fields (NSNI::addNonlocalFieldRows()) and to the hoop stretch of
     * the axisymmetric section (NSNI::addHoopStretchRows()).
     * @param[in] test The test function: that of a node (testFunctionOfNode()), or one with a single component of one
     * (describeStiffness()).
     * @param[in] dY_dx @f$ \partial Y / \partial x @f$.
     * @param[in,out] ofNode The derivatives; the stiffness of the test function is added.
     */
    void addStiffnessOfNode( const TestFunction< nDim >&           test,
                             const Tensor2&                        dY_dx,
                             StiffnessOfNode< nDim, nDofPerNode >& ofNode ) const override
    {
      SQCNIParticle::addStiffnessOfNode( test, dY_dx, ofNode );
      const Tensor2 D = momentWeightedSecondGradientOfTestFunction( test.d2T_dYdY, dY_dx );
      NSNI::addSecondGradientRows< nDim >( D, _stressGradient.modulus, ofNode );
      NSNI::addStressGradientRows< nDim >( D, _stressGradient.g, dY_dx, ofNode );
      if constexpr ( nNonlocal > 0 )
        NSNI::addNonlocalFieldRows< nDim >( D, _stressGradient, this->_mp->tangents.dS_dDeltaF, ofNode );
      if constexpr ( SQCNIParticle::SectionIntegrals::isAxisymmetric )
        NSNI::addHoopStretchRows( D,
                                  _stressGradient.relativeDamageGradient,
                                  this->_mp->tangents.outOfPlane.dTau_dDeltaF33,
                                  Hoop::radiusOfCenter( *this->_mp ),
                                  ofNode );
    }

    /// @brief The test function of a node, with its second gradient. @param[in] A The node. @return The test function.
    TestFunction< nDim > testFunctionOfNode( int A ) const override
    {
      TestFunction< nDim > test = SQCNIParticle::testFunctionOfNode( A );
      test.d2T_dYdY             = secondGradientOfTrialFunction( A );
      return test;
    }

    /// @brief The symmetrized second gradients of the trial functions, in the layout of addRowsOfNode().
    /// @return The nDim^2 x nNodes matrix.
    Eigen::MatrixXd secondGradientsOfTrialFunctions() const override
    {
      return NSNI::secondGradientsOfNodes< nDim >( _d2N_dYdY, this->_nNodes );
    }

    /// @brief Where updateShapeFunctions() of the base class puts the second gradients. @return The array.
    std::array< Eigen::MatrixXd, nDim >* smoothedSecondGradients() override { return &_d2N_dYdY; }

  public:
    using SQCNIParticle::SQCNIParticle;

    /**
     * @brief Number of state variables: those of the base class and of the stabilization (see the class).
     * @return The number of state variables.
     */
    int getNumberOfRequiredStateVars() const override
    {
      return SQCNIParticle::getNumberOfRequiredStateVars() + nStateVarsOfStabilization;
    }

    /**
     * @brief Assign the state variables: those of the stabilization are the last ones.
     * @param[in,out] stateVars State variable vector, owned by the host.
     * @param[in] nStateVars Its size.
     */
    void assignStateVars( double* stateVars, int nStateVars ) override
    {
      const int nOfBase = nStateVars - nStateVarsOfStabilization;
      _stateVars        = stateVars + nOfBase;
      SQCNIParticle::assignStateVars( stateVars, nOfBase );
    }

    /**
     * @brief States: `NSNI stress gradient`, `NSNI work` and that of the method (see the class), otherwise those of the
     * base class.
     * @param[in] stateName Name of the state.
     * @param[in] qp Evaluation point (not used).
     * @return The view on the state.
     */
    Marmot::Utilities::StateView getStateView( const std::string& stateName, int qp ) const override
    {
      if ( stateName == NSNI::stressGradientName )
        return { stressGradientState(), nStressGradient };
      if ( stateName == NSNI::workName )
        return { &work(), 1 };
      if ( const auto ofMethod = Method::getStateView( stateOfMethod(), stateName ) )
        return *ofMethod;
      return SQCNIParticle::getStateView( stateName, qp );
    }

    /**
     * @brief Initialize the state as the base class does. The method gets the undeformed particle; the material is
     * evaluated once for its tangent.
     * @throws std::invalid_argument if the method needs the damage of a material that has none.
     */
    void initializeYourself() override
    {
      SQCNIParticle::initializeYourself();
      std::fill_n( _stateVars, nStateVarsOfStabilization, 0.0 );
      if constexpr ( Method::needsDamage )
        checkMaterialHasDamage();

      const SavedMaterialPoint saved( *this->_mp );
      this->evaluateMaterialPointAtCurrentState( 0.0, 0.0 );
      _method.initialize( stateOfMethod(),
                          { this->_mp->tangents.dS_dDeltaF,
                            _secondMoments_Undeformed,
                            this->_mp->getDensityUndeformed(),
                            this->getVolumeUndeformed() } );
    }

    /**
     * @brief Set a property, of the stress gradient (its getPropertyNames()) or of the base class.
     * @param[in] propertyName Name of the property.
     * @param[in] property Its value.
     */
    void setProperty( const std::string& propertyName, const double* property ) override
    {
      const std::vector< std::string > ofMethod = Method::getPropertyNames();
      if ( std::find( ofMethod.begin(), ofMethod.end(), propertyName ) != ofMethod.end() )
        _method.setProperty( propertyName, property[0], _stateVars ? stateOfMethod() : nullptr );
      else
        SQCNIParticle::setProperty( propertyName, property );
    }

    /**
     * @brief Names of the properties.
     * @return Those of the base class, then those of the stress gradient.
     */
    std::vector< std::string > getPropertyNames() const override
    {
      std::vector< std::string >       names    = SQCNIParticle::getPropertyNames();
      const std::vector< std::string > ofMethod = Method::getPropertyNames();
      names.insert( names.end(), ofMethod.begin(), ofMethod.end() );
      return names;
    }

    /**
     * @brief As the base class; the stress gradient may need properties in the implicit scheme (its
     * checkPropertiesOfImplicitScheme()).
     * @throws std::logic_error if such a property is not set, or if the base class refuses.
     */
    void checkImplicitIncrementIsPossible() const override
    {
      SQCNIParticle::checkImplicitIncrementIsPossible();
      _method.checkPropertiesOfImplicitScheme();
    }

    /**
     * @brief The stiffness of a zero increment as the base class describes it, with the stabilization, which the
     * visitor is told to be a stiffness or a damping in the displacement rows (a stiffness in all others). The state
     * variables of the stabilization are put back.
     * @param[in,out] visitor Receives the stiffness.
     * @param[in] timeNew Time at the end of the zero increment.
     * @param[in] dT Its time increment.
     */
    void describeStiffness( StiffnessVisitor& visitor, double timeNew, double dT ) override
    {
      const SavedStabilization saved( *this );
      visitor.setNumberOfDampedRowsPerNode( Method::isDamping ? nDim : 0 );
      SQCNIParticle::describeStiffness( visitor, timeNew, dT );
    }

    /**
     * @brief Accept the increment (see the base class). The new intermediate configuration is the current one: the
     * second moments are pushed forward to it, and the stress gradient is the one along it, the state variable. The
     * explicit scheme evaluates the forces of the accepted state with them.
     */
    void acceptStateAndPosition() override
    {
      SQCNIParticle::acceptStateAndPosition();
      const Tensor2 F    = this->_mp->dY_dX();
      _secondMomentsPerJ = F % _secondMoments_Undeformed % Fastor::transpose( F );
      _stressGradient.g  = Tensor3( static_cast< const double* >( stressGradientState() ) );
    }

    /**
     * @brief Explicit scheme: as the base class, and keep the velocity gradient of the increment for the lumped
     * momentum. A deactivated particle (Particle::deactivate()) has no stress, and no stress gradient either.
     * @throws std::logic_error if the method refuses a property (its checkPropertiesOfExplicitScheme()).
     * @param[in] dQ Increment of the nodal dofs, node by node.
     * @param[in] timeNew Time at the end of the increment.
     * @param[in] dT Time increment.
     */
    void updatePhysicsExplicit( const double* dQ, double timeNew, double dT ) override
    {
      _method.checkPropertiesOfExplicitScheme();
      SQCNIParticle::updatePhysicsExplicit( dQ, timeNew, dT );
      if ( this->isDeactivated() )
        std::fill_n( stressGradientState(), nStressGradient, 0.0 );
      // a zero-length increment (the start of a step) leaves the rates as they are
      if ( dT <= 0.0 )
        return;
      Tensor2 I;
      I.eye();
      _dv_dY = ( this->_mp->dx_dY() - I ) / dT;
    }

    /**
     * @brief Lumped momentum: that of the base class and the second-order term of the expansion (see the class), with
     * the velocity gradient of the last updatePhysicsExplicit().
     * @param[in,out] pLumped Lumped momentum vector, node by node; the contribution is added.
     */
    void computeLumpedMomentum( double* pLumped ) const override
    {
      using namespace Marmot::Math::Tensors::FastorIndices;
      SQCNIParticle::computeLumpedMomentum( pLumped );

      const Tensor2 momentum = this->_mp->getDensityUndeformed() * Tensor2( _dv_dY % _secondMomentsPerJ );
      for ( int A = 0; A < this->_nNodes; A++ ) {
        const Fastor::Tensor< double, nDim > dT_A_dY( this->_dT_dY.col( A ).data() );
        Fastor::TensorMap< double, nDim >    p_A( pLumped + nDofPerNode * A );
        p_A += Fastor::einsum< ij, j >( momentum, dT_A_dY );
      }
    }
  };

} // namespace Marmot::Discretizations::Meshfree
