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

#include "Marmot/DisplacementMaterialPoint.h"
#include "Marmot/GenericParticle.h" // New base class
#include "Marmot/MarmotMaterialFiniteStrain.h"
#include "Marmot/MarmotMeshfreeApproximation.h"
#include "Marmot/MarmotMonomialBasisFunctions.h"
#include "Marmot/MarmotParticle.h"
#include "Marmot/MarmotParticleSectionIntegrals.h" // Hoop, checkVCIIsAvailable
#include "Marmot/MarmotParticleStiffness.h"
#include "Marmot/MarmotUtils.h"
#include "Marmot/NewmarkBetaIntegrator.h"
#include <algorithm>
#include <vector>

namespace Marmot::Discretizations::Meshfree {

  /// the displacement material point of dimension nDim: DisplacementMaterialPoint2D (plane strain) or
  /// DisplacementMaterialPoint3D
  template < int nDim >
  using MaterialPointType = std::conditional_t< nDim == 2,
                                                Marmot::Discretizations::MaterialPoints::DisplacementMaterialPoint2D,
                                                Marmot::Discretizations::MaterialPoints::DisplacementMaterialPoint3D >;

  /**
   * @class Marmot::Discretizations::Meshfree::DisplacementParticle
   * @brief RKPM particle of the finite-strain displacement formulation, integrated at its center (direct nodal
   * integration); registered as "Displacement/PlaneStrain/Point".
   *
   * @details The particle owns one DisplacementMaterialPoint (see MaterialPointType), which carries the kinematics and
   * the state of a Marmot::Materials::MaterialFiniteStrain; configurations and deformation gradients are those of the
   * material point:
   * @f$ \boldsymbol{X} @f$ undeformed, @f$ \boldsymbol{Y} @f$ intermediate (last accepted state), @f$ \boldsymbol{x}
   * @f$ current, @f$ \boldsymbol{F} = \Delta\boldsymbol{F}\,\boldsymbol{F}_n @f$. The dofs @f$ \Delta q_{Bk} @f$ are
   * the increments of the current step at the nodes (kernel functions) of the particle. With the trial functions
   * @f$ N_B @f$ and the test functions @f$ T_A @f$ (identical, unless VCI corrects the test gradients) and their
   * gradients with respect to @f$ \boldsymbol{Y} @f$, the residual and the tangent are
   * @f[
   *   \Delta F_{iJ} = \delta_{iJ} + \Delta q_{Bi}\,\frac{\partial N_B}{\partial Y_J}, \qquad
   *   r_{Aj} = \frac{\partial T_A}{\partial x_i}\,\tau_{ij}\,V_0 + \rho_0\,a_j\,T_A\,V_0,
   * @f]
   * @f[
   *   \frac{\partial r_{Aj}}{\partial \Delta q_{Bk}} =
   *     \left( \frac{\partial T_A}{\partial x_i}\,\frac{\partial \tau_{ij}}{\partial \Delta F_{kL}}\,
   *     \frac{\partial N_B}{\partial Y_L}
   *     - \frac{\partial T_A}{\partial x_k}\,\tau_{ij}\,\frac{\partial N_B}{\partial x_i} \right) V_0
   *     + \rho_0\,\frac{\partial a_j}{\partial \Delta u_k}\,T_A\,N_B\,V_0,
   * @f]
   * with @f$ \partial(\bullet)/\partial x_i = \Delta F^{-1}_{Ji}\,\partial(\bullet)/\partial Y_J @f$, the undeformed
   * volume @f$ V_0 @f$, the undeformed density @f$ \rho_0 @f$ and the acceleration @f$ \boldsymbol{a} @f$ of a
   * Newmark-beta integration of the center displacement increment (no inertia for the default
   * @f$ \beta = 0 @f$). The second term of the tangent is the geometric stiffness.
   *
   * The derived classes DisplacementParticleSQCNI (SQCNI, SNNI) and ParticleSQCNIxNSNI (NSNI, V-NSNI) change
   * where and how the shape functions and their gradients are evaluated; the subdomain-integrated
   * DisplacementParticleSQCNIxSDI is not derived from this class, but uses the same material point and kernel.
   *
   * Properties (in this order): "VCI order" (from GenericParticle), "newmark-beta beta", "newmark-beta gamma".
   *
   * **Axisymmetric section.** With @p section = Section::Axisymmetric, the particle lives in the meridian half plane
   * @f$ (r, z) @f$: @f$ V_0 @f$ is the undeformed ring volume, the material point sees the hoop stretch increment
   * @f$ \Delta F_{\theta\theta} = 1 + \Delta u_r / \bar r @f$ as its out-of-plane stretch, and the radial force gains
   * the hoop term @f$ T_A\, \tau_{\theta\theta} / (\bar r\, \Delta F_{\theta\theta})\, V_0 @f$ (Hoop), with its
   * tangent. VCI is not available for it. See the page "Axisymmetric Particles" of the documentation.
   *
   * @tparam nDim Spatial dimension (2: plane strain or axisymmetric, 3: 3D).
   * @tparam section The section (Section::Cartesian: plane strain or 3D; Section::Axisymmetric: nDim = 2).
   */
  template < int nDim, Section section = Section::Cartesian >
  class DisplacementParticle : public Marmot::Discretizations::Meshfree::GenericParticle< nDim > {

    static_assert( section == Section::Cartesian || nDim == 2,
                   "an axisymmetric particle lives in the meridian half plane: nDim = 2" );

    using TensorD  = Fastor::Tensor< double, nDim >;       ///< vector of size nDim
    using TensorDD = Fastor::Tensor< double, nDim, nDim >; ///< second-order tensor of size nDim

  protected:
    /// the particle is axisymmetric
    static constexpr bool isAxisymmetric = section == Section::Axisymmetric;

    std::unique_ptr< MaterialPointType< nDim > > _mp; ///< the material point at the particle center

    double _newmark_beta;  ///< Newmark parameter @f$ \beta @f$ (property "newmark-beta beta", default 0)
    double _newmark_gamma; ///< Newmark parameter @f$ \gamma @f$ (property "newmark-beta gamma", default 0)

    /// static vector of valid properties
    inline static const std::vector< std::string > _validProperties = {
      "newmark-beta beta",
      "newmark-beta gamma",
    };

    /**
     * @brief Deformation gradient of the last accepted state.
     * @return @f$ \boldsymbol{F}_n = \partial\boldsymbol{Y}/\partial\boldsymbol{X} @f$ of the material point.
     */
    virtual TensorDD dY_dX() const { return ( this->_mp->dY_dX() ); }

    /**
     * @brief Incremental deformation gradient.
     * @return @f$ \Delta\boldsymbol{F} = \partial\boldsymbol{x}/\partial\boldsymbol{Y} @f$ of the material point.
     */
    virtual TensorDD dx_dY() const { return ( this->_mp->dx_dY() ); }

    /**
     * @brief Total displacement of the particle center at the last accepted state.
     * @return The displacement @f$ \boldsymbol{u} @f$.
     */
    virtual TensorD getDisplacementAtCenter() const
    {
      TensorD u( 0.0 );
      this->_mp->getCenterDisplacement( u.data() );
      return u;
    }

    /**
     * @brief The internal force of node @p A on its displacement dofs at the current response of the material point.
     * @details @f$ f_{Aj} = \partial T_A/\partial x_i\, \tau_{ij} V_0 @f$; an axisymmetric particle adds the hoop
     * term (Hoop::force()). Its derivatives are addStiffnessOfNode(). Derived particles add their own terms (e.g. a
     * stabilization).
     * @param[in] A The node.
     * @param[in] dY_dx The inverse of the gradient of the motion of the particle, @f$ \partial Y / \partial x @f$,
     * the same for all its nodes: computed once per particle by the caller.
     * @return The force @f$ \boldsymbol{f}_A @f$.
     */
    virtual Fastor::Tensor< double, nDim > internalForceOfNode(
      int                                         A,
      const Fastor::Tensor< double, nDim, nDim >& dY_dx ) const;

    /**
     * @brief Evaluate what the stabilization of a derived particle needs of an increment, between the evaluation of the
     * material point and the forces and the stiffness of the nodes (internalForceOfNode(), addStiffnessOfNode()).
     * Called for every evaluated increment, implicit or explicit, also the zero increment of describeStiffness(); not
     * for a deactivated particle (Particle::deactivate()). A particle without a stabilization does nothing.
     * @param[in] dQ Increment of the nodal dofs, node by node.
     * @param[in] dT Time increment.
     * @param[in] scheme The scheme that evaluates the increment.
     */
    virtual void evaluateStabilization( [[maybe_unused]] const double*         dQ,
                                        [[maybe_unused]] double                dT,
                                        [[maybe_unused]] TimeIntegrationScheme scheme )
    {
    }

    /**
     * @brief Evaluate the material point at the current state: a zero increment (evaluateMaterialPoint()).
     * @param[in] timeNew Time at the end of the zero increment.
     * @param[in] dT Its time increment.
     */
    void evaluateMaterialPointAtCurrentState( double timeNew, double dT );

    /**
     * @brief The stiffness of node @p A at the current response of the material point: the tangent of
     * computePhysicsKernels() without the inertia, as derivatives of the force of the node with respect to the
     * interpolated increment (StiffnessOfNode).
     * @details The force of node @f$ A @f$ is @f$ f_{Aj} = \partial T_A/\partial x_i\, \tau_{ij} V_0 @f$; it depends on
     * the gradient of the increment only, @f$ \Delta F_{kl} = \delta_{kl} + \partial \Delta u_k / \partial Y_l @f$:
     * @f[
     *   \frac{\partial f_{Aj}}{\partial (\partial \Delta u_k / \partial Y_l)} = V_0 \Big(
     *   \frac{\partial T_A}{\partial x_i} \frac{\partial \tau_{ij}}{\partial \Delta F_{kl}}
     *   - \frac{\partial T_A}{\partial x_k}\, \tau_{ij} \frac{\partial Y_l}{\partial x_i} \Big),
     * @f]
     * the material part and the geometric part (the spatial gradient of the test function changes with the
     * deformation). An axisymmetric particle adds the hoop terms (Hoop::addStiffnessOfNode()), which depend on the
     * radial increment itself, too. Derived particles add their own terms (e.g. a stabilization).
     * @param[in] A The node.
     * @param[in] dY_dx The inverse of the gradient of the motion of the particle, @f$ \partial Y / \partial x @f$,
     * the same for all its nodes: computed once per particle by the caller.
     * @param[in,out] ofNode The derivatives; the stiffness of the node is added.
     */
    virtual void addStiffnessOfNode( int                                         A,
                                     const Fastor::Tensor< double, nDim, nDim >& dY_dx,
                                     StiffnessOfNode< nDim, nDim >&              ofNode ) const;

    /**
     * @brief The second gradients of the trial shape functions, in the layout of addRowsOfNode().
     * @return An empty matrix: the point particle has none; a stabilized particle overrides it.
     */
    virtual Eigen::MatrixXd secondGradientsOfTrialFunctions() const { return Eigen::MatrixXd(); }

    /**
     * @brief Interpolate the increment of the current step from the nodal increments. A deactivated particle
     * (Particle::deactivate()) translates with its center: of its increment, only @f$ \Delta\boldsymbol{u} @f$ is
     * interpolated, the gradient is zero (@f$ \Delta\boldsymbol{F} = \boldsymbol{I} @f$).
     * @param[in]  dQ    Increment of the nodal dofs, node by node.
     * @param[out] du    @f$ \Delta\boldsymbol{u} = N_B\,\Delta\boldsymbol{q}_B @f$.
     * @param[out] du_dY @f$ \partial\Delta u_i/\partial Y_j = \Delta q_{Bi}\,\partial N_B/\partial Y_j @f$.
     */
    void interpolateIncrement( const double* dQ, TensorD& du, TensorDD& du_dY ) const;

    /**
     * @brief Evaluate the material point for an interpolated increment: reset it to the accepted state, add the
     * increment (and, for an axisymmetric particle, the hoop stretch increment @f$ \Delta u_r / \bar r @f$ of the
     * center, Hoop::addStretchIncrement()), and compute its response and tangents. The material point of a deactivated
     * particle (Particle::deactivate()) is only moved: neither the hoop stretch increment nor the material, and its
     * state "stress" is zero.
     * @param[in] du @f$ \Delta\boldsymbol{u} @f$ at the center.
     * @param[in] du_dY @f$ \partial\Delta\boldsymbol{u}/\partial\boldsymbol{Y} @f$.
     * @param[in] timeNew Time at the end of the increment.
     * @param[in] dT Time increment.
     */
    void evaluateMaterialPoint( const TensorD& du, const TensorDD& du_dY, double timeNew, double dT )
    {
      _mp->prepareYourself( timeNew, dT );
      _mp->incrementDeformation( du, du_dY );
      // a deactivated particle translates: its material is not called, and its hoop stretch, a part of F, stays as it
      // was although the particle moves radially; it has no stress
      if ( this->isDeactivated() ) {
        const auto stress = _mp->getStateView( "stress" );
        std::fill_n( stress.stateLocation, stress.stateSize, 0.0 );
        return;
      }
      if constexpr ( isAxisymmetric )
        Hoop::addStretchIncrement( *_mp, du( 0 ) );
      _mp->computeYourself( timeNew, dT );
    }

  public:
    /// Body load types.
    enum BodyLoadTypes {
      BodyForce, ///< body force ("BODYFORCE")
    };

    /// Distributed load types.
    enum DistributedLoadTypes {
      Pressure,     ///< follower pressure on a particle face ("PRESSURE")
      CWFCorrection ///< consistent weak form boundary correction on a particle face ("CWFCORRECTION")
    };

    /**
     * @brief Supported body loads.
     * @return "BODYFORCE".
     */
    const std::unordered_map< std::string, int >& getSupportedBodyLoadTypes() const override
    {
      static const std::unordered_map< std::string, int > _supportedBodyLoadTypes = { { "BODYFORCE", BodyForce } };
      return _supportedBodyLoadTypes;
    };

    /**
     * @brief Supported distributed loads: none, a point particle has no faces. The particles with a domain
     * (DisplacementParticleSQCNI and its derivatives) support "PRESSURE" and "CWFCORRECTION".
     * @return An empty map.
     */
    const std::unordered_map< std::string, int >& getSupportedDistributedLoadTypes() const override
    {
      static const std::unordered_map< std::string, int > _supportedDistributedLoadTypes = {};
      return _supportedDistributedLoadTypes;
    };

    static constexpr int nDofPerNodeU = nDim;                 ///< dofs per node of the displacement field
    static constexpr int nDofPerNode  = nDofPerNodeU;         ///< dofs per node of all fields

    using Material = Marmot::Materials::MaterialFiniteStrain; ///< material interface consumed by the material point

    using ForceSized = Eigen::Matrix< double, nDim, 1 >;      ///< a force vector

    /**
     * @brief Sets all properties, in the order of getPropertyNames().
     * @param[in] properties The property values.
     * @param[in] nProperties Number of values; must equal the number of property names.
     * @throws std::runtime_error if nProperties does not match.
     */
    void setProperties( const double* properties, int nProperties ) override
    {
      const std::vector< std::string > allPropertyNames = getPropertyNames();

      if ( nProperties != static_cast< int >( allPropertyNames.size() ) ) {
        std::ostringstream oss;
        oss << "Error in " << __PRETTY_FUNCTION__ << ": ";
        oss << "Expected " << allPropertyNames.size() << " properties, but got " << nProperties << ". ";
        oss << "Valid properties are: ";
        for ( const auto& prop : allPropertyNames ) {
          oss << prop << ", ";
        }
        throw std::runtime_error( oss.str() );
      }

      for ( int i = 0; i < nProperties; i++ ) {
        setProperty( allPropertyNames[i], &properties[i] );
      }
    };

    /**
     * @brief Sets a single property; unknown names are passed to GenericParticle::setProperty().
     * @param[in] propertyName Name of the property.
     * @param[in] property Its value.
     * @throws std::runtime_error (from GenericParticle) for an unknown name; std::invalid_argument for a VCI order
     * other than 0 of an axisymmetric particle.
     */
    void setProperty( const std::string& propertyName, const double* property ) override
    {
      if ( propertyName == "newmark-beta beta" ) {
        _newmark_beta = property[0];
      }
      else if ( propertyName == "newmark-beta gamma" ) {
        _newmark_gamma = property[0];
      }
      else {
        if ( propertyName == "VCI order" && static_cast< int >( property[0] ) != 0 )
          checkVCIIsAvailable< section >( __PRETTY_FUNCTION__ );
        // If not a DisplacementParticle specific property, try the base class
        Marmot::Discretizations::Meshfree::GenericParticle< nDim >::setProperty( propertyName, property );
      }
    };

    /**
     * @brief Names of the properties.
     * @return "VCI order", "newmark-beta beta", "newmark-beta gamma".
     */
    std::vector< std::string > getPropertyNames() const override
    {
      std::vector< std::string > names = Marmot::Discretizations::Meshfree::GenericParticle< nDim >::getPropertyNames();
      names.insert( names.end(), _validProperties.begin(), _validProperties.end() );
      return names;
    };

    /**
     * @brief Number of state variables: those of the material point, including the material state, then the entry
     * `deactivated` (Particle::deactivate()).
     * @return The number of state variables.
     */
    int getNumberOfRequiredStateVars() const override
    {
      return this->numberOfStateVarsWithDeactivation( _mp->getNumberOfRequiredStateVars() );
    };

    /**
     * @brief Assigns the state vector: the entry of the deactivation (Particle::deactivate()), and the rest to the
     * material point.
     * @param[in] stateVars State vector, owned by the host.
     * @param[in] nStateVars Its length.
     */
    void assignStateVars( double* stateVars, int nStateVars ) override
    {
      _mp->assignStateVars( stateVars, this->assignDeactivationStateVar( stateVars, nStateVars ) );
    }

    /**
     * @brief Number of dofs per node.
     * @return nDim.
     */
    int getNBaseDof() const override { return nDofPerNodeU; }

    /**
     * @brief The section of the particle, its template parameter.
     * @return The section.
     */
    Section getSection() const override { return section; }

    /**
     * @brief Node fields.
     * @return "displacement".
     */
    const std::vector< std::string >& getFields() const override
    {
      static const std::vector< std::string > nodeFields = { "displacement" };
      return nodeFields;
    };

    /**
     * @brief Constructs the particle and its material point.
     * @param[in] elementID Label of the particle (also the label of the material point).
     * @param[in] nodeCoordinates Coordinates of the particle center in the undeformed configuration (nDim values).
     * @param[in] nNodeCoordiantes Number of coordinates; must be nDim.
     * @param[in] volume Volume of the particle in the undeformed configuration.
     * @param[in] materialName Name of the finite-strain material.
     * @param[in] materialProperties Material properties.
     * @param[in] nMaterialProperties Number of material properties.
     * @param[in] approximation The meshfree approximation for the shape functions.
     * @throws std::invalid_argument for a wrong number of coordinates or an unknown material.
     */
    DisplacementParticle( int                                                     elementID,
                          const double*                                           nodeCoordinates,
                          int                                                     nNodeCoordiantes,
                          double                                                  volume,
                          const std::string&                                      materialName,
                          const double*                                           materialProperties,
                          int                                                     nMaterialProperties,
                          const Marmot::Discretizations::Meshfree::Approximation& approximation );

    /**
     * @brief Initializes the material point.
     */
    void initializeYourself() override { _mp->initializeYourself(); };

    /**
     * @brief Accepts the increment: updates the material point, the intermediate volume
     * @f$ V_Y = V_0 \det\boldsymbol{F}_n @f$ and position, and the VCI monomial basis at the new position.
     */
    void acceptStateAndPosition() override
    {
      _mp->acceptStateAndPosition();
      _mp->prepareYourself( 0, 0 );

      this->updateVolumeToReferenceIntermediate();
      this->updateParticlePositionToReferenceIntermediate();

      // Use base class members for VCI
      Math::computeMonomialBasis( this->_vciOrder, this->_centerReferenceIntermediate, this->_P );
      Math::computeMonomialBasisGradient( this->_vciOrder, this->_centerReferenceIntermediate, this->_P_Gradient );
    };

    /**
     * @brief Updates the material point with the increment dQ and assembles the residual and the tangent of the class
     * description. Also updates velocity and acceleration of the material point by the Newmark-beta scheme.
     * @param[in] dQ Nodal displacement increments of the current step (nDim values per node).
     * @param[in,out] fInt Residual (internal and inertia forces), the contribution is added.
     * @param[in,out] dFInt_ddQ Tangent @f$ \partial r/\partial\Delta q @f$, the contribution is added.
     * @param[in] timeNew Time at the end of the increment.
     * @param[in] dT Time increment.
     * @throws std::logic_error for a deactivated particle (Particle::deactivate()).
     */
    void computePhysicsKernels( const double* dQ, double* fInt, double* dFInt_ddQ, double timeNew, double dT ) override;

    /**
     * @brief Explicit scheme: updates the material point with the increment dQ, and sets
     * @f$ \boldsymbol{v}_{n+1} = \Delta\boldsymbol{u}/\Delta t @f$ and
     * @f$ \boldsymbol{a} = (\boldsymbol{v}_{n+1} - \boldsymbol{v}_n)/\Delta t @f$ (not for a zero-length increment).
     * A deactivated particle (Particle::deactivate()) translates with its center: of its increment, only
     * @f$ \Delta\boldsymbol{u} @f$ is interpolated (the gradients are zero), and evaluateMaterialPoint() moves the
     * material point without calling its material, so that @f$ \boldsymbol{F} @f$ stays as it was.
     * @param[in] dQ Nodal displacement increments of the current step (nDim values per node).
     * @param[in] timeNew Time at the end of the increment.
     * @param[in] dT Time increment.
     */
    void updatePhysicsExplicit( const double* dQ, double timeNew, double dT ) override;

    /**
     * @brief Explicit scheme: the internal force of the state of the last updatePhysicsExplicit() (as
     * computePhysicsKernels(), without inertia and tangent). A deactivated particle (Particle::deactivate()) adds
     * nothing.
     * @param[in,out] fInt Internal force vector, the contribution is added.
     */
    void computePhysicsKernelsExplicit( double* fInt ) override;

    /**
     * @brief Body load: a body force @f$ \boldsymbol{b} @f$ per unit undeformed volume (dead load),
     * @f$ P_{Ai} \mathrel{-}= T_A\,b_i\,V_0 @f$ (the host's sign convention for external loads, as in the cells);
     * the tangent is zero. Used by all particles derived from this one.
     * @param[in] type The body load type (BodyForce).
     * @param[in] load The body force vector (nDim values).
     * @param[in,out] fExt Load vector, the contribution is added.
     * @param[in,out] dExt_dQ Tangent (not modified).
     * @param[in] timeNew Time at the end of the increment.
     * @param[in] dT Time increment.
     * @throws std::invalid_argument for another load type.
     */
    void computeBodyLoad( int type, const double* load, double* fExt, double* dExt_dQ, double timeNew, double dT )
      const override;

    /**
     * @brief Distributed load: a point particle has no faces, so there is none (see
     * getSupportedDistributedLoadTypes()); DisplacementParticleSQCNI implements them.
     * @throws std::invalid_argument always.
     * @param[in] type The distributed load type.
     * @param[in] surfaceID The face of the particle.
     * @param[in] load The load values.
     * @param[in,out] fExt Load vector (not modified).
     * @param[in,out] dExt_dQ Tangent (not modified).
     * @param[in] timeNew Time at the end of the increment.
     * @param[in] dT Time increment.
     */
    void computeDistributedLoad( int           type,
                                 int           surfaceID,
                                 const double* load,
                                 double*       fExt,
                                 double*       dExt_dQ,
                                 double        timeNew,
                                 double        dT ) const override;

    /**
     * @brief Lumped mass, @f$ m_{Ai} \mathrel{+}= \rho_0\,T_A\,V_0 @f$.
     * @param[in,out] mLumped Lumped mass vector (nDim values per node), the contribution is added.
     */
    void computeLumpedInertia( double* mLumped ) const override;

    /**
     * @brief Lumped momentum, @f$ p_{Ai} \mathrel{+}= \rho_0\,T_A\,V_0\,v_i @f$.
     * @param[in,out] pLumped Lumped momentum vector (nDim values per node), the contribution is added.
     */
    void computeLumpedMomentum( double* pLumped ) const override;

    /**
     * @brief Describe the stiffness at the current state to a visitor, see Particle::describeStiffness(): the material
     * point is evaluated at a zero increment, the stiffness of every node follows from addStiffnessOfNode(), and the
     * material point is put back as it was (SavedMaterialPoint). Used by all particles derived from this one. A
     * deactivated particle (Particle::deactivate()) has no stiffness, and describes nothing.
     * @param[in,out] visitor The visitor.
     * @param[in] timeNew The time of the zero increment.
     * @param[in] dT The time increment of the zero increment.
     * @param[in] scheme The scheme whose internal force it is.
     */
    void describeStiffness( StiffnessVisitor&     visitor,
                            double                timeNew,
                            double                dT,
                            TimeIntegrationScheme scheme ) override;

    /**
     * @brief States: `deactivated`, 1 for a deactivated particle and 0 for an active one (Particle::deactivate()),
     * otherwise those of the material point (see DisplacementMaterialPoint::getStateView()).
     * @param[in] stateName Name of the state.
     * @param[in] qp Evaluation point (not used; the particle has a single material point).
     * @return The view on the state.
     */
    Marmot::Utilities::StateView getStateView( const std::string& stateName, int qp ) const override;

    /**
     * @brief The number of VCI constraints (GenericParticle::vci_getNumberOfConstraints()).
     * @return The number of constraints.
     * @throws std::invalid_argument for an axisymmetric particle, which has no VCI: a host that asks for it is refused.
     */
    int vci_getNumberOfConstraints() override
    {
      checkVCIIsAvailable< section >( __PRETTY_FUNCTION__ );
      return GenericParticle< nDim >::vci_getNumberOfConstraints();
    }

    // VCI methods are now in GenericParticle, but vci_compute_Test_P_BoundaryIntegral needs override
    // because it depends on dY_dX() which is physics-specific.
    /**
     * @brief VCI boundary term @f$ R_{AiC} \mathrel{+}= T_A\,P_C\,(N\,dA_Y)_i @f$, with the boundary vector
     * transformed from the undeformed to the intermediate configuration by Nanson's formula,
     * @f$ \boldsymbol{N}\,dA_Y = J_n\,\boldsymbol{F}_n^{-\mathsf T}\,\boldsymbol{N}\,dA_0 @f$.
     * @param[in,out] R_AiC_RowMajor VCI matrix (nNodes x nDim x nVCIConstraints, row major), the contribution is
     * added.
     * @param[in] boundarySurfaceVector Boundary surface vector @f$ \boldsymbol{N}\,dA_0 @f$ (nDim values).
     * @param[in] boundaryFaceID Face ID (not used).
     */
    void vci_compute_Test_P_BoundaryIntegral( double*       R_AiC_RowMajor,
                                              const double* boundarySurfaceVector,
                                              int           boundaryFaceID ) override
    {
      using namespace Fastor;

      Tensor< double, nDim > n_dA0( boundarySurfaceVector ); // undeformed load vector p * N_I * dA_0

      // apply Nanson's formula
      const Tensor< double, nDim, nDim > FInv = inverse( dY_dX() );
      const double                       J    = determinant( dY_dX() );

      const Tensor< double, nDim > n_dAY = J * transpose( FInv ) % n_dA0;

      for ( int A = 0; A < this->_nNodes; A++ )                            // Use base class _nNodes
        for ( int i = 0; i < nDim; i++ )
          for ( int C = 0; C < this->_nVCIConstraints; C++ )               // Use base class _nVCIConstraints
            R_AiC_RowMajor[A * ( nDim * this->_nVCIConstraints ) + i * this->_nVCIConstraints +
                           C] += this->_T( A ) * this->_P( C ) * n_dAY[i]; // Use base class _T, _P
    };

    /**
     * @brief Volume in the undeformed configuration.
     * @return @f$ V_0 @f$ of the material point.
     */
    double getVolumeUndeformed() const override { return _mp->getVolumeUndeformed(); };

    /**
     * @brief Initial conditions are forwarded to the material point, which supports none.
     * @param[in] conditionName Name of the initial condition.
     * @param[in] value Its values.
     * @throws std::invalid_argument always (from DisplacementMaterialPoint::setInitialCondition()).
     */
    void setInitialCondition( const std::string& conditionName, const double* value ) override
    {
      _mp->setInitialCondition( conditionName, value );
    };

  private:
    /**
     * @brief Sets the particle center of GenericParticle to the intermediate position
     * @f$ \boldsymbol{Y} = \boldsymbol{X} + \boldsymbol{u} @f$ of the material point.
     */
    virtual void updateParticlePositionToReferenceIntermediate()
    {
      _mp->getVertexCoordinates(
        this->_centerReferenceIntermediate.data() ); // Use base class _centerReferenceIntermediate
    };

    /**
     * @brief Sets the intermediate volume of GenericParticle, @f$ V_Y = V_0 \det\boldsymbol{F}_n @f$.
     */
    virtual void updateVolumeToReferenceIntermediate()
    {
      this->_volReferenceIntermediate = getVolumeUndeformed() *
                                        determinant( dY_dX() ); // Use base class _volReferenceIntermediate
    };
  };

  template < int nDim, Section section >
  Marmot::Utilities::StateView DisplacementParticle< nDim, section >::getStateView( const std::string& stateName,
                                                                                    int                qp ) const
  {
    if ( stateName == this->deactivationStateName )
      return this->deactivationStateView();
    return _mp->getStateView( stateName );
  }

  template < int nDim, Section section >
  DisplacementParticle< nDim, section >::DisplacementParticle(
    int                                                     elementID,
    const double*                                           centerCoordinates0,
    int                                                     sizeCenterCoordinates0,
    double                                                  volume,
    const std::string&                                      materialName,
    const double*                                           materialProperties,
    int                                                     nMaterialProperties,
    const Marmot::Discretizations::Meshfree::Approximation& approximation )
    : Marmot::Discretizations::Meshfree::GenericParticle< nDim >( elementID,
                                                                  centerCoordinates0,
                                                                  sizeCenterCoordinates0,
                                                                  volume,
                                                                  approximation ), // Call virtual base constructor
      _mp( std::make_unique< MaterialPointType< nDim > >( elementID,
                                                          Eigen::Map< const Eigen::Matrix< double, nDim, 1 > >(
                                                            centerCoordinates0 )
                                                            .data(),
                                                          sizeCenterCoordinates0,
                                                          volume ) ),
      _newmark_beta( 0. ),
      _newmark_gamma( 0. )
  {
    Marmot::Discretizations::MaterialSection materialSection( materialName, materialProperties, nMaterialProperties );

    _mp->assignMaterial( materialSection );
  }

  template < int nDim, Section section >
  void DisplacementParticle< nDim, section >::interpolateIncrement( const double* dQ,
                                                                    TensorD&      du,
                                                                    TensorDD&     du_dY ) const
  {
    using namespace Marmot::Math::Tensors::FastorIndices;
    using namespace Fastor;

    du.zeros();
    du_dY.zeros();
    for ( int B = 0; B < this->_nNodes; B++ ) {
      const auto dQU = TensorD( dQ + nDim * B );
      du += this->_N( B ) * dQU;
      // a deactivated particle translates with its center: the gradient of the increment is discarded (Delta F = I)
      if ( this->isDeactivated() )
        continue;
      du_dY += einsum< i, j >( dQU, TensorD( this->_dN_dY.col( B ).data() ) );
    }
  }

  template < int nDim, Section section >
  void DisplacementParticle< nDim, section >::computePhysicsKernels( const double* dQ,
                                                                     double*       fInt,
                                                                     double*       dFInt_ddQ,
                                                                     double        timeNew,
                                                                     double        dT )
  {

    using namespace Marmot::Math::Tensors::FastorIndices;
    using namespace Fastor;

    this->checkImplicitIncrementIsPossible();

    constexpr int nodeBlockSize = nDim;

    TensorD  du;
    TensorDD du_dY;
    interpolateIncrement( dQ, du, du_dY );
    evaluateMaterialPoint( du, du_dY, timeNew, dT );
    evaluateStabilization( dQ, dT, TimeIntegrationScheme::Implicit );

    const double density0 = _mp->getDensityUndeformed();

    auto v = _mp->getVelocity();
    auto a = _mp->getAcceleration();

    Tensor< double, nDim, nDim > da_ddu( 0.0 );
    Marmot::ContinuumMechanics::TimeIntegration::newmarkBetaIntegration< nDim >( du.data(),
                                                                                 v.data(),
                                                                                 a.data(),
                                                                                 dT,
                                                                                 this->_newmark_beta,
                                                                                 this->_newmark_gamma,
                                                                                 da_ddu.data() );
    _mp->setVelocity( v );
    _mp->setAcceleration( a );

    const double V0 = getVolumeUndeformed();

    Eigen::Map< Eigen::VectorXd > P( fInt, this->_nNodes * nodeBlockSize );
    Eigen::Map< Eigen::MatrixXd > K( dFInt_ddQ, this->_nNodes * nodeBlockSize, this->_nNodes * nodeBlockSize );

    const Tensor< double, nDim, nDim > dY_dx    = inv( _mp->dx_dY() );
    const Eigen::MatrixXd              d2N_dYdY = secondGradientsOfTrialFunctions();

    StiffnessOfNode< nDim, nDim > rowsOfNode;
    for ( int A = 0; A < this->_nNodes; A++ ) {

      const double T_A = this->_T( A );

      Tensor< double, nDim > r_U = internalForceOfNode( A, dY_dx );

      // add inertia
      r_U += density0 * a * T_A * V0;

      P.template segment< nDim >( nodeBlockSize * A ) += Eigen::Map< Eigen::Matrix< double, nDim, 1 > >( r_U.data() );

      // the rows of the tangent: the stiffness of the node plus its inertia
      rowsOfNode.setZero();
      addStiffnessOfNode( A, dY_dx, rowsOfNode );
      rowsOfNode.df_dIncrement += density0 * T_A * V0 *
                                  Eigen::Map< const Eigen::Matrix< double, nDim, nDim, Eigen::RowMajor > >(
                                    da_ddu.data() );
      addRowsOfNode( rowsOfNode, A, this->_N, this->_dN_dY, d2N_dYdY, K );
    }
  }

  template < int nDim, Section section >
  void DisplacementParticle< nDim, section >::updatePhysicsExplicit( const double* dQ, double timeNew, double dT )
  {
    TensorD  du;
    TensorDD du_dY;
    interpolateIncrement( dQ, du, du_dY );
    evaluateMaterialPoint( du, du_dY, timeNew, dT );
    if ( !this->isDeactivated() )
      evaluateStabilization( dQ, dT, TimeIntegrationScheme::Explicit );

    // a zero-length increment (the start of a step) leaves the rates as they are
    if ( dT <= 0.0 )
      return;

    const TensorD v_n  = _mp->getVelocity();
    const TensorD v_np = du / dT;
    _mp->setVelocity( v_np );
    _mp->setAcceleration( TensorD( ( v_np - v_n ) / dT ) );
  }

  template < int nDim, Section section >
  void DisplacementParticle< nDim, section >::computePhysicsKernelsExplicit( double* fInt )
  {
    if ( this->isDeactivated() )
      return;

    const TensorDD dY_dx = inv( _mp->dx_dY() );
    for ( int A = 0; A < this->_nNodes; A++ ) {
      Fastor::TensorMap< double, nDim > fInt_A( fInt + nDim * A );
      fInt_A += internalForceOfNode( A, dY_dx );
    }
  }

  template < int nDim, Section section >
  Fastor::Tensor< double, nDim > DisplacementParticle< nDim, section >::internalForceOfNode(
    int                                         A,
    const Fastor::Tensor< double, nDim, nDim >& dY_dx ) const
  {
    using namespace Marmot::Math::Tensors::FastorIndices;
    using namespace Fastor;

    const double  V0      = getVolumeUndeformed();
    const auto    dT_A_dY = TensorMap< const double, nDim >( this->_dT_dY.col( A ).data() );
    const TensorD dT_A_dx = einsum< ji, j >( dY_dx, dT_A_dY );

    TensorD f_A = einsum< i, ij >( dT_A_dx, _mp->response.S ) * V0;
    if constexpr ( isAxisymmetric )
      f_A( 0 ) += Hoop::force( this->_T( A ),
                               Hoop::radiusOfCenter( *_mp ),
                               _mp->outOfPlaneStretchIncrement(),
                               _mp->response.tau33,
                               V0 );
    return f_A;
  }

  template < int nDim, Section section >
  void DisplacementParticle< nDim, section >::evaluateMaterialPointAtCurrentState( double timeNew, double dT )
  {
    evaluateMaterialPoint( TensorD( 0.0 ), TensorDD( 0.0 ), timeNew, dT );
  }

  template < int nDim, Section section >
  void DisplacementParticle< nDim, section >::addStiffnessOfNode( int                                         A,
                                                                  const Fastor::Tensor< double, nDim, nDim >& dY_dx,
                                                                  StiffnessOfNode< nDim, nDim >& ofNode ) const
  {
    using namespace Marmot::Math::Tensors::FastorIndices;
    using namespace Fastor;

    const auto&   S       = _mp->response.S;
    const auto&   t       = _mp->tangents;
    const double  V0      = getVolumeUndeformed();
    const auto    dT_A_dY = TensorMap< const double, nDim >( this->_dT_dY.col( A ).data() );
    const TensorD dT_A_dx = einsum< ji, j >( dY_dx, dT_A_dY );

    const Tensor< double, nDim, nDim, nDim > material  = einsum< i, ijkl, to_ljk >( dT_A_dx, t.dS_dDeltaF );
    const Tensor< double, nDim, nDim >       dY_dx_x_S = einsum< li, ij >( dY_dx, S );
    const Tensor< double, nDim, nDim, nDim > geometric = einsum< lj, k >( dY_dx_x_S, dT_A_dx );
    ofNode.addToDisplacementGradientBlocks( V0 * ( material - geometric ) );

    if constexpr ( isAxisymmetric )
      Hoop::addStiffnessOfNode( this->_T( A ),
                                dT_A_dx,
                                Hoop::radiusOfCenter( *_mp ),
                                _mp->outOfPlaneStretchIncrement(),
                                V0,
                                _mp->response.tau33,
                                t.outOfPlane.dTau_dDeltaF33,
                                t.outOfPlane.dTau33_dDeltaF,
                                t.outOfPlane.dTau33_dDeltaF33,
                                ofNode );
  }

  template < int nDim, Section section >
  void DisplacementParticle< nDim, section >::describeStiffness( StiffnessVisitor&     visitor,
                                                                 double                timeNew,
                                                                 double                dT,
                                                                 TimeIntegrationScheme scheme )
  {
    if ( this->isDeactivated() )
      return;

    // what the evaluation changes is put back on return
    const SavedMaterialPoint saved( *_mp );

    evaluateMaterialPointAtCurrentState( timeNew, dT );
    evaluateStabilization( std::vector< double >( nDofPerNode * this->_nNodes, 0.0 ).data(), dT, scheme );

    const TensorDD dY_dx = inv( _mp->dx_dY() );
    describeStiffnessNodeByNode< nDim, nDim >( visitor,
                                               this->_N,
                                               this->_dN_dY,
                                               secondGradientsOfTrialFunctions(),
                                               [&]( int A, StiffnessOfNode< nDim, nDim >& ofNode ) {
                                                 addStiffnessOfNode( A, dY_dx, ofNode );
                                               } );
  }

  template < int nDim, Section section >
  void DisplacementParticle< nDim, section >::computeDistributedLoad( int           type,
                                                                      int           surfaceID,
                                                                      const double* load,
                                                                      double*       fExt,
                                                                      double*       dExt_dQ,
                                                                      double        timeNew,
                                                                      double        dT ) const
  {
    throw std::invalid_argument( Marmot::Utilities::MakeString()
                                 << __PRETTY_FUNCTION__ << ": a point particle has no faces for a distributed load" );
  }

  template < int nDim, Section section >
  void DisplacementParticle< nDim, section >::computeBodyLoad( int           type,
                                                               const double* load,
                                                               double*       fExt,
                                                               double*       dExt_dQ,
                                                               double        timeNew,
                                                               double        dT ) const
  {
    switch ( type ) {
    case BodyForce: {
      const double V0 = getVolumeUndeformed();
      for ( int A = 0; A < this->_nNodes; A++ )
        for ( int i = 0; i < nDofPerNodeU; i++ )
          fExt[nDofPerNodeU * A + i] -= this->_T( A ) * load[i] * V0;
      break;
    }
    default:
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__ << ": invalid body load type" );
    }
  }

  template < int nDim, Section section >
  void DisplacementParticle< nDim, section >::computeLumpedInertia( double* mLumped ) const
  {
    const double density0 = _mp->getDensityUndeformed();
    const double V0       = getVolumeUndeformed();

    for ( int A = 0; A < this->_nNodes; A++ ) { // Use base class _nNodes
      const double T_A    = this->_T( A );      // Use base class _T
      const int    idxA_u = nDofPerNodeU * A;

      for ( int i = 0; i < nDofPerNodeU; i++ ) {
        mLumped[idxA_u + i] += density0 * T_A * V0;
      }
    }
  }

  template < int nDim, Section section >
  void DisplacementParticle< nDim, section >::computeLumpedMomentum( double* pLumped ) const
  {
    const double density0 = _mp->getDensityUndeformed();
    const double V0       = getVolumeUndeformed();
    const auto   v        = _mp->getVelocity();

    for ( int A = 0; A < this->_nNodes; A++ ) { // Use base class _nNodes
      const double T_A    = this->_T( A );      // Use base class _T
      const int    idxA_u = nDofPerNodeU * A;

      for ( int i = 0; i < nDofPerNodeU; i++ ) {
        pLumped[idxA_u + i] += density0 * T_A * V0 * v[i];
      }
    }
  }

} // namespace Marmot::Discretizations::Meshfree
