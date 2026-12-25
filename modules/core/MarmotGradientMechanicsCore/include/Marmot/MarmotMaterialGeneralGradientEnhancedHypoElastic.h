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
#include "Marmot/MarmotExceptions.h"
#include "Marmot/MarmotJournal.h"
#include "Marmot/MarmotLowerDimensionalStress.h"
#include "Marmot/MarmotMath.h"
#include "Marmot/MarmotStateHelpers.h"
#include "Marmot/MarmotTypedefs.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace Marmot::Materials {

  /**
   * @brief Base class for general gradient-enhanced hypoelastic material models.
   * @details This class defines the interface for general gradient-enhanced hypoelastic material models,
   * including methods for computing stress, plane stress response, and managing state variables.
   * The template parameter `nNonlocalVariables` specifies the number of nonlocal variables used in the material model.
   *
   * In addition to the standard balance of linear momentum each nonlocal variable introduces an additional balance
   * equation, which is solved simultaneously with the balance of linear momentum. This balance equation is defined as:
   * \f[ \knl_i - \nabla ( c( \knl_i )\, \nabla \knl_i ) = s_i (\boldsymbol \varepsilon,\, \knl_i ) \f]
   * where \f$ \knl_i \f$ is the nonlocal variable, \f$ c( \knl_i ) \f$ is the nonlocal interaction parameter, and
   * \f$ s_i \f$ is the local driving variable for the nonlocal variable \f$ \knl_i \f$. The interaction
   * parameter
   * \f$ c( \knl_i ) \f$ defines the influence of the nonlocal variable on its own gradient and can be used to model
   * phenomena such as damage-dependent interactions. Also phase-field models can be implemented in this framework by
   * defining the nonlocal variable as the phase-field variable and the local driving variable as a function of the
   * strain tensor.
   */
  template < int nNonlocalVariables >
  class MaterialGradientEnhancedHypoElastic {

  protected:
    /// @brief The material properties, a copy owned by the material.
    const std::vector< double > materialProperties;
    /// @brief Number of material properties.
    const int nMaterialProperties;

  public:
    /// @brief Material number (identifier for the material).
    const int materialNumber;

    /**
     * @brief Constructor for the general gradient-enhanced hypoelastic material model.
     * @param matProperties_ Pointer to the array of material properties.
     * @param nMaterialProperties_ Number of material properties.
     * @param materialNumber_ Material number (identifier for the material).
     */
    MaterialGradientEnhancedHypoElastic( const double* matProperties_, int nMaterialProperties_, int materialNumber_ )
      : materialProperties( matProperties_, matProperties_ + nMaterialProperties_ ),
        nMaterialProperties( nMaterialProperties_ ),
        materialNumber( materialNumber_ )
    {
    }

    /**
     * @brief Virtual destructor.
     *
     * This class is abstract and instances are owned through base-class pointers
     * (e.g. the std::unique_ptr held by the gradient-enhanced elements), so the
     * destructor must be virtual — destroying a derived object through a base
     * pointer with a non-virtual destructor is undefined behaviour. libstdc++
     * silently invokes the wrong destructor, while libc++/clang diagnoses it
     * (-Wdelete-abstract-non-virtual-dtor) and emits a trap instruction, which
     * aborted every simulation using such a material on macOS/arm64.
     */
    virtual ~MaterialGradientEnhancedHypoElastic() = default;

    /// @brief Struct to hold the increment information.
    struct increment {
      Marmot::Math::Vector6d                      dStrain; ///< Increment of the strain tensor in Voigt notation
      Eigen::Vector< double, nNonlocalVariables > K;       ///< Nonlocal variables at the current increment
      Eigen::Vector< double, nNonlocalVariables > dK;      ///< Increment of the nonlocal variables
      double                                      time;    ///< Current time
      double                                      dT;      ///< Time increment
    };

    /// @brief Struct to hold the material response information.
    struct response {
      Marmot::Math::Vector6d                      stress; ///< Stress tensor in Voigt notation
      Eigen::Vector< double, nNonlocalVariables > KLocal; ///< Local driving variables at the current increment
      Eigen::Vector< double, nNonlocalVariables > c;      ///< Nonlocal interaction parameters at the current increment
      double*                                     stateVars;            ///< Pointer to the array of state variables
      double                                      elasticEnergyDensity; ///< Elastic strain energy density
      double                                      dissipation;          ///< Dissipation (if applicable)
    };

    /// @brief Struct to hold the algorithmic tangent matrices for the material model.
    struct tangents {
      /// @brief Algorithmic tangent matrix relating the increment of stress to the increment of strain.
      Marmot::Math::Matrix6d dStressddStrain = Marmot::Math::Matrix6d::Zero();
      /// @brief Algorithmic tangent matrix relating the increment of stress to the increment of nonlocal variables.
      Eigen::Matrix< double, 6, nNonlocalVariables >
        dStressddK = Eigen::Matrix< double, 6, nNonlocalVariables >::Zero();
      /// @brief Algorithmic tangent matrix relating the increment of local driving variables to the increment of
      /// strain.
      Eigen::Matrix< double, nNonlocalVariables, 6 >
        dKLocalddStrain = Eigen::Matrix< double, nNonlocalVariables, 6 >::Zero();
      /// @brief Algorithmic tangent matrix relating the increment of local driving variables to the increment of
      /// nonlocal variables.
      Eigen::Matrix< double, nNonlocalVariables, nNonlocalVariables >
        dKLocalddK = Eigen::Matrix< double, nNonlocalVariables, nNonlocalVariables >::Zero();
      /// @brief First derivative of nonlocal interaction parameters with respect to nonlocal variables.
      Eigen::Matrix< double, nNonlocalVariables, nNonlocalVariables >
        dcddK = Eigen::Matrix< double, nNonlocalVariables, nNonlocalVariables >::Zero();
      /// @brief Second derivative of nonlocal interaction parameters with respect to nonlocal variables.
      Eigen::Matrix< double, nNonlocalVariables, nNonlocalVariables >
        d2cddK2 = Eigen::Matrix< double, nNonlocalVariables, nNonlocalVariables >::Zero();
      /**
       * @brief Algorithmic tangent matrix relating the increment of the nonlocal interaction parameters to the
       * increment of strain.
       * @details Nonzero for an interaction parameter that depends on the local state, e.g., on a damage variable
       * driven by the strain; zero, the default, for an interaction parameter that depends at most on the nonlocal
       * variables.
       */
      Eigen::Matrix< double, nNonlocalVariables, 6 >
        dcddStrain = Eigen::Matrix< double, nNonlocalVariables, 6 >::Zero();
    };

    /// @brief The condensation of a 3D tangent to plane stress.
    using PlaneStressCondensation = Marmot::ContinuumMechanics::ReducedStress::Condensation< 3, 3 >;

    /**
     * @brief Derivatives of the 3D strain in plane stress, where the free strains \f$\varepsilon_{33}, \gamma_{13},
     * \gamma_{23}\f$ follow from the in-plane strain and the nonlocal variables.
     * @details The total derivatives of a quantity \f$y( \boldsymbol\varepsilon, \knl )\f$ in plane stress are
     * \f$\frac{\partial y}{\partial \boldsymbol\varepsilon} \frac{\partial \boldsymbol\varepsilon}{\partial
     * \boldsymbol\varepsilon_p}\f$ and \f$\frac{\partial y}{\partial \knl} + \frac{\partial y}{\partial
     * \boldsymbol\varepsilon} \frac{\partial \boldsymbol\varepsilon}{\partial \knl}\f$.
     */
    struct planeStressStrainSensitivity {
      /// @brief 3D strain wrt the in-plane strain, in the columns 11, 22 and 12; the other columns are zero.
      Marmot::Math::Matrix6d dStrain_dStrainInPlane = Marmot::Math::Matrix6d::Zero();
      /// @brief 3D strain wrt the nonlocal variables.
      Eigen::Matrix< double, 6, nNonlocalVariables >
        dStrain_dK = Eigen::Matrix< double, 6, nNonlocalVariables >::Zero();
    };

    /**
     * @brief Layout of the state variables for the material model.
     * @note Must be defined in derived classes to specify the structure and organization of the state variables used in
     * the material model.
     */
    Marmot::Utilities::StateLayoutDynamic stateLayout;

    /**
     * @brief Compute the stress response of the material model including the algorithmic tangents.
     * @param[in,out] res Reference to the response struct to be filled with the computed stress and other response
     * variables.
     * @param[in,out] tan Reference to the tangents struct to be filled with the computed algorithmic tangent matrices.
     * @param[in] inc Reference to the increment struct containing the strain increment, nonlocal variable increments,
     * and time information.
     *
     * This method must be implemented in derived classes to compute the stress response based on the specific material
     * model.
     */
    virtual void computeStress( response& res, tangents& tan, const increment& inc ) const = 0;

    /**
     * @brief Compute the stress response of the material model.
     * @param[in,out] res Reference to the response struct to be filled with the computed stress and other response
     * variables.
     * @param[in] inc Reference to the increment struct containing the strain increment, nonlocal variable increments,
     * and time information.
     *
     * This method can be used when only the stress response is needed without the tangents, e.g., for explicit
     * dynamics. The default implementation calls the `computeStress` method and ignores the tangents, which can be
     * computationally expensive to compute.
     */
    virtual void computeStressExplicit( response& res, const increment& inc ) const
    {
      tangents tan;
      computeStress( res, tan, inc );
    }

    /**
     * @brief Compute the plane stress response of the material model.
     * @param[in,out] res Reference to the response struct to be filled with the computed stress and other response
     * variables.
     * @param[in,out] tan Reference to the tangents struct to be filled with the algorithmic tangents in plane stress:
     * the derivatives with respect to the strain are those with respect to the in-plane strain (the columns 33, 13 and
     * 23 are zero), and all first derivatives include the change of the free strains.
     * @param[in] inc Reference to the increment struct containing the strain increment, nonlocal variable increments,
     * and time information.
     *
     * The default implementation is iteratePlaneStress() around computeStress(), followed by
     * condensePlaneStressTangents(): \f$\sigma_{33} = \sigma_{13} =
     * \sigma_{23} = 0\f$ for the prescribed in-plane strain increment. Derived classes can override this method if a
     * different approach for plane stress computation is desired.
     */
    virtual void computePlaneStress( response& res, tangents& tan, const increment& inc ) const
    {
      const auto condensation = iteratePlaneStress( res, tan, inc );
      condensePlaneStressTangents( tan, condensation );
    }

    /**
     * @brief The plane stress iteration of computePlaneStress() around a given 3D stress update.
     * @tparam ComputeStress3D Callable with the signature of computeStress().
     * @param nStateVars Number of state variables of the material.
     * @param[in,out] res Response, as for computePlaneStress().
     * @param[in,out] tan Tangents of the last call of @p computeStress3D, i.e., of the converged 3D state; see
     * condensePlaneStressTangents().
     * @param[in] inc Increment, as for computePlaneStress(): its components \f$\Delta\varepsilon_{11},
     * \Delta\varepsilon_{22}, \Delta\gamma_{12}\f$ are prescribed, its \f$\Delta\gamma_{13}, \Delta\gamma_{23}\f$ are
     * the initial guess (zero from the elements), and \f$\Delta\varepsilon_{33}\f$ starts from the isochoric guess.
     * @param computeStress3D The 3D stress update, e.g., a variant of computeStress() with additional outputs.
     * @return The condensation of the converged 3D tangent.
     * @details Marmot::ContinuumMechanics::ReducedStress::computeReducedStress() with the free components
     * \f$\sigma_{33} = \sigma_{13} = \sigma_{23} = 0\f$; every call of @p computeStress3D starts from the response and
     * the state variables of the start of the increment. The last call of @p computeStress3D is the one at the
     * converged strain, so additional outputs of the callable refer to the converged 3D state. Throws
     * Marmot::Utilities::StressUpdateFailed if the iteration fails; @p res and the state variables are then those of
     * the start of the increment.
     */
    template < typename ComputeStress3D >
    static PlaneStressCondensation iteratePlaneStress( int               nStateVars,
                                                       response&         res,
                                                       tangents&         tan,
                                                       const increment&  inc,
                                                       ComputeStress3D&& computeStress3D )
    {
      using namespace Marmot::ContinuumMechanics::ReducedStress;

      Eigen::Map< Eigen::VectorXd > stateVars( res.stateVars, nStateVars );
      const Eigen::VectorXd         stateVarsOld = stateVars;
      const response                resOld       = res;
      increment                     incTemp      = inc;

      auto stressUpdate3D = [&]( const Marmot::Math::Vector6d& dStrain,
                                 Marmot::Math::Vector6d&       stress,
                                 Marmot::Math::Matrix6d&       dStress_dStrain ) {
        res             = resOld;
        stateVars       = stateVarsOld;
        incTemp.dStrain = dStrain;
        computeStress3D( res, tan, incTemp );
        stress          = res.stress;
        dStress_dStrain = tan.dStressddStrain;
      };

      // initial guess: isochoric
      Marmot::Math::Vector6d dStrain = inc.dStrain;
      dStrain( 2 )                   = -inc.dStrain( 0 ) - inc.dStrain( 1 );

      try {
        return computeReducedStress( stressUpdate3D, dStrain, planeStressPrescribed, planeStressFree );
      }
      catch ( const Marmot::Utilities::StressUpdateFailed& ) {
        res       = resOld;
        stateVars = stateVarsOld;
        throw;
      }
    }

    /**
     * @brief The plane stress iteration around computeStress().
     * @param[in,out] res Response, as for computePlaneStress().
     * @param[in,out] tan Tangents of the converged 3D state.
     * @param[in] inc Increment, as for computePlaneStress().
     * @return The condensation of the converged 3D tangent.
     */
    PlaneStressCondensation iteratePlaneStress( response& res, tangents& tan, const increment& inc ) const
    {
      return iteratePlaneStress( stateLayout.totalSize(),
                                 res,
                                 tan,
                                 inc,
                                 [this]( response& res3D, tangents& tan3D, const increment& inc3D ) {
                                   computeStress( res3D, tan3D, inc3D );
                                 } );
    }

    /**
     * @brief Condense the tangents of the converged 3D state to plane stress: from the partial derivatives with
     * respect to the 3D strain to the total ones with respect to the in-plane strain and the nonlocal variables.
     * @param[in,out] tan The tangents from iteratePlaneStress(); on output as for computePlaneStress(). The second
     * derivative d2cddK2 is not changed.
     * @param[in] condensation The condensation from iteratePlaneStress().
     * @return The sensitivity of the 3D strain, to condense the derivatives of further quantities.
     * @throws Marmot::Utilities::StressUpdateFailed if the free strains cannot compensate the change of the free
     * stresses with the nonlocal variables (Marmot::ContinuumMechanics::ReducedStress::freeStrainSensitivity()).
     */
    static planeStressStrainSensitivity condensePlaneStressTangents( tangents&                      tan,
                                                                     const PlaneStressCondensation& condensation )
    {
      using namespace Marmot::ContinuumMechanics::ReducedStress;

      const Eigen::Matrix< double, 3, nNonlocalVariables > dStressFree_dK = tan.dStressddK( planeStressFree,
                                                                                            Eigen::placeholders::all );

      planeStressStrainSensitivity sensitivity;
      auto& [dStrain_dStrainInPlane, dStrain_dK] = sensitivity;

      dStrain_dStrainInPlane( planeStressPrescribed, planeStressPrescribed ).setIdentity();
      dStrain_dStrainInPlane( planeStressFree, planeStressPrescribed ) = condensation.dStrainF_dStrainP;
      dStrain_dK( planeStressFree, Eigen::placeholders::all ) = freeStrainSensitivity( condensation, dStressFree_dK );

      tan.dStressddK += tan.dStressddStrain * dStrain_dK;
      tan.dKLocalddK += tan.dKLocalddStrain * dStrain_dK;
      tan.dcddK += tan.dcddStrain * dStrain_dK;

      tan.dStressddStrain *= dStrain_dStrainInPlane;
      tan.dKLocalddStrain *= dStrain_dStrainInPlane;
      tan.dcddStrain *= dStrain_dStrainInPlane;

      return sensitivity;
    }

    /**
     * @brief Compute the plane stress response of the material model without computing tangents.
     * @param[in,out] res Reference to the response struct to be filled with the computed plane stress and other
     * response variables.
     * @param[in] inc Reference to the increment struct containing the strain increment, nonlocal variable increments,
     * and time information.
     *
     * This method can be used when only the plane stress response is needed without the tangents, e.g., for explicit
     * dynamics. The default implementation is iteratePlaneStress() around computeStress(), without the condensation of
     * the tangents. A class that overrides computePlaneStress() overrides this method consistently.
     */
    virtual void computePlaneStressExplicit( response& res, const increment& inc ) const
    {
      tangents tan;
      iteratePlaneStress( res, tan, inc );
    }

    /**
     * @brief Get a view to the state variables.
     * @param stateName Name of the state variable
     * @param stateVars Pointer to the state variable array
     * @return StatView to access the state variable
     */
    Marmot::Utilities::StateView getStateView( const std::string& stateName, double* stateVars ) const
    {
      return stateLayout.getStateView( stateVars, stateName );
    }

    /**
     * @brief Get the total number of required state variables.
     * @return Total number of required state variables
     */
    int getNumberOfRequiredStateVars() const { return stateLayout.totalSize(); }

    /**
     * @brief Initialize the state variables at a material point.
     * @param stateVars Pointer to the state variable array
     * @param nStateVars Number of state variables
     *
     * @note The default implementation initializes all state variables to zero.
     */
    virtual void initializeYourself( double* stateVars, int nStateVars )
    {
      for ( int i = 0; i < nStateVars; ++i ) {
        stateVars[i] = 0.0;
      }
    }
    /**
     * @brief Get the density of the material.
     * @param stateVars Pointer to the array of state variables
     * @return Density of the material
     *
     * This method must be implemented in derived classes to return the density of the material, which is required for
     * dynamic analyses.
     */
    virtual double getDensity( const double* stateVars ) const = 0;

    /**
     * @brief Get the maximum wave speed for the current response state.
     * @param currentResponse Current response state
     * @param K The non-local field values the tangent is to be evaluated at; zero (the default)
     *          asks for the response of the material with its non-local field undamaged.
     * @return Maximum wave speed
     * @details The default implementation computes the 3D algorithmic tangent and returns
     *          `sqrt(max(C_ii) / rho)` with `C_ii` from the Voigt tangent diagonal entries.
     *
     * @note The field is passed in because it is an INPUT to the constitutive law, not a state the
     *       response carries. Leaving it at zero therefore means "zero", not "whatever it currently
     *       is" -- and where damage is driven by that field alone (`m = 1` in GCDP) that is the
     *       virgin tangent however damaged the point is. Pass the current field for the current wave
     *       speed; take the default for an undamaged reference or a conservative critical time step.
     *
     * @note The default is not cheap: it copies the state and runs the full stress update at a zero
     *       strain increment, which on a non-yielding point costs about as much as the stress update
     *       itself. That is fine for a critical time step, computed once per step, but the artificial
     *       bulk viscosity's damage degradation asks for the CURRENT wave speed on every quadrature
     *       point on every explicit increment, and there the default doubles the material cost. A
     *       material whose degraded tangent at a zero strain increment has a closed form -- the usual
     *       \f$(1-\omega)\,\mathbb{C}^\mathrm{el}\f$ of a damage model -- should override this with
     *       that closed form. The override must return what the default returns for it, must honour
     *       `K` as an input, and must not touch the state.
     * Marmot::Testing::checkMaximumWaveSpeedOverrideMatchesDefault() checks all three against the default.
     */
    virtual double getMaximumWaveSpeed(
      const response&                                    currentResponse,
      const Eigen::Vector< double, nNonlocalVariables >& K = Eigen::Vector< double, nNonlocalVariables >::Zero() ) const
    {
      const int nStateVars = getNumberOfRequiredStateVars();

      std::vector< double > stateVarsCopy( nStateVars, 0.0 );
      if ( currentResponse.stateVars != nullptr && nStateVars > 0 ) {
        std::copy_n( currentResponse.stateVars, nStateVars, stateVarsCopy.begin() );
      }

      response responseCopy  = currentResponse;
      responseCopy.stateVars = stateVarsCopy.data();

      tangents  tan;
      increment inc;
      inc.dStrain = Marmot::Math::Vector6d::Zero();
      inc.K       = K;
      inc.dK      = Eigen::Vector< double, nNonlocalVariables >::Zero();
      inc.time    = 0.0;
      inc.dT      = 1.0;

      computeStress( responseCopy, tan, inc );

      const double maxStiffnessDiagonal = std::max( { tan.dStressddStrain( 0, 0 ),
                                                      tan.dStressddStrain( 1, 1 ),
                                                      tan.dStressddStrain( 2, 2 ),
                                                      tan.dStressddStrain( 3, 3 ),
                                                      tan.dStressddStrain( 4, 4 ),
                                                      tan.dStressddStrain( 5, 5 ) } );
      const double density              = getDensity( responseCopy.stateVars );

      return density > 0.0 ? std::sqrt( std::max( 0.0, maxStiffnessDiagonal ) / density ) : 0.0;
    }

    /**
     * @brief Get the nonlocal viscosity of the material.
     * @param stateVars Pointer to the array of state variables
     * @return Vector containing the nonlocal viscosity values for each nonlocal variable
     *
     * This method must be implemented in derived classes to return the nonlocal viscosity values, which are required
     * for dynamic analyses involving nonlocal variables. The returned vector should have a length equal to
     * `nNonlocalVariables`.
     */
    virtual std::vector< double > getNonlocalViscosity( const double* stateVars ) const = 0;

    /**
     * @brief Get the micro-inertia \f$m_k\f$ of each nonlocal variable.
     * @param stateVars Pointer to the array of state variables
     * @return Vector containing the micro-inertia of each nonlocal variable, in seconds squared
     *
     * @details It multiplies the second time derivative of the nonlocal variable, turning its balance from the
     * parabolic (viscous) equation
     * \f$ \eta\,\dot{\bar\varepsilon} + \bar\varepsilon - c\,\nabla^2\bar\varepsilon = \tilde\varepsilon \f$
     * into the damped hyperbolic one
     * \f$ m_k\,\ddot{\bar\varepsilon} + \eta\,\dot{\bar\varepsilon} + \bar\varepsilon -
     * c\,\nabla^2\bar\varepsilon = \tilde\varepsilon \f$, whose critical time step falls off with \f$h\f$ rather than
     * with \f$h^2\f$. The nonlocal viscosity keeps its meaning exactly: what was the coefficient of the highest time
     * derivative becomes the damping.
     *
     * It sits here, next to getNonlocalViscosity(), because the two are **one parameter and not two**: the zeroth-order
     * reaction mode does not ring only while \f$m_k \le \eta^2/4\f$, and the largest admissible value is the best one
     * because the critical time step grows with \f$\sqrt{m_k}\f$. Nothing could check that while the two lived at
     * different levels of the stack, and the deck author computed \f$\eta^2/4\f$ by hand; see
     * validatedNonlocalMicroInertia(), which derived classes should return through.
     *
     * @note The default is zero for every nonlocal variable, which is the quasi-static model and the behaviour of every
     * material that predates this interface: the field is then first order in time and is integrated by its viscosity
     * alone. A derived class opts in by overriding this, and a run opts in by giving the material the property the
     * override reads -- so this is deliberately not pure virtual, unlike getNonlocalViscosity(), which a
     * gradient-enhanced material must answer for any explicit path to exist at all.
     */
    virtual std::vector< double > getNonlocalMicroInertia( [[maybe_unused]] const double* stateVars ) const
    {
      return std::vector< double >( nNonlocalVariables, 0.0 );
    }

  protected:
    /**
     * @brief Validate a micro-inertia against this material's own nonlocal viscosity.
     * @param microInertia The micro-inertia of each nonlocal variable, as read from the material properties
     * @param stateVars Pointer to the array of state variables, to evaluate the nonlocal viscosity at
     * @return @p microInertia unchanged, if every entry is admissible
     * @throws std::invalid_argument if an entry is non-finite, negative, or exceeds \f$\eta^2/4\f$
     *
     * @details Three failures, each of which is silent without this check:
     *
     * - a **non-finite** micro-inertia passes every ordering test, so a NaN would propagate into the lumped inertia
     *   and from there into every increment;
     * - a **negative** one would make the nonlocal field integrate backwards in time;
     * - one **above \f$\eta^2/4\f$** leaves the zeroth-order reaction mode underdamped, so the regularisation rings.
     *   That does not present as a failure but as noise on the nonlocal field, which is indistinguishable by eye from
     *   the mesh-scale oscillation the gradient enhancement exists to remove.
     *
     * A viscosity of zero admits no micro-inertia at all: an undamped second-order field rings forever.
     */
    std::vector< double > validatedNonlocalMicroInertia( std::vector< double > microInertia,
                                                         const double*         stateVars ) const
    {
      const std::vector< double > eta = getNonlocalViscosity( stateVars );

      for ( size_t n = 0; n < microInertia.size(); n++ ) {

        if ( !std::isfinite( microInertia[n] ) )
          throw std::invalid_argument( Marmot::Utilities::MakeString()
                                       << __PRETTY_FUNCTION__ << ": the micro-inertia of nonlocal variable " << n
                                       << " is not a finite number; a NaN passes every ordering test and would "
                                          "propagate into the lumped inertia." );

        if ( microInertia[n] < 0.0 )
          throw std::invalid_argument( Marmot::Utilities::MakeString()
                                       << __PRETTY_FUNCTION__ << ": the micro-inertia of nonlocal variable " << n
                                       << " is negative, which would make the nonlocal field integrate backwards in "
                                          "time." );

        /* The relative slack is what makes the RECOMMENDED value reachable. m_k = eta^2/4 is the best
         * choice, and a deck states both numbers in decimal -- eta = 2e-7 with m_k = 1e-14, say --
         * which rounds to 9.999999999999998e-15 here and would miss a bare `>` by one ulp. Rejecting
         * the one pairing the documentation asks for is not a defensible reading of a bound whose
         * violation is a matter of degree.
         */
        const double admissible = 0.25 * eta[n] * eta[n];
        if ( microInertia[n] > admissible * ( 1.0 + 1e-9 ) )
          throw std::invalid_argument(
            Marmot::Utilities::MakeString()
            << __PRETTY_FUNCTION__ << ": the micro-inertia of nonlocal variable " << n << " is " << microInertia[n]
            << ", above the largest admissible eta^2/4 = " << admissible << " for a nonlocal viscosity of " << eta[n]
            << ". Above it the zeroth-order reaction mode is underdamped and the regularisation rings, "
               "which looks like the mesh-scale oscillation the gradient enhancement exists to remove. "
               "Take exactly eta^2/4: it is the largest admissible value and hence the best one, since "
               "the critical time step grows with sqrt(m_k)." );
      }

      return microInertia;
    }
  };

} // namespace Marmot::Materials
