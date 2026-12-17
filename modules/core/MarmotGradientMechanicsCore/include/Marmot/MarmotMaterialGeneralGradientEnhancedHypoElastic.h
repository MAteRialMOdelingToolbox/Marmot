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
#include <array>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <utility>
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
     * @param[in,out] tan Reference to the tangents struct to be filled with the algorithmic tangents of the converged
     * 3D state; the condensation to plane stress is left to the caller
     * (Marmot::ContinuumMechanics::ReducedStress::condense()).
     * @param[in] inc Reference to the increment struct containing the strain increment, nonlocal variable increments,
     * and time information.
     *
     * The default implementation is iteratePlaneStress() around computeStress(): \f$\sigma_{33} = \sigma_{13} =
     * \sigma_{23} = 0\f$ for the prescribed in-plane strain increment. Derived classes can override this method if a
     * different approach for plane stress computation is desired.
     */
    virtual void computePlaneStress( response& res, tangents& tan, const increment& inc ) const
    {
      using namespace std::placeholders;
      iteratePlaneStress( stateLayout.totalSize(),
                          res,
                          tan,
                          inc,
                          std::bind( &MaterialGradientEnhancedHypoElastic::computeStress, this, _1, _2, _3 ) );
    }

    /**
     * @brief The plane stress iteration of computePlaneStress() around a given 3D stress update.
     * @tparam ComputeStress3D Callable with the signature of computeStress().
     * @param nStateVars Number of state variables of the material.
     * @param[in,out] res Response, as for computePlaneStress().
     * @param[in,out] tan Tangents of the last call of @p computeStress3D, i.e., of the converged 3D state.
     * @param[in] inc Increment, as for computePlaneStress(): its components \f$\Delta\varepsilon_{11},
     * \Delta\varepsilon_{22}, \Delta\gamma_{12}\f$ are prescribed, its \f$\Delta\gamma_{13}, \Delta\gamma_{23}\f$ are
     * the initial guess (zero from the elements), and \f$\Delta\varepsilon_{33}\f$ starts from the isochoric guess.
     * @param computeStress3D The 3D stress update, e.g., a variant of computeStress() with additional outputs.
     * @details iterateReducedStress() with the free components \f$\sigma_{33} = \sigma_{13} = \sigma_{23} = 0\f$.
     */
    template < typename ComputeStress3D >
    static void iteratePlaneStress( int               nStateVars,
                                    response&         res,
                                    tangents&         tan,
                                    const increment&  inc,
                                    ComputeStress3D&& computeStress3D )
    {
      using namespace Marmot::ContinuumMechanics;

      // initial guess: isochoric
      increment initialGuess    = inc;
      initialGuess.dStrain( 2 ) = -inc.dStrain( 0 ) - inc.dStrain( 1 );

      iterateReducedStress( nStateVars,
                            res,
                            tan,
                            initialGuess,
                            ReducedStress::planeStressPrescribed,
                            ReducedStress::planeStressFree,
                            std::forward< ComputeStress3D >( computeStress3D ) );
    }

    /**
     * @brief Compute the uniaxial stress response of the material model.
     * @param[in,out] res Reference to the response struct to be filled with the computed stress and other response
     * variables.
     * @param[in,out] tan Reference to the tangents struct to be filled with the algorithmic tangents of the converged
     * 3D state; the condensation to uniaxial stress is left to the caller
     * (Marmot::ContinuumMechanics::ReducedStress::condense()).
     * @param[in] inc Reference to the increment struct containing the strain increment, nonlocal variable increments,
     * and time information.
     *
     * The default implementation is iterateUniaxialStress() around computeStress(): all stresses but
     * \f$\sigma_{11}\f$ vanish for the prescribed strain increment \f$\Delta\varepsilon_{11}\f$. Derived classes can
     * override this method if a different approach for uniaxial stress computation is desired.
     */
    virtual void computeUniaxialStress( response& res, tangents& tan, const increment& inc ) const
    {
      using namespace std::placeholders;
      iterateUniaxialStress( stateLayout.totalSize(),
                             res,
                             tan,
                             inc,
                             std::bind( &MaterialGradientEnhancedHypoElastic::computeStress, this, _1, _2, _3 ) );
    }

    /**
     * @brief The uniaxial stress iteration of computeUniaxialStress() around a given 3D stress update.
     * @tparam ComputeStress3D Callable with the signature of computeStress().
     * @param nStateVars Number of state variables of the material.
     * @param[in,out] res Response, as for computeUniaxialStress().
     * @param[in,out] tan Tangents of the last call of @p computeStress3D, i.e., of the converged 3D state.
     * @param[in] inc Increment, as for computeUniaxialStress(): its component \f$\Delta\varepsilon_{11}\f$ is
     * prescribed, the other components are the initial guess (zero from the elements, as in
     * Marmot::Materials::MaterialHypoElastic::computeUniaxialStress).
     * @param computeStress3D The 3D stress update, e.g., a variant of computeStress() with additional outputs.
     * @details iterateReducedStress() with the free components \f$\sigma_{22} = \sigma_{33} = \sigma_{12} =
     * \sigma_{13} = \sigma_{23} = 0\f$.
     */
    template < typename ComputeStress3D >
    static void iterateUniaxialStress( int               nStateVars,
                                       response&         res,
                                       tangents&         tan,
                                       const increment&  inc,
                                       ComputeStress3D&& computeStress3D )
    {
      using namespace Marmot::ContinuumMechanics;

      iterateReducedStress( nStateVars,
                            res,
                            tan,
                            inc,
                            ReducedStress::uniaxialStressPrescribed,
                            ReducedStress::uniaxialStressFree,
                            std::forward< ComputeStress3D >( computeStress3D ) );
    }

    /**
     * @brief A reduced stress state (plane or uniaxial stress) of a given 3D stress update, shared by
     * iteratePlaneStress() and iterateUniaxialStress().
     * @tparam nP Number of prescribed components.
     * @tparam nF Number of stress-free components.
     * @tparam ComputeStress3D Callable with the signature of computeStress().
     * @param nStateVars Number of state variables of the material.
     * @param[in,out] res Response of the start of the increment; on return, that of the converged 3D state.
     * @param[in,out] tan Tangents of the last call of @p computeStress3D, i.e., of the converged 3D state.
     * @param[in] inc Increment: its strain components at @p p are prescribed, those at @p f are the initial guess.
     * @param p The prescribed components.
     * @param f The stress-free components.
     * @param computeStress3D The 3D stress update.
     * @details Marmot::ContinuumMechanics::ReducedStress::computeReducedStress() with \f$\sigma_f = 0\f$; every call of
     * @p computeStress3D starts from the response and the state variables of the start of the increment. The last
     * call of @p computeStress3D is the one at the converged strain, so additional outputs of the callable refer to
     * the converged 3D state. Throws Marmot::Utilities::StressUpdateFailed if the iteration fails; @p res and the
     * state variables are then those of the start of the increment.
     */
    template < std::size_t nP, std::size_t nF, typename ComputeStress3D >
    static void iterateReducedStress( int                          nStateVars,
                                      response&                    res,
                                      tangents&                    tan,
                                      const increment&             inc,
                                      const std::array< int, nP >& p,
                                      const std::array< int, nF >& f,
                                      ComputeStress3D&&            computeStress3D )
    {
      using namespace Marmot::ContinuumMechanics;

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

      Marmot::Math::Vector6d dStrain = inc.dStrain;
      try {
        ReducedStress::computeReducedStress( stressUpdate3D, dStrain, p, f );
      }
      catch ( const Marmot::Utilities::StressUpdateFailed& ) {
        res       = resOld;
        stateVars = stateVarsOld;
        throw;
      }
    }

    /**
     * @brief Compute the plane stress response of the material model without computing tangents.
     * @param[in,out] res Reference to the response struct to be filled with the computed plane stress and other
     * response variables.
     * @param[in] inc Reference to the increment struct containing the strain increment, nonlocal variable increments,
     * and time information.
     *
     * This method can be used when only the plane stress response is needed without the tangents, e.g., for explicit
     * dynamics. The default implementation calls the `computePlaneStress` method ignoring the tangents.
     * This method maybe overridden in derived classes if a different approach for plane stress computation is desired.
     */
    virtual void computePlaneStressExplicit( response& res, const increment& inc ) const
    {
      tangents tan;
      computePlaneStress( res, tan, inc );
    }

    /**
     * @brief Compute the uniaxial stress response of the material model without computing tangents.
     * @param[in,out] res Reference to the response struct to be filled with the computed uniaxial stress and other
     * response variables.
     * @param[in] inc Reference to the increment struct containing the strain increment, nonlocal variable increments,
     * and time information.
     *
     * The default implementation calls computeUniaxialStress() ignoring the tangents; derived classes may override it,
     * as computePlaneStressExplicit().
     */
    virtual void computeUniaxialStressExplicit( response& res, const increment& inc ) const
    {
      tangents tan;
      computeUniaxialStress( res, tan, inc );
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
