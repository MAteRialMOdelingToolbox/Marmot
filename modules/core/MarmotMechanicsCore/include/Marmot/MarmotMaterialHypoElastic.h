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
#include "Marmot/MarmotPortability.h"
#include "Marmot/MarmotStateHelpers.h"
#include "Marmot/MarmotTypedefs.h"
#include <algorithm>
#include <cmath>
#include <vector>

namespace Marmot::Materials {

  /**
   *
   * Derived abstract base class for elastic materials expressed purely in rate form.
   *
   * In general, the nominal stress rate tensor \f$ \sigRate \f$ can be written as a function of the nominal stress
   * tensor \f$ \sig \f$, the stretching rate tensor \f$ \epsRate \f$ and the time \f$ t \f$.
   *
   * \f[  \displaystyle \sigRate = f( \sig, \epsRate, t, ...) \f]
   *
   * In course of numerical time integration, this relation will be formulated incrementally as
   *
   * \f[  \displaystyle \Delta \sig = f ( \sig_n, \Delta\eps, \Delta t, t_n, ...) \f]
   *
   * with
   *
   * \f[  \displaystyle \Delta\eps =  \epsRate\, \Delta t \f]
   *
   * and the algorithmic tangent
   *
   * \f[ \displaystyle \frac{d \sig }{d \eps } =  \frac{d \Delta \sig }{d \Delta \eps } \f]
   *
   * This formulation is compatible with an Abaqus interface.
   */
  class MaterialHypoElastic {

  protected:
    const std::vector< double > materialProperties;  ///< The material properties, a copy owned by the material
    const int                   nMaterialProperties; ///< Number of material properties

  public:
    const int materialNumber; ///< Integer identifier for this material instance
    /**
     * @brief Constructs the material with a given set of material properties and an identifier.
     * @param[in] matProperties_       Pointer to the array of material properties.
     * @param[in] nMaterialProperties_ Number of entries in @p matProperties_.
     * @param[in] materialNumber_      Integer identifying this material instance.
     */
    MaterialHypoElastic( const double* matProperties_, int nMaterialProperties_, int materialNumber_ )
      : materialProperties( matProperties_, matProperties_ + nMaterialProperties_ ),
        nMaterialProperties( nMaterialProperties_ ),
        materialNumber( materialNumber_ )
    {
    }

    /// Default destructor
    virtual ~MaterialHypoElastic() = default;

    /// Layout of the state variables
    Marmot::Utilities::StateLayoutDynamic stateLayout;

    /// Structure to hold the material state at a material point in 3D
    struct state3D {
      Marmot::Math::Vector6d stress;               ///< Cauchy stress tensor in Voigt notation
      double                 elasticEnergyDensity; ///< Elastic strain energy density
      double                 dissipation;          ///< Dissipation
      double*                stateVars;            ///< Pointer to array of state variables
      /**
       * @brief Default constructor for state3D
       * Initializes stress to zero, energy and dissipation to zero, and stateVars to nullptr.
       */
      state3D()
        : stress( Marmot::Math::Vector6d::Zero() ),
          elasticEnergyDensity( 0.0 ),
          dissipation( 0.0 ),
          stateVars( nullptr )
      {
      }
      /**
       * @brief Constructor for initializing state3D
       * @param stress_ Cauchy stress tensor in Voigt notation
       * @param elasticEnergyDensity_ Elastic strain energy density
       * @param dissipation_ Dissipation
       * @param stateVars_ Pointer to array of state variables
       */
      state3D( Marmot::Math::Vector6d stress_, double elasticEnergyDensity_, double dissipation_, double* stateVars_ )
        : stress( stress_ ),
          elasticEnergyDensity( elasticEnergyDensity_ ),
          dissipation( dissipation_ ),
          stateVars( stateVars_ )
      {
      }
    };

    // Structure to hold the material state at a material point for 2D plane stress
    /// @brief Structure holding the material state at a material point for 2D plane stress.
    struct state2D {
      Marmot::Math::Vector3d stress;               ///< 2D Cauchy stress tensor in Voigt notation
      double                 elasticEnergyDensity; ///< Elastic strain energy density
      double                 dissipation;          ///< Dissipation
      double*                stateVars;            ///< Pointer to array of state variables

      state2D()
        : stress( Marmot::Math::Vector3d::Zero() ),
          elasticEnergyDensity( 0.0 ),
          dissipation( 0.0 ),
          stateVars( nullptr )
      {
      }
    };

    // Structure to hold the material state at a material point for 1D uniaxial stress
    /// @brief Structure holding the material state at a material point for 1D uniaxial stress.
    struct state1D {
      double  stress;               ///< 1D Cauchy stress
      double  elasticEnergyDensity; ///< Elastic strain energy density
      double  dissipation;          ///< Dissipation
      double* stateVars;            ///< Pointer to array of state variables

      state1D() : stress( 0.0 ), elasticEnergyDensity( 0.0 ), dissipation( 0.0 ), stateVars( nullptr ) {}
    };

    /// @brief Structure carrying (pseudo-)time information passed to the material routines.
    struct timeInfo {
      double time; ///< Current (pseudo-)time
      double dT;   ///< (Pseudo-)time increment from the old (pseudo-)time to the current (pseudo-)time
    };

    /// Characteristic element length
    double characteristicElementLength;
    /**
     * Set the characteristic element length at the considered quadrature point.
     * It is needed for the regularization of materials with softening behavior based on the mesh-adjusted softening
     * modulus.
     *
     * @param[in] length characteristic length; will be assigned to @ref characteristicElementLength
     */
    MARMOT_API void setCharacteristicElementLength( double length );

    /**
     * For a given linearized strain increment \f$\Delta\boldsymbol{\varepsilon}\f$ at the old and the current time,
     * compute the Cauchy stress and the algorithmic tangent
     * \f$\frac{\partial\boldsymbol{\sigma}^{(n+1)}}{\partial\boldsymbol{\varepsilon}^{(n+1)}}\f$.
     *
     * @param[in,out]	state  A state3D instance carrying stress, strain energy, and state variables
     * @param[in,out]	dStress_dStrain	Algorithmic tangent representing the derivative of the Cauchy stress tensor with
     * respect to the linearized strain
     * @param[in]	dStrain linearized strain increment
     * @param[in]	timeInfo Structure carrying the current (pseudo-)time and the (pseudo-)time increment
     */
    virtual void computeStress( state3D&                      state,
                                Marmot::Math::Matrix6d&       dStress_dStrain,
                                const Marmot::Math::Vector6d& dStrain,
                                const timeInfo&               timeInfo ) const = 0;

    /**
     * Explicit version of @ref computeStress for use in explicit time integration schemes.
     * The algorithmic tangent is not needed in explicit schemes and will therefore not be computed.
     * @param[in,out] state  A state3D instance carrying stress, strain energy, and state variables
     * @param[in]   dStrain linearized strain increment
     * @param[in]   timeInfo Structure carrying time information
     *
     * @note The default implementation calls @ref computeStress and ignores the algorithmic tangent.
     * @note Derived classes may override this method for efficiency reasons.
     */
    virtual void computeStressExplicit( state3D&                      state,
                                        const Marmot::Math::Vector6d& dStrain,
                                        const timeInfo&               timeInfo ) const
    {
      Marmot::Math::Matrix6d dStress_dStrain = Marmot::Math::Matrix6d::Zero();
      computeStress( state, dStress_dStrain, dStrain, timeInfo );
    }

    /**
     * Plane stress implementation of computeStress(): \f$\sigma_{33} = \sigma_{13} = \sigma_{23} = 0\f$ for the
     * prescribed in-plane strain increment \f$[\Delta\varepsilon_{11}, \Delta\varepsilon_{22}, \Delta\gamma_{12}]\f$,
     * by Marmot::ContinuumMechanics::ReducedStress::computeReducedStress() around @ref computeStress, with the
     * isochoric initial guess \f$\Delta\varepsilon_{33} = -\Delta\varepsilon_{11} - \Delta\varepsilon_{22}\f$.
     * The tangent is the condensed tangent of the converged 3D state.
     * @param[in,out] stress2D in-plane stress, energies and state variables
     * @param[out] dStress_dStrain2D the condensed in-plane tangent
     * @param[in] dStrain2D the in-plane strain increment
     * @param[in] timeInfo Structure carrying time information
     * @throws Marmot::Utilities::StressUpdateFailed if the plane stress iteration fails; the state variables are
     * then those of the start of the increment
     */
    virtual void computePlaneStress( state2D&                      stress2D,
                                     Marmot::Math::Matrix3d&       dStress_dStrain2D,
                                     const Marmot::Math::Vector3d& dStrain2D,
                                     const timeInfo&               timeInfo ) const;

    /**
     * Uniaxial stress implementation of computeStress(): all stress components but \f$\sigma_{11}\f$ vanish for
     * the prescribed strain increment \f$\Delta\varepsilon_{11}\f$, by
     * Marmot::ContinuumMechanics::ReducedStress::computeReducedStress() around @ref computeStress, with the initial
     * guess of zero lateral and shear strains. The tangent is the condensed tangent of the converged 3D state.
     * @param[in,out] stress1D stress, energies and state variables
     * @param[out] dStress_dStrain1D the condensed tangent \f$\mathrm{d}\sigma_{11} / \mathrm{d}\varepsilon_{11}\f$
     * @param[in] dStrain the strain increment \f$\Delta\varepsilon_{11}\f$
     * @param[in] timeInfo Structure carrying time information
     * @throws Marmot::Utilities::StressUpdateFailed if the uniaxial stress iteration fails; the state variables are
     * then those of the start of the increment
     */
    virtual void computeUniaxialStress( state1D&        stress1D,
                                        double&         dStress_dStrain1D,
                                        const double    dStrain,
                                        const timeInfo& timeInfo ) const;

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
     * @brief Get the maximum wave speed of the material.
     * @param[in] state Current material state
     * @return Maximum wave speed
     * @details The default implementation computes the 3D algorithmic tangent and returns
     *          `sqrt(max(C_ii) / rho)` with `C_ii` from the Voigt tangent diagonal entries.
     */
    virtual double getMaximumWaveSpeed( const state3D& state ) const;

    /**
     * @brief Get the mass density of the material.
     * @param stateVars Pointer to the state variable array
     * @return Mass density of the material
     */
    virtual double getDensity( const double* stateVars ) const = 0;
  };

} // namespace Marmot::Materials
