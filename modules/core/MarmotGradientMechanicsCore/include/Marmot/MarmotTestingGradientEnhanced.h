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
#include "Marmot/MarmotMaterialGeneralGradientEnhancedHypoElastic.h"
#include "Marmot/MarmotTypedefs.h"
#include <Eigen/Core>
#include <vector>

/**
 * @file MarmotTestingGradientEnhanced.h
 * @brief Coordinate-invariance ("spinning top", Turbokreisel) test for small-strain gradient-enhanced materials, and
 * the parts it shares with the frame-indifference test of gradient-enhanced finite-strain materials
 * (MarmotTestingFiniteStrain.h).
 */

namespace Marmot::Testing {

  /**
   * @brief A path of the nonlocal fields for the Turbokreisel tests of gradient-enhanced materials.
   * @details \f$\bar N_K(s) = m\,(1 + K/10)\,(s + \tfrac12 \sin(\pi s))\f$ at \f$s = 1/n, 2/n, \dots, 1\f$: it rises
   * to about \f$1.1\,m\f$ and falls back to \f$m\f$ (times the factor of \f$K\f$), so that damage evolves and the end
   * of the path is unloaded.
   * @tparam nNonlocal Number of nonlocal variables.
   * @param magnitude Magnitude \f$m\f$.
   * @param nIncrements Number of increments \f$n\f$.
   * @return The nonlocal fields at the end of the increments.
   */
  template < int nNonlocal >
  std::vector< Eigen::Vector< double, nNonlocal > > turbokreiselNonlocalPath( double magnitude, int nIncrements = 20 );

  /// @brief Largest errors of a Turbokreisel test of a gradient-enhanced material, each relative to the largest norm
  /// of its quantity along the unrotated path (absolute if that norm is zero).
  struct GradientEnhancedTurbokreiselErrors {
    double stress;       ///< of the stress
    double tangent;      ///< of the tangent of the stress with respect to the strain or the deformation gradient
    double drivingForce; ///< of the local driving forces and the nonlocal radii or interaction parameters
    double coupling;     ///< of the other tangents, the largest of them
  };

  /**
   * @brief A non-proportional strain path for the coordinate-invariance test of small-strain materials.
   * @details \f$\boldsymbol\varepsilon(s) = m\,(s\,\boldsymbol A + \sin(\pi s)\,\boldsymbol B)\f$ at
   * \f$s = 1/n, 2/n, \dots, 1\f$, with fixed tensors \f$\boldsymbol A\f$ (stretch, shear and a change of volume) and
   * \f$\boldsymbol B\f$ (shear, applied and removed again), so that the principal directions turn and the path is
   * partly unloaded.
   * @param magnitude Magnitude \f$m\f$.
   * @param nIncrements Number of increments \f$n\f$.
   * @return The total strains at the end of the increments, in Voigt notation with engineering shear strains.
   */
  std::vector< Marmot::Math::Vector6d > turbokreiselStrainPath( double magnitude, int nIncrements = 20 );

  /// @brief How the nonlocal variables of a small-strain gradient-enhanced material change with the coordinate system.
  enum class NonlocalVariables {
    Scalars, ///< invariants (a nonlocal damage driver, say): they do not change
    Strain,  ///< the six components of a nonlocal strain in Voigt notation (GM7): they rotate like the strain
  };

  /**
   * @brief The coordinate systems of the coordinate-invariance tests: the 100 rotations of
   * Marmot::Testing::spinTurbokreisel for MaterialPointSolverHypoElastic, from a Fibonacci lattice on the hemisphere.
   * @return The rotation matrices \f$\boldsymbol Q\f$.
   */
  std::vector< Marmot::Math::Matrix3d > turbokreiselRotations();

  /**
   * @brief Errors of the coordinate-invariance test ("spinning top", Turbokreisel) for small-strain gradient-enhanced
   * materials.
   * @details Drives the material along @p strainPath and @p nonlocalPath from the initialized state, once as given
   * and then once in each of the coordinate systems @p rotations, with the strains \f$\boldsymbol Q
   * \boldsymbol\varepsilon \boldsymbol Q^T\f$ and the nonlocal variables rotated as @p nonlocalVariables says. The
   * stress of the previous increment is passed to the material, as the material point solvers do. An isotropic
   * material gives in every increment the rotated stress, local driving forces and tangents; the interaction
   * parameters \f$c_K\f$ (and, for NonlocalVariables::Scalars only, their second derivatives) do not change.
   * @tparam nNonlocal Number of nonlocal variables.
   * @param material The material; it is initialized by initializeYourself() before each run.
   * @param strainPath The total strains at the end of the increments, in Voigt notation.
   * @param nonlocalPath The nonlocal variables at the end of the increments, as many as strains.
   * @param dT Size of each time increment.
   * @param nonlocalVariables How the nonlocal variables rotate.
   * @param rotations The coordinate systems.
   * @return The largest errors over all coordinate systems and increments.
   */
  template < int nNonlocal >
  GradientEnhancedTurbokreiselErrors measureTurbokreisel(
    Marmot::Materials::MaterialGradientEnhancedHypoElastic< nNonlocal >& material,
    const std::vector< Marmot::Math::Vector6d >&                         strainPath,
    const std::vector< Eigen::Vector< double, nNonlocal > >&             nonlocalPath,
    double                                                               dT,
    NonlocalVariables                                                    nonlocalVariables = NonlocalVariables::Scalars,
    const std::vector< Marmot::Math::Matrix3d >&                         rotations         = turbokreiselRotations() );

  /**
   * @brief Coordinate-invariance test ("spinning top", Turbokreisel) for small-strain gradient-enhanced materials.
   * @details Compares the errors of measureTurbokreisel() with the tolerances and prints them on failure: the errors
   * of the stress and of the driving forces with @p stressTol, those of the tangents with @p stiffnessTol.
   * @tparam nNonlocal Number of nonlocal variables.
   * @param material The material; it is initialized by initializeYourself() before each run.
   * @param strainPath The total strains at the end of the increments, in Voigt notation.
   * @param nonlocalPath The nonlocal variables at the end of the increments, as many as strains.
   * @param dT Size of each time increment.
   * @param stressTol Tolerance of the relative errors of the stress and the driving forces.
   * @param stiffnessTol Tolerance of the relative errors of the tangents.
   * @param nonlocalVariables How the nonlocal variables rotate.
   * @param rotations The coordinate systems.
   * @return `true` if all errors are within their tolerances, `false` otherwise, for empty paths or for paths of
   * different lengths.
   */
  template < int nNonlocal >
  bool spinTurbokreisel( Marmot::Materials::MaterialGradientEnhancedHypoElastic< nNonlocal >& material,
                         const std::vector< Marmot::Math::Vector6d >&                         strainPath,
                         const std::vector< Eigen::Vector< double, nNonlocal > >&             nonlocalPath,
                         double                                                               dT,
                         double                                                               stressTol    = 1e-10,
                         double                                                               stiffnessTol = 1e-10,
                         NonlocalVariables                            nonlocalVariables = NonlocalVariables::Scalars,
                         const std::vector< Marmot::Math::Matrix3d >& rotations         = turbokreiselRotations() );

} // namespace Marmot::Testing
