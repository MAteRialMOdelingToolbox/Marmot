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
#include "Marmot/MarmotFastorTensorBasics.h"
#include "Marmot/MarmotMaterialFiniteStrain.h"
#include <vector>

/**
 * @file MarmotTestingFiniteStrain.h
 * @brief Frame-indifference ("spinning top", Turbokreisel) test for finite-strain materials.
 */

namespace Marmot::Testing {

  /**
   * @brief A non-proportional deformation path for spinTurbokreisel().
   * @details \f$\boldsymbol F(s) = \boldsymbol I + m\,(s\,\boldsymbol A + \sin(\pi s)\,\boldsymbol B)\f$ at
   * \f$s = 1/n, 2/n, \dots, 1\f$, with fixed tensors \f$\boldsymbol A\f$ (stretch, shear and a change of volume)
   * and \f$\boldsymbol B\f$ (shear and rotation, applied and removed again), so that the principal directions turn
   * and the path is partly unloaded.
   * @param magnitude Magnitude \f$m\f$ of the displacement gradient; \f$\det\boldsymbol F > 0\f$ for
   * \f$m \le 0.5\f$.
   * @param nIncrements Number of increments \f$n\f$.
   * @return The deformation gradients at the end of the increments.
   */
  std::vector< Marmot::Math::Tensors::FastorTensors::Tensor33d > turbokreiselDeformationPath( double magnitude,
                                                                                              int    nIncrements = 20 );

  /// @brief Largest errors of the frame-indifference test, relative to the largest norms along the path.
  struct TurbokreiselErrors {
    double stress;  ///< of the Kirchhoff stress
    double tangent; ///< of the tangent dTau/dF
  };

  /**
   * @brief Errors of the frame-indifference test ("spinning top", Turbokreisel) for finite-strain materials.
   * @details Drives the material along @p deformationPath, \f$\boldsymbol F_1, \dots, \boldsymbol F_n\f$, from the
   * initialized state, once as given and then, for each of 20 axes \f$\boldsymbol a\f$ spread over a hemisphere, with
   * a superimposed rigid rotation that starts from the identity and grows in every increment,
   * \f$\boldsymbol F_i^* = \boldsymbol Q_i \boldsymbol F_i\f$ with
   * \f$\boldsymbol Q_i = \boldsymbol R(\boldsymbol a, 2\, i/n)\f$. A frame-indifferent material gives in every
   * increment
   * \f[
   *   \boldsymbol\tau^*_i = \boldsymbol Q_i\, \boldsymbol\tau_i\, \boldsymbol Q_i^T, \qquad
   *   \frac{\partial \tau^*_{ij}}{\partial F^*_{kl}} = Q_{ia}\, Q_{jb}\, Q_{kc}\,
   *   \frac{\partial \tau_{ab}}{\partial F_{cl}},
   * \f]
   * exactly if its integration is objective, as for total Lagrangian formulations, and up to the error of the
   * integration otherwise, as for rate formulations (Hughes-Winget) or substepping that interpolates
   * \f$\boldsymbol F\f$. The previous Kirchhoff stress is passed to the material in each increment, as the material
   * point solvers do.
   * @param material The material; it is initialized by initializeYourself() before each run.
   * @param deformationPath The deformation gradients at the end of the increments.
   * @param dT Size of each time increment.
   * @return The largest errors of the stress and of the tangent over all rotations and increments, relative to the
   * largest norm of the stress and of the tangent along the unrotated path.
   */
  TurbokreiselErrors measureTurbokreisel(
    Marmot::Materials::MaterialFiniteStrain&                              material,
    const std::vector< Marmot::Math::Tensors::FastorTensors::Tensor33d >& deformationPath,
    double                                                                dT );

  /**
   * @brief Frame-indifference test ("spinning top", Turbokreisel) for finite-strain materials with an objective
   * integration.
   * @details Compares the errors of measureTurbokreisel() with the tolerances and prints them on failure.
   * @param material The material; it is initialized by initializeYourself() before each run.
   * @param deformationPath The deformation gradients at the end of the increments.
   * @param dT Size of each time increment.
   * @param stressTol Tolerance of the relative error of the stress.
   * @param stiffnessTol Tolerance of the relative error of the tangent.
   * @return `true` if both errors are within their tolerances, `false` otherwise or for an empty path.
   */
  bool spinTurbokreisel( Marmot::Materials::MaterialFiniteStrain&                              material,
                         const std::vector< Marmot::Math::Tensors::FastorTensors::Tensor33d >& deformationPath,
                         double                                                                dT,
                         double                                                                stressTol    = 1e-10,
                         double                                                                stiffnessTol = 1e-10 );

  /**
   * @brief Observed order of convergence of the frame-indifference errors, for materials whose integration is
   * objective only in the limit of small increments.
   * @details Measures the errors of measureTurbokreisel() along turbokreiselDeformationPath() with
   * @p nIncrements and with four times as many increments over the same time,
   * \f$p = \log_4 (e_n / e_{4n})\f$, for the stress and for the tangent.
   * @param material The material.
   * @param magnitude Magnitude of the deformation path.
   * @param nIncrements Number of increments of the coarser path.
   * @param totalTime Duration of the path.
   * @return The smaller of the two orders.
   */
  double turbokreiselConvergenceOrder( Marmot::Materials::MaterialFiniteStrain& material,
                                       double                                   magnitude,
                                       int                                      nIncrements,
                                       double                                   totalTime );

} // namespace Marmot::Testing
