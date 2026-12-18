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

#include "Marmot/MarmotMeshfreeKernelFunction.h"
#include <stdexcept>
#include <vector>

namespace Marmot::Discretizations::Meshfree {

  /**
   * @class Marmot::Discretizations::Meshfree::Approximation
   * @brief Abstract interface of a meshfree approximation, which evaluates shape functions from a set of kernels.
   *
   * Given an evaluation point @f$ \boldsymbol{x} @f$ and a list of @f$ n @f$ candidate kernel functions
   * @f$ \phi_A @f$, @f$ A = 0, \dots, n-1 @f$ (KernelFunction), an approximation computes the
   * shape functions @f$ \Psi_A(\boldsymbol{x}) @f$, alone or with their gradients. The output arrays are indexed by the
   * position of the kernel in the candidate list; candidates that do not cover @f$ \boldsymbol{x} @f$ get zero
   * entries.
   *
   * The gradient output is a column-major @f$ d \times n @f$ array, i.e., entry @f$ i + d\,A @f$ holds
   * @f$ \partial \Psi_A / \partial x_i @f$, where @f$ d @f$ is the spatial dimension. The second gradient output
   * (computeShapeFunctionsGradientsAndSecondGradients()) is a column-major @f$ d^2 \times n @f$ array, entry
   * @f$ (i\, d + j) + d^2 A @f$ holds @f$ \partial^2 \Psi_A / \partial x_i \partial x_j @f$.
   */
  class Approximation {

  public:
    /// @brief Default constructor.
    Approximation() = default;

    /// @brief Virtual destructor; approximations are used through base-class pointers.
    virtual ~Approximation() = default;

    /**
     * @brief Compute the shape function values @f$ \Psi_A(\boldsymbol{x}) @f$.
     * @param[in]  coord               Coordinates @f$ \boldsymbol{x} @f$ of the evaluation point (length @f$ d @f$).
     * @param[in]  kernelFunctions     The @f$ n @f$ candidate kernel functions.
     * @param[out] shapeFunctionValues Shape function values (length @f$ n @f$).
     */
    virtual void computeShapeFunctions( const double*                               coord,
                                        const std::vector< const KernelFunction* >& kernelFunctions,
                                        double*                                     shapeFunctionValues ) const = 0;

    /**
     * @brief Compute the shape function values and gradients in one pass.
     * @param[in]  coord                       Coordinates @f$ \boldsymbol{x} @f$ of the evaluation point.
     * @param[in]  kernelFunctions             The @f$ n @f$ candidate kernel functions.
     * @param[out] shapeFunctionValues         Shape function values (length @f$ n @f$).
     * @param[out] shapeFunctionValueGradients Shape function gradients, column-major @f$ d \times n @f$.
     */
    virtual void computeShapeFunctionsAndGradients( const double*                               coord,
                                                    const std::vector< const KernelFunction* >& kernelFunctions,
                                                    double*                                     shapeFunctionValues,
                                                    double* shapeFunctionValueGradients ) const = 0;

    /**
     * @brief Compute the shape function values, gradients and second gradients
     * @f$ \partial^2 \Psi_A / \partial x_i \partial x_j @f$ in one pass, for formulations with second gradients of the
     * primary field in the weak form (e.g. strain gradient elasticity), which need @f$ C^1 @f$-continuous shape
     * functions, i.e. kernels that are at least @f$ C^1 @f$.
     * @details Appended to the interface, with a default that throws: an approximation without second gradients
     * refuses a particle that needs them.
     * @param[in]  coord                             Coordinates @f$ \boldsymbol{x} @f$ of the evaluation point.
     * @param[in]  kernelFunctions                   The @f$ n @f$ candidate kernel functions.
     * @param[out] shapeFunctionValues               Shape function values (length @f$ n @f$).
     * @param[out] shapeFunctionValueGradients       Shape function gradients, column-major @f$ d \times n @f$.
     * @param[out] shapeFunctionValueSecondGradients Second gradients, column-major @f$ d^2 \times n @f$: entry
     *                                               @f$ (i\, d + j) + d^2 A @f$ holds
     *                                               @f$ \partial^2 \Psi_A / \partial x_i \partial x_j @f$.
     * @throws std::runtime_error in the default implementation.
     */
    virtual void computeShapeFunctionsGradientsAndSecondGradients(
      [[maybe_unused]] const double*                               coord,
      [[maybe_unused]] const std::vector< const KernelFunction* >& kernelFunctions,
      [[maybe_unused]] double*                                     shapeFunctionValues,
      [[maybe_unused]] double*                                     shapeFunctionValueGradients,
      [[maybe_unused]] double*                                     shapeFunctionValueSecondGradients ) const
    {
      throw std::runtime_error( "Approximation::computeShapeFunctionsGradientsAndSecondGradients: not implemented for "
                                "this approximation." );
    }
  };

} // namespace Marmot::Discretizations::Meshfree
