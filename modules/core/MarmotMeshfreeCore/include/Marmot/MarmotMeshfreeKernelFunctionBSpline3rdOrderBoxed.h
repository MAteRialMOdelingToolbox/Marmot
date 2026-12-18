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
#include <cmath>

namespace Marmot::Discretizations::Meshfree {

  /**
   * @class Marmot::Discretizations::Meshfree::KernelFunctionBSpline3rdOrderBoxed
   * @brief Boxed tensor-product kernel from 3rd order (cubic) B-splines.
   *
   * The kernel of node @f$ A @f$ with center @f$ \boldsymbol{x}_A @f$ and support radius @f$ a @f$ is the
   * tensor product of one-dimensional 3rd order (cubic) B-splines @f$ w @f$ in each coordinate direction,
   * @f[
   *   \phi_A(\boldsymbol{x}) = \prod_{i=1}^{d} w\left( x_i - x_{A,i} \right),
   * @f]
   * with
   * @f[
   *   w(r) = \begin{cases} \tfrac{2}{3} - 4 z^2 + 4 z^3, & 0 \le z \le \tfrac{1}{2}, \\
   *                        \tfrac{4}{3} (1 - z)^3, & \tfrac{1}{2} < z \le 1, \\
   *                        0, & z > 1, \end{cases}
   *   \qquad z = \frac{|r|}{a}.
   * @f]
   * @f$ w @f$ is the standard cubic B-spline on the uniform knots @f$ \{-a, -a/2, 0, a/2, a\} @f$ (knot spacing
   * @f$ a/2 @f$, @f$ w(0) = 2/3 @f$); it is @f$ C^2 @f$-continuous, so the kernel and the resulting reproducing
   * kernel shape functions are @f$ C^2 @f$.
   *
   * The support is the open box @f$ |x_i - x_{A,i}| < a @f$, @f$ i = 1, \dots, d @f$ (hence "boxed"); its
   * bounding box is @f$ [\boldsymbol{x}_A - a, \boldsymbol{x}_A + a] @f$. The support radius @f$ a @f$ is
   * the half edge length of the box, identical in all directions, and the kernel is not normalized (the reproducing
   * kernel correction removes any constant scaling of the kernel).
   *
   * @note The kernel does not own its center coordinates: it stores the pointer passed to the constructor, and
   * moveTo() writes the new center through this pointer. The pointed-to storage must outlive the kernel.
   */
  class KernelFunctionBSpline3rdOrderBoxed : public KernelFunction {

  private:
    double*      _centerCoord;   ///< non-owning pointer to the center coordinates @f$ \boldsymbol{x}_A @f$
    const double _supportRadius; ///< support radius @f$ a @f$ (half edge length of the support box)
    const int    _dim;           ///< spatial dimension @f$ d @f$

  public:
    /**
     * @brief Construct the kernel.
     * @param[in] centerCoord   Pointer to the center coordinates @f$ \boldsymbol{x}_A @f$ (length @f$ d @f$); the
     *                          kernel keeps (and moveTo() modifies) this storage, it is not copied.
     * @param[in] dim           Spatial dimension @f$ d @f$, 1 to maxDim.
     * @param[in] supportRadius Support radius @f$ a @f$.
     * @throws std::invalid_argument if the dimension is not supported.
     */
    KernelFunctionBSpline3rdOrderBoxed( double* centerCoord, int dim, double supportRadius );

    /// @brief Default destructor.
    virtual ~KernelFunctionBSpline3rdOrderBoxed() = default;

    /**
     * @brief Evaluate the tensor-product kernel @f$ \phi_A(\boldsymbol{x}) = \prod_i w(x_i - x_{A,i}) @f$.
     * @param[in] coord Coordinates @f$ \boldsymbol{x} @f$ of the evaluation point (length @f$ d @f$).
     * @return The kernel value; zero outside the support box.
     */
    double computeKernelFunction( const double* coord ) const override;

    /**
     * @brief Evaluate the kernel and its gradient (product rule) at once, from one evaluation of the one-dimensional
     * factors @f$ w @f$ and @f$ w' @f$ per direction:
     * @f$ \partial \phi_A / \partial x_i = w'(x_i - x_{A,i}) \prod_{j \neq i} w(x_j - x_{A,j}) @f$.
     *
     * @param[in]  coord Coordinates @f$ \boldsymbol{x} @f$ of the evaluation point (length @f$ d @f$).
     * @param[out] grad  Gradient @f$ \partial \phi_A / \partial x_i @f$ (length @f$ d @f$).
     * @return The kernel value @f$ \phi_A(\boldsymbol{x}) @f$, as computeKernelFunction().
     */
    double computeKernelFunctionAndGradient( const double* coord, double* grad ) const override;

    /**
     * @brief Evaluate the one-dimensional B-spline @f$ w(r) @f$ and, if asked for, its derivatives, which
     * share @f$ z @f$ with it: the first derivative
     * @f[
     *   \frac{\mathrm{d}w}{\mathrm{d}r} = \frac{\operatorname{sign}(r)}{a} \begin{cases} -8 z + 12 z^2, &
     *   z \le \tfrac{1}{2}, \\ -4 (1 - z)^2, & \tfrac{1}{2} < z \le 1, \\ 0, & z > 1. \end{cases}
     * @f]
     * and its second derivative
     * @f[
     *   \frac{\mathrm{d}^2 w}{\mathrm{d}r^2} = \frac{1}{a^2} \begin{cases} -8 + 24 z, & z \le \tfrac{1}{2}, \\
     *   8 - 8 z, & \tfrac{1}{2} < z \le 1, \\ 0, & z > 1 \end{cases}
     * @f]
     * @param[in]  coord_minus_center Signed distance @f$ r = x_i - x_{A,i} @f$ in one coordinate direction.
     * @param[out] dw_dr              The derivative @f$ \mathrm{d}w / \mathrm{d}r @f$; nullptr if not needed.
     * @param[out] d2w_dr2            The second derivative @f$ \mathrm{d}^2 w / \mathrm{d}r^2 @f$; nullptr if not
     *                                needed.
     * @return @f$ w(r) @f$.
     */
    double computeBSpline3rdOrder( double  coord_minus_center,
                                   double* dw_dr   = nullptr,
                                   double* d2w_dr2 = nullptr ) const;

    /**
     * @brief Get the center coordinates.
     * @return The (non-owning) pointer passed to the constructor.
     */
    const double* getCenterCoordinates() const override;

    /**
     * @brief Move the kernel center by overwriting the referenced center coordinates.
     * @param[in] coord New center coordinates (length @f$ d @f$).
     */
    void moveTo( const double* coord ) override;

    /**
     * @brief Check whether a point lies within the support, the open box @f$ |x_i - x_{A,i}| < a @f$: strictly inside
     * the bounding box of getBoundingBox(), compared with the same bounds.
     *
     * The test is on the coordinates, not on the sign of the kernel: the kernel vanishes at the end of its support
     * like @f$ (1 - z)^p @f$, so its value just inside is far below the round-off of the coordinates, and the answer
     * must not depend on it. A particle manager that assigns kernel functions by their bounding boxes thereby assigns
     * exactly the kernel functions this test finds.
     * @param[in] coord Coordinates of the point (length @f$ d @f$).
     * @return True if the point is strictly inside the support box.
     */
    bool isInSupport( const double* coord ) const override;

    /**
     * @brief Get the bounding box @f$ [\boldsymbol{x}_A - a, \boldsymbol{x}_A + a] @f$ of the support.
     * @param[out] min Lower corner @f$ x_{A,i} - a @f$ (length @f$ d @f$).
     * @param[out] max Upper corner @f$ x_{A,i} + a @f$ (length @f$ d @f$).
     */
    void getBoundingBox( double* min, double* max ) const override;

    /**
     * @brief Evaluate the kernel, its gradient and its second derivatives (product rule) at once, from one evaluation
     * of the one-dimensional factors @f$ w @f$, @f$ w' @f$ and @f$ w'' @f$ per direction:
     * @f[
     *   \frac{\partial^2 \phi_A}{\partial x_i \partial x_j} = \begin{cases}
     *     w''(x_i - x_{A,i}) \prod_{k \neq i} w(x_k - x_{A,k}), & i = j, \\
     *     w'(x_i - x_{A,i})\, w'(x_j - x_{A,j}) \prod_{k \neq i, j} w(x_k - x_{A,k}), & i \neq j. \end{cases}
     * @f]
     * @param[in]  coord   Coordinates @f$ \boldsymbol{x} @f$ of the evaluation point (length @f$ d @f$).
     * @param[out] grad    Gradient @f$ \partial \phi_A / \partial x_i @f$ (length @f$ d @f$).
     * @param[out] hessian Second derivatives, @f$ d \times d @f$ (entry @f$ i\, d + j @f$).
     * @return The kernel value @f$ \phi_A(\boldsymbol{x}) @f$, as computeKernelFunction().
     */
    double computeKernelFunctionGradientAndHessian( const double* coord, double* grad, double* hessian ) const override;
  };

} // namespace Marmot::Discretizations::Meshfree
