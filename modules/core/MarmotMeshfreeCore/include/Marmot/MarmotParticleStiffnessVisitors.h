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

#include "Marmot/MarmotParticle.h"
#include "Marmot/MarmotParticleStiffness.h"

/**
 * @file
 * @brief The visitors of a particle's stiffness that a host applies (Particle::describeStiffness()): the bound of its
 * absolute value, for the critical time step of an explicit scheme, and its assembly. The particles do not
 * include this header; both visitors and their free functions are compiled in Marmot, for nDim 2 and 3 (a host that
 * compiled them with its own flags, e.g. with FMA contraction, would change the last bits of their results).
 */

namespace Marmot::Discretizations::Meshfree {

  /**
   * @brief Bounds the absolute value of a particle's stiffness and of its damping times nonnegative weights,
   * @f$ |\boldsymbol{K}|\, \boldsymbol{W} @f$ and @f$ |\boldsymbol{C}|\, \boldsymbol{W} @f$, from the stiffness it
   * describes, without forming it.
   *
   * @details What a critical time step needs from a stiffness is a bound of its spectral radius, e.g. the
   * Collatz-Wielandt bound, @f$ \max_i (|\boldsymbol{K}|\boldsymbol{w})_i / w_i @f$ for positive weights
   * @f$ \boldsymbol{w} @f$. The stiffness of a particle with @f$ n @f$ nodes has @f$ n^2 @f$ blocks; this bound of
   * @f$ |\boldsymbol{K}|\boldsymbol{W} @f$ costs @f$ O(n) @f$: the stiffness is linear in the shape functions of the
   * other node @f$ B @f$ (see StiffnessVisitor), and the sum over @f$ B @f$ is taken from a few
   * weighted moments of the shape functions, computed once per particle. Row @f$ i @f$ of
   * node @f$ A @f$, column component @f$ k @f$, with the weights @f$ w_B @f$ of component @f$ k @f$ of the nodes and
   * the factors @f$ a = \partial f_{Ai}/\partial \Delta q_k @f$, @f$ \boldsymbol{b} @f$ (its gradient factors) and
   * @f$ \boldsymbol{h} @f$ (its second-gradient factors):
   * @f[
   *   \sum_B |K_{Ai,Bk} + C_{Ai,Bk} / \Delta t|\, w_B \le |a| \sum_B w_B |N_B|
   *   + \sqrt{ \sum_B w_B \|\boldsymbol{g}_B\| \; \boldsymbol{b}^T \Big( \sum_B
   *     \frac{w_B}{\|\boldsymbol{g}_B\|} \boldsymbol{g}_B \boldsymbol{g}_B^T \Big) \boldsymbol{b} }
   *   + (\text{the same for } \boldsymbol{h} \text{ and the second gradients}),
   * @f]
   * with @f$ \boldsymbol{g}_B = \partial N_B / \partial \boldsymbol{Y} @f$. The first term is exact; the others are
   * the Cauchy-Schwarz inequality over the nodes, @f$ \sum_B w_B |\boldsymbol{b}\cdot\boldsymbol{g}_B| \le
   * \sqrt{\sum_B w_B \|\boldsymbol{g}_B\|} \sqrt{\sum_B w_B (\boldsymbol{b}\cdot\boldsymbol{g}_B)^2 /
   * \|\boldsymbol{g}_B\|} @f$, which keeps the directions of the gradients: it is exact if all gradients are
   * parallel, and @f$ 2/\sqrt{3} @f$ times the exact sum (@f$ \pi/(2\sqrt{2}) @f$ in 2D) if their directions are
   * spread evenly. The terms are added by the triangle inequality. They bound the stiffness; the last one, the
   * stabilization, bounds the damping over the time increment in the rows the particle describes as one
   * (StiffnessVisitor::setNumberOfDampedRowsPerNode()): the two are kept apart, because the
   * scheme that integrates them treats them differently. An explicit scheme takes the damping with the velocity of the
   * increment before, and is stable for @f$ \lambda_\mathrm{max}( \Delta t^2 \boldsymbol{M}^{-1}\boldsymbol{K} +
   * 2 \Delta t\, \boldsymbol{M}^{-1}\boldsymbol{C} ) \le 4 @f$. The bound holds for every stiffness of the form of
   * StiffnessVisitor, symmetric or not; the second gradients of the shape functions must be symmetric (their
   * symmetric components are used).
   *
   * The factors of node @f$ A @f$ are those of the particle times its test function, @f$ b_\beta = \sum_\alpha
   * T_A^\alpha\, D^{\alpha\beta}_{ik} @f$ (StiffnessVisitor), so each square is a quadratic form of the components of
   * the test function whose matrix belongs to the particle:
   * @f[
   *   \boldsymbol{b}^T \boldsymbol{M}\, \boldsymbol{b} = \boldsymbol{T}_A^T\, (\boldsymbol{D}_{ik} \boldsymbol{M}
   *   \boldsymbol{D}_{ik}^T)\, \boldsymbol{T}_A .
   * @f]
   * The matrix of the form is computed once; what is left per node are the products of the components of its test
   * function and a root per form.
   *
   * Round-off: the square of a bound that nearly vanishes is a small difference of large terms. Such a bound may come
   * out low, by at most about the square root of the machine precision times the bounds of the other nodes. A row that
   * limits a time step is not one of them.
   *
   * A host uses it through addBoundOfAbsoluteStiffnessTimes().
   *
   * @tparam nDim Spatial dimension.
   */
  template < int nDim >
  class AbsoluteStiffnessBound : public StiffnessVisitor {
  public:
    /// The number of independent components of a symmetric second gradient.
    static constexpr int nSym = nDim * ( nDim + 1 ) / 2;

    /**
     * @brief A bound to be added to @p bound, for the weights @p columnWeights.
     * @param[in] columnWeights The nonnegative weights @f$ \boldsymbol{W} @f$, column-major, (nNodes nDofPerNode) x
     * nColumns, in the dof order of the particle.
     * @param[in] nColumns The number of columns of @p columnWeights.
     * @param[in,out] bound The bound of the stiffness, column-major, (nNodes nDofPerNode) x nColumns; the bound of
     * every row is added.
     * @param[in,out] boundOfDamping The bound of the damping, likewise.
     * @param[in] dT The time increment the stiffness is described for.
     */
    AbsoluteStiffnessBound( const double* columnWeights,
                            int           nColumns,
                            double*       bound,
                            double*       boundOfDamping,
                            double        dT )
      : _columnWeights( columnWeights ),
        _nColumns( nColumns ),
        _bound( bound ),
        _boundOfDamping( boundOfDamping ),
        _dT( dT )
    {
    }

    /**
     * @brief Add the bound of all rows, @f$ (|\boldsymbol{K}|\boldsymbol{W})_{Ai,c} @f$ for all nodes, components and
     * columns.
     * @param[in] nDimOfParticle The spatial dimension of the particle; must be nDim.
     * @param[in] nDofPerNode The number of dofs per node.
     * @param[in] nNodes The number of nodes.
     * @param[in] nComponents The number of components of a shape function.
     * @param[in] testFunctions The components of the test functions, nComponents x nNodes.
     * @param[in] trialFunctions Those of the trial functions.
     * @param[in] D The matrix of the particle.
     * @throws std::invalid_argument if the particle is not of dimension nDim.
     */
    void visitStiffness( int           nDimOfParticle,
                         int           nDofPerNode,
                         int           nNodes,
                         int           nComponents,
                         const double* testFunctions,
                         const double* trialFunctions,
                         const double* D ) override;

  private:
    const double* _columnWeights;  ///< the weights, column-major
    const int     _nColumns;       ///< the number of columns of the weights
    double*       _bound;          ///< the bound of the stiffness, column-major
    double*       _boundOfDamping; ///< the bound of the damping, column-major
    const double  _dT;             ///< the time increment the stiffness is described for
  };

  /**
   * @brief Add upper bounds of @f$ |\boldsymbol{K}|\, \boldsymbol{W} @f$ and @f$ |\boldsymbol{C}|\, \boldsymbol{W}
   * @f$, the absolute values of a particle's stiffness and of the damping of its stabilization (zero for a particle
   * whose stabilization is not a damping) times nonnegative weights, without forming them (AbsoluteStiffnessBound,
   * which the particle describes its stiffness to; see Particle::describeStiffness() for the state it is of). The
   * particle is left as it was found.
   *
   * @details The bound a host needs for the critical time step of an explicit scheme, e.g. by the Collatz-Wielandt
   * bound of the mass-scaled stiffness, which needs @f$ |\boldsymbol{K}|\boldsymbol{w} @f$ only. It costs O(nodes)
   * instead of the O(nodes^2) of the stiffness.
   * @param[in,out] particle The particle (Particle::describeStiffness()).
   * @param[in] columnWeights The nonnegative weights @f$ \boldsymbol{W} @f$, column-major, nDof x nColumns, in the dof
   * order of the particle.
   * @param[in] nColumns The number of columns of @p columnWeights.
   * @param[in,out] bound Column-major, nDof x nColumns: the bound of the stiffness is added.
   * @param[in,out] boundOfDamping Column-major, nDof x nColumns: the bound of the damping is added.
   * @param[in] timeNew The time of the zero increment the stiffness is evaluated with.
   * @param[in] dT The time increment of the zero increment.
   * @throws std::invalid_argument for a particle of a dimension other than 2 or 3; std::runtime_error from a particle
   * that does not describe its stiffness.
   */
  void addBoundOfAbsoluteStiffnessTimes( Particle&     particle,
                                         const double* columnWeights,
                                         int           nColumns,
                                         double*       bound,
                                         double*       boundOfDamping,
                                         double        timeNew,
                                         double        dT );

  /**
   * @brief Assembles the stiffness of a particle from the matrix it describes: the blocks @f$ \boldsymbol{K}_{AB} @f$
   * of all nodes (see StiffnessVisitor), without the inertia.
   *
   * A host uses it through assembleStiffness().
   *
   * @tparam nDim Spatial dimension.
   */
  template < int nDim >
  class StiffnessAssembler : public StiffnessVisitor {
  public:
    /**
     * @brief A stiffness to be added to @p K.
     * @param[in,out] K The stiffness, column-major, nDof x nDof; the stiffness of the particle is added.
     */
    explicit StiffnessAssembler( double* K ) : _K( K ) {}

    /**
     * @brief Add the blocks @f$ \boldsymbol{K}_{AB} @f$ of all nodes.
     * @param[in] nDimOfParticle The spatial dimension of the particle; must be nDim.
     * @param[in] nDofPerNode The number of dofs per node.
     * @param[in] nNodes The number of nodes.
     * @param[in] nComponents The number of components of a shape function.
     * @param[in] testFunctions The components of the test functions, nComponents x nNodes.
     * @param[in] trialFunctions Those of the trial functions.
     * @param[in] D The matrix of the particle.
     * @throws std::invalid_argument if the particle is not of dimension nDim.
     */
    void visitStiffness( int           nDimOfParticle,
                         int           nDofPerNode,
                         int           nNodes,
                         int           nComponents,
                         const double* testFunctions,
                         const double* trialFunctions,
                         const double* D ) override;

  private:
    double* _K; ///< the stiffness, column-major
  };

  /// @cond INTERNAL (compiled once, in Marmot: src/MarmotParticleStiffnessVisitors.cpp)
  extern template class AbsoluteStiffnessBound< 2 >;
  extern template class AbsoluteStiffnessBound< 3 >;
  extern template class StiffnessAssembler< 2 >;
  extern template class StiffnessAssembler< 3 >;
  /// @endcond

  /**
   * @brief Add the stiffness of a particle to a matrix (StiffnessAssembler, which the particle describes its
   * stiffness to; see Particle::describeStiffness() for the state it is of): the tangent of computePhysicsKernels() at
   * a zero increment, without the inertia. The particle is left as it was found.
   * @param[in,out] particle The particle (Particle::describeStiffness()).
   * @param[in,out] K Column-major, nDof x nDof, in the dof order of the particle: the stiffness is added.
   * @param[in] timeNew The time of the zero increment the stiffness is evaluated with.
   * @param[in] dT The time increment of the zero increment.
   * @throws std::invalid_argument for a particle of a dimension other than 2 or 3; std::runtime_error from a particle
   * that does not describe its stiffness.
   */
  void assembleStiffness( Particle& particle, double* K, double timeNew, double dT );

} // namespace Marmot::Discretizations::Meshfree
