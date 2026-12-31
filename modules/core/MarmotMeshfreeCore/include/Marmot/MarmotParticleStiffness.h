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
#include "Marmot/MarmotUtils.h"
#include <Eigen/Core>
#include <Fastor/Fastor.h>
#include <algorithm>
#include <array>
#include <vector>

namespace Marmot::Discretizations::Meshfree {

  /**
   * @brief A test function at the evaluation point of a particle: its value, its gradient and, for a stabilized
   * particle, its second gradient.
   * @tparam nDim Spatial dimension.
   */
  template < int nDim >
  struct TestFunction {
    double                               T        = 0.0;                                         ///< @f$ T @f$
    Fastor::Tensor< double, nDim >       dT_dY    = Fastor::Tensor< double, nDim >( 0.0 );       ///< its gradient
    Fastor::Tensor< double, nDim, nDim > d2T_dYdY = Fastor::Tensor< double, nDim, nDim >( 0.0 ); ///< symmetric
  };

  /**
   * @brief The components a shape function has at the evaluation point of a particle, in the order in which
   * StiffnessVisitor takes them: the value, the gradient along each direction and the independent components
   * @f$ (l, m), l \le m @f$ of the symmetric second gradient.
   * @tparam nDim Spatial dimension.
   */
  template < int nDim >
  struct ShapeFunctionComponents {
    static constexpr int nSym           = nDim * ( nDim + 1 ) / 2; ///< the components of the second gradient
    static constexpr int gradient       = 1;                       ///< the first component of the gradient
    static constexpr int secondGradient = 1 + nDim;                ///< the first component of the second gradient
    static constexpr int nMax           = 1 + nDim + nSym;         ///< the number of all components

    /**
     * @brief The number of components of the shape functions of a particle.
     * @param[in] withSecondGradients Whether the particle has second gradients.
     * @return The number.
     */
    static constexpr int number( bool withSecondGradients ) { return withSecondGradients ? nMax : secondGradient; }

    /**
     * @brief The component of the second gradient along two directions.
     * @param[in] l The first direction.
     * @param[in] m The second one.
     * @return The number of the component @f$ (l, m) @f$, the same as that of @f$ (m, l) @f$.
     */
    static constexpr int ofSecondGradient( int l, int m )
    {
      const int first = l < m ? l : m, second = l < m ? m : l;
      return secondGradient + first * nDim - first * ( first - 1 ) / 2 + second - first;
    }

    /**
     * @brief The test function with one component of one, and the others zero.
     * @param[in] component The number of the component.
     * @return The test function.
     */
    static TestFunction< nDim > unitTestFunction( int component )
    {
      TestFunction< nDim > unit;
      if ( component == 0 )
        unit.T = 1.0;
      for ( int l = 0; l < nDim; l++ ) {
        if ( component == gradient + l )
          unit.dT_dY( l ) = 1.0;
        for ( int m = 0; m < nDim; m++ )
          if ( component == ofSecondGradient( l, m ) )
            unit.d2T_dYdY( l, m ) = 1.0;
      }
      return unit;
    }
  };

  /**
   * @brief Sees the stiffness of a particle in the factored form in which the particle describes it
   * (Particle::describeStiffness()).
   *
   * @details The block of the stiffness that couples node @f$ A @f$ with node @f$ B @f$ is
   * @f[
   *   \boldsymbol{K}_{AB} = \sum_{\alpha,\beta} T_A^\alpha\, \boldsymbol{D}^{\alpha\beta}\, N_B^\beta .
   * @f]
   * - @f$ N_B^\beta @f$ are the components of the trial function of node @f$ B @f$ at the evaluation point of the
   *   particle: its value, its gradient and, for a stabilized particle, its second gradient (ShapeFunctionComponents).
   *   The particle sees the increments of its nodes only through the increment it interpolates there,
   *   @f$ \sum_B N_B^\beta \Delta\boldsymbol{Q}_B @f$, so its stiffness is linear in them.
   * - @f$ T_A^\alpha @f$ are those of the test function of node @f$ A @f$. The force on a node is the virtual work of
   *   the particle for this test function: a sum of terms that are each a stress or a residual of a nonlocal field
   *   times the value, the gradient or the second gradient of the test function. It is linear in the test function,
   *   and so is its derivative, the stiffness.
   * - @f$ \boldsymbol{D}^{\alpha\beta} @f$ is what is left without the nodes: the derivative of the factor of
   *   @f$ T_A^\alpha @f$ in the force with respect to component @f$ \beta @f$ of the interpolated increment. At small
   *   strains, it is the material tangent times the volume; in general it holds the material, geometric, nonlocal,
   *   hoop and stabilization terms alike.
   *
   * There is one matrix @f$ \boldsymbol{D} @f$ per particle, however many nodes it has.
   *
   * The components of the second gradient of the trial functions enter through the stabilization alone, which is a
   * stiffness or a damping, row by row (setNumberOfDampedRowsPerNode()): as a damping, their blocks are those of @f$
   * \boldsymbol{C}_{AB} / \Delta t @f$, with a damping matrix @f$ \boldsymbol{C} @f$ that does not depend on the time
   * increment @f$ \Delta t @f$ the stiffness is described for. A visitor can therefore tell the two apart.
   *
   * The visitor is not templated, as Particle is not: the dimension and the number of dofs per node are given with the
   * shape functions, and all arrays are column-major. They are valid during the call only.
   */
  class StiffnessVisitor {
  public:
    virtual ~StiffnessVisitor() = default;

    /**
     * @brief Say what the blocks of the second gradients of the trial functions are that the particle describes next
     * (see the class): a damping over the time increment in the first rows of every node, the first components of its
     * force, and a stiffness in the others. All rows are a stiffness by default. A stabilized particle calls it before
     * visitStiffness().
     * @param[in] nRows The number of rows per node that are a damping over the time increment.
     */
    void setNumberOfDampedRowsPerNode( int nRows ) { _nDampedRows = nRows; }

    /**
     * @brief The stiffness of the particle. With @f$ n @f$ = nDofPerNode and @f$ n_c @f$ = nComponents:
     * @param[in] nDim The spatial dimension.
     * @param[in] nDofPerNode The number of dofs per node.
     * @param[in] nNodes The number of nodes.
     * @param[in] nComponents The number of components of a shape function, ShapeFunctionComponents::number().
     * @param[in] testFunctions The components @f$ T_A^\alpha @f$, @f$ n_c @f$ x nNodes.
     * @param[in] trialFunctions The components @f$ N_B^\beta @f$, @f$ n_c @f$ x nNodes.
     * @param[in] D The matrix @f$ \boldsymbol{D} @f$, @f$ n_c n @f$ x @f$ n_c n @f$: entry @f$ (\alpha n + i, \beta n
     * + k) @f$ couples component @f$ i @f$ of the force with component @f$ k @f$ of the interpolated increment (the
     * fields of a node, in its dof order).
     */
    virtual void visitStiffness( int           nDim,
                                 int           nDofPerNode,
                                 int           nNodes,
                                 int           nComponents,
                                 const double* testFunctions,
                                 const double* trialFunctions,
                                 const double* D ) = 0;

  protected:
    int _nDampedRows = 0; ///< see setNumberOfDampedRowsPerNode()
  };

  /**
   * @brief The stiffness of one node of a particle, or of any test function: the derivatives of its force with respect
   * to the increment the particle interpolates: its value, its gradient and its second gradient.
   *
   * @tparam nDim        Spatial dimension.
   * @tparam nDofPerNode Number of degrees of freedom per node.
   */
  template < int nDim, int nDofPerNode >
  struct StiffnessOfNode {
    /// @brief A derivative of the force of the node with respect to a component of the interpolated increment.
    using Block = Eigen::Matrix< double, nDofPerNode, nDofPerNode >;

    /// @f$ \partial \boldsymbol{f}_A / \partial \Delta\boldsymbol{q} @f$.
    Block df_dIncrement;
    /// The blocks @f$ \partial \boldsymbol{f}_A / \partial (\partial \Delta\boldsymbol{q} / \partial Y_l) @f$
    /// side by side, block @f$ l @f$ in the columns @f$ l\, n_{\text{dof/node}} @f$ on (see gradientBlock()).
    Eigen::Matrix< double, nDofPerNode, nDim * nDofPerNode > df_dIncrementGradient;
    /// The blocks @f$ \partial \boldsymbol{f}_A / \partial (\partial^2 \Delta\boldsymbol{q} / \partial Y_l
    /// \partial Y_m) @f$ side by side, block @f$ l\, n_{\text{dim}} + m @f$ (see secondGradientBlock()); zero for a
    /// particle without second gradients.
    Eigen::Matrix< double, nDofPerNode, nDim * nDim * nDofPerNode > df_dIncrementSecondGradient;

    /// @brief Set all derivatives to zero.
    void setZero()
    {
      df_dIncrement.setZero();
      df_dIncrementGradient.setZero();
      df_dIncrementSecondGradient.setZero();
    }

    /**
     * @brief The derivative with respect to the gradient of the interpolated increment along @f$ Y_l @f$.
     * @param[in] l The direction.
     * @return Block @f$ l @f$ of df_dIncrementGradient.
     */
    auto gradientBlock( int l ) { return df_dIncrementGradient.template middleCols< nDofPerNode >( nDofPerNode * l ); }

    /**
     * @brief The derivative with respect to the gradient of the interpolated increment along @f$ Y_l @f$.
     * @param[in] l The direction.
     * @return Block @f$ l @f$ of df_dIncrementGradient.
     */
    auto gradientBlock( int l ) const
    {
      return df_dIncrementGradient.template middleCols< nDofPerNode >( nDofPerNode * l );
    }

    /**
     * @brief The derivative with respect to the second gradient of the interpolated increment along
     * @f$ Y_l, Y_m @f$.
     * @param[in] lm The index @f$ l\, n_{\text{dim}} + m @f$.
     * @return Block @p lm of df_dIncrementSecondGradient.
     */
    auto secondGradientBlock( int lm )
    {
      return df_dIncrementSecondGradient.template middleCols< nDofPerNode >( nDofPerNode * lm );
    }

    /**
     * @brief The derivative with respect to the second gradient of the interpolated increment along
     * @f$ Y_l, Y_m @f$.
     * @param[in] lm The index @f$ l\, n_{\text{dim}} + m @f$.
     * @return Block @p lm of df_dIncrementSecondGradient.
     */
    auto secondGradientBlock( int lm ) const
    {
      return df_dIncrementSecondGradient.template middleCols< nDofPerNode >( nDofPerNode * lm );
    }

    /// @brief A derivative of the displacement rows with respect to displacements, row-major as a Fastor tensor.
    using DisplacementBlock = Eigen::Matrix< double, nDim, nDim, Eigen::RowMajor >;

    /**
     * @brief Add to the displacement rows the derivative with respect to the displacement gradient. The displacement
     * comes first in the dofs of a node.
     * @param[in] df_dGradient @f$ \partial f_{Aj} / \partial (\partial \Delta u_k / \partial Y_l) @f$ at
     * @f$ (l, j, k) @f$, the order of the blocks.
     */
    void addToDisplacementGradientBlocks( const Fastor::Tensor< double, nDim, nDim, nDim >& df_dGradient )
    {
      for ( int l = 0; l < nDim; l++ )
        gradientBlock( l ).template topLeftCorner< nDim, nDim >() += Eigen::Map< const DisplacementBlock >(
          df_dGradient.data() + l * nDim * nDim );
    }

    /**
     * @brief Add to the displacement rows the derivative with respect to the second gradient of the displacement.
     * @param[in] df_dSecondGradient @f$ \partial f_{Aj} / \partial (\partial^2 \Delta u_k / \partial Y_l \partial
     * Y_m) @f$ at @f$ (l, m, j, k) @f$, the order of the blocks.
     */
    void addToDisplacementSecondGradientBlocks(
      const Fastor::Tensor< double, nDim, nDim, nDim, nDim >& df_dSecondGradient )
    {
      for ( int lm = 0; lm < nDim * nDim; lm++ )
        secondGradientBlock( lm ).template topLeftCorner< nDim, nDim >() += Eigen::Map< const DisplacementBlock >(
          df_dSecondGradient.data() + lm * nDim * nDim );
    }
  };

  /**
   * @brief Add the rows of node @p A to a matrix of a particle: @f$ \boldsymbol{K}_{AB} @f$ for all nodes @f$ B @f$,
   * from the derivatives of the force of the node (StiffnessOfNode) and the trial shape functions at the evaluation
   * point. computePhysicsKernels() of a particle forms its tangent this way, from the stiffness of each node and its
   * inertia.
   *
   * @tparam nDim        Spatial dimension.
   * @tparam nDofPerNode Number of degrees of freedom per node.
   * @param[in] ofNode The derivatives of the force of node @p A with respect to the interpolated increment (in
   * computePhysicsKernels() with its inertia).
   * @param[in] A The node.
   * @param[in] N The trial shape functions @f$ N_B @f$, 1 x nNodes.
   * @param[in] dN_dY Their gradients @f$ \partial N_B / \partial Y_l @f$, nDim x nNodes.
   * @param[in] d2N_dYdY Their second gradients, nDim^2 x nNodes, entry @f$ (l\, n_{\text{dim}} + m, B) @f$ is
   * @f$ \partial^2 N_B / \partial Y_l \partial Y_m @f$; empty for a particle without second gradients.
   * @param[in,out] K The matrix, column-major, (nNodes nDofPerNode) x (nNodes nDofPerNode); the rows are added.
   */
  template < int nDim, int nDofPerNode >
  void addRowsOfNode( const StiffnessOfNode< nDim, nDofPerNode >& ofNode,
                      int                                         A,
                      const Eigen::MatrixXd&                      N,
                      const Eigen::MatrixXd&                      dN_dY,
                      const Eigen::MatrixXd&                      d2N_dYdY,
                      Eigen::Ref< Eigen::MatrixXd >               K )
  {
    const int idxA = nDofPerNode * A;
    for ( int B = 0; B < N.size(); B++ ) {
      typename StiffnessOfNode< nDim, nDofPerNode >::Block K_AB = ofNode.df_dIncrement * N( B );
      for ( int l = 0; l < nDim; l++ )
        K_AB += ofNode.gradientBlock( l ) * dN_dY( l, B );
      if ( d2N_dYdY.size() )
        for ( int lm = 0; lm < nDim * nDim; lm++ )
          K_AB += ofNode.secondGradientBlock( lm ) * d2N_dYdY( lm, B );
      K.template block< nDofPerNode, nDofPerNode >( idxA, nDofPerNode * B ) += K_AB;
    }
  }

  /**
   * @brief The components of the shape functions of all nodes, as StiffnessVisitor takes them.
   * @tparam nDim Spatial dimension.
   * @param[in] N The shape functions, 1 x nNodes.
   * @param[in] dN_dY Their gradients, nDim x nNodes.
   * @param[in] d2N_dYdY Their second gradients, nDim^2 x nNodes; empty for a particle without second gradients.
   * @return The components, one column per node.
   */
  template < int nDim >
  Eigen::MatrixXd componentsOfShapeFunctions( const Eigen::MatrixXd& N,
                                              const Eigen::MatrixXd& dN_dY,
                                              const Eigen::MatrixXd& d2N_dYdY )
  {
    using Components                    = ShapeFunctionComponents< nDim >;
    const bool      withSecondGradients = d2N_dYdY.size() != 0;
    Eigen::MatrixXd components( Components::number( withSecondGradients ), N.size() );
    components.row( 0 )                                            = N;
    components.template middleRows< nDim >( Components::gradient ) = dN_dY;
    if ( withSecondGradients )
      for ( int l = 0; l < nDim; l++ )
        for ( int m = l; m < nDim; m++ )
          components.row( Components::ofSecondGradient( l, m ) ) = d2N_dYdY.row( l * nDim + m );
    return components;
  }

  /**
   * @brief Describe the stiffness of a particle to a visitor (StiffnessVisitor::visitStiffness()). What the particles'
   * describeStiffness() share, once their material point is evaluated at the state the stiffness is for.
   *
   * @details The stiffness is linear in the test function (StiffnessVisitor), so row @f$ \alpha @f$ of the matrix
   * @f$ \boldsymbol{D} @f$ is the stiffness of the test function whose component @f$ \alpha @f$ is one and whose others
   * are zero.
   *
   * @tparam nDim              Spatial dimension.
   * @tparam nDofPerNode       Number of degrees of freedom per node.
   * @tparam AddStiffnessOfTestFunction A callable `(const TestFunction& test, StiffnessOfNode& ofNode)` that adds the
   * stiffness of this test function to the (zeroed) @p ofNode, e.g. a particle's addStiffnessOfNode().
   * @param[in,out] visitor The visitor.
   * @param[in] T The test functions, 1 x nNodes.
   * @param[in] dT_dY Their gradients, nDim x nNodes.
   * @param[in] N The trial shape functions, 1 x nNodes.
   * @param[in] dN_dY Their gradients, nDim x nNodes.
   * @param[in] d2N_dYdY The second gradients of both, nDim^2 x nNodes; empty for a particle without second gradients.
   * @param[in] addStiffnessOfTestFunction The stiffness of a test function.
   */
  template < int nDim, int nDofPerNode, typename AddStiffnessOfTestFunction >
  void describeStiffnessTo( StiffnessVisitor&                 visitor,
                            const Eigen::MatrixXd&            T,
                            const Eigen::MatrixXd&            dT_dY,
                            const Eigen::MatrixXd&            N,
                            const Eigen::MatrixXd&            dN_dY,
                            const Eigen::MatrixXd&            d2N_dYdY,
                            const AddStiffnessOfTestFunction& addStiffnessOfTestFunction )
  {
    using Components                  = ShapeFunctionComponents< nDim >;
    constexpr int n                   = nDofPerNode;
    constexpr int nMax                = Components::nMax * n;
    const bool    withSecondGradients = d2N_dYdY.size() != 0;
    const int     nComponents         = Components::number( withSecondGradients );

    // as many columns as the particle needs, in a buffer of the largest size
    Eigen::Matrix< double, Eigen::Dynamic, Eigen::Dynamic, Eigen::ColMajor, nMax, nMax > D( nComponents * n,
                                                                                            nComponents * n );
    D.setZero();
    StiffnessOfNode< nDim, n > ofNode;
    for ( int alpha = 0; alpha < nComponents; alpha++ ) {
      ofNode.setZero();
      addStiffnessOfTestFunction( Components::unitTestFunction( alpha ), ofNode );
      const auto blockOfTrial = [&]( int beta ) { return D.template block< n, n >( alpha * n, beta * n ); };
      blockOfTrial( 0 )       = ofNode.df_dIncrement;
      for ( int l = 0; l < nDim; l++ )
        blockOfTrial( Components::gradient + l ) = ofNode.gradientBlock( l );
      if ( withSecondGradients )
        for ( int l = 0; l < nDim; l++ )
          for ( int m = 0; m < nDim; m++ )
            blockOfTrial( Components::ofSecondGradient( l, m ) ) += ofNode.secondGradientBlock( l * nDim + m );
    }

    const Eigen::MatrixXd testFunctions  = componentsOfShapeFunctions< nDim >( T, dT_dY, d2N_dYdY );
    const Eigen::MatrixXd trialFunctions = componentsOfShapeFunctions< nDim >( N, dN_dY, d2N_dYdY );
    visitor.visitStiffness( nDim,
                            n,
                            static_cast< int >( N.size() ),
                            nComponents,
                            testFunctions.data(),
                            trialFunctions.data(),
                            D.data() );
  }

  /**
   * @brief What an evaluation of a material point changes, saved, and put back when this goes out of scope: the
   * response and the tangents the material point keeps, and its state variables.
   *
   * @details A particle describes its stiffness (Particle::describeStiffness()) at a zero increment of its material
   * point, which overwrites all three. It saves them first; they are put back also if the evaluation or the visitor
   * throws, so the particle is left as it was found. The state variables are those the material point was assigned
   * (MaterialPoint::getAssignedStateVars()). The density the material point keeps is not touched: it is taken once,
   * at initializeYourself().
   *
   * @tparam MaterialPoint A material point with the public members @c response and @c tangents.
   */
  template < typename MaterialPoint >
  class SavedMaterialPoint {
  public:
    /**
     * @brief Save the response, the tangents and the state variables of a material point.
     * @param[in,out] materialPoint The material point; it is put back on destruction.
     */
    explicit SavedMaterialPoint( MaterialPoint& materialPoint )
      : _materialPoint( materialPoint ),
        _response( materialPoint.response ),
        _tangents( materialPoint.tangents ),
        _stateVars( materialPoint.getAssignedStateVars() ),
        _savedStateVars( _stateVars.stateLocation, _stateVars.stateLocation + _stateVars.stateSize )
    {
    }

    /// @brief Put the response, the tangents and the state variables back.
    ~SavedMaterialPoint()
    {
      _materialPoint.response = _response;
      _materialPoint.tangents = _tangents;
      std::copy( _savedStateVars.begin(), _savedStateVars.end(), _stateVars.stateLocation );
    }

    SavedMaterialPoint( const SavedMaterialPoint& )            = delete; ///< not copyable: it puts back once
    SavedMaterialPoint& operator=( const SavedMaterialPoint& ) = delete; ///< not copyable: it puts back once

  private:
    MaterialPoint&                            _materialPoint;  ///< the material point
    const decltype( MaterialPoint::response ) _response;       ///< its saved response
    const decltype( MaterialPoint::tangents ) _tangents;       ///< its saved tangents
    const Marmot::Utilities::StateView        _stateVars;      ///< where its state variables are
    const std::vector< double >               _savedStateVars; ///< their saved values
  };

  /**
   * @brief The NSNI stabilization of the displacement rows of a particle (ParticleSQCNIxNSNI); the dofs of a node start
   * with the displacement.
   *
   * @details The stabilization adds to the force of node @f$ A @f$ the term @f$ D_{iK}\, \partial \tau_{ij} /
   * \partial Y_K @f$, with the moment-weighted second gradient of the test function
   * @f[
   *   D_{iK} = \frac{\partial Y_j}{\partial x_i}\, \frac{\partial^2 T_A}{\partial Y_j \partial Y_L}\,
   *   \frac{M^Y_{LK}}{J_Y} ,
   * @f]
   * the second moments @f$ \boldsymbol{M}^Y @f$ of the particle domain and @f$ J_Y = \det \partial\boldsymbol{Y} /
   * \partial\boldsymbol{X} @f$. The second gradients of the shape functions are the smoothed ones of the particle
   * domain, @f$ \partial^2 N_B / \partial Y_I \partial Y_J @f$ from the face sums `d2N_dYdY[J](I, B)` of
   * @f$ \partial N_B / \partial Y_I\, n_J\, dA / V @f$, symmetrized.
   */
  namespace NSNI {

    /**
     * @brief The symmetrized smoothed second gradient of the shape function of node @p B.
     * @tparam nDim Spatial dimension.
     * @param[in] d2N_dYdY The face sums: `d2N_dYdY[J](I, B)` is the sum of @f$ \partial N_B / \partial Y_I\, n_J\,
     * dA / V @f$.
     * @param[in] B The node.
     * @return @f$ \tfrac{1}{2} (\text{d2N\_dYdY}[J](I, B) + \text{d2N\_dYdY}[I](J, B)) @f$ at @f$ (I, J) @f$.
     */
    template < int nDim >
    Fastor::Tensor< double, nDim, nDim > secondGradientOfNode( const std::array< Eigen::MatrixXd, nDim >& d2N_dYdY,
                                                               int                                        B )
    {
      Fastor::Tensor< double, nDim, nDim > d2N_B_dYdY( 0.0 );
      for ( int J = 0; J < nDim; J++ )
        for ( int I = 0; I < nDim; I++ )
          d2N_B_dYdY( I, J ) += 0.5 * ( d2N_dYdY[J]( I, B ) + d2N_dYdY[I]( J, B ) );
      return d2N_B_dYdY;
    }

    /**
     * @brief The symmetrized smoothed second gradients of all nodes, in the layout of addRowsOfNode().
     * @tparam nDim Spatial dimension.
     * @param[in] d2N_dYdY The face sums, see secondGradientOfNode().
     * @param[in] nNodes The number of nodes.
     * @return The nDim^2 x nNodes matrix, entry @f$ (l\, n_{\text{dim}} + m, B) @f$.
     */
    template < int nDim >
    Eigen::MatrixXd secondGradientsOfNodes( const std::array< Eigen::MatrixXd, nDim >& d2N_dYdY, int nNodes )
    {
      Eigen::MatrixXd secondGradients( nDim * nDim, nNodes );
      for ( int B = 0; B < nNodes; B++ ) {
        const Fastor::Tensor< double, nDim, nDim > d2N_B_dYdY = secondGradientOfNode< nDim >( d2N_dYdY, B );
        secondGradients.col( B ) = Eigen::Map< const Eigen::VectorXd >( d2N_B_dYdY.data(), nDim * nDim );
      }
      return secondGradients;
    }

    /**
     * @brief The moment-weighted second gradient @f$ \boldsymbol{D} @f$ of a test function.
     * @tparam nDim Spatial dimension.
     * @param[in] dY_dx The inverse of the gradient of the motion of the particle, @f$ \partial Y / \partial x @f$.
     * @param[in] d2T_dYdY The second gradient of the test function of the node.
     * @param[in] secondMomentsPerJ The second moments of the particle domain over the volume ratio,
     * @f$ \boldsymbol{M}^Y / J_Y @f$.
     * @return @f$ D_{iK} @f$.
     */
    template < int nDim >
    Fastor::Tensor< double, nDim, nDim > momentWeightedSecondGradient(
      const Fastor::Tensor< double, nDim, nDim >& dY_dx,
      const Fastor::Tensor< double, nDim, nDim >& d2T_dYdY,
      const Fastor::Tensor< double, nDim, nDim >& secondMomentsPerJ )
    {
      using namespace Marmot::Math::Tensors::FastorIndices;
      const Fastor::Tensor< double, nDim, nDim > d2T_dYdY_x_M = Fastor::einsum< ij, jk >( d2T_dYdY, secondMomentsPerJ );
      return Fastor::einsum< ji, jk >( dY_dx, d2T_dYdY_x_M );
    }

    /**
     * @brief The work of the stabilization forces of all nodes of a particle over an increment, @f$ W = \sum_A \Delta
     * q_{Aj}\, D_{A,iK}\, g_{ijK} = \partial Y_L / \partial x_i\; H_{jLM}\, M^Y_{MK} / J_Y\; g_{ijK} @f$.
     * @tparam nDim Spatial dimension.
     * @param[in] dTau_dY The stress gradient @f$ \boldsymbol{g} @f$, @f$ g_{ijK} = \partial \tau_{ij} / \partial Y_K
     * @f$.
     * @param[in] secondGradientOfIncrement @f$ H_{jLM} = \partial^2 \Delta u_j / \partial Y_L \partial Y_M @f$.
     * @param[in] dY_dx @f$ \partial Y / \partial x @f$.
     * @param[in] secondMomentsPerJ @f$ \boldsymbol{M}^Y / J_Y @f$.
     * @return @f$ W @f$.
     */
    template < int nDim >
    double workOfStabilization( const Fastor::Tensor< double, nDim, nDim, nDim >& dTau_dY,
                                const Fastor::Tensor< double, nDim, nDim, nDim >& secondGradientOfIncrement,
                                const Fastor::Tensor< double, nDim, nDim >&       dY_dx,
                                const Fastor::Tensor< double, nDim, nDim >&       secondMomentsPerJ )
    {
      using namespace Marmot::Math::Tensors::FastorIndices;
      using Tensor3 = Fastor::Tensor< double, nDim, nDim, nDim >;
      // the second gradient of the increment with one leg along x, then weighted with the moments
      const Tensor3 H_x            = Fastor::einsum< Li, jLM, to_ijM >( dY_dx, secondGradientOfIncrement );
      const Tensor3 momentWeighted = Fastor::einsum< ijM, MK >( H_x, secondMomentsPerJ );
      return Fastor::einsum< ijK, ijK >( momentWeighted, dTau_dY ).toscalar();
    }

    /**
     * @brief Add the derivatives of the stabilization of node @f$ A @f$ with respect to the second gradient of the
     * displacement increment,
     * @f$ \partial f_{Aj} / \partial (\partial^2 \Delta u_k / \partial Y_l \partial Y_m) = D_{im}\,
     * \partial \tau_{ij} / \partial \Delta F_{kl} @f$.
     * @tparam nDim        Spatial dimension.
     * @tparam nDofPerNode Number of degrees of freedom per node; the displacement comes first.
     * @param[in] D The moment-weighted second gradient of the test function of the node.
     * @param[in] dTau_dDeltaF The derivative of the Kirchhoff stress with respect to the increment of the deformation
     * gradient, or what the stress gradient takes instead (its modulus, see MarmotNSNIStressGradient.h).
     * @param[in,out] ofNode The derivatives of the node; the stabilization is added.
     */
    template < int nDim, int nDofPerNode >
    void addSecondGradientRows( const Fastor::Tensor< double, nDim, nDim >&             D,
                                const Fastor::Tensor< double, nDim, nDim, nDim, nDim >& dTau_dDeltaF,
                                StiffnessOfNode< nDim, nDofPerNode >&                   ofNode )
    {
      using namespace Marmot::Math::Tensors::FastorIndices;
      ofNode.addToDisplacementSecondGradientBlocks( Fastor::einsum< im, ijkl, to_lmjk >( D, dTau_dDeltaF ) );
    }

    /**
     * @brief Add the derivatives of the stabilization of node @f$ A @f$ through the spatial gradient of the shape
     * functions, @f$ \partial f_{Aj} / \partial (\partial \Delta u_k /
     * \partial Y_l) \mathrel{-}= D_{km}\, \partial \tau_{ij} / \partial Y_m\, \partial Y_l / \partial x_i @f$; zero
     * without a stress gradient.
     * @tparam nDim        Spatial dimension.
     * @tparam nDofPerNode Number of degrees of freedom per node; the displacement comes first.
     * @param[in] D The moment-weighted second gradient of the test function of the node.
     * @param[in] dTau_dY The gradient of the Kirchhoff stress along @f$ \boldsymbol{Y} @f$.
     * @param[in] dY_dx The inverse of the gradient of the motion of the particle.
     * @param[in,out] ofNode The derivatives of the node; the stabilization is added.
     */
    template < int nDim, int nDofPerNode >
    void addStressGradientRows( const Fastor::Tensor< double, nDim, nDim >&       D,
                                const Fastor::Tensor< double, nDim, nDim, nDim >& dTau_dY,
                                const Fastor::Tensor< double, nDim, nDim >&       dY_dx,
                                StiffnessOfNode< nDim, nDofPerNode >&             ofNode )
    {
      using namespace Marmot::Math::Tensors::FastorIndices;
      const Fastor::Tensor< double, nDim, nDim, nDim > dY_dx_x_dTau_dY = Fastor::einsum< li, ijm >( dY_dx, dTau_dY );
      ofNode.addToDisplacementGradientBlocks( -Fastor::einsum< ljm, km >( dY_dx_x_dTau_dY, D ) );
    }

    /**
     * @brief Add the derivatives of the stabilization of node @f$ A @f$ that come from the nonlocal fields @f$
     * \bar{N}_K @f$ in its stress gradient @f$ \boldsymbol{g} @f$ (StressGradientOfIncrement):
     * @f{align*}{
     *   \partial f_{Aj} / \partial \Delta\bar{N}_K &= D_{iL}\, \partial g_{ijL} / \partial \Delta\bar{N}_K , &
     *   \partial f_{Aj} / \partial (\partial \Delta\bar{N}_K / \partial Y_l) &= D_{il}\, S^K_{ij} , &
     *   \partial f_{Aj} / \partial (\partial \Delta u_k / \partial Y_l) &= -D_{iL}\, q_L\, \partial \tau_{ij} /
     *   \partial \Delta F_{kl} .
     * @f}
     * @tparam nDim        Spatial dimension.
     * @tparam nNonlocal   Number of nonlocal fields; they follow the displacement in the dofs of a node.
     * @tparam nDofPerNode Number of degrees of freedom per node.
     * @param[in] D The moment-weighted second gradient of the test function of the node.
     * @param[in] stressGradient The stress gradient with its derivatives.
     * @param[in] dTau_dDeltaF The tangent of the material.
     * @param[in,out] ofNode The derivatives of the node; the stabilization is added.
     */
    template < int nDim, int nNonlocal, int nDofPerNode >
    void addNonlocalFieldRows( const Fastor::Tensor< double, nDim, nDim >&             D,
                               const StressGradientOfIncrement< nDim, nNonlocal >&     stressGradient,
                               const Fastor::Tensor< double, nDim, nDim, nDim, nDim >& dTau_dDeltaF,
                               StiffnessOfNode< nDim, nDofPerNode >&                   ofNode )
    {
      using namespace Marmot::Math::Tensors::FastorIndices;
      using Tensor1 = Fastor::Tensor< double, nDim >;
      using Tensor2 = Fastor::Tensor< double, nDim, nDim >;
      using Vector  = Eigen::Matrix< double, nDim, 1 >;
      using Matrix  = Eigen::Matrix< double, nDim, nDim, Eigen::RowMajor >;

      for ( int K = 0; K < nNonlocal; K++ ) {
        const int     column   = nDim + K;
        const Tensor1 df_dN    = Fastor::einsum< iL, ijL >( D, stressGradient.dg_dNonlocalField[K] );
        const Tensor2 df_dN_dY = Fastor::einsum< il, ij, to_jl >( D, stressGradient.dg_dNonlocalGradient[K] );
        ofNode.df_dIncrement.template block< nDim, 1 >( 0, column ) += Eigen::Map< const Vector >( df_dN.data() );
        for ( int l = 0; l < nDim; l++ )
          ofNode.gradientBlock( l )
            .template block< nDim, 1 >( 0, column ) += Eigen::Map< const Matrix >( df_dN_dY.data() ).col( l );
      }

      const Tensor1 D_x_q = Fastor::einsum< iL, L >( D, stressGradient.relativeDamageGradient );
      ofNode.addToDisplacementGradientBlocks( -Fastor::einsum< i, ijkl, to_ljk >( D_x_q, dTau_dDeltaF ) );
    }

    /**
     * @brief Add the derivative of the stabilization of node @f$ A @f$ of an axisymmetric particle through the hoop
     * stretch @f$ \Delta F_{\theta\theta} = 1 + \Delta u_r / \bar r @f$ in the stress of its stress gradient,
     * @f$ \partial f_{Aj} / \partial \Delta u_r = -D_{iL}\, q_L\, \partial \tau_{ij} / \partial \Delta
     * F_{\theta\theta} / \bar r @f$ (StressGradientOfIncrement::relativeDamageGradient).
     * @tparam nDofPerNode Number of degrees of freedom per node; the displacement comes first.
     * @param[in] D The moment-weighted second gradient of the test function of the node.
     * @param[in] relativeDamageGradient @f$ \boldsymbol{q} @f$.
     * @param[in] dTau_dDeltaF33 @f$ \partial \tau_{ij} / \partial \Delta F_{\theta\theta} @f$, in-plane @f$ ij @f$.
     * @param[in] r The radius @f$ \bar r @f$ of the center.
     * @param[in,out] ofNode The derivatives of the node; the stabilization is added.
     */
    template < int nDofPerNode >
    void addHoopStretchRows( const Fastor::Tensor< double, 2, 2 >& D,
                             const Fastor::Tensor< double, 2 >&    relativeDamageGradient,
                             const Fastor::Tensor< double, 2, 2 >& dTau_dDeltaF33,
                             double                                r,
                             StiffnessOfNode< 2, nDofPerNode >&    ofNode )
    {
      using namespace Marmot::Math::Tensors::FastorIndices;
      const Fastor::Tensor< double, 2 > D_x_q        = Fastor::einsum< iL, L >( D, relativeDamageGradient );
      const Fastor::Tensor< double, 2 > df_dDeltaF33 = -Fastor::einsum< i, ij >( D_x_q, dTau_dDeltaF33 );
      for ( int j = 0; j < 2; j++ )
        ofNode.df_dIncrement( j, 0 ) += df_dDeltaF33( j ) / r;
    }

  } // namespace NSNI

} // namespace Marmot::Discretizations::Meshfree
