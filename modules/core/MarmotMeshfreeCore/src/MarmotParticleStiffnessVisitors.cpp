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

#include "Marmot/MarmotParticleStiffnessVisitors.h"
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace Marmot::Discretizations::Meshfree {

  namespace {

    /**
     * @brief Check that a visitor of one dimension sees a particle of the same one.
     * @param[in] visitor The name of the visitor, for the message.
     * @param[in] nDim The dimension of the visitor.
     * @param[in] nDimOfParticle The dimension of the particle.
     * @throws std::invalid_argument if they differ.
     */
    void checkDimension( const char* visitor, int nDim, int nDimOfParticle )
    {
      if ( nDimOfParticle != nDim )
        throw std::invalid_argument( std::string( visitor ) + ": a particle of dimension " +
                                     std::to_string( nDimOfParticle ) + " for a visitor of dimension " +
                                     std::to_string( nDim ) );
    }

    /**
     * @brief The stiffness a particle describes, as the bound takes it (StiffnessVisitor::visitStiffness()): the shape
     * functions with one row per node and one column per component, since all operations run over the nodes.
     */
    struct DescribedStiffness {
      int             n;           ///< the number of dofs per node
      int             nNodes;      ///< the number of nodes
      int             nComponents; ///< the number of components of a shape function
      Eigen::MatrixXd T;           ///< the test functions, nNodes x nComponents
      Eigen::MatrixXd N;           ///< the trial functions, nNodes x nComponents
      const double*   D;           ///< the matrix of the particle, column-major

      /**
       * @brief An entry of the matrix of the particle, @f$ D^{\alpha\beta}_{ik} @f$.
       * @param[in] alpha The component of the test function.
       * @param[in] i The component of the force.
       * @param[in] beta The component of the trial function.
       * @param[in] k The component of the interpolated increment.
       * @return The entry.
       */
      double entry( int alpha, int i, int beta, int k ) const
      {
        return D[( beta * n + k ) * nComponents * n + alpha * n + i];
      }
    };

    /**
     * @brief The weights of the bound without those that are zero: a column of the weights has commonly weights for the
     * dofs of one field only.
     */
    struct Weights {
      /// @brief The component of the nodes in a column of the weights.
      struct Component {
        int column;                        ///< the column of the weights
        int k;                             ///< the component of the nodes
      };
      std::vector< Component > components; ///< those with a weight that is not zero
      Eigen::MatrixXd          w;          ///< their weights, one row per node, one column per component
    };

    /**
     * @brief Gather the weights that are not zero.
     * @param[in] columnWeights The weights, column-major, (nNodes n) x nColumns.
     * @param[in] nColumns The number of columns.
     * @param[in] nNodes The number of nodes.
     * @param[in] n The number of dofs per node.
     * @return The weights.
     */
    Weights gatherWeights( const double* columnWeights, int nColumns, int nNodes, int n )
    {
      Weights         weights;
      Eigen::MatrixXd w( nNodes, nColumns * n );
      for ( int column = 0; column < nColumns; column++ )
        for ( int k = 0; k < n; k++ ) {
          const Eigen::Map< const Eigen::VectorXd, 0, Eigen::InnerStride<> > ofComponent( columnWeights +
                                                                                            column * n * nNodes + k,
                                                                                          nNodes,
                                                                                          Eigen::InnerStride<>( n ) );
          if ( ( ofComponent.array() != 0.0 ).any() ) {
            w.col( weights.components.size() ) = ofComponent;
            weights.components.push_back( { column, k } );
          }
        }
      weights.w = w.leftCols( weights.components.size() );
      return weights;
    }

    /**
     * @brief The rows of one component of the force of all nodes in a column of a bound.
     * @param[in] bound The bound, column-major, (nNodes n) x nColumns.
     * @param[in] column The column.
     * @param[in] i The component of the force.
     * @param[in] nNodes The number of nodes.
     * @param[in] n The number of dofs per node.
     * @return The entries, one per node.
     */
    Eigen::Map< Eigen::ArrayXd, 0, Eigen::InnerStride<> > rowsOfComponent( double* bound,
                                                                           int     column,
                                                                           int     i,
                                                                           int     nNodes,
                                                                           int     n )
    {
      return { bound + column * n * nNodes + i, nNodes, Eigen::InnerStride<>( n ) };
    }

    /**
     * @brief Add the sums over the values of the trial functions, @f$ |a| \sum_B w_B |N_B| @f$: they are exact.
     * @param[in] stiffness The stiffness.
     * @param[in] weights The weights.
     * @param[in,out] bound The bound the sums are added to.
     */
    void addSumsOverTheValues( const DescribedStiffness& stiffness, const Weights& weights, double* bound )
    {
      const int             n    = stiffness.n;
      const Eigen::VectorXd sums = weights.w.transpose() * stiffness.N.col( 0 ).cwiseAbs();
      for ( int q = 0; q < sums.size(); q++ )
        for ( int i = 0; i < n; i++ ) {
          const auto [column, k] = weights.components[q];
          Eigen::VectorXd a      = Eigen::VectorXd::Zero( stiffness.nNodes ); // of all nodes
          for ( int alpha = 0; alpha < stiffness.nComponents; alpha++ )
            if ( const double D_ik = stiffness.entry( alpha, i, 0, k ); D_ik != 0.0 )
              a += D_ik * stiffness.T.col( alpha );
          rowsOfComponent( bound, column, i, stiffness.nNodes, n ) += sums( q ) * a.array().abs();
        }
    }

    /**
     * @brief The products @f$ g_{B\beta}\, g_{B\gamma}, \gamma \le \beta @f$ of the columns of a matrix, one column per
     * pair: a quadratic form of the rows is linear in them, so many forms of many rows are one matrix product.
     * @param[in] g One row per node.
     * @return One row per node, one column per pair, in the order (0, 0), (1, 0), (1, 1), (2, 0), ...
     */
    Eigen::MatrixXd productsOfPairsOfColumns( const Eigen::MatrixXd& g )
    {
      Eigen::MatrixXd products( g.rows(), g.cols() * ( g.cols() + 1 ) / 2 );
      for ( int beta = 0, pair = 0; beta < g.cols(); beta++ )
        for ( int gamma = 0; gamma <= beta; gamma++, pair++ )
          products.col( pair ) = g.col( beta ).cwiseProduct( g.col( gamma ) );
      return products;
    }

    /**
     * @brief The moments of the gradients of the trial functions, or of their second gradients, one per weighted
     * component: @f$ \boldsymbol{M} = \sum_B w_B \|\boldsymbol{g}_B\| \; \sum_B w_B\, \boldsymbol{g}_B
     * \boldsymbol{g}_B^T / \|\boldsymbol{g}_B\| @f$.
     * @tparam nGradient The number of components of a gradient.
     * @param[in] g The gradients, one row per node.
     * @param[in] weights The weights.
     * @return The moments.
     */
    template < int nGradient >
    std::vector< Eigen::Matrix< double, nGradient, nGradient > > momentsOfGradients( const Eigen::MatrixXd& g,
                                                                                     const Weights&         weights )
    {
      const Eigen::ArrayXd  norms       = g.rowwise().norm();
      const Eigen::VectorXd sumsOfNorms = weights.w.transpose() * norms.matrix();
      // a node without a gradient has no direction, and adds nothing
      const Eigen::MatrixXd wOverNorms = weights.w.array().colwise() * ( norms == 0.0 ).select( 0.0, norms.inverse() );
      const Eigen::MatrixXd sumsOfProducts = productsOfPairsOfColumns( g ).transpose() * wOverNorms;

      std::vector< Eigen::Matrix< double, nGradient, nGradient > > moments( weights.components.size() );
      for ( size_t q = 0; q < moments.size(); q++ )
        for ( int beta = 0, pair = 0; beta < nGradient; beta++ )
          for ( int gamma = 0; gamma <= beta; gamma++, pair++ )
            moments[q]( beta, gamma ) = moments[q]( gamma, beta ) = sumsOfNorms( q ) * sumsOfProducts( pair, q );
      return moments;
    }

    /**
     * @brief The squares of the bounds as quadratic forms of the test functions, @f$ \boldsymbol{T}_A^T \boldsymbol{Q}
     * \boldsymbol{T}_A @f$ with @f$ \boldsymbol{Q} = \boldsymbol{D}_{ik} \boldsymbol{M} \boldsymbol{D}_{ik}^T @f$: one
     * form for all nodes, for every component @f$ i @f$ of the force and every weighted component @f$ k @f$.
     */
    struct QuadraticForms {
      /// @brief The rows of the bound a form belongs to.
      struct Rows {
        int column;                     ///< the column of the bound
        int i;                          ///< the component of the force
      };
      std::vector< int >  components;   ///< the components of the test functions the forms depend on
      std::vector< Rows > rows;         ///< the rows of every form
      Eigen::MatrixXd     coefficients; ///< one column per form, one row per pair as in productsOfPairsOfColumns()
    };

    /**
     * @brief The components of the test functions whose force depends on some components of the trial functions: e.g.
     * the terms of the second gradients depend on the second gradients of the test functions alone.
     * @param[in] stiffness The stiffness.
     * @param[in] first The first of the components of the trial functions.
     * @param[in] nGradient Their number.
     * @return The components.
     */
    std::vector< int > componentsOfTheTestFunctionsFor( const DescribedStiffness& stiffness, int first, int nGradient )
    {
      const int                                 n     = stiffness.n;
      const int                                 nRows = stiffness.nComponents * n;
      const Eigen::Map< const Eigen::MatrixXd > D( stiffness.D, nRows, nRows );
      std::vector< int >                        components;
      for ( int alpha = 0; alpha < stiffness.nComponents; alpha++ )
        if ( ( D.block( alpha * n, first * n, n, nGradient * n ).array() != 0.0 ).any() )
          components.push_back( alpha );
      return components;
    }

    /**
     * @brief Form the quadratic forms of a particle.
     * @tparam nGradient The number of components of a gradient.
     * @param[in] stiffness The stiffness.
     * @param[in] weights The weights.
     * @param[in] moments The moments of the gradients.
     * @param[in] first The first component of the gradient among those of a shape function.
     * @return The forms that are not zero.
     */
    template < int nGradient >
    QuadraticForms quadraticFormsOf( const DescribedStiffness&                                           stiffness,
                                     const Weights&                                                      weights,
                                     const std::vector< Eigen::Matrix< double, nGradient, nGradient > >& moments,
                                     int                                                                 first )
    {
      QuadraticForms forms;
      forms.components   = componentsOfTheTestFunctionsFor( stiffness, first, nGradient );
      const int       nT = static_cast< int >( forms.components.size() );
      Eigen::MatrixXd coefficients( nT * ( nT + 1 ) / 2, weights.components.size() * stiffness.n );

      Eigen::Matrix< double, nGradient, Eigen::Dynamic > D_ik( nGradient, nT ), M_x_D( nGradient, nT );
      for ( size_t q = 0; q < weights.components.size(); q++ )
        for ( int i = 0; i < stiffness.n; i++ ) {
          const auto [column, k] = weights.components[q];
          for ( int alpha = 0; alpha < nT; alpha++ )
            for ( int beta = 0; beta < nGradient; beta++ )
              D_ik( beta, alpha ) = stiffness.entry( forms.components[alpha], i, first + beta, k );
          if ( ( D_ik.array() == 0.0 ).all() ) // e.g. a displacement row has none for the gradient of a nonlocal field
            continue;
          M_x_D.noalias() = moments[q] * D_ik;
          for ( int alpha = 0, pair = 0; alpha < nT; alpha++ )
            for ( int beta = 0; beta <= alpha; beta++, pair++ ) // Q is symmetric: a pair stands for both its entries
              coefficients( pair, forms.rows.size() ) = ( alpha == beta ? 1.0 : 2.0 ) *
                                                        M_x_D.col( alpha ).dot( D_ik.col( beta ) );
          forms.rows.push_back( { column, i } );
        }
      forms.coefficients = coefficients.leftCols( forms.rows.size() );
      return forms;
    }

    /**
     * @brief Where the roots of the quadratic forms go: the rows of a damping have their own bound.
     */
    struct Destination {
      double* bound;          ///< the bound of the stiffness
      double* boundOfDamping; ///< the bound of the damping
      int     nDampedRows;    ///< the first components of the force that are a damping over the time increment
      double  dT;             ///< the time increment
    };

    /**
     * @brief Add the roots of the quadratic forms of all nodes to the bounds.
     * @param[in] stiffness The stiffness.
     * @param[in] forms The forms.
     * @param[in,out] destination The bounds.
     */
    void addRootsOfTheForms( const DescribedStiffness& stiffness,
                             const QuadraticForms&     forms,
                             const Destination&        destination )
    {
      const Eigen::MatrixXd squares = productsOfPairsOfColumns(
                                        stiffness.T( Eigen::indexing::all, forms.components ) ) *
                                      forms.coefficients;
      for ( size_t f = 0; f < forms.rows.size(); f++ ) {
        const auto [column, i] = forms.rows[f];
        const bool isDamped    = i < destination.nDampedRows; // described as C / dT
        // Round-off may leave the square of a vanishing bound slightly negative: it is taken as zero. A square that is
        // not a number stays one, so that the host notices the broken stiffness.
        rowsOfComponent( isDamped ? destination.boundOfDamping : destination.bound,
                         column,
                         i,
                         stiffness.nNodes,
                         stiffness.n ) += ( isDamped ? destination.dT : 1.0 ) *
                                          squares.col( f ).array().max< Eigen::PropagateNaN >( 0.0 ).sqrt();
      }
    }

    /**
     * @brief Add the bounds of the sums over the gradients of the trial functions, or over their second gradients:
     * @f$ \sqrt{\boldsymbol{T}_A^T \boldsymbol{Q} \boldsymbol{T}_A} @f$.
     * @tparam nGradient The number of components of a gradient.
     * @param[in] stiffness The stiffness.
     * @param[in] weights The weights.
     * @param[in] first The first component of the gradient among those of a shape function.
     * @param[in,out] destination The bounds.
     */
    template < int nGradient >
    void addBoundsOfTheSumsOverTheGradients( const DescribedStiffness& stiffness,
                                             const Weights&            weights,
                                             int                       first,
                                             const Destination&        destination )
    {
      const auto moments = momentsOfGradients< nGradient >( stiffness.N.middleCols( first, nGradient ), weights );
      const auto forms   = quadraticFormsOf< nGradient >( stiffness, weights, moments, first );
      addRootsOfTheForms( stiffness, forms, destination );
    }

    /**
     * @brief Let a particle describe its stiffness to a visitor of its dimension.
     * @tparam Visitor The visitor template, e.g. AbsoluteStiffnessBound.
     * @tparam Arguments The types of the arguments of its constructor.
     * @param[in,out] particle The particle.
     * @param[in] timeNew The time of the zero increment.
     * @param[in] dT The time increment of the zero increment.
     * @param[in] arguments The arguments of the constructor of the visitor.
     * @throws std::invalid_argument for a particle of a dimension other than 2 or 3.
     */
    template < template < int > class Visitor, typename... Arguments >
    void describeTo( Particle& particle, double timeNew, double dT, Arguments... arguments )
    {
      switch ( particle.getDimension() ) {
      case 2: {
        Visitor< 2 > visitor( arguments... );
        particle.describeStiffness( visitor, timeNew, dT );
        break;
      }
      case 3: {
        Visitor< 3 > visitor( arguments... );
        particle.describeStiffness( visitor, timeNew, dT );
        break;
      }
      default:
        throw std::invalid_argument( "the stiffness visitors: a particle of dimension " +
                                     std::to_string( particle.getDimension() ) );
      }
    }

  } // namespace

  template < int nDim >
  void AbsoluteStiffnessBound< nDim >::visitStiffness( int           nDimOfParticle,
                                                       int           nDofPerNode,
                                                       int           nNodes,
                                                       int           nComponents,
                                                       const double* testFunctions,
                                                       const double* trialFunctions,
                                                       const double* D )
  {
    checkDimension( "AbsoluteStiffnessBound", nDim, nDimOfParticle );
    using Components     = ShapeFunctionComponents< nDim >;
    using ShapeFunctions = Eigen::Map< const Eigen::MatrixXd >;

    const DescribedStiffness stiffness{ nDofPerNode,
                                        nNodes,
                                        nComponents,
                                        ShapeFunctions( testFunctions, nComponents, nNodes ).transpose(),
                                        ShapeFunctions( trialFunctions, nComponents, nNodes ).transpose(),
                                        D };
    const Weights            weights = gatherWeights( _columnWeights, _nColumns, nNodes, nDofPerNode );

    addSumsOverTheValues( stiffness, weights, _bound );
    addBoundsOfTheSumsOverTheGradients< nDim >( stiffness,
                                                weights,
                                                Components::gradient,
                                                { _bound, _boundOfDamping, 0, _dT } );
    if ( nComponents == Components::nMax )
      addBoundsOfTheSumsOverTheGradients< Components::nSym >( stiffness,
                                                              weights,
                                                              Components::secondGradient,
                                                              { _bound, _boundOfDamping, _nDampedRows, _dT } );
  }

  template < int nDim >
  void StiffnessAssembler< nDim >::visitStiffness( int           nDimOfParticle,
                                                   int           nDofPerNode,
                                                   int           nNodes,
                                                   int           nComponents,
                                                   const double* testFunctions,
                                                   const double* trialFunctions,
                                                   const double* D )
  {
    checkDimension( "StiffnessAssembler", nDim, nDimOfParticle );
    using Map   = Eigen::Map< const Eigen::MatrixXd >;
    const int n = nDofPerNode;
    const Map T( testFunctions, nComponents, nNodes ), N( trialFunctions, nComponents, nNodes );
    const Map ofParticle( D, nComponents * n, nComponents * n );

    Eigen::Map< Eigen::MatrixXd > K( _K, n * nNodes, n * nNodes );
    for ( int A = 0; A < nNodes; A++ ) {
      Eigen::MatrixXd ofNode = Eigen::MatrixXd::Zero( n, nComponents * n ); // sum_alpha T_A^alpha D^{alpha beta}
      for ( int alpha = 0; alpha < nComponents; alpha++ )
        ofNode += T( alpha, A ) * ofParticle.middleRows( alpha * n, n );
      for ( int B = 0; B < nNodes; B++ )
        for ( int beta = 0; beta < nComponents; beta++ )
          K.block( n * A, n * B, n, n ) += ofNode.middleCols( beta * n, n ) * N( beta, B );
    }
  }

  template class AbsoluteStiffnessBound< 2 >;
  template class AbsoluteStiffnessBound< 3 >;
  template class StiffnessAssembler< 2 >;
  template class StiffnessAssembler< 3 >;

  void addBoundOfAbsoluteStiffnessTimes( Particle&     particle,
                                         const double* columnWeights,
                                         int           nColumns,
                                         double*       bound,
                                         double*       boundOfDamping,
                                         double        timeNew,
                                         double        dT )
  {
    describeTo< AbsoluteStiffnessBound >( particle, timeNew, dT, columnWeights, nColumns, bound, boundOfDamping, dT );
  }

  void assembleStiffness( Particle& particle, double* K, double timeNew, double dT )
  {
    describeTo< StiffnessAssembler >( particle, timeNew, dT, K );
  }

} // namespace Marmot::Discretizations::Meshfree
