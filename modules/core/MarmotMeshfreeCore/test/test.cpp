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
#include "Marmot/MarmotJournal.h"
#include "Marmot/MarmotLagrangianCellGeometry.h"
#include "Marmot/MarmotMPMLibrary.h"
#include "Marmot/MarmotMeshfreeKernelFunctionBSpline2ndOrderBoxed.h"
#include "Marmot/MarmotMeshfreeKernelFunctionBSpline3rdOrderBoxed.h"
#include "Marmot/MarmotMeshfreeReproducingKernelApproximation.h"
#include "Marmot/MarmotMeshfreeReproducingKernelApproximationImplicit.h"
#include "Marmot/MarmotMonomialBasisFunctions.h"
#include "Marmot/MarmotNSNIStoredStressGradient.h"
#include "Marmot/MarmotNSNIStressGradient.h"
#include "Marmot/MarmotNSNIViscousStressGradient.h"
#include "Marmot/MarmotParticleDomain.h"
#include "Marmot/MarmotParticleLibrary.h"
#include "Marmot/MarmotParticleStiffnessVisitors.h"
#include "Marmot/MarmotParticleTesting.h"
#include "Marmot/MarmotTesting.h"
#include <Eigen/Dense>
#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace Marmot;
using namespace Marmot::Discretizations::Meshfree;
using namespace Marmot::Testing;

namespace {

  // all exponent tuples (a_1, ..., a_dim) with sum <= order
  std::vector< std::vector< int > > exponents( int order, int dim )
  {
    if ( dim == 0 )
      return { {} };
    std::vector< std::vector< int > > result;
    for ( int i = 0; i <= order; i++ )
      for ( auto rest : exponents( order - i, dim - 1 ) ) {
        rest.push_back( i );
        result.push_back( rest );
      }
    return result;
  }

  double monomial( const std::vector< int >& a, const Eigen::VectorXd& x )
  {
    double m = 1;
    for ( size_t d = 0; d < a.size(); d++ )
      m *= std::pow( x[d], a[d] );
    return m;
  }

  double monomialDerivative( const std::vector< int >& a, const Eigen::VectorXd& x, int i )
  {
    if ( a[i] == 0 )
      return 0;
    double m = a[i] * std::pow( x[i], a[i] - 1 );
    for ( size_t d = 0; d < a.size(); d++ )
      if ( int( d ) != i )
        m *= std::pow( x[d], a[d] );
    return m;
  }

  bool throws( const std::function< void() >& f )
  {
    try {
      f();
    }
    catch ( const std::exception& ) {
      return true;
    }
    return false;
  }

  Eigen::VectorXd point( int dim, double offset )
  {
    Eigen::VectorXd x( dim );
    for ( int d = 0; d < dim; d++ )
      x[d] = offset + 0.13 * ( d + 1 );
    return x;
  }

  // a regular grid of n^dim kernels with spacing 1
  template < typename Kernel >
  struct KernelGrid {
    std::vector< Eigen::VectorXd >                                          centers;
    std::vector< std::unique_ptr< Kernel > >                                kernels;
    std::vector< const Marmot::Discretizations::Meshfree::KernelFunction* > pointers;

    KernelGrid( int dim, int n, double supportRadius )
    {
      const int nTotal = static_cast< int >( std::pow( n, dim ) );
      centers.reserve( nTotal ); // the kernels keep pointers to their centres
      for ( int k = 0; k < nTotal; k++ ) {
        Eigen::VectorXd c( dim );
        for ( int d = 0, r = k; d < dim; d++, r /= n )
          c[d] = r % n;
        centers.push_back( c );
        kernels.emplace_back( std::make_unique< Kernel >( centers.back().data(), dim, supportRadius ) );
        pointers.push_back( kernels.back().get() );
      }
    }
  };

  // The components of the shape functions of a particle: a column per node, the second gradients (nDim^2 x nNodes) by
  // their independent components.
  Eigen::MatrixXd componentsOf( const Eigen::MatrixXd& N,
                                const Eigen::MatrixXd& dN_dY,
                                const Eigen::MatrixXd& d2N_dYdY )
  {
    using namespace Marmot::Discretizations::Meshfree;
    return dN_dY.rows() == 2 ? componentsOfShapeFunctions< 2 >( N, dN_dY, d2N_dYdY )
                             : componentsOfShapeFunctions< 3 >( N, dN_dY, d2N_dYdY );
  }

  // The visitors of a particle's stiffness, fed by hand with a particle of 5 dofs per node in 3D: the assembled
  // stiffness is the formula of StiffnessVisitor, block by block, and the bound of |K| W is never below it. A particle
  // of another dimension is refused.
  void testStiffnessVisitorsOnAnyDofsPerNode()
  {
    using namespace Marmot::Discretizations::Meshfree;
    constexpr int                    nDim = 3, n = 5, nNodes = 4, nDof = n * nNodes;
    std::mt19937                     gen( 7 );
    std::uniform_real_distribution<> u( -1.0, 1.0 );
    const auto                       random = [&]( int rows, int cols ) {
      Eigen::MatrixXd m( rows, cols );
      for ( int i = 0; i < m.size(); i++ )
        m( i ) = u( gen );
      return m;
    };
    const Eigen::MatrixXd N = random( 1, nNodes ), dN_dY = random( nDim, nNodes );
    Eigen::MatrixXd       d2N_dYdY( nDim * nDim, nNodes );
    for ( int B = 0; B < nNodes; B++ )
      for ( int l = 0; l < nDim; l++ )
        for ( int m = l; m < nDim; m++ )
          d2N_dYdY( l * nDim + m, B ) = d2N_dYdY( m * nDim + l, B ) = u( gen );
    // the test functions are others than the trial functions, as with a correction of their gradients
    const int             nComponents = ShapeFunctionComponents< nDim >::nMax;
    const Eigen::MatrixXd trial = componentsOf( N, dN_dY, d2N_dYdY ), test = random( nComponents, nNodes ),
                          D = random( nComponents * n, nComponents * n );

    // the second gradients are the damping over the time increment in the first rows of a node, a stiffness in the
    // others
    constexpr int                  nDampedRows = 3;
    const double                   dT          = 0.1;
    Eigen::MatrixXd                K = Eigen::MatrixXd::Zero( nDof, nDof ), bound = Eigen::MatrixXd::Zero( nDof, 1 );
    Eigen::MatrixXd                boundOfDamping = bound;
    const Eigen::MatrixXd          W              = Eigen::MatrixXd::Ones( nDof, 1 );
    StiffnessAssembler< nDim >     assembler( K.data() );
    AbsoluteStiffnessBound< nDim > absoluteStiffness( W.data(), 1, bound.data(), boundOfDamping.data(), dT );
    absoluteStiffness.setNumberOfDampedRowsPerNode( nDampedRows );
    for ( StiffnessVisitor* visitor : std::vector< StiffnessVisitor* >{ &assembler, &absoluteStiffness } )
      visitor->visitStiffness( nDim, n, nNodes, nComponents, test.data(), trial.data(), D.data() );

    Eigen::MatrixXd byHand = Eigen::MatrixXd::Zero( nDof, nDof ), damping = byHand;
    for ( int A = 0; A < nNodes; A++ )
      for ( int B = 0; B < nNodes; B++ )
        for ( int alpha = 0; alpha < nComponents; alpha++ )
          for ( int beta = 0; beta < nComponents; beta++ )
            for ( int i = 0; i < n; i++ )
              for ( int k = 0; k < n; k++ ) {
                const double K_ik     = test( alpha, A ) * D( alpha * n + i, beta * n + k ) * trial( beta, B );
                const bool   isDamped = beta >= ShapeFunctionComponents< nDim >::secondGradient && i < nDampedRows;
                ( isDamped ? damping : byHand )( n * A + i, n * B + k ) += isDamped ? dT * K_ik : K_ik;
              }
    throwExceptionOnFailure( ( K - byHand - damping / dT ).cwiseAbs().maxCoeff() <= 1e-14 * K.cwiseAbs().maxCoeff(),
                             "StiffnessAssembler: the stiffness of 5 dofs per node is not the formula" );
    const Eigen::MatrixXd exact = byHand.cwiseAbs() * W;
    throwExceptionOnFailure( ( bound - exact ).minCoeff() >= -1e-12 * exact.maxCoeff(),
                             "AbsoluteStiffnessBound: the bound of 5 dofs per node lies below |K| W" );
    const Eigen::MatrixXd exactOfDamping = damping.cwiseAbs() * W;
    throwExceptionOnFailure( ( boundOfDamping - exactOfDamping ).minCoeff() >= -1e-12 * exactOfDamping.maxCoeff(),
                             "AbsoluteStiffnessBound: the bound of 5 dofs per node lies below |C| W" );

    for ( StiffnessVisitor* visitor : std::vector< StiffnessVisitor* >{ &assembler, &absoluteStiffness } ) {
      bool refused = false;
      try {
        visitor->visitStiffness( 2, n, nNodes, nComponents, test.data(), trial.data(), D.data() );
      }
      catch ( const std::invalid_argument& ) {
        refused = true;
      }
      throwExceptionOnFailure( refused, "a stiffness visitor takes a particle of another dimension" );
    }
  }

  // The bound of |K| W and |C| W is the documented formula (AbsoluteStiffnessBound), here summed over the nodes once
  // for every row, component and column: for several columns of weights with zeros among them, with and without second
  // gradients. A particle without second gradients has no damping, so its bound is not written to.
  template < int nDim, int nDofPerNode >
  void checkAbsoluteStiffnessBoundAgainstItsFormula( bool withSecondGradients )
  {
    using namespace Marmot::Discretizations::Meshfree;
    constexpr int                    n = nDofPerNode, nNodes = 6, nDof = n * nNodes, nColumns = 3;
    const int                        nDampedRows = withSecondGradients ? nDim : 0;
    const double                     dT          = 0.1;
    std::mt19937                     gen( 11 );
    std::uniform_real_distribution<> u( -1.0, 1.0 );
    const auto                       random = [&]( int rows, int cols ) {
      Eigen::MatrixXd m( rows, cols );
      for ( int i = 0; i < m.size(); i++ )
        m( i ) = u( gen );
      return m;
    };

    const Eigen::MatrixXd N     = random( 1, nNodes );
    Eigen::MatrixXd       dN_dY = random( nDim, nNodes );
    dN_dY.col( 1 ).setZero(); // a node without a gradient has no direction
    Eigen::MatrixXd d2N_dYdY( nDim * nDim, nNodes );
    for ( int B = 0; B < nNodes; B++ ) {
      const Eigen::MatrixXd m                                               = random( nDim, nDim );
      Eigen::Map< Eigen::MatrixXd >( d2N_dYdY.col( B ).data(), nDim, nDim ) = m + m.transpose();
    }
    Eigen::MatrixXd W = random( nDof, nColumns ).cwiseMax( 0.0 ); // about half of the weights are zero
    for ( int B = 0; B < nNodes; B++ )
      W( n * B, 1 ) = 0.0;                                        // a component without any weight

    // sqrt( sum_B w_B |g_B| ) sqrt( sum_B w_B ( b . g_B )^2 / |g_B| ), the Cauchy-Schwarz bound of sum_B w_B |b . g_B|;
    // b . g_B is taken over all components of a second gradient, |g_B| over the independent ones
    const auto cauchySchwarz = [&]( const Eigen::VectorXd& factors, const Eigen::MatrixXd& gradients, int k, int c ) {
      double sumOfNorms = 0.0, sumOfSquares = 0.0;
      for ( int B = 0; B < nNodes; B++ ) {
        double squareOfNorm = gradients.col( B ).squaredNorm();
        if ( gradients.rows() == nDim * nDim )
          for ( int l = 0; l < nDim; l++ )
            for ( int m = 0; m < l; m++ )
              squareOfNorm -= std::pow( gradients( l * nDim + m, B ), 2 );
        if ( squareOfNorm == 0.0 )
          continue;
        sumOfNorms += W( n * B + k, c ) * std::sqrt( squareOfNorm );
        sumOfSquares += W( n * B + k, c ) * std::pow( factors.dot( gradients.col( B ) ), 2 ) /
                        std::sqrt( squareOfNorm );
      }
      return std::sqrt( sumOfNorms * sumOfSquares );
    };

    Eigen::MatrixXd                bound = Eigen::MatrixXd::Zero( nDof, nColumns ), boundOfDamping = bound;
    Eigen::MatrixXd                expected = bound, expectedOfDamping = bound;
    AbsoluteStiffnessBound< nDim > visitor( W.data(),
                                            nColumns,
                                            bound.data(),
                                            withSecondGradients ? boundOfDamping.data() : nullptr,
                                            dT );
    visitor.setNumberOfDampedRowsPerNode( nDampedRows );
    using Components                  = ShapeFunctionComponents< nDim >;
    const int             nComponents = Components::number( withSecondGradients );
    const Eigen::MatrixXd trial       = componentsOf( N, dN_dY, withSecondGradients ? d2N_dYdY : Eigen::MatrixXd() ),
                          test = random( nComponents, nNodes ), D = random( nComponents * n, nComponents * n );
    visitor.visitStiffness( nDim, n, nNodes, nComponents, test.data(), trial.data(), D.data() );
    for ( int A = 0; A < nNodes; A++ ) {
      // the factors of the node; those of (l, m) and (m, l) share the component of the symmetric second gradient
      Eigen::MatrixXd ofNode = Eigen::MatrixXd::Zero( n, nComponents * n );
      for ( int alpha = 0; alpha < nComponents; alpha++ )
        ofNode += test( alpha, A ) * D.middleRows( alpha * n, n );
      const Eigen::MatrixXd a = ofNode.leftCols( n ), b = ofNode.middleCols( Components::gradient * n, nDim * n );
      Eigen::MatrixXd       h = Eigen::MatrixXd::Zero( n, nDim * nDim * n );
      if ( withSecondGradients )
        for ( int l = 0; l < nDim; l++ )
          for ( int m = 0; m < nDim; m++ )
            h.middleCols( n * ( l * nDim + m ), n ) = ofNode.middleCols( Components::ofSecondGradient( l, m ) * n, n ) *
                                                      ( l == m ? 1.0 : 0.5 );

      for ( int c = 0; c < nColumns; c++ )
        for ( int i = 0; i < n; i++ )
          for ( int k = 0; k < n; k++ ) {
            Eigen::VectorXd b_ik( nDim ), h_ik( nDim * nDim );
            for ( int l = 0; l < nDim; l++ )
              b_ik( l ) = b( i, n * l + k );
            for ( int lm = 0; lm < nDim * nDim; lm++ )
              h_ik( lm ) = h( i, n * lm + k );
            for ( int B = 0; B < nNodes; B++ )
              expected( n * A + i, c ) += std::abs( a( i, k ) ) * W( n * B + k, c ) * std::abs( N( 0, B ) );
            expected( n * A + i, c ) += cauchySchwarz( b_ik, dN_dY, k, c );
            if ( withSecondGradients && i < nDampedRows )
              expectedOfDamping( n * A + i, c ) += dT * cauchySchwarz( h_ik, d2N_dYdY, k, c );
            else if ( withSecondGradients )
              expected( n * A + i, c ) += cauchySchwarz( h_ik, d2N_dYdY, k, c );
          }
    }

    const std::string name = Marmot::Utilities::MakeString()
                             << "AbsoluteStiffnessBound, " << n << " dofs per node in " << nDim << "D"
                             << ( withSecondGradients ? "" : " without second gradients" );
    throwExceptionOnFailure( ( bound - expected ).cwiseAbs().maxCoeff() <= 1e-13 * expected.maxCoeff(),
                             name + ": the bound of |K| W is not the formula" );
    throwExceptionOnFailure( ( boundOfDamping - expectedOfDamping ).cwiseAbs().maxCoeff() <=
                               1e-13 * expectedOfDamping.maxCoeff(),
                             name + ": the bound of |C| W is not the formula" );
  }

  void testAbsoluteStiffnessBoundAgainstItsFormula()
  {
    for ( const bool withSecondGradients : { true, false } ) {
      checkAbsoluteStiffnessBoundAgainstItsFormula< 2, 2 >( withSecondGradients );
      checkAbsoluteStiffnessBoundAgainstItsFormula< 2, 3 >( withSecondGradients );
      checkAbsoluteStiffnessBoundAgainstItsFormula< 3, 3 >( withSecondGradients );
      checkAbsoluteStiffnessBoundAgainstItsFormula< 3, 4 >( withSecondGradients );
      checkAbsoluteStiffnessBoundAgainstItsFormula< 3, 9 >( withSecondGradients );
    }
  }

  // A stiffness that is not a number leaves a bound that is not a number, in the rows of its component and nowhere
  // else: the host must see it, whichever component of the trial functions it belongs to.
  void testAbsoluteStiffnessBoundKeepsNaN()
  {
    using namespace Marmot::Discretizations::Meshfree;
    constexpr int               nDim = 3, n = 4, nNodes = 2, nDof = n * nNodes;
    const int                   nComponents = ShapeFunctionComponents< nDim >::nMax;
    const Eigen::MatrixXd       functions   = Eigen::MatrixXd::Constant( nComponents, nNodes, 0.3 );
    const std::vector< double > W( nDof, 1.0 );
    for ( int broken = 0; broken < nComponents; broken++ ) {
      Eigen::MatrixXd D  = Eigen::MatrixXd::Ones( nComponents * n, nComponents * n );
      D( 0, broken * n ) = std::numeric_limits< double >::quiet_NaN(); // row 0 of the value of the test function

      std::vector< double >          bound( nDof, 0.0 ), boundOfDamping( nDof, 0.0 );
      AbsoluteStiffnessBound< nDim > visitor( W.data(), 1, bound.data(), boundOfDamping.data(), 1.0 );
      visitor.setNumberOfDampedRowsPerNode( nDim );
      visitor.visitStiffness( nDim, n, nNodes, nComponents, functions.data(), functions.data(), D.data() );
      for ( int row = 0; row < nDof; row++ )
        throwExceptionOnFailure( std::isnan( bound[row] + boundOfDamping[row] ) == ( row % n == 0 ),
                                 Marmot::Utilities::MakeString()
                                   << "AbsoluteStiffnessBound: the factor of component " << broken
                                   << " is not a number in row 0, the bound of row " << row << " is " << bound[row]
                                   << " and " << boundOfDamping[row] );
    }
  }

} // namespace

void testMonomialBasis()
{
  for ( int dim = 1; dim <= 3; dim++ )
    for ( int order = 0; order <= 3; order++ ) {
      const auto a = exponents( order, dim );
      const int  n = Math::computeSizeOfMonomialBasisVector( order, dim );
      throwExceptionOnFailure( n == int( a.size() ),
                               Marmot::Utilities::MakeString()
                                 << "size of the basis of order " << order << " in " << dim << "D" );

      const Eigen::VectorXd x = point( dim, 0.7 );
      Eigen::VectorXd       H( n );
      Eigen::MatrixXd       dH( n, dim );
      Math::computeMonomialBasis( order, x, H );
      Math::computeMonomialBasisGradient( order, x, dH );

      // the basis is ordered as the exponent tuples above; compare with the direct evaluation
      for ( int k = 0; k < n; k++ ) {
        throwExceptionOnFailure( checkIfEqual( H[k], monomial( a[k], x ), 1e-14 ),
                                 Marmot::Utilities::MakeString()
                                   << "monomial " << k << " of order " << order << " in " << dim << "D" );
        for ( int i = 0; i < dim; i++ )
          throwExceptionOnFailure( checkIfEqual( dH( k, i ), monomialDerivative( a[k], x, i ), 1e-13 ),
                                   Marmot::Utilities::MakeString()
                                     << "derivative " << i << " of monomial " << k << " of order " << order << " in "
                                     << dim << "D: " << dH( k, i ) << " vs " << monomialDerivative( a[k], x, i ) );
      }
    }
}

template < typename Kernel >
void checkKernel( const std::string& name )
{
  for ( int dim = 1; dim <= 3; dim++ ) {
    Eigen::VectorXd c = point( dim, 0.2 );
    const double    r = 1.3;
    Kernel          kernel( c.data(), dim, r );

    throwExceptionOnFailure( kernel.getCenterCoordinates() == c.data(), name + ": center coordinates" );
    throwExceptionOnFailure( kernel.computeKernelFunction( c.data() ) > 0, name + ": positive at the center" );

    Eigen::VectorXd lower( dim ), upper( dim );
    kernel.getBoundingBox( lower.data(), upper.data() );
    throwExceptionOnFailure( ( lower - ( c.array() - r ).matrix() ).norm() < 1e-14 &&
                               ( upper - ( c.array() + r ).matrix() ).norm() < 1e-14,
                             name + ": bounding box" );

    // outside the box: no support, zero value
    Eigen::VectorXd outside = c;
    outside[dim - 1] += 1.01 * r;
    throwExceptionOnFailure( !kernel.isInSupport( outside.data() ) &&
                               kernel.computeKernelFunction( outside.data() ) == 0,
                             name + ": support" );

    // the gradient is the derivative of the value
    for ( double s : { 0.1, 0.45, 0.8 } ) {
      Eigen::VectorXd x = c;
      for ( int d = 0; d < dim; d++ )
        x[d] += s * r * ( d % 2 ? -1 : 1 ) / ( d + 1 );
      throwExceptionOnFailure( kernel.isInSupport( x.data() ), name + ": support inside" );

      Eigen::VectorXd grad( dim );
      throwExceptionOnFailure( kernel.computeKernelFunctionAndGradient( x.data(), grad.data() ) ==
                                 kernel.computeKernelFunction( x.data() ),
                               name + ": the value with the gradient is the value" );
      for ( int i = 0; i < dim; i++ ) {
        const double    h  = 1e-6;
        Eigen::VectorXd xp = x, xm = x;
        xp[i] += h;
        xm[i] -= h;
        const double fd = ( kernel.computeKernelFunction( xp.data() ) - kernel.computeKernelFunction( xm.data() ) ) /
                          ( 2 * h );
        throwExceptionOnFailure( std::abs( grad[i] - fd ) < 1e-7 * ( 1 + std::abs( fd ) ),
                                 Marmot::Utilities::MakeString()
                                   << name << ": gradient " << i << " in " << dim << "D" );
      }
    }

    // moving the kernel moves its support
    Eigen::VectorXd target = c;
    target[0] += 5.0;
    kernel.moveTo( target.data() );
    throwExceptionOnFailure( kernel.isInSupport( target.data() ) && !kernel.isInSupport( point( dim, 0.2 ).data() ),
                             name + ": moveTo" );
  }
}

void testKernelFunctions()
{
  checkKernel< Marmot::Discretizations::Meshfree::KernelFunctionBSpline2ndOrderBoxed >( "BSpline2ndOrderBoxed" );
  checkKernel< Marmot::Discretizations::Meshfree::KernelFunctionBSpline3rdOrderBoxed >( "BSpline3rdOrderBoxed" );
}

// near the end of the support, at a gap g to it: the value is the B-spline there to round-off, positive, and the
// point is in the support; the support is the open box, with the bounds of the bounding box
template < typename Kernel >
void checkKernelNearTheEndOfItsSupport( const std::string& name, const std::function< double( double ) >& w_atGap )
{
  double center = 0.0;
  Kernel kernel( &center, 1, 1.0 );

  for ( double g : { 1e-2, 1e-4, 1e-6, 1e-8 } ) {
    const double x   = 1 - g;
    const double gap = 1 - x; // exact, unlike g
    const double w   = kernel.computeKernelFunction( &x );
    throwExceptionOnFailure( std::abs( w - w_atGap( gap ) ) <= 1e-12 * w_atGap( gap ) && kernel.isInSupport( &x ),
                             Marmot::Utilities::MakeString() << name << ": value " << w << " at a gap of " << gap
                                                             << " to the end of the support, not " << w_atGap( gap ) );
  }

  double lower, upper;
  kernel.getBoundingBox( &lower, &upper );
  const double justInside = std::nextafter( upper, 0.0 );
  throwExceptionOnFailure( kernel.isInSupport( &justInside ) && !kernel.isInSupport( &upper ) &&
                             !kernel.isInSupport( &lower ),
                           name + ": the support is the open box" );
}

void testKernelFunctionsNearTheEndOfTheirSupport()
{
  checkKernelNearTheEndOfItsSupport<
    Marmot::Discretizations::Meshfree::KernelFunctionBSpline2ndOrderBoxed >( "BSpline2ndOrderBoxed", []( double gap ) {
    return 2 * gap * gap;
  } );
  checkKernelNearTheEndOfItsSupport<
    Marmot::Discretizations::Meshfree::KernelFunctionBSpline3rdOrderBoxed >( "BSpline3rdOrderBoxed", []( double gap ) {
    return 4.0 / 3.0 * gap * gap * gap;
  } );
}

// reproduction of the complete polynomial basis of the requested order by the values, and of its derivatives by
// the gradients; for the explicit (direct) derivatives, also consistency with the shape function values
template < typename Kernel, typename Approximation >
void checkApproximation( const std::string& name, int dim, int order, double supportRadius, bool directDerivatives )
{
  KernelGrid< Kernel > grid( dim, 6, supportRadius );
  const Approximation  approximation( dim, order );
  const int            nNodes = static_cast< int >( grid.pointers.size() );
  const auto           a      = exponents( order, dim );

  auto values = [&]( const Eigen::VectorXd& x ) {
    Eigen::VectorXd N( nNodes );
    approximation.computeShapeFunctions( x.data(), grid.pointers, N.data() );
    return N;
  };

  for ( double offset : { 2.1, 2.55, 3.0 } ) {
    const Eigen::VectorXd x = point( dim, offset );
    Eigen::VectorXd       N( nNodes );
    Eigen::MatrixXd       dN( dim, nNodes );
    approximation.computeShapeFunctionsAndGradients( x.data(), grid.pointers, N.data(), dN.data() );

    throwExceptionOnFailure( ( N - values( x ) ).norm() < 1e-12, name + ": values of both evaluations differ" );

    for ( const auto& alpha : a ) {
      double          reproduced         = 0;
      Eigen::VectorXd reproducedGradient = Eigen::VectorXd::Zero( dim );
      for ( int A = 0; A < nNodes; A++ ) {
        reproduced += N[A] * monomial( alpha, grid.centers[A] );
        reproducedGradient += dN.col( A ) * monomial( alpha, grid.centers[A] );
      }
      throwExceptionOnFailure( std::abs( reproduced - monomial( alpha, x ) ) < 1e-10,
                               Marmot::Utilities::MakeString()
                                 << name << ", order " << order << " in " << dim << "D: monomial not reproduced" );
      for ( int i = 0; i < dim; i++ )
        throwExceptionOnFailure( std::abs( reproducedGradient[i] - monomialDerivative( alpha, x, i ) ) < 1e-9,
                                 Marmot::Utilities::MakeString()
                                   << name << ", order " << order << " in " << dim
                                   << "D: derivative of a monomial not reproduced, " << reproducedGradient[i] << " vs "
                                   << monomialDerivative( alpha, x, i ) );
    }

    if ( directDerivatives )
      for ( int i = 0; i < dim; i++ ) {
        const double    h  = 1e-6;
        Eigen::VectorXd xp = x, xm = x;
        xp[i] += h;
        xm[i] -= h;
        const Eigen::VectorXd fd = ( values( xp ) - values( xm ) ) / ( 2 * h );
        throwExceptionOnFailure( ( dN.row( i ).transpose() - fd ).norm() < 1e-6 * ( 1 + fd.norm() ),
                                 Marmot::Utilities::MakeString()
                                   << name << ", order " << order << " in " << dim
                                   << "D: gradients are not the derivatives of the values" );
      }
  }
}

void testReproducingKernelApproximation()
{
  using K2 = Marmot::Discretizations::Meshfree::KernelFunctionBSpline2ndOrderBoxed;
  using K3 = Marmot::Discretizations::Meshfree::KernelFunctionBSpline3rdOrderBoxed;
  using RK = Marmot::Discretizations::Meshfree::ReproducingKernelApproximation;
  for ( int dim = 1; dim <= 3; dim++ )
    for ( int order = 1; order <= 2; order++ ) {
      const double r = order == 1 ? 1.6 : 2.4;
      checkApproximation< K2, RK >( "RK, 2nd order B-spline", dim, order, r, true );
      checkApproximation< K3, RK >( "RK, 3rd order B-spline", dim, order, r, true );
    }
}

void testImplicitGradientReproducingKernelApproximation()
{
  using K2  = Marmot::Discretizations::Meshfree::KernelFunctionBSpline2ndOrderBoxed;
  using K3  = Marmot::Discretizations::Meshfree::KernelFunctionBSpline3rdOrderBoxed;
  using IRK = Marmot::Discretizations::Meshfree::ReproducingKernelApproximationImplicit;
  // implicit gradients reproduce the derivatives of the basis, but are not the derivatives of the values
  for ( int dim = 1; dim <= 3; dim++ )
    for ( int order = 1; order <= 2; order++ ) {
      const double r = order == 1 ? 1.6 : 2.4;
      checkApproximation< K2, IRK >( "implicit RK, 2nd order B-spline", dim, order, r, false );
      checkApproximation< K3, IRK >( "implicit RK, 3rd order B-spline", dim, order, r, false );
    }
}

// the moment matrix assembly is protected: expose it for the test, with the kernel evaluation it takes its input from
struct MomentMatrixAccess : Marmot::Discretizations::Meshfree::ReproducingKernelApproximation {
  using ReproducingKernelApproximation::conditionOfMomentMatrix;
  using ReproducingKernelApproximation::ReproducingKernelApproximation;

  // the moment matrix at x, and its gradients if dM_dx is given
  void momentMatrix( const Eigen::VectorXd&                                                         x,
                     const std::vector< const Marmot::Discretizations::Meshfree::KernelFunction* >& kernels,
                     int                                                                            order,
                     MomentMatrix&                                                                  M,
                     MomentMatrixGradient*                                                          dM_dx ) const
  {
    std::vector< double > phi( kernels.size() ), dPhi_dx( _dim * kernels.size() );
    evaluateKernelFunctions( x.data(), kernels, phi.data(), dPhi_dx.data() );
    Eigen::MatrixXd H, dH_dx;
    evaluateBasisOfKernels( x.data(), kernels, phi.data(), order, H, &dH_dx );
    assembleMomentMatrix( H, &dH_dx, phi.data(), dPhi_dx.data(), M, dM_dx );
  }
};

void testMomentMatrixGradient()
{
  using RK = MomentMatrixAccess;
  for ( int dim = 1; dim <= 3; dim++ )
    for ( int order = 1; order <= 2; order++ ) {
      KernelGrid< Marmot::Discretizations::Meshfree::KernelFunctionBSpline3rdOrderBoxed > grid( dim, 6, 2.4 );
      const RK                                                                            rk( dim, order );
      const Eigen::VectorXd                                                               x = point( dim, 2.3 );
      RK::MomentMatrix                                                                    M, MWithoutGradients;
      RK::MomentMatrixGradient                                                            dM;
      rk.momentMatrix( x, grid.pointers, order, M, &dM );
      rk.momentMatrix( x, grid.pointers, order, MWithoutGradients, nullptr );
      throwExceptionOnFailure( ( M - MWithoutGradients ).norm() < 1e-14 * M.norm(),
                               "moment matrix with and without its gradients differs" );
      for ( int i = 0; i < dim; i++ ) {
        const double    h  = 1e-6;
        Eigen::VectorXd xp = x, xm = x;
        xp[i] += h;
        xm[i] -= h;
        RK::MomentMatrix Mp, Mm;
        rk.momentMatrix( xp, grid.pointers, order, Mp, nullptr );
        rk.momentMatrix( xm, grid.pointers, order, Mm, nullptr );
        const Eigen::MatrixXd fd = ( Mp - Mm ) / ( 2 * h );
        throwExceptionOnFailure( ( dM[i] - fd ).norm() < 1e-6 * ( 1 + fd.norm() ),
                                 Marmot::Utilities::MakeString()
                                   << "gradient " << i << " of the moment matrix of order " << order << " in " << dim
                                   << "D" );
      }
    }
}

void testCompletenessOrderIsReducedForFewNodes()
{
  // two kernels in 1D cannot carry a quadratic basis: the order drops to 1
  KernelGrid< Marmot::Discretizations::Meshfree::KernelFunctionBSpline2ndOrderBoxed > grid( 1, 2, 1.6 );
  const Marmot::Discretizations::Meshfree::ReproducingKernelApproximation             approximation( 1, 2 );
  const double                                                                        x = 0.4;
  double                                                                              N[2], dN[2];
  approximation.computeShapeFunctionsAndGradients( &x, grid.pointers, N, dN );
  throwExceptionOnFailure( checkIfEqual( N[0] + N[1], 1.0, 1e-14 ), "partition of unity with a reduced order" );
  throwExceptionOnFailure( std::abs( N[0] * 0 + N[1] * 1 - x ) < 1e-12,
                           "two nodes in 1D still reproduce a linear field" );
}

// the evaluation is of a fixed largest size: a basis beyond it, a dimension beyond 3 or a negative order is refused
void testUnsupportedBasisIsRefused()
{
  using RK = Marmot::Discretizations::Meshfree::ReproducingKernelApproximation;
  throwExceptionOnFailure( !throws( [] { RK( 3, 3 ); } ), "the cubic basis in 3D is supported" );
  for ( const auto& [dim, order] : { std::pair( 3, 4 ), std::pair( 4, 1 ), std::pair( 2, -1 ) } )
    throwExceptionOnFailure( throws( [dim = dim, order = order] { RK( dim, order ); } ),
                             Marmot::Utilities::MakeString()
                               << "dimension " << dim << " and order " << order << " must be refused" );
}

// a singular moment matrix must throw instead of silently losing the partition of unity: three collinear nodes in 2D
// pass the node count check of a linear basis, and a point outside all supports has no kernel at all
void testSingularMomentMatrixThrows()
{
  using K = Marmot::Discretizations::Meshfree::KernelFunctionBSpline2ndOrderBoxed;
  std::vector< Eigen::VectorXd >                                          centers = { Eigen::Vector2d( 0, 0 ),
                                                                                      Eigen::Vector2d( 1, 0 ),
                                                                                      Eigen::Vector2d( 2, 0 ) };
  std::vector< std::unique_ptr< K > >                                     kernels;
  std::vector< const Marmot::Discretizations::Meshfree::KernelFunction* > pointers;
  for ( auto& c : centers ) {
    kernels.emplace_back( std::make_unique< K >( c.data(), 2, 1.6 ) );
    pointers.push_back( kernels.back().get() );
  }
  const Marmot::Discretizations::Meshfree::ReproducingKernelApproximation         rk( 2, 1 );
  const Marmot::Discretizations::Meshfree::ReproducingKernelApproximationImplicit irk( 2, 1 );

  for ( const Eigen::Vector2d& x : { Eigen::Vector2d( 1.1, 0.2 ), Eigen::Vector2d( 10, 10 ) } ) {
    double N[3], dN[6];
    throwExceptionOnFailure( throws( [&]() { rk.computeShapeFunctions( x.data(), pointers, N ); } ) &&
                               throws( [&]() { rk.computeShapeFunctionsAndGradients( x.data(), pointers, N, dN ); } ) &&
                               throws( [&]() { irk.computeShapeFunctionsAndGradients( x.data(), pointers, N, dN ); } ),
                             Marmot::Utilities::MakeString()
                               << "a singular moment matrix at " << x.transpose() << " must throw" );
  }
}

// One layer of kernels on a lattice of spacing 1, support radius 1.6, every other centre lifted by a small jitter out
// of the plane z = 0 (a wall of particles), and a point at z = 0.8 above it (in the void next to the wall): the
// covering kernels lie nearly in one plane, on one side of the point. Reproducing the linear field z there needs shape
// functions of the size of the distance over the jitter: the moment matrix of the linear basis is nearly singular, and
// singular without a jitter.
struct OneSidedKernels {
  using K = Marmot::Discretizations::Meshfree::KernelFunctionBSpline3rdOrderBoxed;
  std::vector< Eigen::VectorXd >                                          centers;
  std::vector< std::unique_ptr< K > >                                     kernels;
  std::vector< const Marmot::Discretizations::Meshfree::KernelFunction* > pointers;
  Eigen::Vector3d                                                         point;

  explicit OneSidedKernels( double jitter, double length = 1.0 ) : point( length * Eigen::Vector3d( 2.1, 1.8, 0.8 ) )
  {
    centers.reserve( 25 ); // the kernels keep pointers to their centres
    for ( int j = 0; j < 5; j++ )
      for ( int i = 0; i < 5; i++ ) {
        centers.push_back( length * Eigen::Vector3d( i, j, ( i + j ) % 2 ? jitter : 0.0 ) );
        kernels.emplace_back( std::make_unique< K >( centers.back().data(), 3, length * 1.6 ) );
        pointers.push_back( kernels.back().get() );
      }
  }
};

// The optional limit on the condition of the moment matrix: at the one-sided point, the linear shape functions of the
// unlimited approximation are large; above the limit the point gets the Shepard functions (order 0): a partition of
// unity of values in [0, 1], with gradients of the size of the inverse support radius. The condition is that of the
// moment matrix scaled to a unit diagonal, the same in any unit of length.
void testConditionLimitOfTheMomentMatrix()
{
  using RK  = Marmot::Discretizations::Meshfree::ReproducingKernelApproximation;
  using IRK = Marmot::Discretizations::Meshfree::ReproducingKernelApproximationImplicit;
  const OneSidedKernels oneSided( 0.02 );
  const int             n = static_cast< int >( oneSided.pointers.size() );

  const MomentMatrixAccess access( 3, 1 );
  RK::MomentMatrix         M;
  access.momentMatrix( oneSided.point, oneSided.pointers, 1, M, nullptr );
  const double condition = access.conditionOfMomentMatrix( M );
  throwExceptionOnFailure( condition > 1e4,
                           Marmot::Utilities::MakeString()
                             << "the one-sided point must be nearly singular, condition " << condition );

  const OneSidedKernels inMillimetres( 0.02, 1000.0 );
  RK::MomentMatrix      MInMillimetres;
  access.momentMatrix( inMillimetres.point, inMillimetres.pointers, 1, MInMillimetres, nullptr );
  throwExceptionOnFailure( checkIfEqual( access.conditionOfMomentMatrix( MInMillimetres ),
                                         condition,
                                         1e-6 * condition ),
                           "the condition of the scaled moment matrix depends on the unit of length" );

  Eigen::VectorXd N( n ), NLimited( n );
  Eigen::MatrixXd dN( 3, n ), dNLimited( 3, n );
  RK( 3, 1 ).computeShapeFunctionsAndGradients( oneSided.point.data(), oneSided.pointers, N.data(), dN.data() );
  RK( 3, 1, 1e4 )
    .computeShapeFunctionsAndGradients( oneSided.point.data(), oneSided.pointers, NLimited.data(), dNLimited.data() );
  throwExceptionOnFailure( N.cwiseAbs().maxCoeff() > 10.0,
                           Marmot::Utilities::MakeString()
                             << "without a limit, the one-sided point must have large shape functions, max |N| "
                             << N.cwiseAbs().maxCoeff() );

  double sumOfShepardKernels = 0;
  for ( int A = 0; A < n; A++ )
    sumOfShepardKernels += oneSided.pointers[A]->computeKernelFunction( oneSided.point.data() );
  for ( int A = 0; A < n; A++ ) {
    const double phi_A = oneSided.pointers[A]->computeKernelFunction( oneSided.point.data() );
    throwExceptionOnFailure( std::abs( NLimited( A ) - phi_A / sumOfShepardKernels ) < 1e-14,
                             "above the limit, the shape functions are the Shepard functions" );
  }
  throwExceptionOnFailure( checkIfEqual( NLimited.sum(), 1.0, 1e-14 ) && NLimited.minCoeff() >= 0.0 &&
                             dNLimited.cwiseAbs().maxCoeff() * 1.6 < 10.0 && dNLimited.rowwise().sum().norm() < 1e-12,
                           Marmot::Utilities::MakeString()
                             << "above the limit: a partition of unity in [0, 1] with bounded gradients, max |dN| "
                             << dNLimited.cwiseAbs().maxCoeff() );
  for ( int i = 0; i < 3; i++ ) {
    const double    h  = 1e-6;
    Eigen::Vector3d xp = oneSided.point, xm = oneSided.point;
    xp[i] += h;
    xm[i] -= h;
    Eigen::VectorXd Np( n ), Nm( n );
    RK( 3, 1, 1e4 ).computeShapeFunctions( xp.data(), oneSided.pointers, Np.data() );
    RK( 3, 1, 1e4 ).computeShapeFunctions( xm.data(), oneSided.pointers, Nm.data() );
    throwExceptionOnFailure( ( dNLimited.row( i ).transpose() - ( Np - Nm ) / ( 2 * h ) ).norm() < 1e-6,
                             "above the limit, the gradients are those of the Shepard functions" );
  }
  // the implicit approximation chooses the order as the explicit one, and at the order 0 its gradients are the
  // Shepard gradients as well (its implicit gradients of order 0 would vanish identically)
  Eigen::VectorXd NImplicit( n );
  Eigen::MatrixXd dNImplicit( 3, n );
  IRK( 3, 1, 1e4 )
    .computeShapeFunctionsAndGradients( oneSided.point.data(), oneSided.pointers, NImplicit.data(), dNImplicit.data() );
  throwExceptionOnFailure( ( NImplicit - NLimited ).norm() < 1e-14,
                           "the implicit approximation chooses the order as the explicit one" );
  throwExceptionOnFailure( dNLimited.cwiseAbs().maxCoeff() > 0.1 && ( dNImplicit - dNLimited ).norm() < 1e-12,
                           Marmot::Utilities::MakeString()
                             << "above the limit, the implicit gradients must be the Shepard gradients, max |dN| "
                             << dNImplicit.cwiseAbs().maxCoeff() << ", difference "
                             << ( dNImplicit - dNLimited ).norm() );

  // a healthy point is evaluated bit for bit as without a limit, by both approximations
  KernelGrid< Marmot::Discretizations::Meshfree::KernelFunctionBSpline3rdOrderBoxed > grid( 3, 6, 1.6 );
  const int             nGrid = static_cast< int >( grid.pointers.size() );
  const Eigen::VectorXd x     = point( 3, 2.55 );
  for ( bool implicit : { false, true } ) {
    std::unique_ptr< RK > unlimited = implicit ? std::make_unique< IRK >( 3, 1 ) : std::make_unique< RK >( 3, 1 );
    std::unique_ptr< RK > limited   = implicit ? std::make_unique< IRK >( 3, 1, 1e4 )
                                               : std::make_unique< RK >( 3, 1, 1e4 );
    Eigen::VectorXd       NGrid( nGrid ), NGridLimited( nGrid );
    Eigen::MatrixXd       dNGrid( 3, nGrid ), dNGridLimited( 3, nGrid );
    unlimited->computeShapeFunctionsAndGradients( x.data(), grid.pointers, NGrid.data(), dNGrid.data() );
    limited->computeShapeFunctionsAndGradients( x.data(), grid.pointers, NGridLimited.data(), dNGridLimited.data() );
    throwExceptionOnFailure( NGrid == NGridLimited && dNGrid == dNGridLimited,
                             "a healthy point is not evaluated bit for bit as without a limit" );
  }

  // a singular moment matrix of the linear basis (all covering kernels in one plane) gets the order 0 with a limit
  const OneSidedKernels coplanar( 0.0 );
  throwExceptionOnFailure( throws( [&] {
                             RK( 3, 1 ).computeShapeFunctions( coplanar.point.data(), coplanar.pointers, N.data() );
                           } ) &&
                             !throws( [&] {
                               RK( 3, 1, 1e4 )
                                 .computeShapeFunctions( coplanar.point.data(), coplanar.pointers, N.data() );
                             } ) &&
                             checkIfEqual( N.sum(), 1.0, 1e-14 ),
                           "a singular moment matrix of the linear basis must throw without a limit and get the "
                           "Shepard functions with one" );

  // a point in the plane of the coplanar kernels: the monomial normal to the plane vanishes at every kernel, so its
  // diagonal entry of the moment matrix is zero, the condition infinite, and with a limit the point gets the Shepard
  // functions
  const Eigen::Vector3d            inThePlane( 2.1, 1.8, 0.0 );
  MomentMatrixAccess::MomentMatrix MInThePlane;
  access.momentMatrix( inThePlane, coplanar.pointers, 1, MInThePlane, nullptr );
  throwExceptionOnFailure( MInThePlane( 3, 3 ) == 0.0 &&
                             std::isinf( MomentMatrixAccess::conditionOfMomentMatrix( MInThePlane ) ),
                           "in the plane of the kernels, the moment matrix must have a zero diagonal entry and an "
                           "infinite condition" );
  throwExceptionOnFailure( throws( [&] {
                             RK( 3, 1 ).computeShapeFunctions( inThePlane.data(), coplanar.pointers, N.data() );
                           } ),
                           "in the plane of the kernels, the linear basis must throw without a limit" );
  RK( 3, 1, 1e4 ).computeShapeFunctions( inThePlane.data(), coplanar.pointers, N.data() );
  double sumOfKernelsInThePlane = 0;
  for ( int A = 0; A < n; A++ )
    sumOfKernelsInThePlane += coplanar.pointers[A]->computeKernelFunction( inThePlane.data() );
  for ( int A = 0; A < n; A++ )
    throwExceptionOnFailure( std::abs( N( A ) - coplanar.pointers[A]->computeKernelFunction( inThePlane.data() ) /
                                                  sumOfKernelsInThePlane ) < 1e-14,
                             "in the plane of the kernels, the shape functions must be the Shepard functions" );
  throwExceptionOnFailure( checkIfEqual( N.sum(), 1.0, 1e-14 ), "in the plane: a partition of unity" );

  // an exactly singular matrix is infinitely ill-conditioned, also when its factorization ends on a zero pivot
  for ( const Eigen::Matrix2d& singular :
        { Eigen::Matrix2d{ { 1.0, 1.0 }, { 1.0, 1.0 } }, Eigen::Matrix2d{ { 4.0, 2.0 }, { 2.0, 1.0 } } } )
    throwExceptionOnFailure( std::isinf( MomentMatrixAccess::conditionOfMomentMatrix( singular ) ),
                             Marmot::Utilities::MakeString()
                               << "a singular matrix must have an infinite condition, not "
                               << MomentMatrixAccess::conditionOfMomentMatrix( singular ) );

  for ( double limit : { 0.5, -1.0, std::numeric_limits< double >::quiet_NaN() } )
    throwExceptionOnFailure( throws( [limit] { RK( 3, 1, limit ); } ) && throws( [limit] { IRK( 3, 1, limit ); } ),
                             Marmot::Utilities::MakeString() << "the condition limit " << limit << " must be refused" );

  // a point that no kernel covers (beyond the supports of the 5 x 5 kernels, nearest to the kernel at (4, 4, 0)):
  // without a limit it throws; with one, both approximations give the nearest kernel alone, N = 1 there, zero
  // gradients
  const Eigen::Vector3d outside( 6.0, 5.5, 0.3 );
  int                   nearest = -1;
  for ( int A = 0; A < n; A++ )
    if ( ( oneSided.centers[A] - Eigen::Vector3d( 4.0, 4.0, oneSided.centers[A][2] ) ).norm() == 0.0 )
      nearest = A;
  throwExceptionOnFailure( nearest >= 0, "the kernel at (4, 4) must exist" );
  for ( int A = 0; A < n; A++ )
    throwExceptionOnFailure( oneSided.pointers[A]->computeKernelFunction( outside.data() ) == 0.0,
                             "the outside point must be covered by no kernel" );
  throwExceptionOnFailure( throws( [&] {
                             RK( 3, 1 ).computeShapeFunctions( outside.data(), oneSided.pointers, N.data() );
                           } ) &&
                             throws( [&] {
                               IRK( 3, 1 ).computeShapeFunctionsAndGradients( outside.data(),
                                                                              oneSided.pointers,
                                                                              N.data(),
                                                                              dN.data() );
                             } ),
                           "an uncovered point must throw without a limit" );
  for ( bool implicit : { false, true } ) {
    std::unique_ptr< RK > limited   = implicit ? std::make_unique< IRK >( 3, 1, 1e4 )
                                               : std::make_unique< RK >( 3, 1, 1e4 );
    Eigen::VectorXd       NOutside  = Eigen::VectorXd::Constant( n, 7.0 );
    Eigen::MatrixXd       dNOutside = Eigen::MatrixXd::Constant( 3, n, 7.0 );
    limited->computeShapeFunctionsAndGradients( outside.data(), oneSided.pointers, NOutside.data(), dNOutside.data() );
    Eigen::VectorXd expected = Eigen::VectorXd::Zero( n );
    expected( nearest )      = 1.0;
    throwExceptionOnFailure( NOutside == expected && dNOutside.isZero( 0.0 ),
                             "with a limit, an uncovered point takes the nearest kernel alone, with zero gradients" );
    NOutside.setConstant( 7.0 );
    limited->computeShapeFunctions( outside.data(), oneSided.pointers, NOutside.data() );
    throwExceptionOnFailure( NOutside == expected, "the values alone must be the same" );
  }
}

// A point that no kernel covers, with a limit on the condition of the moment matrix: it takes the kernel nearest to it
// in units of the kernels' supports alone (ReproducingKernelApproximation::evaluateAtAnUncoveredPoint()). Stepped
// across the edge of the support of its last covering kernel, it keeps that kernel, where the nearest centre would not:
// with unequal support radii (1D) and through a corner (2D). Ties go to the smaller distance to the centre, then to the
// first candidate; a point with a coordinate that is not finite is refused.
void testUncoveredPoint()
{
  using K   = Marmot::Discretizations::Meshfree::KernelFunctionBSpline2ndOrderBoxed;
  using RK  = Marmot::Discretizations::Meshfree::ReproducingKernelApproximation;
  using IRK = Marmot::Discretizations::Meshfree::ReproducingKernelApproximationImplicit;

  struct Kernels {
    std::vector< Eigen::VectorXd >                                          centers;
    std::vector< std::unique_ptr< K > >                                     kernels;
    std::vector< const Marmot::Discretizations::Meshfree::KernelFunction* > pointers;
    Kernels( const std::vector< std::pair< Eigen::VectorXd, double > >& centersAndRadii )
    {
      centers.reserve( centersAndRadii.size() ); // the kernels keep pointers to their centres
      for ( const auto& [center, radius] : centersAndRadii ) {
        centers.push_back( center );
        kernels.emplace_back(
          std::make_unique< K >( centers.back().data(), static_cast< int >( center.size() ), radius ) );
        pointers.push_back( kernels.back().get() );
      }
    }
  };

  // the shape functions of the point with each approximation (values alone, and with explicit and implicit gradients),
  // all with a limit; each must be the kernel `expected` alone, and the gradients of an uncovered point must be zero
  const auto checkTakesKernelAlone =
    [&]( const Kernels& kernels, const Eigen::VectorXd& x, int expected, bool uncovered, const std::string& what ) {
      const int       dim = static_cast< int >( x.size() ), nC = static_cast< int >( kernels.pointers.size() );
      Eigen::VectorXd expectedN = Eigen::VectorXd::Zero( nC );
      expectedN( expected )     = 1.0;
      for ( bool implicit : { false, true } ) {
        std::unique_ptr< RK > rk = implicit ? std::make_unique< IRK >( dim, 1, 1e4 )
                                            : std::make_unique< RK >( dim, 1, 1e4 );
        Eigen::VectorXd       N  = Eigen::VectorXd::Constant( nC, 7.0 );
        Eigen::MatrixXd       dN = Eigen::MatrixXd::Constant( dim, nC, 7.0 );
        rk->computeShapeFunctionsAndGradients( x.data(), kernels.pointers, N.data(), dN.data() );
        throwExceptionOnFailure( ( N - expectedN ).cwiseAbs().maxCoeff() < 1e-14 && ( !uncovered || dN.isZero( 0.0 ) ),
                                 Marmot::Utilities::MakeString()
                                   << what << ": at " << x.transpose() << " the shape functions are " << N.transpose()
                                   << ", not those of kernel " << expected << " alone" );
        N.setConstant( 7.0 );
        rk->computeShapeFunctions( x.data(), kernels.pointers, N.data() );
        throwExceptionOnFailure( ( N - expectedN ).cwiseAbs().maxCoeff() < 1e-14,
                                 what + ": the values alone must be the same" );
      }
    };

  // 1D, unequal radii: A at -2 (radius 3.5) covers up to 1.5, C at 0 (radius 1) up to 1. Beyond 1.5 the point is
  // nearer to the centre of C, but in units of the supports it is nearer to A (3.51 / 3.5 against 1.51 / 1)
  {
    const Kernels kernels(
      { { Eigen::VectorXd::Constant( 1, -2.0 ), 3.5 }, { Eigen::VectorXd::Constant( 1, 0.0 ), 1.0 } } );
    checkTakesKernelAlone( kernels, Eigen::VectorXd::Constant( 1, 1.49 ), 0, false, "1D, just inside" );
    checkTakesKernelAlone( kernels, Eigen::VectorXd::Constant( 1, 1.51 ), 0, true, "1D, just outside" );
  }

  // 2D, a corner exit, equal radii 1.6: A at (0, 0) alone covers (1.59, 1.59); just beyond its corner, at
  // (1.61, 1.61), the centre of C at (1.6, -0.2) is nearer, but the point is nearer to A in units of the supports
  {
    const Kernels kernels( { { Eigen::Vector2d( 0.0, 0.0 ), 1.6 }, { Eigen::Vector2d( 1.6, -0.2 ), 1.6 } } );
    checkTakesKernelAlone( kernels, Eigen::Vector2d( 1.59, 1.59 ), 0, false, "2D corner, just inside" );
    checkTakesKernelAlone( kernels, Eigen::Vector2d( 1.61, 1.61 ), 0, true, "2D corner, just outside" );
  }

  // ties: equally far in units of the supports (2 / 1 = 1 / 0.5), the smaller distance to the centre wins, in either
  // order of the candidates; equally far in both, the first candidate
  {
    const Eigen::VectorXd origin = Eigen::VectorXd::Zero( 1 );
    const Kernels         farFirst(
      { { Eigen::VectorXd::Constant( 1, -2.0 ), 1.0 }, { Eigen::VectorXd::Constant( 1, 1.0 ), 0.5 } } );
    const Kernels nearFirst(
      { { Eigen::VectorXd::Constant( 1, 1.0 ), 0.5 }, { Eigen::VectorXd::Constant( 1, -2.0 ), 1.0 } } );
    checkTakesKernelAlone( farFirst, origin, 1, true, "a tie in units of the supports, the nearer centre second" );
    checkTakesKernelAlone( nearFirst, origin, 0, true, "a tie in units of the supports, the nearer centre first" );
    const Kernels symmetric(
      { { Eigen::VectorXd::Constant( 1, 1.0 ), 0.5 }, { Eigen::VectorXd::Constant( 1, -1.0 ), 0.5 } } );
    checkTakesKernelAlone( symmetric, origin, 0, true, "a tie in both, the first candidate" );
  }

  // a point with a coordinate that is not finite (a diverged one) is refused, with a limit and without
  {
    const Kernels         kernels( { { Eigen::Vector2d( 0.0, 0.0 ), 1.6 }, { Eigen::Vector2d( 1.0, 0.0 ), 1.6 } } );
    const Eigen::Vector2d notFinite( std::numeric_limits< double >::quiet_NaN(), 0.5 );
    double                N[2], dN[4];
    for ( double limit : { 1e4, std::numeric_limits< double >::infinity() } )
      throwExceptionOnFailure( throws( [&] {
                                 RK( 2, 1, limit ).computeShapeFunctions( notFinite.data(), kernels.pointers, N );
                               } ) &&
                                 throws( [&] {
                                   IRK( 2, 1, limit )
                                     .computeShapeFunctionsAndGradients( notFinite.data(), kernels.pointers, N, dN );
                                 } ),
                               Marmot::Utilities::MakeString()
                                 << "a point that is not finite must be refused (limit " << limit << ")" );
  }
}

// The condition of the scaled moment matrix of the linear basis on a regular lattice of kernels (spacing 1): inside,
// and at a face, an edge and a corner of a body of particles whose kernels sit at the particle centres, half a spacing
// beyond the outermost centres. These are the bounds the documentation quotes for the choice of the limit.
void testConditionOfTheMomentMatrixOnALattice()
{
  using K = Marmot::Discretizations::Meshfree::KernelFunctionBSpline3rdOrderBoxed;
  const MomentMatrixAccess access( 3, 1 );
  for ( const auto& [supportRadius, bound] : { std::pair( 1.6, 1e4 ), std::pair( 2.4, 1e2 ) } ) {
    KernelGrid< K > grid( 3, 6, supportRadius );
    for ( const Eigen::Vector3d& x : { Eigen::Vector3d( 2.55, 2.45, 2.6 ),
                                       Eigen::Vector3d( -0.5, 2.45, 2.6 ),
                                       Eigen::Vector3d( -0.5, -0.5, 2.6 ),
                                       Eigen::Vector3d( -0.5, -0.5, -0.5 ) } ) {
      MomentMatrixAccess::MomentMatrix M;
      access.momentMatrix( x, grid.pointers, 1, M, nullptr );
      const double condition = MomentMatrixAccess::conditionOfMomentMatrix( M );
      throwExceptionOnFailure( condition < bound,
                               Marmot::Utilities::MakeString()
                                 << "support radius " << supportRadius << ", point " << x.transpose()
                                 << ": the condition " << condition << " exceeds " << bound );
    }
  }
}

// With a limit, the order of a point is lowered one order at a time: near the corner of a body, the quadratic basis
// exceeds the limit where the linear one does not, and the point keeps the linear completeness; a point where the
// quadratic basis is below the limit keeps it.
void testOrderIsLoweredOneAtATime()
{
  using K  = Marmot::Discretizations::Meshfree::KernelFunctionBSpline3rdOrderBoxed;
  using RK = Marmot::Discretizations::Meshfree::ReproducingKernelApproximation;
  KernelGrid< K >          grid( 3, 6, 2.4 );
  const int                n = static_cast< int >( grid.pointers.size() );
  const MomentMatrixAccess access( 3, 2 );
  const double             limit = 1e3;

  const Eigen::Vector3d            nearTheCorner( -0.25, -0.25, -0.25 );
  MomentMatrixAccess::MomentMatrix M1, M2;
  access.momentMatrix( nearTheCorner, grid.pointers, 1, M1, nullptr );
  access.momentMatrix( nearTheCorner, grid.pointers, 2, M2, nullptr );
  throwExceptionOnFailure( MomentMatrixAccess::conditionOfMomentMatrix( M2 ) > limit &&
                             MomentMatrixAccess::conditionOfMomentMatrix( M1 ) < limit,
                           "near the corner, the quadratic basis must exceed the limit and the linear one not" );

  Eigen::VectorXd N( n ), NLinear( n );
  Eigen::MatrixXd dN( 3, n ), dNLinear( 3, n );
  RK( 3, 2, limit ).computeShapeFunctionsAndGradients( nearTheCorner.data(), grid.pointers, N.data(), dN.data() );
  RK( 3, 1 ).computeShapeFunctionsAndGradients( nearTheCorner.data(), grid.pointers, NLinear.data(), dNLinear.data() );
  Eigen::Vector3d reproduced = Eigen::Vector3d::Zero();
  for ( int A = 0; A < n; A++ )
    reproduced += N( A ) * grid.centers[A];
  throwExceptionOnFailure( ( N - NLinear ).norm() < 1e-14 && ( dN - dNLinear ).norm() < 1e-12 &&
                             ( reproduced - nearTheCorner ).norm() < 1e-12,
                           "above the limit of the quadratic basis, the point must get the linear one" );

  const Eigen::Vector3d atTheFace( 0.0, 2.45, 2.6 );
  Eigen::VectorXd       NQuadratic( n );
  RK( 3, 2, limit ).computeShapeFunctions( atTheFace.data(), grid.pointers, N.data() );
  RK( 3, 2 ).computeShapeFunctions( atTheFace.data(), grid.pointers, NQuadratic.data() );
  throwExceptionOnFailure( N == NQuadratic, "below the limit, the point must keep the quadratic basis" );
}

// the inverse isoparametric map and the point location test of a distorted cell (Newton's method), and of a box cell
template < int nDim, int nNodes >
void checkLagrangianCellInverseMap( const std::vector< double >& nodes, bool box )
{
  using Geometry = Marmot::Discretizations::Cells::LagrangianCellGeometry< nDim, nNodes >;
  using Xi       = typename Geometry::XiSized;
  const Geometry geometry( nodes.data() );
  const auto     X = Eigen::Map< const Eigen::Matrix< double, nDim, nNodes > >( nodes.data() );

  for ( const double a : { -0.9, -0.3, 0.0, 0.45, 0.8 } ) {
    Xi xi;
    for ( int i = 0; i < nDim; i++ )
      xi( i ) = a + 0.07 * i;
    const Xi x = X * geometry.N( xi ).transpose();
    throwExceptionOnFailure( ( geometry.findReferenceCoordinate( x ) - xi ).norm() < 1e-10,
                             Marmot::Utilities::MakeString() << nDim << "D cell: inverse map of " << xi.transpose() );
    throwExceptionOnFailure( geometry.isCoordinateInCell( x.data() ),
                             Marmot::Utilities::MakeString()
                               << nDim << "D cell: a point at " << xi.transpose() << " is in the cell" );
  }

  // a point of the bounding box outside a distorted cell: xi_0 = 1.2 (inside its bounding box for these cells)
  Xi xi      = Xi::Zero();
  xi( 0 )    = 1.2;
  const Xi x = X * geometry.N( xi ).transpose();
  double   lo[nDim], hi[nDim];
  geometry.getBoundingBox( lo, hi );
  bool inBox = true;
  for ( int i = 0; i < nDim; i++ )
    inBox = inBox && x( i ) >= lo[i] && x( i ) < hi[i];
  if ( !box && inBox )
    throwExceptionOnFailure( !geometry.isCoordinateInCell( x.data() ),
                             Marmot::Utilities::MakeString()
                               << nDim << "D cell: a point outside the distorted cell is not in it" );
}

void testLagrangianCellInverseMap()
{
  checkLagrangianCellInverseMap< 2, 4 >( { 0, 0, 2, 0, 2, 1, 0, 1 }, true );
  checkLagrangianCellInverseMap< 2, 4 >( { 0, 0, 2, 0.3, 2.6, 1.4, -0.2, 1 }, false );
  checkLagrangianCellInverseMap< 3, 8 >( { 0, 0, 0, 2, 0, 0, 2, 1, 0, 0, 1, 0, 0, 0, 1, 2, 0, 1, 2, 1, 1, 0, 1, 1 },
                                         true );
  checkLagrangianCellInverseMap< 3, 8 >( { 0, 0, 0, 2,   0.2, 0,   2.4, 1.3, 0.1, -0.1, 1, 0,
                                           0, 0, 1, 2.2, 0,   1.2, 2.5, 1.2, 1.3, 0,    1, 1.1 },
                                         false );
}

// the subdomains of a particle domain are deformed about the centroid of the parent, so that they tile the
// deformed parent (about their own centroids, they would overlap or leave gaps for any F != I)
void testSubdomainsTileTheDeformedDomain()
{
  using Domain               = ParticleDomain< 2, 4 >;
  const double    vertices[] = { -1, -1, 1, -1, 1, 1, -1, 1 };
  Domain          main( vertices, 8, Domain::DeformationGradient );
  auto            subdomains = main.uniformSubdivided();
  Eigen::Matrix2d F;
  F << 2, 0.3, 0.1, 1;
  const Eigen::Vector2d u( 0.4, -0.2 );

  main.acceptStateAndPosition( F, u );
  double volume = 0;
  for ( auto& sd : subdomains ) {
    const Eigen::Matrix< double, 2, 4 > X = sd.getGeometryDeformedVertexCoordinates(); // undeformed, not accepted
    sd.acceptStateAndPosition( F, u );
    const Eigen::Matrix< double, 2, 4 > x = sd.getGeometryDeformedVertexCoordinates();
    throwExceptionOnFailure( ( x - ( ( F * X ).colwise() + u ) ).norm() < 1e-13,
                             "a subdomain follows the homogeneous map of the parent about the parent centroid" );
    volume += Domain::getVolumeFromVertices( x );
  }
  throwExceptionOnFailure( checkIfEqual( volume,
                                         Domain::getVolumeFromVertices( main.getGeometryDeformedVertexCoordinates() ),
                                         1e-12 ),
                           "the deformed subdomains tile the deformed domain" );
}

// the factories: a Lagrangian and a B-spline cell may share a name (the B-spline registration checked the wrong map
// for duplicates), names are case-insensitive, and an unknown name is reported by name
void testFactories()
{

  const std::string name = "Test/FactoryCell";
  throwExceptionOnFailure( Marmot::Registry::CellFactory::registerCell( name,
                                                                        []( int, const double*, int )
                                                                          -> Marmot::Discretizations::Cells::Cell* {
                                                                          return nullptr;
                                                                        } ),
                           "Lagrangian cell registration" );
  throwExceptionOnFailure( Marmot::Registry::CellFactory::
                             registerBSplineCell( name,
                                                  []( int, const double*, int, const double*, int )
                                                    -> Marmot::Discretizations::Cells::Cell* { return nullptr; } ),
                           "a B-spline cell may have the name of a Lagrangian cell" );
  throwExceptionOnFailure( Marmot::Registry::CellFactory::createCell( "TEST/FACTORYCELL", 1, nullptr, 0 ) == nullptr &&
                             Marmot::Registry::CellFactory::createBSplineCell( "test/factorycell",
                                                                               1,
                                                                               nullptr,
                                                                               0,
                                                                               nullptr,
                                                                               0 ) == nullptr,
                           "cells are created by their case-insensitive name" );

  const std::string unknown  = "No/Such/CellElement";
  bool              reported = false;
  try {
    Marmot::Registry::CellElementFactory::createCellElement( unknown, 42, nullptr, 0, "gauss", 1 );
  }
  catch ( const std::invalid_argument& e ) {
    reported = std::string( e.what() ).find( unknown ) != std::string::npos;
  }
  throwExceptionOnFailure( reported, "an unknown cell element is reported by its name" );

  bool threw = false;
  try {
    Marmot::Registry::MaterialPointFactory::createMaterialPoint( "No/Such/MaterialPoint", 1, nullptr, 0, 1.0 );
  }
  catch ( const std::invalid_argument& ) {
    threw = true;
  }
  throwExceptionOnFailure( threw, "an unknown material point must throw" );
}

namespace {
  using Tensor22   = Fastor::Tensor< double, 2, 2 >;
  using Tensor222  = Fastor::Tensor< double, 2, 2, 2 >;
  using Tensor2222 = Fastor::Tensor< double, 2, 2, 2, 2 >;

  Tensor22 identity()
  {
    Tensor22 I;
    I.eye();
    return I;
  }

  // the linear elastic tangent, with a stiffness of the pair (0, 0)
  Tensor2222 elasticTangent( double c0000 )
  {
    using namespace Marmot::Math::Tensors::FastorIndices;
    using Fastor::einsum;

    const double   lambda = 3.0, mu = 2.0;
    const Tensor22 I = identity();
    Tensor2222     C = lambda * einsum< ij, kl >( I, I ) +
                   mu * ( einsum< ik, jl, to_ijkl >( I, I ) + einsum< il, jk, to_ijkl >( I, I ) );
    C( 0, 0, 0, 0 ) = c0000;
    return C;
  }

  template < typename T >
  double distance( const T& a, const T& b )
  {
    double largest = 0.0;
    for ( Fastor::FASTOR_INDEX i = 0; i < a.size(); i++ )
      largest = std::max( largest, std::abs( a.data()[i] - b.data()[i] ) );
    return largest;
  }

  // The stress gradient of an increment with the material tangent, the deformation gradient dx_dY and the second
  // gradient H, from the stress gradient g_n; without stress and
  // damage.
  template < typename StressGradient, int nNonlocal = 0 >
  NSNI::StressGradientOfIncrement< 2, nNonlocal > evaluate( const StressGradient& method,
                                                            double*               state,
                                                            const Tensor2222&     tangent,
                                                            const Tensor22&       dx_dY,
                                                            const Tensor222&      H,
                                                            const Tensor222&      g_n,
                                                            double                dT )
  {
    const Tensor22 dY_dx = Fastor::inverse( dx_dY ), tau( 0.0 );
    return method.evaluateIncrement( state,
                                     { .tau          = tau,
                                       .dTau_dDeltaF = tangent,
                                       .dx_dY        = dx_dY,
                                       .dY_dx        = dY_dx,
                                       .H            = H,
                                       .g_n          = g_n,
                                       .dT           = dT } );
  }

  // the work of a stabilization, as the particle sums it up, for the second gradient H, applied with the first tangent
  // of the material and removed with the second one, at small strains
  template < typename StressGradient >
  double workOfACycle( const StressGradient&              method,
                       double*                            state,
                       const std::array< Tensor2222, 2 >& tangents,
                       const Tensor222&                   H )
  {
    double    work = 0.0;
    Tensor222 g( 0.0 ), increment = H;
    for ( const Tensor2222& tangent : tangents ) {
      const Tensor222 g_np = evaluate( method, state, tangent, identity(), increment, g, 0.5 ).g;
      work += NSNI::workOfStabilization< 2 >( Tensor222( 0.5 * ( g + g_np ) ), increment, identity(), identity() );
      g         = g_np;
      increment = -H;
    }
    return work;
  }
} // namespace

void testPositivePartOfTheTangentOfNSNI()
{
  // a stable tangent is its own positive part, a softening one is not
  const Tensor2222 stable = elasticTangent( 7.0 ), softening = elasticTangent( -7.0 );
  throwExceptionOnFailure( distance( NSNI::positivePartOfCurrentTangent< 2 >( stable, identity() ), stable ) < 1e-14,
                           "the positive part of a stable tangent is the tangent" );
  const Tensor2222 positive = NSNI::positivePartOfCurrentTangent< 2 >( softening, identity() );
  throwExceptionOnFailure( distance( NSNI::positivePartOfCurrentTangent< 2 >( positive, identity() ), positive ) <
                               1e-14 &&
                             distance( positive, softening ) > 1.0,
                           "the positive part of a softening tangent is a projection" );

  // the power of the damping with it is not negative, that with the tangent itself is
  Tensor22 G( 0.0 );
  G( 0, 0 )   = 1.0;
  auto energy = [&]( const Tensor2222& C ) {
    using namespace Marmot::Math::Tensors::FastorIndices;
    const Tensor22 C_x_G = Fastor::einsum< ijkl, kl, to_ji >( C, G );
    return Fastor::einsum< ji, ji >( G, C_x_G ).toscalar();
  };
  throwExceptionOnFailure( energy( softening ) < 0.0 && energy( positive ) >= 0.0, "the positive part dissipates" );

  // in the current configuration: d tau / d F' = d tau / d F . Delta F^T, for Delta F = diag( 2, 1 )
  Tensor22 stretch = identity();
  stretch( 0, 0 )  = 2.0;
  Tensor2222 C( 0.0 );
  C( 0, 0, 0, 0 ) = 5.0;
  throwExceptionOnFailure( checkIfEqual( NSNI::positivePartOfCurrentTangent< 2 >( C, stretch )( 0, 0, 0, 0 ),
                                         10.,
                                         1e-13 ),
                           "the positive part is taken in the current configuration" );
}

void testStoredStressGradientOfNSNI()
{
  using StoredStressGradient = NSNI::SummedStressGradientOfDeformation< 2 >;
  const StoredStressGradient                             nsni;
  std::array< double, StoredStressGradient::nStateVars > state{};
  const Tensor2222                                       C = elasticTangent( 7.0 );

  Tensor222 g;
  for ( int a = 0; a < 8; a++ )
    g.data()[a] = 1.0 + a;
  auto after = [&]( const Tensor22& dx_dY ) {
    return evaluate( nsni, state.data(), C, dx_dY, Tensor222( 0.0 ), g, 0.5 );
  };
  throwExceptionOnFailure( distance( after( identity() ).modulus, C ) == 0.0, "the modulus is the tangent" );
  throwExceptionOnFailure( distance( after( identity() ).g, g ) < 1e-14, "the stress gradient is stored" );

  // a rotation by 90 degrees and a stretch: e1 -> e2, e2 -> -e1; the stretch does not count
  Tensor22 F( 0.0 );
  F( 1, 0 )               = 1.5;
  F( 0, 1 )               = -0.8;
  const Tensor222 rotated = after( F ).g;
  for ( int K = 0; K < 2; K++ )
    throwExceptionOnFailure( checkIfEqual( rotated( 1, 1, K ), g( 0, 0, K ), 1e-13 ) &&
                               checkIfEqual( rotated( 0, 0, K ), g( 1, 1, K ), 1e-13 ) &&
                               checkIfEqual( rotated( 0, 1, K ), -g( 1, 0, K ), 1e-13 ),
                             "the stored stress gradient rotates with the particle" );
}

namespace {

  // A material with the damage omega( N ) = 1 - exp( -N ) for a growing nonlocal field N, and a linear elastic
  // effective stress, at one state of a particle: the deformation is described by the strain-like tensor E, the
  // gradients in the particle by the second gradient H and the gradient of N.
  struct StateOfDamagedParticle {
    Tensor22                    E;
    Tensor222                   H;
    double                      N;
    Fastor::Tensor< double, 2 > dN_dY;

    double integrity() const { return std::exp( -N ); }

    Tensor22 effectiveStress() const
    {
      using namespace Marmot::Math::Tensors::FastorIndices;
      return Fastor::einsum< ijkl, kl >( elasticTangent( 7.0 ), E );
    }

    // the gradient of ( 1 - omega( N ) ) C : E, by the product rule
    Tensor222 exactStressGradient() const
    {
      using namespace Marmot::Math::Tensors::FastorIndices;
      return integrity() * Tensor222( Fastor::einsum< ijmM, mMK >( elasticTangent( 7.0 ), H ) -
                                      Fastor::einsum< ij, L >( effectiveStress(), dN_dY ) );
    }
  };

  // The stress gradient of a method along a path of such states, at small strains; the damage grows if N does.
  template < typename Method >
  Tensor222 stressGradientAfter( const std::vector< StateOfDamagedParticle >& path )
  {
    using Tensor2 = Fastor::Tensor< double, 2 >;
    Method                                   method;
    std::array< double, Method::nStateVars > state{};
    method.initialize( state.data(), { elasticTangent( 7.0 ), identity(), 1.0, 1.0 } );

    StateOfDamagedParticle last{ Tensor22( 0.0 ), Tensor222( 0.0 ), 0.0, Tensor2( 0.0 ) };
    Tensor222              g( 0.0 );
    const Tensor22         I = identity();
    for ( const StateOfDamagedParticle& now : path ) {
      const Tensor2222 tangent    = now.integrity() * elasticTangent( 7.0 );
      const Tensor22   tau        = now.integrity() * now.effectiveStress();
      const Tensor22   dTau_dN    = now.N > last.N ? Tensor22( -tau ) : Tensor22( 0.0 );
      const Tensor222  H          = now.H - last.H;
      Tensor2          dDeltaN_dY = now.dN_dY;
      dDeltaN_dY -= last.dN_dY;
      const auto result = method.evaluateIncrement( state.data(),
                                                    { .tau          = tau,
                                                      .dTau_dDeltaF = tangent,
                                                      .dx_dY        = I,
                                                      .dY_dx        = I,
                                                      .H            = H,
                                                      .g_n          = g,
                                                      .dT           = 0.5,
                                                      .dTau_dN      = { dTau_dN },
                                                      .dDeltaN_dY   = { dDeltaN_dY },
                                                      .dN_dY        = { now.dN_dY },
                                                      .damage       = 1.0 - now.integrity() } );
      throwExceptionOnFailure( !result.g_withCurrentTangents,
                               "without held tangents, the stored stress gradient is that of the forces" );
      g    = result.g;
      last = now;
    }
    return g;
  }
} // namespace

void testStoredEffectiveStressGradientRotates()
{
  // DH-NSNI, without a second gradient of the increment and without a stress: the stored gradient of the effective
  // stress rotates with the particle, the damage of 0.25 is applied to it, and it is stored along the current
  // configuration. The increment is a rotation by 90 degrees after a stretch: x1 = -0.8 Y2, x2 = 1.5 Y1.
  using Method = NSNI::DegradedStressGradient< 2, 1 >;
  Method                                   method;
  std::array< double, Method::nStateVars > state{};
  method.initialize( state.data(), { elasticTangent( 7.0 ), identity(), 1.0, 1.0 } );
  Tensor222 gEff_n;
  for ( int a = 0; a < 8; a++ )
    gEff_n.data()[a] = state[a] = 1.0 + a;

  Tensor22 F( 0.0 );
  F( 0, 1 )              = -0.8;
  F( 1, 0 )              = 1.5;
  const Tensor22   F_inv = Fastor::inverse( F ), tau( 0.0 );
  const Tensor222  zero( 0.0 );
  const Tensor2222 tangent = 0.75 * elasticTangent( 7.0 );
  const Tensor222  g       = method
                        .evaluateIncrement( state.data(),
                                            { .tau          = tau,
                                              .dTau_dDeltaF = tangent,
                                              .dx_dY        = F,
                                              .dY_dx        = F_inv,
                                              .H            = zero,
                                              .g_n          = zero,
                                              .dT           = 0.5,
                                              .damage       = 0.25 } )
                        .g;

  const Tensor222 stored( static_cast< const double* >( state.data() ) );
  // the rotation e1 -> e2, e2 -> -e1 of the two indices of the stress
  const int    from[2] = { 1, 0 };
  const double sign[2] = { -1.0, 1.0 };
  for ( int i = 0; i < 2; i++ )
    for ( int j = 0; j < 2; j++ ) {
      const auto rotated = [&]( int K ) { return sign[i] * sign[j] * gEff_n( from[i], from[j], K ); };
      for ( int K = 0; K < 2; K++ )
        throwExceptionOnFailure( checkIfEqual( g( i, j, K ), 0.75 * rotated( K ), 1e-13 ),
                                 "the effective stress gradient rotates with the particle and is degraded" );
      // Y1 = x2 / 1.5, Y2 = -x1 / 0.8
      throwExceptionOnFailure( checkIfEqual( stored( i, j, 0 ), -rotated( 1 ) / 0.8, 1e-13 ) &&
                                 checkIfEqual( stored( i, j, 1 ), rotated( 0 ) / 1.5, 1e-13 ),
                               "the effective stress gradient is stored along the current configuration" );
    }
}

namespace {

  // Two nonlocal fields, without a second gradient of the displacement: the tangents of the first increment are held in
  // the second evaluation, those of each field with the gradient of this field.
  template < typename Method >
  void checkTwoNonlocalFields( const std::string& name )
  {
    using namespace Marmot::Math::Tensors::FastorIndices;
    using Tensor1 = Fastor::Tensor< double, 2 >;

    Tensor22 tau;
    tau( 0, 0 )        = 3.0;
    tau( 1, 1 )        = -1.0;
    tau( 0, 1 )        = 0.5;
    tau( 1, 0 )        = 0.5;
    const Tensor22   I = identity();
    const Tensor222  zero( 0.0 );
    const Tensor2222 C = elasticTangent( 7.0 );
    Tensor1          gradientOfFirst, gradientOfSecond;
    gradientOfFirst( 0 )  = 1.0;
    gradientOfFirst( 1 )  = -2.0;
    gradientOfSecond( 0 ) = 0.5;
    gradientOfSecond( 1 ) = 4.0;

    Method                                         method;
    std::array< double, Method::nStateVars >       state{};
    const std::array< double, Method::nStateVars > accepted{};
    // the stress decreases by the factors r1 and r2 with the two fields
    auto evaluateWith = [&]( double r1, double r2 ) {
      state = accepted;
      return method.evaluateIncrement( state.data(),
                                       { .tau          = tau,
                                         .dTau_dDeltaF = C,
                                         .dx_dY        = I,
                                         .dY_dx        = I,
                                         .H            = zero,
                                         .g_n          = zero,
                                         .dT           = 0.5,
                                         .dTau_dN      = { Tensor22( -r1 * tau ), Tensor22( -r2 * tau ) },
                                         .dDeltaN_dY   = { gradientOfFirst, gradientOfSecond },
                                         .dN_dY        = { gradientOfFirst, gradientOfSecond } } );
    };
    auto expected = [&]( double r1, double r2 ) {
      const Tensor1 q = r1 * gradientOfFirst + r2 * gradientOfSecond;
      return Tensor222( -Fastor::einsum< ij, L >( tau, q ) );
    };

    throwExceptionOnFailure( distance( evaluateWith( 0.2, 0.7 ).g, expected( 0.2, 0.7 ) ) < 1e-14,
                             name + ": the stress gradient of two nonlocal fields" );
    method.setProperty( NSNI::heldTangentName, 2.0, state.data() );
    const auto held = evaluateWith( 0.4, 0.1 );
    throwExceptionOnFailure( distance( held.g, expected( 0.2, 0.7 ) ) < 1e-14 &&
                               distance( held.dg_dNonlocalGradient[0], Tensor22( -0.2 * tau ) ) < 1e-14 &&
                               distance( held.dg_dNonlocalGradient[1], Tensor22( -0.7 * tau ) ) < 1e-14,
                             name + ": the held tangents of two nonlocal fields" );
    throwExceptionOnFailure( held.g_withCurrentTangents &&
                               distance( *held.g_withCurrentTangents, expected( 0.4, 0.1 ) ) < 1e-14,
                             name + ": what is stored does not follow from the current tangents of the two fields" );
  }
} // namespace

void testTwoNonlocalFields()
{
  checkTwoNonlocalFields< NSNI::SummedStressGradientOfAllFields< 2, 2 > >( "GE-NSNI" );
  checkTwoNonlocalFields< NSNI::DegradedStressGradient< 2, 2 > >( "DH-NSNI" );
}

void testStressGradientOfADamagedParticle()
{
  using NSNI1   = NSNI::SummedStressGradientOfDeformation< 2, 1 >;
  using GENSNI1 = NSNI::SummedStressGradientOfAllFields< 2, 1 >;
  using DHNSNI1 = NSNI::DegradedStressGradient< 2, 1 >;
  using namespace Marmot::Math::Tensors::FastorIndices;

  StateOfDamagedParticle end;
  end.E         = 0.0;
  end.E( 0, 0 ) = 0.02;
  end.E( 1, 0 ) = end.E( 0, 1 ) = -0.01;
  end.H                         = 0.0;
  end.H( 0, 0, 0 )              = 0.3;
  end.H( 1, 1, 1 )              = -0.2;
  end.N                         = 1.2;
  end.dN_dY( 0 )                = 4.0;
  end.dN_dY( 1 )                = -3.0;
  auto fraction                 = [&]( double deformation, double nonlocalField ) {
    return StateOfDamagedParticle{ deformation * end.E,
                                   deformation * end.H,
                                   nonlocalField * end.N,
                                   nonlocalField * end.dN_dY };
  };

  // the first increment, from the undeformed state: the damage is taken with its value at the end by all methods, NSNI
  // omits the term of the nonlocal field
  const Tensor222 exact         = end.exactStressGradient();
  const Tensor222 ofDeformation = end.integrity() * Fastor::einsum< ijmM, mMK >( elasticTangent( 7.0 ), end.H );
  throwExceptionOnFailure( distance( stressGradientAfter< GENSNI1 >( { end } ), exact ) < 1e-14 &&
                             distance( stressGradientAfter< DHNSNI1 >( { end } ), exact ) < 1e-14,
                           "GE-NSNI and DH-NSNI expand the stress in both fields" );
  throwExceptionOnFailure( distance( stressGradientAfter< NSNI1 >( { end } ), ofDeformation ) < 1e-14 &&
                             distance( exact, ofDeformation ) > 0.1,
                           "NSNI expands the stress in the deformation only" );

  // more increments, on a path that damages the deformed particle: DH-NSNI follows the product rule, whatever the path
  // is; the sums of NSNI and GE-NSNI keep what was added before the damage
  const std::vector< StateOfDamagedParticle > path = { fraction( 0.5, 0.0 ),
                                                       fraction( 1.0, 0.3 ),
                                                       fraction( 1.0, 0.7 ),
                                                       fraction( 1.0, 1.0 ) };
  throwExceptionOnFailure( distance( stressGradientAfter< DHNSNI1 >( path ), exact ) < 1e-14,
                           "DH-NSNI depends on the path of the damage" );
  throwExceptionOnFailure( distance( stressGradientAfter< GENSNI1 >( path ), exact ) > 0.1 &&
                             distance( stressGradientAfter< NSNI1 >( path ), exact ) > 0.1,
                           "NSNI and GE-NSNI follow the damage, so this test tests nothing" );

  // the damage stops growing: the material gives no derivative of the damage any more, and its gradient is omitted
  std::vector< StateOfDamagedParticle > stopped = path;
  stopped.push_back( path.back() );
  throwExceptionOnFailure( distance( stressGradientAfter< DHNSNI1 >( stopped ), ofDeformation ) < 1e-14,
                           "DH-NSNI: the gradient of a damage that does not grow" );

  // a uniform damage of a deformed particle: the stress gradient of DH-NSNI decreases with the stress, that of the
  // others does not
  StateOfDamagedParticle intact = end, damaged = end;
  intact.N      = 0.0;
  intact.dN_dY  = 0.0;
  damaged.dN_dY = 0.0;
  throwExceptionOnFailure( distance( stressGradientAfter< DHNSNI1 >( { intact, damaged } ), ofDeformation ) < 1e-14,
                           "DH-NSNI does not degrade the stress gradient" );
  for ( const Tensor222& g :
        { stressGradientAfter< NSNI1 >( { intact, damaged } ), stressGradientAfter< GENSNI1 >( { intact, damaged } ) } )
    throwExceptionOnFailure( distance( g, intact.exactStressGradient() ) < 1e-14,
                             "NSNI and GE-NSNI degrade the stress gradient, contrary to their description" );

  // a material without any integrity has no stress gradient, and all numbers remain finite
  StateOfDamagedParticle gone = end;
  gone.N                      = 1e4;
  throwExceptionOnFailure( distance( stressGradientAfter< DHNSNI1 >( { end, gone, gone } ), Tensor222( 0.0 ) ) == 0.0,
                           "DH-NSNI: a fully damaged particle" );
}

namespace {

  // The tangents that a method with a stored stress gradient takes, by the stiffness c of the material: a state without
  // stress and damage, in which g = c C : H for the increment from zero.
  template < typename Method >
  void checkHeldTangents( const std::string& name )
  {
    using namespace Marmot::Math::Tensors::FastorIndices;

    const Tensor2222 C = elasticTangent( 7.0 );
    Tensor222        H( 0.0 );
    H( 0, 0, 0 )           = 0.3;
    const Tensor222 ofUnit = Fastor::einsum< ijmM, mMK >( C, H );
    const Tensor22  I      = identity();
    const Tensor222 g_n( 0.0 );

    Method                                         method;
    const std::array< double, Method::nStateVars > accepted = [&]() {
      std::array< double, Method::nStateVars > state{};
      method.initialize( state.data(), { C, I, 1.0, 1.0 } ); // the last accepted state has the stiffness 1
      return state;
    }();

    std::array< double, Method::nStateVars > state{};
    auto                                     check = [&]( double c, double ofForce, const char* what ) {
      state = accepted; // as the host restores it before every evaluation
      const Tensor2222 tangent = c * C;
      const auto       result = evaluate< Method, 1 >( method, state.data(), tangent, I, H, g_n, 0.5 );
      throwExceptionOnFailure( distance( result.g, Tensor222( ofForce * ofUnit ) ) < 1e-14 &&
                                 distance( result.modulus, Tensor2222( ofForce * C ) ) < 1e-14,
                               name + ": the force does not take the tangent " + what );
      throwExceptionOnFailure( distance( result.g_withCurrentTangents.value_or( result.g ), Tensor222( c * ofUnit ) ) <
                                 1e-14,
                               name + ": what is stored does not follow from the current tangent, " + what );
    };

    check( 0.5, 0.5, "of the current state, without passes" );
    method.setProperty( NSNI::heldTangentName, 1.0, state.data() );
    check( 0.5, 1.0, "of the last accepted state in the first pass" );
    check( 0.3, 1.0, "of the last accepted state in the whole first pass" );
    method.setProperty( NSNI::heldTangentName, 2.0, state.data() );
    check( 0.3, 0.3, "of the state the first pass has found" );
    check( 0.2, 0.3, "of the first pass in the whole second pass" );
    method.setProperty( NSNI::heldTangentName, 1.0, state.data() );
    check( 0.2, 1.0, "of the last accepted state in a repeated increment" );
    for ( const double held : { 1.0, 2.0 } ) {
      method.setProperty( NSNI::heldTangentName, held, state.data() );
      method.setProperty( NSNI::heldTangentName, 0.0, state.data() );
      check( 0.4, 0.4, "of the current state after the solver has released the tangents" );
    }

    method.setProperty( NSNI::currentTangentName, 0.0, state.data() );
    check( 0.5, 1.0, "of the last accepted state, chosen by the property" );
    method.setProperty( NSNI::currentTangentName, 1.0, state.data() );
    check( 0.5, 0.5, "of the current state, chosen by the property" );

    bool refusedWithoutState = false;
    try {
      method.setProperty( NSNI::heldTangentName, 2.0, nullptr );
    }
    catch ( const std::logic_error& ) {
      refusedWithoutState = true;
    }
    throwExceptionOnFailure( refusedWithoutState, name + ": the tangents of a state that does not exist are held" );

    for ( const std::string& property : Method::getPropertyNames() ) {
      bool refused = false;
      try {
        method.setProperty( property, 0.5, state.data() );
      }
      catch ( const std::invalid_argument& ) {
        refused = true;
      }
      throwExceptionOnFailure( refused, name + ": an invalid value is refused, " + property );
    }
  }
} // namespace

void testHeldTangentsOfStoredStressGradients()
{
  checkHeldTangents< NSNI::SummedStressGradientOfDeformation< 2, 1 > >( "NSNI" );
  checkHeldTangents< NSNI::SummedStressGradientOfAllFields< 2, 1 > >( "GE-NSNI" );
  checkHeldTangents< NSNI::DegradedStressGradient< 2, 1 > >( "DH-NSNI" );
}

void testViscousStressGradientOfNSNI()
{
  using VNSNI = NSNI::ViscousStressGradient< 2 >;

  // a box of 2 x 1 in plane strain: M = V diag( 4, 1 ) / 12, so h^2 is the mean of the squared edges
  const double                  V = 2.0;
  NSNI::UndeformedParticle< 2 > undeformed{ elasticTangent( 7.0 ), Tensor22( 0.0 ), 8.0, V };
  undeformed.secondMoments( 0, 0 ) = V * 4.0 / 12.0;
  undeformed.secondMoments( 1, 1 ) = V * 1.0 / 12.0;
  const double timeOfWave          = std::sqrt( 2.5 ) / std::sqrt( 7.0 / undeformed.density );

  VNSNI                                   vnsni;
  std::array< double, VNSNI::nStateVars > state;
  vnsni.initialize( state.data(), undeformed );
  throwExceptionOnFailure( checkIfEqual( vnsni.relaxationTime(), timeOfWave, 1e-14 ), "relaxation time h / c" );

  const Tensor2222 stiff = elasticTangent( 7.0 ), softening = elasticTangent( -7.0 );
  const Tensor2222 positive = NSNI::positivePartOfCurrentTangent< 2 >( softening, identity() );
  const Tensor222  g_n( 1.0 );
  const double     dT = 0.5;

  // the modulus of the next increment, damped with the current tangent (1) or the last accepted one (0); the increment
  // is accepted: every call leaves its tangent in the state
  auto modulusOfNextIncrement = [&]( double currentTangent, const Tensor2222& tangent, const Tensor22& dx_dY ) {
    vnsni.setProperty( NSNI::currentTangentName, currentTangent, nullptr );
    return evaluate( vnsni, state.data(), tangent, dx_dY, Tensor222( 0.0 ), g_n, dT ).modulus;
  };
  auto expectedModulus = [&]( const Tensor2222& positivePart ) { return Tensor2222( timeOfWave / dT * positivePart ); };

  // unless the property is set, the current tangent
  throwExceptionOnFailure( distance( evaluate( vnsni, state.data(), softening, identity(), g_n, g_n, dT ).modulus,
                                     expectedModulus( positive ) ) < 1e-13,
                           "the default is the current tangent" );
  vnsni.initialize( state.data(), undeformed );

  // the tangent of the last accepted state, whatever that of the current state is
  throwExceptionOnFailure( distance( modulusOfNextIncrement( 0.0, softening, identity() ), expectedModulus( stiff ) ) <
                             1e-13,
                           "the first increment is damped with the undeformed tangent" );
  throwExceptionOnFailure( distance( modulusOfNextIncrement( 0.0, stiff, identity() ), expectedModulus( positive ) ) <
                             1e-13,
                           "the next increment is damped with the positive part of the last accepted tangent" );

  // the tangent of the current state, whatever that of the last accepted state was
  throwExceptionOnFailure( distance( modulusOfNextIncrement( 1.0, softening, identity() ),
                                     expectedModulus( positive ) ) < 1e-13 &&
                             distance( modulusOfNextIncrement( 1.0, stiff, identity() ), expectedModulus( stiff ) ) <
                               1e-13,
                           "an increment is damped with the positive part of the current tangent" );

  // a tangent without a negative part is its own positive part, also in the current configuration: referred back to
  // the start of the increment, it is the tangent of the material again
  Tensor22 stretch = identity();
  stretch( 0, 0 )  = 2.0;
  Tensor2222 C( 0.0 );
  C( 0, 0, 0, 0 ) = 5.0;
  throwExceptionOnFailure( distance( modulusOfNextIncrement( 1.0, C, stretch ), expectedModulus( C ) ) < 1e-13,
                           "the modulus refers to the start of the increment" );

  for ( const double currentTangent : { 0.0, 1.0 } ) {
    vnsni.setProperty( NSNI::currentTangentName, currentTangent, nullptr );
    const auto withoutTime = evaluate( vnsni, state.data(), stiff, identity(), Tensor222( 1.0 ), g_n, 0.0 );
    throwExceptionOnFailure( distance( withoutTime.modulus, Tensor2222( 0.0 ) ) == 0.0 &&
                               distance( withoutTime.g, Tensor222( 0.0 ) ) == 0.0,
                             "an increment without time is not damped" );
    const auto withoutDeformation = evaluate( vnsni, state.data(), stiff, identity(), Tensor222( 0.0 ), g_n, dT );
    throwExceptionOnFailure( distance( withoutDeformation.g, Tensor222( 0.0 ) ) == 0.0,
                             "a viscous stress gradient is not stored" );
  }

  // the implicit scheme takes a relaxation time that was set, not h / c; the particle keeps it when it is initialized
  throwExceptionOnFailure( throwsLogicError( [&]() { vnsni.checkPropertiesOfImplicitScheme(); } ),
                           "the implicit scheme takes h / c" );
  VNSNI ofStatics;
  ofStatics.setProperty( VNSNI::relaxationTimeName, 3.0, nullptr );
  ofStatics.initialize( state.data(), undeformed );
  throwExceptionOnFailure( throwsLogicError( [&]() { ofStatics.checkPropertiesOfImplicitScheme(); } ),
                           "the implicit scheme takes the default of the tangent" );
  ofStatics.setProperty( NSNI::currentTangentName, 0.0, nullptr );
  ofStatics.checkPropertiesOfImplicitScheme();
  throwExceptionOnFailure( ofStatics.relaxationTime() == 3.0, "a relaxation time that was set is kept" );

  const double nan = std::numeric_limits< double >::quiet_NaN(), infinity = std::numeric_limits< double >::infinity();
  for ( const auto& [property, invalid] : std::vector< std::pair< std::string, double > >{
          { VNSNI::relaxationTimeName, -1.0 },
          { VNSNI::relaxationTimeName, nan },
          { VNSNI::relaxationTimeName, infinity },
          { NSNI::currentTangentName, 0.5 },
          { NSNI::currentTangentName, nan },
        } ) {
    bool refused = false;
    try {
      vnsni.setProperty( property, invalid, nullptr );
    }
    catch ( const std::invalid_argument& ) {
      refused = true;
    }
    throwExceptionOnFailure( refused, "an invalid value of the property is refused: " + property );
  }
}

void testWorkOfACycleOfNSNI()
{
  // the elastic tangent and a smaller, still positive one of a particle that yields and hardens
  const Tensor2222 elastic = elasticTangent( 7.0 ), plastic = elasticTangent( 2.0 );
  Tensor222        H( 0.0 );
  H( 0, 0, 0 ) = 0.3;
  H( 0, 0, 1 ) = -0.2;
  H( 1, 1, 0 ) = 0.1;

  // 1/2 H : ( elastic - plastic ) : H, which differ by 5 in the pair (0, 0)
  const double difference = 0.5 * 5.0 * ( 0.3 * 0.3 + 0.2 * 0.2 );

  // NSNI: an elastic cycle is closed; stored elastically and released while the particle yields, more work is returned
  // than was put in; in the opposite order, the same amount is lost
  NSNI::SummedStressGradientOfDeformation< 2 >                                   nsni;
  std::array< double, NSNI::SummedStressGradientOfDeformation< 2 >::nStateVars > ofNSNI{};
  throwExceptionOnFailure( std::abs( workOfACycle( nsni, ofNSNI.data(), { elastic, elastic }, H ) ) < 1e-14,
                           "an elastic cycle of NSNI is closed" );
  throwExceptionOnFailure( checkIfEqual( workOfACycle( nsni, ofNSNI.data(), { elastic, plastic }, H ),
                                         -difference,
                                         1e-14 ),
                           "NSNI returns more work than was put in" );
  throwExceptionOnFailure( checkIfEqual( workOfACycle( nsni, ofNSNI.data(), { plastic, elastic }, H ),
                                         difference,
                                         1e-14 ),
                           "NSNI loses work in the opposite order" );

  // V-NSNI stores nothing that it could return: it dissipates in each of these cycles
  using VNSNI = NSNI::ViscousStressGradient< 2 >;
  VNSNI vnsni;
  vnsni.setProperty( VNSNI::relaxationTimeName, 1.0, nullptr );
  for ( const double currentTangent : { 0.0, 1.0 } ) {
    vnsni.setProperty( NSNI::currentTangentName, currentTangent, nullptr );
    for ( const auto& tangents : { std::array< Tensor2222, 2 >{ elastic, elastic },
                                   std::array< Tensor2222, 2 >{ elastic, plastic },
                                   std::array< Tensor2222, 2 >{ plastic, elastic } } ) {
      std::array< double, VNSNI::nStateVars > state;
      vnsni.initialize( state.data(), { elastic, identity(), 1.0, 1.0 } );
      throwExceptionOnFailure( workOfACycle( vnsni, state.data(), tangents, H ) > 0.0, "V-NSNI dissipates" );
    }
  }
}

void testViscousStressGradientDissipatesInLargeIncrements()
{
  // tangents without any symmetry and with negative eigenvalues, large deformations and rotations: the work of the
  // damping with the current tangent is positive in all of them; with the tangent itself instead of its positive part,
  // it is not
  using VNSNI = NSNI::ViscousStressGradient< 2 >;
  VNSNI vnsni;
  vnsni.setProperty( VNSNI::relaxationTimeName, 1.0, nullptr );
  std::array< double, VNSNI::nStateVars > state{};

  int nNegativeWithTheTangent = 0;
  // a deterministic sequence of values between -1 and 1
  double entry     = 0.0;
  auto   nextEntry = [&]() { return std::sin( entry += 1.7 ); };
  for ( int sample = 0; sample < 200; sample++ ) {
    Tensor2222 tangent;
    Tensor222  H;
    Tensor22   dx_dY = identity(), moments;
    for ( int k = 0; k < 16; k++ )
      tangent.data()[k] = nextEntry();
    for ( int k = 0; k < 8; k++ )
      H.data()[k] = nextEntry();
    for ( int k = 0; k < 4; k++ )
      dx_dY.data()[k] += 0.45 * nextEntry();
    const double a = nextEntry(), b = nextEntry(), c = nextEntry();
    // second moments L L^T: symmetric and positive semi-definite
    moments( 0, 0 ) = a * a + b * b;
    moments( 1, 1 ) = c * c;
    moments( 0, 1 ) = moments( 1, 0 ) = b * c;

    using namespace Marmot::Math::Tensors::FastorIndices;
    const Tensor2222 damping = evaluate( vnsni, state.data(), tangent, dx_dY, H, Tensor222( 0.0 ), 1.0 ).modulus;
    const Tensor22   dY_dx   = Fastor::inverse( dx_dY );
    auto             workOf  = [&]( const Tensor2222& modulus ) {
      return NSNI::workOfStabilization< 2 >( Fastor::einsum< ijmM, mMK >( modulus, H ), H, dY_dx, moments );
    };
    throwExceptionOnFailure( workOf( damping ) > -1e-13, "the damping with the current tangent dissipates" );
    nNegativeWithTheTangent += workOf( tangent ) < 0.0;
  }
  // the control: with the tangent itself, more than a quarter of the samples create energy
  throwExceptionOnFailure( nNegativeWithTheTangent > 50, "the samples have tangents with a negative part" );
}

int main()
{
  auto testFunctions = std::vector< std::function< void() > >{ testMonomialBasis,
                                                               testKernelFunctions,
                                                               testKernelFunctionsNearTheEndOfTheirSupport,
                                                               testReproducingKernelApproximation,
                                                               testImplicitGradientReproducingKernelApproximation,
                                                               testMomentMatrixGradient,
                                                               testCompletenessOrderIsReducedForFewNodes,
                                                               testUnsupportedBasisIsRefused,
                                                               testSingularMomentMatrixThrows,
                                                               testConditionLimitOfTheMomentMatrix,
                                                               testUncoveredPoint,
                                                               testConditionOfTheMomentMatrixOnALattice,
                                                               testOrderIsLoweredOneAtATime,
                                                               testLagrangianCellInverseMap,
                                                               testSubdomainsTileTheDeformedDomain,
                                                               testFactories,
                                                               testStiffnessVisitorsOnAnyDofsPerNode,
                                                               testAbsoluteStiffnessBoundAgainstItsFormula,
                                                               testAbsoluteStiffnessBoundKeepsNaN,
                                                               testPositivePartOfTheTangentOfNSNI,
                                                               testStoredStressGradientOfNSNI,
                                                               testStressGradientOfADamagedParticle,
                                                               testStoredEffectiveStressGradientRotates,
                                                               testTwoNonlocalFields,
                                                               testHeldTangentsOfStoredStressGradients,
                                                               testViscousStressGradientOfNSNI,
                                                               testViscousStressGradientDissipatesInLargeIncrements,
                                                               testWorkOfACycleOfNSNI };
  executeTestsAndCollectExceptions( testFunctions );
  return 0;
}
