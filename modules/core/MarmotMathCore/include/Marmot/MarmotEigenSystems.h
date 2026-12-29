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
#include "Marmot/MarmotAutomaticDifferentiationTypes.h"
#include "Marmot/MarmotFastorTensorBasics.h"
#include "Marmot/MarmotMath.h"
#include <algorithm>
#include <cmath>
#include <type_traits>
#include <utility>

namespace Marmot::Math {

  namespace EigenSystemJacobi {

    /**
     * @brief Magnitude of an entry for the decisions of the Jacobi method
     * @param x entry
     * @return its absolute primal value
     */
    template < typename T >
    double magnitude( const T& x, bool )
    {
      return std::abs( Math::Tensors::makeReal( x ) );
    }

    /**
     * @brief Magnitude of a first-order vector-mode entry for the decisions of the Jacobi method
     * @details With @p countDerivatives, the partial derivatives count as well, so that the method also annihilates
     * the derivative parts of the off-diagonal entries; otherwise the derivatives of the eigenvectors are wrong.
     * @param x entry
     * @param countDerivatives whether the partial derivatives count
     * @return its absolute primal value, plus its absolute partial derivatives with @p countDerivatives
     */
    template < size_t nDirections >
    double magnitude( const Differentiation::Automatic::JacobianDual< nDirections >& x, bool countDerivatives )
    {
      double m = std::abs( Differentiation::Automatic::value( x ) );
      if ( countDerivatives )
        for ( size_t i = 0; i < nDirections; ++i )
          m += std::abs( Differentiation::Automatic::partialDerivative( x, i ) );
      return m;
    }

    /// Relative gap from which eigenvalues count as distinct, and the derivative parts in the decisions of the method
    inline constexpr double distinctTolerance = 1e-8;

  } // namespace EigenSystemJacobi

  template < typename T = double >
  std::pair< Marmot::Math::Tensors::FastorTensors::Tensor3t< T >, Marmot::Math::Tensors::FastorTensors::Tensor33t< T > > computeEigenSystemJacobi(
    const Marmot::Math::Tensors::FastorTensors::Tensor33t< T >& A_in )
  {
    using namespace Marmot::Math::Tensors::FastorTensors;

    Tensor33t< T > A = A_in; // Copy to manipulate internally

    // The derivative parts of the off-diagonals count in the decisions of the method, so that it annihilates them too,
    // unless eigenvalues (nearly) coincide: their eigenvectors are not differentiable, and the derivative parts are
    // then left as the primal decisions make them.
    bool countDerivatives = false;
    if constexpr ( !std::is_same_v< T, double > ) {
      const Tensor3d lambda = computeEigenSystemJacobi< double >( Math::Tensors::makeReal( A_in ) ).first;
      const double   gap    = EigenSystemJacobi::distinctTolerance *
                         std::max( { std::abs( lambda( 0 ) ), std::abs( lambda( 2 ) ), 1e-300 } );
      countDerivatives = lambda( 0 ) - lambda( 1 ) >= gap && lambda( 1 ) - lambda( 2 ) >= gap;
    }
    const auto magnitude = [countDerivatives]( const T& x ) {
      return EigenSystemJacobi::magnitude( x, countDerivatives );
    };

    Tensor33t< T > V;

    // Initialize Eigenvectors to Identity Matrix
    V( 0, 0 ) = T( 1 );
    V( 0, 1 ) = T( 0 );
    V( 0, 2 ) = T( 0 );
    V( 1, 0 ) = T( 0 );
    V( 1, 1 ) = T( 1 );
    V( 1, 2 ) = T( 0 );
    V( 2, 0 ) = T( 0 );
    V( 2, 1 ) = T( 0 );
    V( 2, 2 ) = T( 1 );

    int max_sweeps = 50;

    for ( int sweep = 0; sweep < max_sweeps; ++sweep ) {
      // Sum of the off-diagonals, including their derivative parts, to check for convergence
      double sm = magnitude( A( 0, 1 ) ) + magnitude( A( 0, 2 ) ) + magnitude( A( 1, 2 ) );

      if ( sm < 1e-13 )
        break; // Converged

      // Iterate over upper off-diagonal elements
      for ( int p = 0; p < 2; ++p ) {
        for ( int q = p + 1; q < 3; ++q ) {

          const double apq_real = std::abs( Math::Tensors::makeReal( A( p, q ) ) );
          const double h_real = std::abs( Math::Tensors::makeReal( A( q, q ) ) - Math::Tensors::makeReal( A( p, p ) ) );

          // Rotate if the primal off-diagonal is non-zero. An off-diagonal that is zero in the primal space but not in
          // its derivative parts is rotated away to first order once the diagonal entries differ; while they are equal,
          // it is left to a later sweep, after the other rotations have separated them.
          if ( apq_real > 1e-14 || ( magnitude( A( p, q ) ) > 1e-14 && apq_real < 1e-6 * h_real ) ) {
            T h = A( q, q ) - A( p, p );
            T t;

            // Prevent division by zero and catastrophic cancellation
            if ( apq_real < 1e-6 * h_real ) {
              t = A( p, q ) / h;
            }
            else {
              T theta = T( 0.5 ) * h / A( p, q );
              T denom = sqrt( T( 1.0 ) + theta * theta );
              // Branch strictly on primal sign to maintain derivative continuity
              if ( Math::Tensors::makeReal( theta ) < 0.0 ) {
                t = T( -1.0 ) / ( -theta + denom );
              }
              else {
                t = T( 1.0 ) / ( theta + denom );
              }
            }

            T c     = T( 1.0 ) / sqrt( T( 1.0 ) + t * t );
            T s     = t * c;
            T tau   = s / ( T( 1.0 ) + c );
            T h_val = t * A( p, q );

            // Apply rotations to A
            A( p, p ) -= h_val;
            A( q, q ) += h_val;
            A( p, q ) = T( 0.0 );
            A( q, p ) = T( 0.0 );

            for ( int r = 0; r < 3; ++r ) {
              if ( r != p && r != q ) {
                T arp     = A( r, p );
                T arq     = A( r, q );
                A( r, p ) = arp - s * ( arq + arp * tau );
                A( r, q ) = arq + s * ( arp - arq * tau );
                A( p, r ) = A( r, p );
                A( q, r ) = A( r, q );
              }
            }

            // Apply rotations to V (Eigenvectors)
            for ( int r = 0; r < 3; ++r ) {
              T vrp     = V( r, p );
              T vrq     = V( r, q );
              V( r, p ) = vrp - s * ( vrq + vrp * tau );
              V( r, q ) = vrq + s * ( vrp - vrq * tau );
            }
          }
        }
      }
    }

    Tensor3t< T > eigenvalues;
    eigenvalues( 0 ) = A( 0, 0 );
    eigenvalues( 1 ) = A( 1, 1 );
    eigenvalues( 2 ) = A( 2, 2 );

    // Sort descending (must swap eigenvectors to match)
    for ( int i = 0; i < 2; ++i ) {
      for ( int j = i + 1; j < 3; ++j ) {
        if ( Math::Tensors::makeReal( eigenvalues( i ) ) < Math::Tensors::makeReal( eigenvalues( j ) ) ) {
          std::swap( eigenvalues( i ), eigenvalues( j ) );
          for ( int r = 0; r < 3; ++r ) {
            std::swap( V( r, i ), V( r, j ) );
          }
        }
      }
    }

    return std::make_pair( eigenvalues, V );
  }

  template < typename T = double >
  std::pair< Marmot::Math::Tensors::FastorTensors::Tensor3t< T >, Marmot::Math::Tensors::FastorTensors::Tensor33t< T > > computeEigenSystemWithCardano(
    const Marmot::Math::Tensors::FastorTensors::Tensor33t< T >& A )
  {
    using namespace Marmot::Math::Tensors::FastorTensors;

    const T trA = trace( A );

    const T p1 = -trA;
    const T p2 = 0.5 * ( trA * trA - trace( A % A ) );
    const T p3 = -det( A );

    const T a = p2 - ( p1 * p1 ) / 3.0;
    const T b = ( 2.0 * p1 * p1 * p1 ) / 27.0 - ( p1 * p2 ) / 3.0 + p3;

    Tensor3t< T > eigenvalues;

    // 1. SAFE BRANCHING: Use the primal value to check for isotropic/repeated states
    // This prevents the derivative of sqrt(-a) from exploding when 'a' approaches 0.
    if ( std::abs( Math::Tensors::makeReal( a ) ) < 1e-14 ) {
      T root           = -p1 / 3.0;
      eigenvalues( 0 ) = root;
      eigenvalues( 1 ) = root;
      eigenvalues( 2 ) = root;
    }
    else {
      T r = sqrt( -a / 3.0 );

      // Protect against division by zero in the dual part
      T aux = 3.0 * b / ( 2.0 * a ) * sqrt( -3.0 / a );

      // 2. SAFE CLAMPING: We must evaluate the primal part to clamp,
      // but if we hardcode `aux = 1.0`, we kill the derivative.
      // A common AD trick is to let the dual library handle the clamp,
      // or re-assign with a zeroed dual part if exactly at the boundary.
      double aux_real = Math::Tensors::makeReal( aux );
      if ( aux_real <= -1.0 ) {
        aux = T( -1.0 ); // Kills gradient at exact boundary to prevent NaN in acos derivative
      }
      else if ( aux_real >= 1.0 ) {
        aux = T( 1.0 ); // Kills gradient at exact boundary to prevent NaN in acos derivative
      }

      T theta = acos( aux );

      for ( int k = 0; k < 3; ++k ) {
        // T(2.0) and T(3.0) ensure we don't accidentally cast down to double
        eigenvalues( k ) = T( 2.0 ) * r *
                             cos( ( theta - T( 2.0 ) * T( Marmot::Math::Constants::Pi ) * T( k ) ) / T( 3.0 ) ) -
                           p1 / T( 3.0 );
      }
    }

    // Sort descending (using primal values for the logic operators)
    if ( Math::Tensors::makeReal( eigenvalues( 0 ) ) < Math::Tensors::makeReal( eigenvalues( 1 ) ) )
      std::swap( eigenvalues( 0 ), eigenvalues( 1 ) );
    if ( Math::Tensors::makeReal( eigenvalues( 1 ) ) < Math::Tensors::makeReal( eigenvalues( 2 ) ) )
      std::swap( eigenvalues( 1 ), eigenvalues( 2 ) );
    if ( Math::Tensors::makeReal( eigenvalues( 0 ) ) < Math::Tensors::makeReal( eigenvalues( 1 ) ) )
      std::swap( eigenvalues( 0 ), eigenvalues( 1 ) );

    // ------------------------------------------------------------------
    // EIGENVECTOR COMPUTATION
    // ------------------------------------------------------------------
    Tensor33t< T > eigenvectors;

    auto get_eigenvector = [&]( T lambda, Tensor3t< T >& v ) {
      T B[3][3] = { { A( 0, 0 ) - lambda, A( 0, 1 ), A( 0, 2 ) },
                    { A( 1, 0 ), A( 1, 1 ) - lambda, A( 1, 2 ) },
                    { A( 2, 0 ), A( 2, 1 ), A( 2, 2 ) - lambda } };

      T v1[3] = { B[1][1] * B[2][2] - B[1][2] * B[2][1],
                  B[1][2] * B[2][0] - B[1][0] * B[2][2],
                  B[1][0] * B[2][1] - B[1][1] * B[2][0] };
      T v2[3] = { B[2][1] * B[0][2] - B[2][2] * B[0][1],
                  B[2][2] * B[0][0] - B[2][0] * B[0][2],
                  B[2][0] * B[0][1] - B[2][1] * B[0][0] };
      T v3[3] = { B[0][1] * B[1][2] - B[0][2] * B[1][1],
                  B[0][2] * B[1][0] - B[0][0] * B[1][2],
                  B[0][0] * B[1][1] - B[0][1] * B[1][0] };

      // 3. USE PRIMAL FOR NORM COMPARISONS, BUT PRESERVE `T` FOR THE DIVISION
      double n1_real = Math::Tensors::makeReal( T( sqrt( v1[0] * v1[0] + v1[1] * v1[1] + v1[2] * v1[2] ) ) );
      double n2_real = Math::Tensors::makeReal( T( sqrt( v2[0] * v2[0] + v2[1] * v2[1] + v2[2] * v2[2] ) ) );
      double n3_real = Math::Tensors::makeReal( T( sqrt( v3[0] * v3[0] + v3[1] * v3[1] + v3[2] * v3[2] ) ) );

      double max_norm_real = n1_real;
      T*     best_v        = v1;

      if ( n2_real > max_norm_real ) {
        max_norm_real = n2_real;
        best_v        = v2;
      }
      if ( n3_real > max_norm_real ) {
        max_norm_real = n3_real;
        best_v        = v3;
      }

      // Calculate the actual dual norm strictly for the winning vector
      T max_norm_dual = sqrt( best_v[0] * best_v[0] + best_v[1] * best_v[1] + best_v[2] * best_v[2] );

      if ( max_norm_real > 1e-10 ) {
        v( 0 ) = best_v[0] / max_norm_dual; // Divide by Dual to keep gradient!
        v( 1 ) = best_v[1] / max_norm_dual;
        v( 2 ) = best_v[2] / max_norm_dual;
      }
      else {
        v( 0 ) = T( 0.0 );
        v( 1 ) = T( 0.0 );
        v( 2 ) = T( 0.0 );
      }
    };

    auto make_orthogonal = []( const Tensor3t< T >& v, Tensor3t< T >& n ) {
      // Use real parts to find the smallest axis
      double abs_x = std::abs( Math::Tensors::makeReal( v( 0 ) ) );
      double abs_y = std::abs( Math::Tensors::makeReal( v( 1 ) ) );
      double abs_z = std::abs( Math::Tensors::makeReal( v( 2 ) ) );

      Tensor3t< T > axis;
      axis( 0 ) = T( 0 );
      axis( 1 ) = T( 0 );
      axis( 2 ) = T( 0 );
      if ( abs_x <= abs_y && abs_x <= abs_z )
        axis( 0 ) = T( 1.0 );
      else if ( abs_y <= abs_x && abs_y <= abs_z )
        axis( 1 ) = T( 1.0 );
      else
        axis( 2 ) = T( 1.0 );

      n( 0 ) = v( 1 ) * axis( 2 ) - v( 2 ) * axis( 1 );
      n( 1 ) = v( 2 ) * axis( 0 ) - v( 0 ) * axis( 2 );
      n( 2 ) = v( 0 ) * axis( 1 ) - v( 1 ) * axis( 0 );

      // Normalize using dual math
      T len = sqrt( n( 0 ) * n( 0 ) + n( 1 ) * n( 1 ) + n( 2 ) * n( 2 ) );
      n( 0 ) /= len;
      n( 1 ) /= len;
      n( 2 ) /= len;
    };

    Tensor3t< T > e1, e2, e3;

    double max_eig = std::max( { std::abs( Math::Tensors::makeReal( eigenvalues( 0 ) ) ),
                                 std::abs( Math::Tensors::makeReal( eigenvalues( 1 ) ) ),
                                 std::abs( Math::Tensors::makeReal( eigenvalues( 2 ) ) ) } );
    double tol     = 1e-6 * std::max( max_eig, 1.0 );

    bool root_01_repeated = std::abs( Math::Tensors::makeReal( T( eigenvalues( 0 ) - eigenvalues( 1 ) ) ) ) < tol;
    bool root_12_repeated = std::abs( Math::Tensors::makeReal( T( eigenvalues( 1 ) - eigenvalues( 2 ) ) ) ) < tol;

    if ( root_01_repeated && root_12_repeated ) {
      e1( 0 ) = T( 1.0 );
      e1( 1 ) = T( 0.0 );
      e1( 2 ) = T( 0.0 );
      e2( 0 ) = T( 0.0 );
      e2( 1 ) = T( 1.0 );
      e2( 2 ) = T( 0.0 );
      e3( 0 ) = T( 0.0 );
      e3( 1 ) = T( 0.0 );
      e3( 2 ) = T( 1.0 );
    }
    else if ( root_01_repeated ) {
      get_eigenvector( eigenvalues( 2 ), e3 );
      make_orthogonal( e3, e1 );
      e2( 0 ) = e3( 1 ) * e1( 2 ) - e3( 2 ) * e1( 1 );
      e2( 1 ) = e3( 2 ) * e1( 0 ) - e3( 0 ) * e1( 2 );
      e2( 2 ) = e3( 0 ) * e1( 1 ) - e3( 1 ) * e1( 0 );
    }
    else if ( root_12_repeated ) {
      get_eigenvector( eigenvalues( 0 ), e1 );
      make_orthogonal( e1, e2 );
      e3( 0 ) = e1( 1 ) * e2( 2 ) - e1( 2 ) * e2( 1 );
      e3( 1 ) = e1( 2 ) * e2( 0 ) - e1( 0 ) * e2( 2 );
      e3( 2 ) = e1( 0 ) * e2( 1 ) - e1( 1 ) * e2( 0 );
    }
    else {
      get_eigenvector( eigenvalues( 0 ), e1 );
      get_eigenvector( eigenvalues( 1 ), e2 );
      e3( 0 ) = e1( 1 ) * e2( 2 ) - e1( 2 ) * e2( 1 );
      e3( 1 ) = e1( 2 ) * e2( 0 ) - e1( 0 ) * e2( 2 );
      e3( 2 ) = e1( 0 ) * e2( 1 ) - e1( 1 ) * e2( 0 );
    }

    eigenvectors( 0, 0 ) = e1( 0 );
    eigenvectors( 0, 1 ) = e2( 0 );
    eigenvectors( 0, 2 ) = e3( 0 );
    eigenvectors( 1, 0 ) = e1( 1 );
    eigenvectors( 1, 1 ) = e2( 1 );
    eigenvectors( 1, 2 ) = e3( 1 );
    eigenvectors( 2, 0 ) = e1( 2 );
    eigenvectors( 2, 1 ) = e2( 2 );
    eigenvectors( 2, 2 ) = e3( 2 );

    return std::make_pair( eigenvalues, eigenvectors );
  }

} // namespace Marmot::Math
