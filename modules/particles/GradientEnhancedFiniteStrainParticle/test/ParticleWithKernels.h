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

#include "Marmot/MarmotMeshfreeKernelFunctionBSpline2ndOrderBoxed.h"
#include "Marmot/MarmotMeshfreeReproducingKernelApproximation.h"
#include "Marmot/MarmotParticle.h"
#include "Marmot/MarmotParticleLibrary.h"
#include "Marmot/MarmotParticleTesting.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/MarmotUtils.h"
#include <Eigen/Dense>
#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <random>
#include <string>
#include <utility>
#include <vector>

/**
 * @file ParticleWithKernels.h
 * @brief A gradient-enhanced particle amid the kernel functions of its nodes, for the tests of these particles.
 */
namespace Marmot::Testing {

  // GRADIENTENHANCEDCOMPRESSIBLENEOHOOKEDAMAGE: K, G, kappa0, kappaF, l, rho
  inline const std::vector< double > matProps = { 3500., 1500., 1e-3, 1e-2, 0.3, 2.0 };

  // a grid of 5^nDim 2nd order B-spline kernels with spacing 1 around the particle
  template < int nDim >
  struct KernelGrid {
    std::vector< std::array< double, 3 > >                                                                  centers;
    std::vector< std::unique_ptr< Marmot::Discretizations::Meshfree::KernelFunctionBSpline2ndOrderBoxed > > kernels;
    std::vector< const Marmot::Discretizations::Meshfree::KernelFunction* >                                 pointers;

    KernelGrid()
    {
      const int nz = nDim == 3 ? 5 : 1;
      for ( int k = 0; k < nz; k++ )
        for ( int j = 0; j < 5; j++ )
          for ( int i = 0; i < 5; i++ )
            centers.push_back( { double( i ), double( j ), double( k ) } );
      for ( auto& c : centers ) {
        kernels.emplace_back(
          std::make_unique< Marmot::Discretizations::Meshfree::KernelFunctionBSpline2ndOrderBoxed >( c.data(),
                                                                                                     nDim,
                                                                                                     1.6 ) );
        pointers.push_back( kernels.back().get() );
      }
    }
  };

  template < int nDim, int nNonlocal = 1 >
  struct Setup {
    static constexpr int nBlock = nDim + nNonlocal; // interleaved particle dof vector [u_1 N_1 u_2 N_2 ...]

    KernelGrid< nDim >                                                grid;
    Marmot::Discretizations::Meshfree::ReproducingKernelApproximation approximation{ nDim, 1 };
    std::unique_ptr< Marmot::Discretizations::Meshfree::Particle >    particle;
    std::vector< double >                                             stateVars;
    std::vector< int >                                                assignedGridIndices;

    // a particle that takes implicit increments
    Setup( const std::string&           name,
           const std::vector< double >& vertices,
           double                       volume,
           const std::string&           materialName       = "GRADIENTENHANCEDCOMPRESSIBLENEOHOOKEDAMAGE",
           const std::vector< double >& materialProperties = matProps,
           std::optional< double >      nsniRelaxationTime = 1.0 )
      : Setup( name,
               vertices,
               volume,
               materialName,
               materialProperties,
               nsniRelaxationTime,
               currentTangentOfTheImplicitScheme( name ) )
    {
    }

    Setup( const std::string&           name,
           const std::vector< double >& vertices,
           double                       volume,
           const std::string&           materialName,
           const std::vector< double >& materialProperties,
           std::optional< double >      nsniRelaxationTime,
           std::optional< double >      nsniCurrentTangent )
    {
      particle.reset(
        Marmot::Registry::ParticleFactory::createParticle( name,
                                                           1,
                                                           vertices.data(),
                                                           static_cast< int >( vertices.size() ),
                                                           volume,
                                                           materialName,
                                                           materialProperties.data(),
                                                           static_cast< int >( materialProperties.size() ),
                                                           approximation ) );
      stateVars.assign( particle->getNumberOfRequiredStateVars(), 0.0 );
      particle->assignStateVars( stateVars.data(), static_cast< int >( stateVars.size() ) );
      particle->initializeYourself();
      // a relaxation time of V-NSNI as long as the tests' increments; the other methods keep their defaults
      setPropertiesOfNSNI( *particle, nsniRelaxationTime, nsniCurrentTangent );
      assignKernels();
    }

    // the union over all evaluation points, as the host's particle manager does it
    void assignKernels()
    {
      const int             nEval = particle->getNumberOfEvaluationPoints();
      std::vector< double > eval( nEval * nDim );
      particle->getEvaluationCoordinates( eval.data() );

      std::vector< const Marmot::Discretizations::Meshfree::KernelFunction* > assigned;
      assignedGridIndices.clear();
      for ( size_t g = 0; g < grid.pointers.size(); g++ )
        for ( int e = 0; e < nEval; e++ )
          if ( grid.pointers[g]->isInSupport( &eval[e * nDim] ) ) {
            assigned.push_back( grid.pointers[g] );
            assignedGridIndices.push_back( static_cast< int >( g ) );
            break;
          }
      particle->assignMeshfreeKernelFunctions( assigned );
    }

    int nNodes() const { return static_cast< int >( assignedGridIndices.size() ); }
    int nDof() const { return nNodes() * nBlock; }

    // set properties by name, the others to zero
    void setProperties( const std::map< std::string, double >& values )
    {
      const auto            names = particle->getPropertyNames();
      std::vector< double > p( names.size(), 0.0 );
      for ( size_t i = 0; i < names.size(); i++ )
        if ( values.count( names[i] ) )
          p[i] = values.at( names[i] );
      particle->setProperties( p.data(), static_cast< int >( p.size() ) );
    }

    // the residual and its tangent for an increment, which leaves its state in the state variables
    std::pair< Eigen::VectorXd, Eigen::MatrixXd > evaluate( const Eigen::VectorXd& dQ, double dT = 1.0 )
    {
      Eigen::VectorXd P = Eigen::VectorXd::Zero( nDof() );
      Eigen::MatrixXd K = Eigen::MatrixXd::Zero( nDof(), nDof() );
      particle->computePhysicsKernels( dQ.data(), P.data(), K.data(), dT, dT );
      return { P, K };
    }

    // the same, with the state variables put back
    std::pair< Eigen::VectorXd, Eigen::MatrixXd > trial( const Eigen::VectorXd& dQ, double dT = 1.0 )
    {
      const auto backup = stateVars;
      const auto result = evaluate( dQ, dT );
      stateVars         = backup;
      return result;
    }

    // let the particle hold the tangents of this increment, as a solver does it between two passes
    void holdTangentsOf( const Eigen::VectorXd& dQ )
    {
      const auto backup = stateVars;
      evaluate( dQ );
      holdTangentsOfNSNI( *particle, 2.0 );
      stateVars = backup;
    }

    void accept( const Eigen::VectorXd& dQ, double dT = 1.0 )
    {
      evaluate( dQ, dT );
      holdTangentsOfNSNI( *particle, 0.0 ); // as a solver that works in passes does at the end
      particle->acceptStateAndPosition();
      assignKernels();
    }

    // a uniform translation t of all nodes, without a nonlocal field
    Eigen::VectorXd translation( const Eigen::Matrix< double, nDim, 1 >& t ) const
    {
      Eigen::VectorXd dQ = Eigen::VectorXd::Zero( nDof() );
      for ( int A = 0; A < nNodes(); A++ )
        dQ.template segment< nDim >( A * nBlock ) = t;
      return dQ;
    }
  };

  template < int nDim, int nNonlocal = 1 >
  Eigen::VectorXd increment( int nNodes, double scaleU, double N0 )
  {
    constexpr int   nBlock = nDim + nNonlocal;
    Eigen::VectorXd dQ( nNodes * nBlock );
    for ( int A = 0; A < nNodes; A++ ) {
      for ( int i = 0; i < nDim; i++ )
        dQ[A * nBlock + i] = scaleU * std::sin( 1.7 * ( A * nDim + i + 1 ) );
      for ( int K = 0; K < nNonlocal; K++ )
        dQ[A * nBlock + nDim + K] = N0 * ( 1. + 0.3 * std::cos( 0.9 * ( A + 1 ) + K ) );
    }
    return dQ;
  }

  // A finite-difference check of a tangent K = df/dQ at Q0: the central differences f'(Q0) D along the columns of D,
  // compared with K D. Up to 64 dofs, D is the identity, i.e. the full finite-difference Jacobian with its column-wise
  // diagnostics; beyond, three fixed random unit directions per field, which exercise the same code with O(1) instead
  // of O(nDof) residual evaluations, so that the tests of the higher-order cells and of the particles with many nodes
  // stay fast also at -O0 (coverage). A wrong tangent fails the directional check with probability one.
  struct NumericalTangent {
    Eigen::MatrixXd     D;        ///< the directions, one per column
    Eigen::MatrixXd     KD;       ///< f'(Q0) D by central differences
    std::vector< bool > nonlocal; ///< direction j acts on the nonlocal dofs only

    /// relative error of K against the difference quotients
    double error( const Eigen::MatrixXd& K ) const { return ( K * D - KD ).norm() / KD.norm(); }
  };

  inline NumericalTangent numericalTangentAlong( const std::function< Eigen::VectorXd( const Eigen::VectorXd& ) >& f,
                                                 const Eigen::VectorXd&                                            Q0,
                                                 const std::function< bool( int ) >& isNonlocal,
                                                 double                              hU,
                                                 double                              hN )
  {
    const int        n = static_cast< int >( Q0.size() );
    NumericalTangent t;
    if ( n <= 64 ) {
      t.D = Eigen::MatrixXd::Identity( n, n );
      for ( int j = 0; j < n; j++ )
        t.nonlocal.push_back( isNonlocal( j ) );
    }
    else {
      std::mt19937                             rng( 1 );
      std::uniform_real_distribution< double > uniform( -1.0, 1.0 );
      std::vector< Eigen::VectorXd >           directions;
      for ( bool field : { false, true } ) {
        bool any = false;
        for ( int j = 0; j < n; j++ )
          any = any || isNonlocal( j ) == field;
        for ( int k = 0; any && k < 3; k++ ) {
          Eigen::VectorXd d = Eigen::VectorXd::Zero( n );
          for ( int j = 0; j < n; j++ )
            if ( isNonlocal( j ) == field )
              d[j] = uniform( rng );
          directions.push_back( d.normalized() );
          t.nonlocal.push_back( field );
        }
      }
      t.D.resize( n, directions.size() );
      for ( size_t k = 0; k < directions.size(); k++ )
        t.D.col( k ) = directions[k];
    }
    t.KD.resize( f( Q0 ).size(), t.D.cols() );
    for ( int j = 0; j < t.D.cols(); j++ ) {
      const double h = t.nonlocal[j] ? hN : hU;
      t.KD.col( j )  = ( f( Q0 + h * t.D.col( j ) ) - f( Q0 - h * t.D.col( j ) ) ) / ( 2 * h );
    }
    return t;
  }

  // interleaved layout [u_1 N_1 u_2 N_2 ...]; the nonlocal field is small, hence its smaller step
  template < int nDim >
  NumericalTangent numericalTangent( const std::function< Eigen::VectorXd( const Eigen::VectorXd& ) >& f,
                                     const Eigen::VectorXd&                                            Q0 )
  {
    return numericalTangentAlong(
      f, Q0, []( int j ) { return ( j % ( nDim + 1 ) ) == nDim; }, 1e-7, 1e-9 );
  }

  // the particle geometries: a point, a quad and a hexahedron in the interior of the kernel grid
  inline std::vector< double > vertices( const std::string& shape )
  {
    if ( shape == "Point" )
      return { 1.9, 2.2 };
    if ( shape == "Point3D" )
      return { 1.9, 2.2, 2.0 };
    if ( shape == "Quad" )
      return { 1.6, 1.9, 2.2, 1.9, 2.2, 2.5, 1.6, 2.5 };
    // Hexa
    std::vector< double > v;
    for ( double z : { 1.7, 2.3 } )
      for ( auto [x, y] :
            std::vector< std::pair< double, double > >{ { 1.6, 1.9 }, { 2.2, 1.9 }, { 2.2, 2.5 }, { 1.6, 2.5 } } ) {
        v.push_back( x );
        v.push_back( y );
        v.push_back( z );
      }
    return v;
  }

  inline double volume( const std::string& shape )
  {
    return shape == "Hexa" || shape == "Point3D" ? 0.216 : 0.36;
  }

  inline void checkTangent( const std::string&      what,
                            const Eigen::MatrixXd&  K,
                            const NumericalTangent& numK,
                            double                  tolerance = 1e-7 )
  {
    const double err = numK.error( K );
    throwExceptionOnFailure( err < tolerance,
                             Marmot::Utilities::MakeString()
                               << what << ": tangent inconsistent, relative error " << err );
  }

} // namespace Marmot::Testing
