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
#include "Marmot/DisplacementParticle.h"
#include "Marmot/MarmotMeshfreeKernelFunctionBSpline2ndOrderBoxed.h"
#include "Marmot/MarmotMeshfreeReproducingKernelApproximation.h"
#include "Marmot/MarmotParticleLibrary.h"
#include "Marmot/MarmotParticleTesting.h"
#include "Marmot/MarmotTesting.h"
#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <random>
#include <string>
#include <vector>

using namespace Marmot;
using namespace Marmot::Discretizations::Meshfree;
using namespace Marmot::Testing;

namespace {

  // COMPRESSIBLEHYPERELASTICITY: isochoric NeoHooke (0), volumetric DollSchweizerhof (6), mu = G, kappa = K,
  // alpha = 1, beta = 3, rho -- the compressible Neo-Hooke model of Pence & Gou (variant B) with K, G
  const double                density  = 2.0;
  const std::vector< double > matProps = { 0., 6., 1500., 3500., 1., 3., density };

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

  template < int nDim >
  struct Setup {
    KernelGrid< nDim >                                                grid;
    Marmot::Discretizations::Meshfree::ReproducingKernelApproximation approximation{ nDim, 1 };
    std::unique_ptr< Marmot::Discretizations::Meshfree::Particle >    particle;
    std::vector< double >                                             stateVars;
    std::vector< int >                                                assignedGridIndices;
    double                                                            volume;

    // a particle that takes implicit increments
    Setup( const std::string&           name,
           const std::vector< double >& vertices,
           double                       volume_,
           std::optional< double >      nsniRelaxationTime         = 1.0,
           bool                         acceptBeforeInitialization = false )
      : Setup( name,
               vertices,
               volume_,
               nsniRelaxationTime,
               acceptBeforeInitialization,
               currentTangentOfTheImplicitScheme( name ) )
    {
    }

    Setup( const std::string&           name,
           const std::vector< double >& vertices,
           double                       volume_,
           std::optional< double >      nsniRelaxationTime,
           bool                         acceptBeforeInitialization,
           std::optional< double >      nsniCurrentTangent )
      : volume( volume_ )
    {
      particle.reset( Marmot::Registry::ParticleFactory::createParticle( name,
                                                                         1,
                                                                         vertices.data(),
                                                                         static_cast< int >( vertices.size() ),
                                                                         volume,
                                                                         "COMPRESSIBLEHYPERELASTICITY",
                                                                         matProps.data(),
                                                                         static_cast< int >( matProps.size() ),
                                                                         approximation ) );
      stateVars.assign( particle->getNumberOfRequiredStateVars(), 0.0 );
      particle->assignStateVars( stateVars.data(), static_cast< int >( stateVars.size() ) );
      // a host that sets an initial velocity may accept the particle before it is initialized, with the deformation
      // gradient still zero
      if ( acceptBeforeInitialization )
        particle->acceptStateAndPosition();
      particle->initializeYourself();
      if ( acceptBeforeInitialization )
        particle->acceptStateAndPosition();
      // a relaxation time of V-NSNI as long as the tests' increments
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

    // a uniform translation t of all nodes
    Eigen::VectorXd translation( const Eigen::Matrix< double, nDim, 1 >& t ) const
    {
      Eigen::VectorXd dQ( nDof() );
      for ( int A = 0; A < nNodes(); A++ )
        dQ.template segment< nDim >( A * nDim ) = t;
      return dQ;
    }
    int nDof() const { return nNodes() * nDim; }

    std::pair< Eigen::VectorXd, Eigen::MatrixXd > trial( const Eigen::VectorXd& dQ, double dT = 1.0 )
    {
      const auto      backup = stateVars;
      Eigen::VectorXd P      = Eigen::VectorXd::Zero( nDof() );
      Eigen::MatrixXd K      = Eigen::MatrixXd::Zero( nDof(), nDof() );
      particle->computePhysicsKernels( dQ.data(), P.data(), K.data(), dT, dT );
      stateVars = backup;
      return { P, K };
    }

    void accept( const Eigen::VectorXd& dQ, double dT = 1.0 )
    {
      Eigen::VectorXd P = Eigen::VectorXd::Zero( nDof() );
      Eigen::MatrixXd K = Eigen::MatrixXd::Zero( nDof(), nDof() );
      particle->computePhysicsKernels( dQ.data(), P.data(), K.data(), dT, dT );
      particle->acceptStateAndPosition();
      assignKernels();
    }
  };

  // fill freed heap chunks of many sizes with garbage, so that members which are read before they are set show up as
  // garbage instead of as zeros or as stale values of a previous, identical object
  void dirtyHeap()
  {
    for ( int n = 1; n <= 1024; n += 1 + n / 8 )
      std::vector< double >( n, 1.2345e300 );
  }

  Eigen::VectorXd increment( int nDof, double scale )
  {
    Eigen::VectorXd dQ( nDof );
    for ( int i = 0; i < nDof; i++ )
      dQ[i] = scale * std::sin( 1.7 * ( i + 1 ) );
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

    /// relative error of the rows selected by @p row, along the directions of one field
    double error( const Eigen::MatrixXd& K, const std::function< bool( int ) >& row, bool nonlocalDirections ) const
    {
      const Eigen::MatrixXd KDa = K * D;
      double                num = 0, den = 0;
      for ( int j = 0; j < D.cols(); j++ )
        if ( nonlocal[j] == nonlocalDirections )
          for ( int a = 0; a < KD.rows(); a++ )
            if ( row( a ) ) {
              num += std::pow( KDa( a, j ) - KD( a, j ), 2 );
              den += std::pow( KD( a, j ), 2 );
            }
      return std::sqrt( num / std::max( den, 1e-300 ) );
    }
  };

  NumericalTangent numericalTangentAlong( const std::function< Eigen::VectorXd( const Eigen::VectorXd& ) >& f,
                                          const Eigen::VectorXd&                                            Q0,
                                          const std::function< bool( int ) >&                               isNonlocal,
                                          double                                                            hU,
                                          double                                                            hN )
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

  NumericalTangent numericalTangent( const std::function< Eigen::VectorXd( const Eigen::VectorXd& ) >& f,
                                     const Eigen::VectorXd&                                            Q0 )
  {
    return numericalTangentAlong(
      f, Q0, []( int ) { return false; }, 1e-7, 1e-7 );
  }

  // the particle geometries: a point, a quad and a hexahedron in the interior of the kernel grid
  std::vector< double > vertices( const std::string& shape )
  {
    if ( shape == "Point" )
      return { 1.9, 2.2 };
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

  // faceted particles compute their volume from the vertices and require 0 here
  double volumeArgument( const std::string& shape )
  {
    return shape == "Point" ? 0.36 : 0.0;
  }

  template < int nDim >
  void checkParticle( const std::string& name, const std::string& shape, double tangentTolerance )
  {
    const auto   v   = vertices( shape );
    const double vol = volumeArgument( shape );

    // consistent tangent, from the undeformed state and after an accepted finite increment
    for ( bool afterStep : { false, true } ) {
      Setup< nDim > s( name, v, vol );
      if ( afterStep )
        s.accept( increment( s.nDof(), 0.03 ) );
      const Eigen::VectorXd dQ = increment( s.nDof(), afterStep ? 0.01 : 0.03 );
      const auto [P, K]        = s.trial( dQ );
      const auto   numK        = numericalTangent( [&]( const Eigen::VectorXd& q ) { return s.trial( q ).first; }, dQ );
      const double err         = numK.error( K );
      throwExceptionOnFailure( err < tangentTolerance,
                               Marmot::Utilities::MakeString()
                                 << name << ( afterStep ? ", second" : ", first" )
                                 << " step: tangent inconsistent, relative error " << err );

      // translation invariance: the residuals of every direction sum to zero
      for ( int i = 0; i < nDim; i++ ) {
        double sum = 0;
        for ( int A = 0; A < s.nNodes(); A++ )
          sum += P[A * nDim + i];
        throwExceptionOnFailure( std::abs( sum ) < 1e-10 * P.norm(), name + ": residuals are not self-equilibrated" );
      }
    }

    // a finite rigid rotation (about z) does not load the particle
    {
      Setup< nDim >   s( name, v, vol );
      const double    phi = 0.5;
      Eigen::Matrix3d R   = Eigen::Matrix3d::Identity();
      R.topLeftCorner< 2, 2 >() << std::cos( phi ), -std::sin( phi ), std::sin( phi ), std::cos( phi );
      Eigen::VectorXd dQ( s.nDof() );
      for ( int A = 0; A < s.nNodes(); A++ ) {
        const Eigen::Vector3d X( s.grid.centers[s.assignedGridIndices[A]].data() );
        dQ.segment< nDim >( A * nDim ) = ( ( R - Eigen::Matrix3d::Identity() ) * X ).template head< nDim >();
      }
      const auto P = s.trial( dQ ).first;
      throwExceptionOnFailure( P.norm() < 1e-8,
                               Marmot::Utilities::MakeString()
                                 << name << ": rigid rotation loads the particle, |P| = " << P.norm() );
    }

    // body force per unit undeformed volume: by the partition of unity of the test functions, the nodal loads sum
    // to -b V0 (the host's sign convention); a dead load has no tangent
    {
      Setup< nDim > s( name, v, vol );
      s.trial( increment( s.nDof(), 0.03 ) );
      const double    b[3] = { 1.5, -2.0, 0.7 };
      Eigen::VectorXd P    = Eigen::VectorXd::Zero( s.nDof() );
      Eigen::MatrixXd K    = Eigen::MatrixXd::Zero( s.nDof(), s.nDof() );
      s.particle
        ->computeBodyLoad( s.particle->getSupportedBodyLoadTypes().at( "BODYFORCE" ), b, P.data(), K.data(), 1.0, 1.0 );
      const double V0 = s.particle->getVolumeUndeformed();
      for ( int i = 0; i < nDim; i++ ) {
        double sum = 0;
        for ( int A = 0; A < s.nDof() / nDim; A++ )
          sum += P[A * nDim + i];
        throwExceptionOnFailure( std::abs( sum + b[i] * V0 ) < 1e-12 * ( 1. + V0 ),
                                 Marmot::Utilities::MakeString()
                                   << name << ": body force " << sum << " != -b V0 = " << -b[i] * V0 );
      }
      throwExceptionOnFailure( K.norm() == 0.0, name + ": a dead body load has no tangent" );
    }

    // a point particle has no faces: no distributed loads
    if ( shape == "Point" || shape == "Point3D" ) {
      Setup< nDim > s( name, v, vol );
      throwExceptionOnFailure( s.particle->getSupportedDistributedLoadTypes().empty(),
                               name + ": a point particle advertises distributed loads" );
      Eigen::VectorXd P     = Eigen::VectorXd::Zero( s.nDof() );
      Eigen::MatrixXd K     = Eigen::MatrixXd::Zero( s.nDof(), s.nDof() );
      const double    p     = 1.0;
      bool            threw = false;
      try {
        s.particle->computeDistributedLoad( 0, 1, &p, P.data(), K.data(), 1.0, 1.0 );
      }
      catch ( const std::invalid_argument& ) {
        threw = true;
      }
      throwExceptionOnFailure( threw, name + ": a distributed load on a point particle must throw" );
    }

    // lumped mass (lumped inertia is optional in the particle interface)
    {
      dirtyHeap(); // the density must be known right after initialization, before the first increment
      Setup< nDim >   s( name, v, vol );
      const double    V           = s.particle->getVolumeUndeformed();
      Eigen::VectorXd m           = Eigen::VectorXd::Zero( s.nDof() );
      bool            implemented = true;
      try {
        s.particle->computeLumpedInertia( m.data() );
      }
      catch ( const std::runtime_error& ) {
        implemented = false;
      }
      if ( implemented )
        throwExceptionOnFailure( std::abs( m.sum() - nDim * density * V ) < 1e-12 * ( 1. + V ),
                                 Marmot::Utilities::MakeString()
                                   << name << ": lumped mass " << m.sum() << " != nDim rho V" );
    }

    // pressure load tangent on the first face of particles that have faces
    if ( shape != "Point" ) {
      Setup< nDim >         s( name, v, vol );
      const auto            it   = s.particle->getSupportedDistributedLoadTypes().find( "PRESSURE" );
      const double          p    = 2.0;
      const Eigen::VectorXd dQ   = increment( s.nDof(), 0.03 );
      auto                  load = [&]( const Eigen::VectorXd& q ) {
        s.trial( q ); // no state is committed; loads read the current configuration from the kernels
        Eigen::VectorXd P = Eigen::VectorXd::Zero( s.nDof() );
        Eigen::MatrixXd K = Eigen::MatrixXd::Zero( s.nDof(), s.nDof() );
        // the configuration of the current increment is the one the particle computed last
        s.particle->computePhysicsKernels( q.data(), P.data(), K.data(), 1.0, 1.0 );
        P.setZero();
        K.setZero();
        s.particle->computeDistributedLoad( it->second, 1, &p, P.data(), K.data(), 1.0, 1.0 );
        return std::make_pair( P, K );
      };
      const auto backup   = s.stateVars;
      const auto [P0, K0] = load( dQ );
      const auto numK     = numericalTangent(
        [&]( const Eigen::VectorXd& q ) {
          const auto r = load( q ).first;
          s.stateVars  = backup;
          return r;
        },
        dQ );
      s.stateVars = backup;
      throwExceptionOnFailure( P0.norm() > 0, name + ": pressure must load the particle" );
      const double err = std::min( numK.error( K0 ), numK.error( -K0 ) );
      throwExceptionOnFailure( err < 1e-6,
                               Marmot::Utilities::MakeString()
                                 << name << ": pressure load tangent inconsistent, " << err );

      // as for the elements, a positive pressure pushes on the face: in the undeformed configuration, the residual
      // of the load (P = -f_ext, summed over the nodes by the partition of unity) is p |face| n, with the outward
      // normal n of the axis-aligned face pointing from the particle center to the face center
      using Vec = Eigen::Matrix< double, nDim, 1 >;
      Vec center, faceCenter, PSum = Vec::Zero();
      s.particle->getCenterCoordinates( center.data() );
      s.particle->getFaceCoordinates( 1, faceCenter.data() );
      const Vec    n           = ( faceCenter - center ).normalized();
      const double faceArea    = std::pow( 0.6, nDim - 1 );
      const auto   PUndeformed = load( Eigen::VectorXd::Zero( s.nDof() ) ).first;
      s.stateVars              = backup;
      for ( int A = 0; A < s.nNodes(); A++ )
        PSum += PUndeformed.template segment< nDim >( A * nDim );
      throwExceptionOnFailure( ( PSum - p * faceArea * n ).norm() < 1e-10 * p * faceArea,
                               Marmot::Utilities::MakeString()
                                 << name << ": a positive pressure must push on the face, P = " << PSum.transpose()
                                 << " != p |face| n = " << ( p * faceArea * n ).transpose() );
    }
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

  int numberOfFaces( const std::string& shape )
  {
    return shape == "Quad" ? 4 : shape == "Hexa" ? 6 : 0;
  }

  // the parts of the particle interface beyond the mechanics: properties, geometry, state, VCI, explicit kernels
  template < int nDim >
  void checkInterface( const std::string& name, const std::string& shape )
  {
    using Vec      = Eigen::Matrix< double, nDim, 1 >;
    const auto   v = vertices( shape );
    const double V = volumeArgument( shape );

    // properties
    {
      Setup< nDim > s( name, v, V );
      const auto    names = s.particle->getPropertyNames();
      throwExceptionOnFailure( std::find( names.begin(), names.end(), "VCI order" ) != names.end(),
                               name + ": VCI order is a property" );
      std::vector< double > tooFew( names.size() - 1, 0.0 );
      throwExceptionOnFailure( throws( [&]() {
                                 s.particle->setProperties( tooFew.data(), static_cast< int >( tooFew.size() ) );
                               } ),
                               name + ": a wrong number of properties must throw" );
      const double one = 1.0;
      throwExceptionOnFailure( throws( [&]() { s.particle->setProperty( "no such property", &one ); } ),
                               name + ": an unknown property must throw" );

      // the number of VCI constraints is the size of the complete basis in nDim dimensions
      s.setProperties( { { "VCI order", 1.0 } } );
      throwExceptionOnFailure( s.particle->vci_getNumberOfConstraints() == nDim + 1,
                               Marmot::Utilities::MakeString()
                                 << name << ": " << s.particle->vci_getNumberOfConstraints()
                                 << " linear VCI constraints in " << nDim << "D" );

      throwExceptionOnFailure( s.particle->getFields() == std::vector< std::string >{ "displacement" },
                               name + ": fields" );
      throwExceptionOnFailure( s.particle->getNBaseDof() == nDim && s.particle->getDimension() == nDim,
                               name + ": dimension" );
      throwExceptionOnFailure( !s.particle->getParticleShape().empty(), name + ": shape" );
      throwExceptionOnFailure( throws( [&]() { s.particle->setInitialCondition( "no such condition", &one ); } ),
                               name + ": an unknown initial condition must throw" );
      throwExceptionOnFailure( throws( [&]() { s.particle->setInitialCondition( "geostaticstress", &one ); } ),
                               name + ": the unsupported geostatic stress must throw, not be ignored" );
    }

    // the states of the subdomains start at multiples of 8 doubles of the particle's state, aligned like the state of
    // a stand-alone material point (Fastor may use aligned SIMD stores into them)
    if ( name.find( "SDI" ) != std::string::npos ) {
      Setup< nDim > s( name, v, V );
      for ( int subdomain : { 0, 1 } ) {
        const auto offset = s.particle->getStateView( "displacement", subdomain ).stateLocation - s.stateVars.data();
        throwExceptionOnFailure( offset % 8 == 0,
                                 Marmot::Utilities::MakeString() << name << ": the state of subdomain " << subdomain
                                                                 << " starts at the unaligned offset " << offset );
      }
    }

    // geometry of the undeformed particle
    {
      Setup< nDim > s( name, v, V );
      const int     nV = s.particle->getNumberOfVertices();
      throwExceptionOnFailure( nV * nDim == int( v.size() ), name + ": number of vertices" );

      Eigen::VectorXd vert( nV * nDim ), vis( nV * nDim );
      s.particle->getVertexCoordinates( vert.data() );
      s.particle->getVisualizationVertexCoordinates( vis.data() );
      const Eigen::Map< const Eigen::VectorXd > v0( v.data(), v.size() );
      throwExceptionOnFailure( ( vert - v0 ).norm() < 1e-14 && ( vis - v0 ).norm() < 1e-14,
                               name + ": undeformed vertices" );

      Vec center, mean = Vec::Zero();
      s.particle->getCenterCoordinates( center.data() );
      for ( int k = 0; k < nV; k++ )
        mean += v0.template segment< nDim >( k * nDim ) / nV;
      throwExceptionOnFailure( ( center - mean ).norm() < 1e-14, name + ": center" );

      if ( numberOfFaces( shape ) == 0 )
        throwExceptionOnFailure( throws( [&]() { s.particle->getFaceCoordinates( 1, center.data() ); } ),
                                 name + ": a point has no faces" );
      else {
        Vec faceMean = Vec::Zero();
        for ( int f = 1; f <= numberOfFaces( shape ); f++ ) {
          Vec c;
          s.particle->getFaceCoordinates( f, c.data() );
          faceMean += c / numberOfFaces( shape );
        }
        throwExceptionOnFailure( ( faceMean - mean ).norm() < 1e-14, name + ": face centers" );
      }

      Eigen::VectorXd N( s.nNodes() );
      s.particle->getInterpolationVector( N.data(), center.data() );
      throwExceptionOnFailure( std::abs( N.sum() - 1.0 ) < 1e-12, name + ": interpolation is a partition of unity" );
    }

    // a translation is carried by every vertex and by the material point(s)
    {
      Setup< nDim > s( name, v, V );
      const Vec     t = Vec::LinSpaced( 0.1, 0.1 * nDim );
      s.accept( s.translation( t ) );

      const auto u = s.particle->getStateView( "displacement", 0 );
      throwExceptionOnFailure( ( Eigen::Map< const Vec >( u.stateLocation ) - t ).norm() < 1e-12,
                               name + ": displacement of a translation" );
      if ( numberOfFaces( shape ) > 0 )
        for ( const char* state : { "vertex displacements", "smoothing vertex displacements" } ) {
          const auto view = s.particle->getStateView( state, 0 );
          throwExceptionOnFailure( view.stateSize == int( v.size() ), name + ": size of " + state );
          for ( size_t k = 0; k < v.size() / nDim; k++ )
            throwExceptionOnFailure( ( Eigen::Map< const Vec >( view.stateLocation + k * nDim ) - t ).norm() < 1e-12,
                                     name + ": " + state + " of a translation" );
        }

      Vec translated;
      s.particle->getCenterCoordinates( translated.data() );
      Vec mean = Vec::Zero();
      for ( size_t k = 0; k < v.size() / nDim; k++ )
        mean += Eigen::Map< const Vec >( &v[k * nDim] ) / ( v.size() / nDim );
      throwExceptionOnFailure( ( translated - mean - t ).norm() < 1e-12, name + ": translated center" );
    }

    // VCI of order 0: the correction eta = M^-1 R makes the corrected test functions satisfy the divergence
    // theorem, R = int_dOmega T n - int_Omega grad T = 0, for every node whose correction is active (M > 0)
    if ( numberOfFaces( shape ) > 0 ) {
      // the host corrects before the first increment: nothing may depend on a previously accepted state. Dirty the
      // heap first, so that a basis which is never evaluated shows up as garbage instead of as zeros.
      dirtyHeap();
      Setup< nDim > s( name, v, V );
      const int     nC = s.particle->vci_getNumberOfConstraints();
      throwExceptionOnFailure( nC == 1, name + ": one constraint of order 0" );

      auto residual = [&]() {
        Eigen::VectorXd R = Eigen::VectorXd::Zero( s.nDof() ), vol = Eigen::VectorXd::Zero( s.nDof() );
        for ( int f = 1; f <= numberOfFaces( shape ); f++ )
          s.particle->vci_compute_Test_P_BoundaryIntegral( R.data(), nullptr, f );
        s.particle->vci_compute_TestGradient_P_Integral( vol.data() );
        s.particle->vci_compute_Test_PGradient_Integral( vol.data() );
        return Eigen::VectorXd( R - vol );
      };

      Eigen::VectorXd M = Eigen::VectorXd::Zero( s.nNodes() );
      s.particle->vci_compute_MMatrix( M.data() );
      const Eigen::VectorXd R0 = residual();
      Eigen::VectorXd       eta( s.nDof() );
      for ( int A = 0; A < s.nNodes(); A++ )
        eta.template segment< nDim >( A * nDim ) = M[A] > 0
                                                     ? Eigen::VectorXd( R0.template segment< nDim >( A * nDim ) / M[A] )
                                                     : Eigen::VectorXd::Zero( nDim );
      throwExceptionOnFailure( std::abs( M.maxCoeff() - s.particle->getVolumeUndeformed() ) < 1e-12,
                               name + ": M of order 0 is the volume" );
      s.particle->vci_assignTestFunctionCorrectionTerms( eta.data() );
      const Eigen::VectorXd R1 = residual();
      for ( int A = 0; A < s.nNodes(); A++ )
        if ( M[A] > 0 )
          throwExceptionOnFailure( R1.template segment< nDim >( A * nDim ).norm() < 1e-12,
                                   Marmot::Utilities::MakeString() << name << ": VCI residual after the correction, "
                                                                   << R1.template segment< nDim >( A * nDim ).norm() );
    }
    else {
      // a point particle contributes T n dA at its center to the boundary integral
      Setup< nDim >   s( name, v, V );
      Eigen::VectorXd R = Eigen::VectorXd::Zero( s.nDof() );
      const Vec       n = Vec::LinSpaced( 0.3, 0.6 );
      s.particle->acceptStateAndPosition();
      s.particle->vci_compute_Test_P_BoundaryIntegral( R.data(), n.data(), 0 );
      Vec sum = Vec::Zero();
      for ( int A = 0; A < s.nNodes(); A++ )
        sum += R.template segment< nDim >( A * nDim );
      throwExceptionOnFailure( ( sum - n ).norm() < 1e-12, name + ": point boundary integral" );
    }

    // dynamics: with Newmark integration, the inertia enters residual and tangent consistently
    {
      Setup< nDim > s( name, v, V );
      s.setProperties(
        { { "newmark-beta beta", 0.25 }, { "newmark-beta gamma", 0.5 }, { "NSNI relaxation time", 0.01 } } );
      const double          dT = 0.01;
      const Eigen::VectorXd dQ = increment( s.nDof(), 0.003 );
      const auto [P, K]        = s.trial( dQ, dT );
      const auto   numK = numericalTangent( [&]( const Eigen::VectorXd& q ) { return s.trial( q, dT ).first; }, dQ );
      const double err  = numK.error( K );
      throwExceptionOnFailure( err < ( name.find( "xNSNI" ) != std::string::npos ? 5e-3 : 1e-7 ),
                               Marmot::Utilities::MakeString() << name << ": dynamic tangent inconsistent, " << err );

      // lumped momentum of the accepted state: m v
      s.accept( dQ, dT );
      Eigen::VectorXd p = Eigen::VectorXd::Zero( s.nDof() );
      if ( !throws( [&]() { s.particle->computeLumpedMomentum( p.data() ); } ) ) {
        const auto vel = s.particle->getStateView( "velocity", 0 );
        for ( int i = 0; i < nDim; i++ ) {
          double sum = 0;
          for ( int A = 0; A < s.nNodes(); A++ )
            sum += p[A * nDim + i];
          throwExceptionOnFailure( std::abs( sum - density * s.particle->getVolumeUndeformed() *
                                                     vel.stateLocation[i] ) < 1e-10 * ( 1 + std::abs( sum ) ),
                                   name + ": lumped momentum is not m v" );
        }
      }
    }

    // the explicit internal force (of all but the SDI particles) is the quasi-static implicit one
    if ( name.find( "SDI" ) == std::string::npos ) {
      Setup< nDim >         s( name, v, V );
      const Eigen::VectorXd dQ        = increment( s.nDof(), 0.03 );
      const Eigen::VectorXd P         = s.trial( dQ ).first;
      Eigen::VectorXd       PExplicit = Eigen::VectorXd::Zero( s.nDof() );
      s.particle->updatePhysicsExplicit( dQ.data(), 1.0, 1.0 );
      s.particle->computePhysicsKernelsExplicit( PExplicit.data() );
      throwExceptionOnFailure( ( P - PExplicit ).norm() < 1e-10 * P.norm(),
                               Marmot::Utilities::MakeString()
                                 << name << ": explicit internal force differs from the implicit one, "
                                 << ( P - PExplicit ).norm() / P.norm() );
    }
    // the SDI particles refuse the explicit path, instead of being integrated with its mass and without its force
    else {
      Setup< nDim >         s( name, v, V );
      const Eigen::VectorXd dQ        = increment( s.nDof(), 0.03 );
      Eigen::VectorXd       PExplicit = Eigen::VectorXd::Zero( s.nDof() );
      throwExceptionOnFailure( throws( [&]() { s.particle->updatePhysicsExplicit( dQ.data(), 1.0, 1.0 ); } ) &&
                                 throws( [&]() { s.particle->computePhysicsKernelsExplicit( PExplicit.data() ); } ),
                               name + ": a particle without the explicit path must refuse it" );
    }

    // the weak-form correction on all faces balances the internal force of a homogeneous deformation (divergence
    // theorem of the smoothed gradient), before and after an accepted finite increment
    // (after a step, only the full SQCNI smooths over the deformed particle itself, which makes the balance exact)
    const bool smoothsOverDeformedParticle = name.find( "SQCNI/" ) != std::string::npos ||
                                             name.find( "SQCNIxNSNI/" ) != std::string::npos ||
                                             name.find( "SQCNIxVNSNI/" ) != std::string::npos;
    if ( numberOfFaces( shape ) > 0 &&
         Setup< nDim >( name, v, V ).particle->getSupportedDistributedLoadTypes().count( "CWFCORRECTION" ) )
      for ( bool afterStep : { false, true } ) {
        if ( afterStep && !smoothsOverDeformedParticle )
          continue;
        Setup< nDim >                       s( name, v, V );
        Eigen::Matrix< double, nDim, nDim > G = Eigen::Matrix< double, nDim, nDim >::Zero();
        G.diagonal().setConstant( 0.04 );
        G( 0, 1 )        = 0.03;
        auto homogeneous = [&]( const Eigen::Matrix< double, nDim, nDim >& H ) {
          Eigen::VectorXd dQ( s.nDof() );
          for ( int A = 0; A < s.nNodes(); A++ )
            dQ.template segment< nDim >( A * nDim ) = H * Eigen::Map< const Vec >(
                                                            s.grid.centers[s.assignedGridIndices[A]].data() );
          return dQ;
        };
        if ( afterStep )
          s.accept( homogeneous( G ) );
        const Eigen::VectorXd dQ = homogeneous( 0.5 * G.transpose() );
        // the loads read the configuration of the last computation, so compute once more without restoring
        Eigen::VectorXd P = Eigen::VectorXd::Zero( s.nDof() ), Pc = P;
        Eigen::MatrixXd K = Eigen::MatrixXd::Zero( s.nDof(), s.nDof() ), Kc = K;
        s.particle->computePhysicsKernels( dQ.data(), P.data(), K.data(), 1.0, 1.0 );
        const int cwf = s.particle->getSupportedDistributedLoadTypes().at( "CWFCORRECTION" );
        for ( int f = 1; f <= numberOfFaces( shape ); f++ )
          s.particle->computeDistributedLoad( cwf, f, nullptr, Pc.data(), Kc.data(), 1.0, 1.0 );
        throwExceptionOnFailure( ( P + Pc ).norm() < 1e-10 * P.norm(),
                                 Marmot::Utilities::MakeString()
                                   << name << ( afterStep ? ", second step" : ", first step" )
                                   << ": weak-form correction does not balance a homogeneous state, "
                                   << ( P + Pc ).norm() / P.norm() );

        // a component mask (load 1 = x only) keeps exactly those rows of the full correction, residual and tangent
        {
          Eigen::VectorXd Pm    = Eigen::VectorXd::Zero( s.nDof() );
          Eigen::MatrixXd Km    = Eigen::MatrixXd::Zero( s.nDof(), s.nDof() );
          const double    xOnly = 1.0;
          for ( int f = 1; f <= numberOfFaces( shape ); f++ )
            s.particle->computeDistributedLoad( cwf, f, &xOnly, Pm.data(), Km.data(), 1.0, 1.0 );
          double err = 0;
          for ( int r = 0; r < s.nDof(); r++ ) {
            const double kept = r % nDim == 0 ? 1.0 : 0.0;
            err += std::abs( Pm( r ) - kept * Pc( r ) ) + ( Km.row( r ) - kept * Kc.row( r ) ).cwiseAbs().sum();
          }
          throwExceptionOnFailure( err < 1e-12 * ( 1 + Pc.norm() + Kc.norm() ),
                                   Marmot::Utilities::MakeString()
                                     << name << ": masked weak-form correction differs from the selected rows, "
                                     << err );
        }
      }

    // distributed loads in the explicit interface agree with the implicit ones
    if ( numberOfFaces( shape ) > 0 ) {
      const auto& loads = Setup< nDim >( name, v, V ).particle->getSupportedDistributedLoadTypes();
      for ( const auto& [loadName, type] : loads ) {
        Setup< nDim >         s( name, v, V );
        const double          p  = 2.0;
        const Eigen::VectorXd dQ = increment( s.nDof(), 0.03 );
        Eigen::VectorXd       P = Eigen::VectorXd::Zero( s.nDof() ), PExplicit = P;
        Eigen::MatrixXd       K = Eigen::MatrixXd::Zero( s.nDof(), s.nDof() );
        s.trial( dQ );
        s.particle->computeDistributedLoad( type, 2, &p, P.data(), K.data(), 1.0, 1.0 );
        // only the pressure is available explicitly, and the SDI particles refuse the explicit loads
        if ( throws(
               [&]() { s.particle->computeDistributedLoadExplicit( type, 2, &p, PExplicit.data(), 1.0, 1.0 ); } ) ||
             PExplicit.norm() == 0 )
          continue;
        throwExceptionOnFailure( ( P - PExplicit ).norm() < 1e-12 * ( 1 + P.norm() ),
                                 name + ": explicit " + loadName + " differs from the implicit one" );
      }
    }
  }

  // The bound of |K| W of the particle for the critical time step (addBoundOfAbsoluteStiffnessTimes), against
  // the stiffness itself, the tangent of a zero increment, at a state off the reference: never below |K| W, and its
  // largest entry of each column (what the Collatz-Wielandt bound takes) at most maxOverestimate times the exact one
  // (the Cauchy-Schwarz inequality over the nodes overestimates the gradient terms by about 1.2 in 2D, 1.3 in 3D).
  // Two columns of positive, varying weights: on all dofs, and on the first component only.
  template < int nDim >
  void checkBoundOfAbsoluteStiffness( const std::string& name, const std::string& shape, double maxOverestimate )
  {
    Setup< nDim > s( name, vertices( shape ), volumeArgument( shape ) );
    s.accept( increment( s.nDof(), 0.02 ) );

    const int             n = s.nDof();
    const Eigen::MatrixXd K = s.trial( Eigen::VectorXd::Zero( n ) ).second;
    Eigen::MatrixXd       W = Eigen::MatrixXd::Zero( n, 2 );
    for ( int a = 0; a < n; a++ ) {
      W( a, 0 ) = 1.0 + 0.5 * std::sin( 0.7 * a );
      if ( a % nDim == 0 )
        W( a, 1 ) = 1.0 + 0.5 * std::cos( 0.3 * a );
    }

    Marmot::Testing::checkAbsoluteStiffnessBoundAgainstStiffness( name, *s.particle, K, W, maxOverestimate );

    // the description of the stiffness leaves the particle as it was, also in the middle of an increment
    Marmot::Testing::checkDescribingTheStiffnessLeavesTheParticleUnchanged( name,
                                                                            *s.particle,
                                                                            s.stateVars,
                                                                            increment( n, 0.01 ) );
  }

  // A rotation about e3 by an angle that is far from small.
  Eigen::Matrix2d rotationAboutE3()
  {
    return Eigen::Rotation2Dd( 0.5 ).toRotationMatrix();
  }

  // With the current tangent, the forces of a V-NSNI particle rotate with it, however large the rotation of the
  // increment is.
  template < int nDim >
  void checkVNSNIRotatesWithTheParticle( const std::string& name, const std::string& shape )
  {
    const auto force = [&]( const Eigen::Matrix< double, nDim, nDim >& rotation ) {
      Setup< nDim > s( name, vertices( shape ), volumeArgument( shape ), 1.0, false, 1.0 );
      s.accept( increment( s.nDof(), 0.03 ) );
      // the node at Y moves to rotation ( Y + du )
      Eigen::VectorXd dQ = increment( s.nDof(), 0.05 );
      for ( int A = 0; A < s.nNodes(); A++ ) {
        const Eigen::Matrix< double, nDim, 1 > Y = Eigen::Map< const Eigen::Matrix< double, nDim, 1 > >(
          s.grid.centers[s.assignedGridIndices[A]].data() );
        const Eigen::Matrix< double, nDim, 1 > du = dQ.segment< nDim >( A * nDim );
        dQ.segment< nDim >( A * nDim )            = rotation * ( Y + du ) - Y;
      }
      return explicitForceAfterIncrement( *s.particle, dQ, 1.0 );
    };

    Eigen::Matrix< double, nDim, nDim > R = Eigen::Matrix< double, nDim, nDim >::Identity();
    R.template topLeftCorner< 2, 2 >()    = rotationAboutE3();
    Eigen::VectorXd rotated               = force( Eigen::Matrix< double, nDim, nDim >::Identity() );
    for ( int A = 0; A < rotated.size() / nDim; A++ )
      rotated.segment< nDim >( A * nDim ) = ( R * rotated.segment< nDim >( A * nDim ) ).eval();
    const double error = ( force( R ) - rotated ).norm() / rotated.norm();
    throwExceptionOnFailure( error < 1e-10,
                             Marmot::Utilities::MakeString()
                               << name << ": the damping does not rotate with the particle, " << error );
  }

  // V-NSNI is a damping, also for a particle that was accepted before it was initialized; with the current tangent, its
  // forces rotate with the particle
  template < int nDim >
  void checkVNSNI( const std::string& name, const std::string& shape )
  {
    const Setup< nDim >   sizes( name, vertices( shape ), volumeArgument( shape ) );
    const Eigen::VectorXd velocities = increment( sizes.nDof(), 0.1 );

    // the edge over the speed of the longitudinal wave, rho c^2 = K + 4/3 G
    const double edge = std::pow( sizes.particle->getVolumeUndeformed(), 1.0 / nDim );
    for ( const bool acceptBeforeInitialization : { false, true } )
      checkStabilizationIsADamping< Setup< nDim > >(
        name + ( acceptBeforeInitialization ? ", accepted before it was initialized" : "" ),
        [&]( std::optional< double > relaxationTime ) {
          return std::make_unique< Setup< nDim > >( name,
                                                    vertices( shape ),
                                                    volumeArgument( shape ),
                                                    relaxationTime,
                                                    acceptBeforeInitialization );
        },
        velocities,
        edge / std::sqrt( ( 3500. + 4. / 3. * 1500. ) / density ) );

    checkVNSNIRotatesWithTheParticle< nDim >( name, shape );
    checkMaterialTangentOfTheDamping< nDim, Setup< nDim > >(
      name,
      [&]( std::optional< double > currentTangent ) {
        return std::make_unique< Setup< nDim > >( name,
                                                  vertices( shape ),
                                                  volumeArgument( shape ),
                                                  1.0,
                                                  false,
                                                  currentTangent );
      },
      increment( sizes.nDof(), 0.05 ) );
  }

  // NSNI is a stiffness; the forces of a deformed particle, the stored ones included, rotate with it
  template < int nDim >
  void checkNSNI( const std::string& name, const std::string& shape )
  {
    // in increments this small, the update of the smoothing domain does not matter
    const std::string withoutNSNI = nDim == 2 ? "DisplacementSQCNI/PlaneStrain/Quad" : "DisplacementSQCNI/3D/Hexa";
    auto              makeSetup   = [&]( bool stabilized ) {
      return std::make_unique< Setup< nDim > >( stabilized ? name : withoutNSNI,
                                                vertices( shape ),
                                                volumeArgument( shape ) );
    };
    const std::unique_ptr< Setup< nDim > > s = makeSetup( true );
    checkStabilizationIsAStiffness< Setup< nDim > >( name, makeSetup, increment( s->nDof(), 1e-6 ) );

    s->accept( increment( s->nDof(), 0.03 ) );
    Eigen::Matrix3d R         = Eigen::Matrix3d::Identity();
    R.topLeftCorner< 2, 2 >() = rotationAboutE3();
    Eigen::VectorXd       rotation( s->nDof() ), rotated( s->nDof() );
    const Eigen::VectorXd P = s->trial( Eigen::VectorXd::Zero( s->nDof() ) ).first;
    for ( int A = 0; A < s->nNodes(); A++ ) {
      const Eigen::Vector3d X( s->grid.centers[s->assignedGridIndices[A]].data() );
      rotation.segment< nDim >( A * nDim ) = ( ( R - Eigen::Matrix3d::Identity() ) * X ).template head< nDim >();
      rotated.segment< nDim >( A * nDim )  = R.topLeftCorner< nDim, nDim >() * P.segment< nDim >( A * nDim );
    }
    const double error = ( s->trial( rotation ).first - rotated ).norm() / P.norm();
    throwExceptionOnFailure( error < 1e-10,
                             Marmot::Utilities::MakeString()
                               << name << ": the forces do not rotate with the particle, " << error );

    // the explicit force of an accepted state is the one of a zero increment from it, also after a large rotation
    s->particle->updatePhysicsExplicit( rotation.data(), 1.0, 1.0 );
    s->particle->acceptStateAndPosition();
    s->assignKernels();
    Eigen::VectorXd ofAcceptedState = Eigen::VectorXd::Zero( s->nDof() );
    s->particle->computePhysicsKernelsExplicit( ofAcceptedState.data() );
    const Eigen::VectorXd ofZeroIncrement = s->trial( Eigen::VectorXd::Zero( s->nDof() ) ).first;
    throwExceptionOnFailure( ( ofAcceptedState - ofZeroIncrement ).norm() < 1e-10 * ofZeroIncrement.norm(),
                             name + ": the explicit force of an accepted state is not the one of a zero increment" );
  }

  // A point of the particle's own (a vertex, the center) moves with getInterpolationVectorLinearizedAboutCenter():
  // after an accepted increment dQ from a deformed state, x_new - x = sum_B G_B dQ_B to round-off, and G sums to one.
  // The shape functions at a vertex, getInterpolationVector(), do not move it (they differ by a large fraction of the
  // motion), the reason a constraint that measures a vertex must distribute its force with G.
  template < int nDim >
  void checkOwnPointsMoveWithTheLinearizedInterpolation( const std::string& name, const std::string& shape )
  {
    using Points = Eigen::Matrix< double, nDim, Eigen::Dynamic >;
    Setup< nDim > s( name, vertices( shape ), volumeArgument( shape ) );
    s.accept( increment( s.nDof(), 0.05 ) ); // a deformed, accepted state

    const int nV = s.particle->getNumberOfVertices();
    const int nN = s.nNodes();
    Points    points( nDim, nV + 1 );
    s.particle->getVertexCoordinates( points.data() );
    s.particle->getCenterCoordinates( points.col( nV ).data() );

    Eigen::MatrixXd G( nN, nV + 1 ), N( nN, nV + 1 );
    for ( int k = 0; k <= nV; k++ ) {
      s.particle->getInterpolationVectorLinearizedAboutCenter( G.col( k ).data(), points.col( k ).data() );
      s.particle->getInterpolationVector( N.col( k ).data(), points.col( k ).data() );
    }

    Eigen::VectorXd dQ( s.nDof() );
    for ( int i = 0; i < s.nDof(); i++ )
      dQ[i] = 0.03 * std::cos( 2.3 * ( i + 1 ) );
    const Eigen::Map< const Points > dq( dQ.data(), nDim, nN );
    s.accept( dQ );

    Points moved( nDim, nV + 1 );
    s.particle->getVertexCoordinates( moved.data() );
    s.particle->getCenterCoordinates( moved.col( nV ).data() );
    const Points motion = moved - points;

    throwExceptionOnFailure( ( motion - dq * G ).norm() < 1e-12 * motion.norm(),
                             name +
                               ": a point of the particle moves with getInterpolationVectorLinearizedAboutCenter()" );
    throwExceptionOnFailure( ( G.colwise().sum().array() - 1.0 ).abs().maxCoeff() < 1e-12,
                             name + ": the linearized interpolation is a partition of unity" );
    if ( shape != "Point" )
      throwExceptionOnFailure( ( motion.leftCols( nV ) - dq * N.leftCols( nV ) ).norm() > 1e-2 * motion.norm(),
                               name + ": the shape functions at the vertices do not move them" );
  }

  // updateShapeFunctions() of a particle that has moved evaluates its shape functions anew, and the same as assigning
  // its kernel functions again (Marmot::Testing::checkUpdatingTheShapeFunctionsEqualsAssigningTheKernelFunctionsAgain)
  template < int nDim >
  void checkUpdateShapeFunctions( const std::string& name, const std::string& shape )
  {
    Setup< nDim > s( name, vertices( shape ), volumeArgument( shape ) );
    s.accept( increment( s.nDof(), 0.02 ) ); // a deformed, accepted state

    std::vector< const Marmot::Discretizations::Meshfree::KernelFunction* > kernelFunctions;
    for ( const int g : s.assignedGridIndices )
      kernelFunctions.push_back( s.grid.pointers[g] );
    Marmot::Testing::checkUpdatingTheShapeFunctionsEqualsAssigningTheKernelFunctionsAgain( name,
                                                                                           *s.particle,
                                                                                           kernelFunctions,
                                                                                           s.stateVars,
                                                                                           increment( s.nDof(),
                                                                                                      0.03 ) );
  }

  // A deactivated particle (Particle::deactivate()) with the explicit path, all but the SDI particles, as the page
  // "Deactivated Particles" says (Marmot::Testing::checkDeactivatedParticle()). The increment taken while it is
  // deactivated is reversed, so that it is not a multiple of the deforming one: another deformation, which the particle
  // discards.
  template < int nDim >
  void testDeactivation( const std::string& name, const std::string& shape )
  {
    Setup< nDim > s( name, vertices( shape ), volumeArgument( shape ) );
    Marmot::Testing::checkDeactivatedParticle( name,
                                               *s.particle,
                                               increment( s.nDof(), 0.02 ),
                                               increment( s.nDof(), -0.01 ).reverse(),
                                               1e-3 );
  }

  // a particle without the explicit path (SDI) has no entry `deactivated` in its state, and refuses the
  // deactivation
  template < int nDim >
  void testDeactivationIsRefused( const std::string& name, const std::string& shape )
  {
    Setup< nDim > s( name, vertices( shape ), volumeArgument( shape ) );
    throwExceptionOnFailure( Marmot::Testing::throwsLogicError( [&]() { s.particle->deactivate(); } ) &&
                               !s.particle->isDeactivated(),
                             name + ": a particle without the explicit path is deactivated" );
  }
} // namespace

int main()
{
  const std::vector< std::pair< std::string, std::string > > planeStrain = {
    { "Displacement/PlaneStrain/Point", "Point" },
    { "DisplacementSQCNI/PlaneStrain/Quad", "Quad" },
    { "DisplacementSNNI/PlaneStrain/Quad", "Quad" },
    { "DisplacementSQCNI_R/PlaneStrain/Quad", "Quad" },
    { "DisplacementSQCNI_RU/PlaneStrain/Quad", "Quad" },
    { "DisplacementSQCNIxNSNI/PlaneStrain/Quad", "Quad" },
    { "DisplacementSNNIxNSNI/PlaneStrain/Quad", "Quad" },
    { "DisplacementSQCNI_RxNSNI/PlaneStrain/Quad", "Quad" },
    { "DisplacementSQCNI_RUxNSNI/PlaneStrain/Quad", "Quad" },
    { "DisplacementSQCNIxVNSNI/PlaneStrain/Quad", "Quad" },
    { "DisplacementSNNIxVNSNI/PlaneStrain/Quad", "Quad" },
    { "DisplacementSQCNI_RxVNSNI/PlaneStrain/Quad", "Quad" },
    { "DisplacementSQCNI_RUxVNSNI/PlaneStrain/Quad", "Quad" },
    { "DisplacementSQCNIxSDI/PlaneStrain/Quad", "Quad" },
  };
  const std::vector< std::pair< std::string, std::string > > solid = {
    { "DisplacementSQCNI/3D/Hexa", "Hexa" },
    { "DisplacementSQCNIxNSNI/3D/Hexa", "Hexa" },
    { "DisplacementSNNIxNSNI/3D/Hexa", "Hexa" },
    { "DisplacementSQCNI_RxNSNI/3D/Hexa", "Hexa" },
    { "DisplacementSQCNI_RUxNSNI/3D/Hexa", "Hexa" },
    { "DisplacementSQCNIxVNSNI/3D/Hexa", "Hexa" },
    { "DisplacementSNNIxVNSNI/3D/Hexa", "Hexa" },
    { "DisplacementSQCNI_RxVNSNI/3D/Hexa", "Hexa" },
    { "DisplacementSQCNI_RUxVNSNI/3D/Hexa", "Hexa" },
    { "DisplacementSQCNIxSDI/3D/Hexa", "Hexa" },
    { "DisplacementSNNIxSDI/3D/Hexa", "Hexa" },
    { "DisplacementR-SNNIxSDI/3D/Hexa", "Hexa" },
    { "DisplacementRS-SNNIxSDI/3D/Hexa", "Hexa" },
  };

  std::vector< std::function< void() > > testFunctions;
  testFunctions.push_back( [&]() {
    for ( const auto& [name, shape] : planeStrain )
      throwExceptionOnFailure( Marmot::Registry::ParticleFactory::isRegistered( name ), name + " is registered" );
    throwExceptionOnFailure( Marmot::Registry::ParticleFactory::isRegistered( "displacement/planestrain/point" ),
                             "the registry is case-insensitive" );
    throwExceptionOnFailure( !Marmot::Registry::ParticleFactory::isRegistered( "NoSuchParticle/3D/Hexa" ),
                             "an unknown name is not registered" );
  } );
  // the tangent of NSNI omits d2tau/dF2 (not exposed by the material interface) and the derivative of the rotation of
  // the stored stress gradient, so it is approximate by construction; all others, V-NSNI included, are exact
  auto tolerance = []( const std::string& name ) { return name.find( "xNSNI" ) != std::string::npos ? 5e-3 : 1e-7; };
  for ( const auto& [name, shape] : planeStrain )
    testFunctions.push_back(
      [&, name = name, shape = shape]() { checkParticle< 2 >( name, shape, tolerance( name ) ); } );
  for ( const auto& [name, shape] : solid )
    testFunctions.push_back(
      [&, name = name, shape = shape]() { checkParticle< 3 >( name, shape, tolerance( name ) ); } );
  for ( const auto& [name, shape] : planeStrain )
    testFunctions.push_back( [name = name, shape = shape]() { checkInterface< 2 >( name, shape ); } );
  for ( const auto& [name, shape] : solid )
    testFunctions.push_back( [name = name, shape = shape]() { checkInterface< 3 >( name, shape ); } );
  // the bound of the absolute stiffness, for every particle with an own inertia (all but the SDI particles)
  for ( const auto& [name, shape] : planeStrain )
    if ( name.find( "SDI" ) == std::string::npos )
      testFunctions.push_back(
        [name = name, shape = shape]() { checkBoundOfAbsoluteStiffness< 2 >( name, shape, 1.5 ); } );
  for ( const auto& [name, shape] : solid )
    if ( name.find( "SDI" ) == std::string::npos )
      testFunctions.push_back(
        [name = name, shape = shape]() { checkBoundOfAbsoluteStiffness< 3 >( name, shape, 1.5 ); } );
  for ( const auto& [name, shape] : planeStrain )
    testFunctions.push_back(
      [name = name, shape = shape]() { checkOwnPointsMoveWithTheLinearizedInterpolation< 2 >( name, shape ); } );
  for ( const auto& [name, shape] : solid )
    testFunctions.push_back(
      [name = name, shape = shape]() { checkOwnPointsMoveWithTheLinearizedInterpolation< 3 >( name, shape ); } );
  for ( const auto& [name, shape] : planeStrain )
    testFunctions.push_back( [name = name, shape = shape]() { checkUpdateShapeFunctions< 2 >( name, shape ); } );
  for ( const auto& [name, shape] : solid )
    testFunctions.push_back( [name = name, shape = shape]() { checkUpdateShapeFunctions< 3 >( name, shape ); } );
  // the stabilization of NSNI is a stiffness, that of V-NSNI a damping
  for ( const auto& [name, shape] : planeStrain ) {
    if ( name.find( "xNSNI" ) != std::string::npos )
      testFunctions.push_back( [name = name, shape = shape]() { checkNSNI< 2 >( name, shape ); } );
    if ( name.find( "xVNSNI" ) != std::string::npos )
      testFunctions.push_back( [name = name, shape = shape]() { checkVNSNI< 2 >( name, shape ); } );
  }
  for ( const auto& [name, shape] : solid ) {
    if ( name.find( "xNSNI" ) != std::string::npos )
      testFunctions.push_back( [name = name, shape = shape]() { checkNSNI< 3 >( name, shape ); } );
    if ( name.find( "xVNSNI" ) != std::string::npos )
      testFunctions.push_back( [name = name, shape = shape]() { checkVNSNI< 3 >( name, shape ); } );
  }
  // deactivation: the particles with the explicit path take it, the others (SDI) refuse it
  for ( const auto& [name, shape] : planeStrain ) {
    if ( name.find( "SDI" ) == std::string::npos )
      testFunctions.push_back( [name = name, shape = shape]() { testDeactivation< 2 >( name, shape ); } );
    else
      testFunctions.push_back( [name = name, shape = shape]() { testDeactivationIsRefused< 2 >( name, shape ); } );
  }
  for ( const auto& [name, shape] : solid ) {
    if ( name.find( "SDI" ) == std::string::npos )
      testFunctions.push_back( [name = name, shape = shape]() { testDeactivation< 3 >( name, shape ); } );
    else
      testFunctions.push_back( [name = name, shape = shape]() { testDeactivationIsRefused< 3 >( name, shape ); } );
  }

  executeTestsAndCollectExceptions( testFunctions );
  return 0;
}
