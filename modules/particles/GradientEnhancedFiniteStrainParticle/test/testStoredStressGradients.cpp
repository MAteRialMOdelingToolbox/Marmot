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
#include "Marmot/MarmotParticle.h"
#include "Marmot/MarmotParticleLibrary.h"
#include "Marmot/MarmotTesting.h"
#include "ParticleWithKernels.h"
#include <Eigen/Dense>
#include <algorithm>
#include <functional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

/* The particles that store the stress gradient of their stabilization, NSNI, GE-NSNI and DH-NSNI, with a material that
 * is damaged by its nonlocal field: the tangents they hold in the passes of an implicit increment, the tangent of the
 * particle, and the work of the stabilization while the material is damaged. The equations of the methods themselves
 * are tested in TestMarmotMeshfreeCore. */

using namespace Marmot;
using namespace Marmot::Discretizations::Meshfree;
using namespace Marmot::Testing;

namespace {

  // the property "NSNI current tangent": 1, the default
  template < int nDim >
  Setup< nDim > makeSetup( const std::string& name, double currentTangent = 1.0 )
  {
    const std::string shape          = nDim == 2 ? "Quad" : "Hexa";
    const bool        isAxisymmetric = name.find( "Axisymmetric" ) != std::string::npos;
    return Setup< nDim >( name,
                          vertices( shape ),
                          isAxisymmetric ? 0.0 : volume( shape ), // an axisymmetric particle computes its own
                          "GRADIENTENHANCEDCOMPRESSIBLENEOHOOKEDAMAGE",
                          matProps,
                          std::nullopt,
                          currentTangent );
  }

  double largestDifference( const std::vector< double >& a, const std::vector< double >& b )
  {
    double largest = 0.0;
    for ( size_t i = 0; i < a.size(); i++ )
      largest = std::max( largest, std::abs( a[i] - b[i] ) / std::max( 1.0, std::abs( a[i] ) ) );
    return largest;
  }

  // With held tangents, the force is a smooth function of the increment, and the tangent of the particle is complete:
  // the damage grows (the nonlocal field exceeds kappa0 = 1e-3), and the held derivative of the damage is not zero.
  template < int nDim >
  void checkTangentWithHeldTangents( const std::string& name )
  {
    Setup< nDim >         s        = makeSetup< nDim >( name );
    const Eigen::VectorXd previous = increment< nDim >( s.nNodes(), 0.02, 5e-3 );
    const Eigen::VectorXd dQ       = increment< nDim >( s.nNodes(), 0.015, 7e-3 );
    s.holdTangentsOf( previous );
    const auto numK = numericalTangent< nDim >( [&]( const Eigen::VectorXd& q ) { return s.trial( q ).first; }, dQ );
    checkTangent( name + ", held tangents", s.trial( dQ ).second, numK );
  }

  // The passes of an implicit increment, as a solver makes them.
  template < int nDim >
  void checkPasses( const std::string& name )
  {
    Setup< nDim > s = makeSetup< nDim >( name ), direct = makeSetup< nDim >( name ),
                  lagging       = makeSetup< nDim >( name, 0.0 );
    const Eigen::VectorXd first = increment< nDim >( s.nNodes(), 0.02, 3e-3 );
    for ( Setup< nDim >* p : { &s, &direct, &lagging } )
      p->accept( first );
    const Eigen::VectorXd dQ = increment< nDim >( s.nNodes(), 0.01, 4e-3 );

    // the first pass takes the tangents of the last accepted state
    const Eigen::VectorXd withOwnTangents = direct.trial( dQ ).first;
    holdTangentsOfNSNI( *s.particle, 1.0 );
    const Eigen::VectorXd ofFirstPass = s.trial( dQ ).first;
    throwExceptionOnFailure( ofFirstPass == lagging.trial( dQ ).first,
                             name + ": the first pass does not take the last accepted tangents" );
    throwExceptionOnFailure( ( ofFirstPass - withOwnTangents ).norm() > 1e-6 * withOwnTangents.norm(),
                             name + ": the increment does not change the tangents, so this check tests nothing" );

    // renewed at a state, the force there is that with its own tangents, and what is stored is the same in any case
    s.holdTangentsOf( dQ );
    throwExceptionOnFailure( ( s.trial( dQ ).first - withOwnTangents ).norm() < 1e-13 * withOwnTangents.norm(),
                             name + ": the renewed tangents are not those of the state" );

    // the solver has released the tangents: the next increment takes the current ones again
    s.accept( dQ );
    direct.accept( dQ );
    throwExceptionOnFailure( largestDifference( s.stateVars, direct.stateVars ) < 1e-13,
                             name + ": the accepted state is another one with held tangents" );
    const Eigen::VectorXd next     = increment< nDim >( s.nNodes(), -0.01, 1e-3 );
    const Eigen::VectorXd expected = direct.trial( next ).first;
    throwExceptionOnFailure( ( s.trial( next ).first - expected ).norm() < 1e-12 * expected.norm(),
                             name + ": tangents are held after the solver has released them" );

    // a particle that gets the state variables of another one, e.g. from a checkpoint, continues as that one
    Setup< nDim > resumed = makeSetup< nDim >( name );
    std::copy( direct.stateVars.begin(), direct.stateVars.end(), resumed.stateVars.begin() );
    resumed.particle->acceptStateAndPosition();
    resumed.assignKernels();
    for ( Setup< nDim >* p : { &resumed, &direct } )
      holdTangentsOfNSNI( *p->particle, 1.0 );
    throwExceptionOnFailure( resumed.trial( next ).first == direct.trial( next ).first,
                             name + ": a particle resumed from its state variables is another one" );
  }

  // The explicit scheme evaluates the forces after the increment was accepted, with the stored stress gradient. An
  // increment from the undeformed state must leave the same stress gradient, work and force of the momentum balance as
  // in the implicit scheme. (The nonlocal balance is summed up over the explicit increments, and is not compared.)
  template < int nDim >
  void checkExplicitScheme( const std::string& name )
  {
    Setup< nDim >         ofExplicit = makeSetup< nDim >( name ), ofImplicit = makeSetup< nDim >( name );
    const Eigen::VectorXd dQ = increment< nDim >( ofExplicit.nNodes(), 0.02, 5e-3 );
    ofExplicit.particle->updatePhysicsExplicit( dQ.data(), 1.0, 1.0 );
    ofExplicit.particle->acceptStateAndPosition();
    ofExplicit.assignKernels();
    ofImplicit.accept( dQ );

    auto valuesOf = [&]( const Setup< nDim >& s, const std::string& state ) {
      const auto view = s.particle->getStateView( state, 0 );
      return std::vector< double >( view.stateLocation, view.stateLocation + view.stateSize );
    };
    for ( const std::string state : { "NSNI stress gradient", "NSNI work" } )
      throwExceptionOnFailure( largestDifference( valuesOf( ofExplicit, state ), valuesOf( ofImplicit, state ) ) <
                                 1e-13,
                               name + ": the explicit scheme leaves another state " + state );

    auto forceOf = [&]( Setup< nDim >& s ) {
      Eigen::VectorXd P = Eigen::VectorXd::Zero( s.nDof() );
      s.particle->computePhysicsKernelsExplicit( P.data() );
      for ( int A = 0; A < s.nNodes(); A++ )
        P( A * Setup< nDim >::nBlock + nDim ) = 0.0;
      return P;
    };
    const Eigen::VectorXd expected = forceOf( ofImplicit );
    throwExceptionOnFailure( expected.norm() > 0.0 &&
                               ( forceOf( ofExplicit ) - expected ).norm() < 1e-12 * expected.norm(),
                             name + ": the explicit force after the increment is another one" );

    bool refused = false;
    try {
      makeSetup< nDim >( name, 0.0 ).particle->updatePhysicsExplicit( dQ.data(), 1.0, 1.0 );
    }
    catch ( const std::logic_error& ) {
      refused = true;
    }
    throwExceptionOnFailure( refused, name + ": the explicit scheme takes the last accepted tangents" );
  }

  // An uneven deformation of the intact particle, then a uniform damage, then the deformation taken back. What the
  // stabilization has stored while the particle was intact cannot be returned with the damaged stiffness (1 - omega) C:
  // DH-NSNI loses the part of the damage, 1/2 omega H : C : H, and NSNI and GE-NSNI create the same amount.
  template < int nDim >
  void checkWorkOfADamagedCycle( const std::string& name, bool createsEnergy )
  {
    Setup< nDim >         s          = makeSetup< nDim >( name );
    const Eigen::VectorXd load       = increment< nDim >( s.nNodes(), 1e-5, 0.0 );
    auto                  work       = [&]() { return *s.particle->getStateView( "NSNI work", 0 ).stateLocation; };
    auto                  damageWith = [&]( double nonlocalField ) {
      Eigen::VectorXd dQ = Eigen::VectorXd::Zero( s.nDof() );
      for ( int A = 0; A < s.nNodes(); A++ )
        dQ( A * Setup< nDim >::nBlock + nDim ) = nonlocalField;
      return dQ;
    };

    s.accept( load );
    const double stored = work();
    s.accept( damageWith( 4e-3 ) );
    const double omega = *s.particle->getStateView( "omega", 0 ).stateLocation;
    s.accept( -load );
    throwExceptionOnFailure( stored > 0.0 && omega > 0.5, name + ": the cycle has no work or no damage" );
    // stored with C; released with the mean of the forces before and after, i.e. from (1 - omega) C : H to zero by
    // DH-NSNI, and from C : H to C : H - (1 - omega) C : H = omega C : H by the others
    const double expected = createsEnergy ? -omega * stored : omega * stored;
    throwExceptionOnFailure( std::abs( work() / expected - 1.0 ) < 1e-3,
                             Marmot::Utilities::MakeString()
                               << name << ": the work of the cycle is " << work() << ", expected " << expected );
  }

  // GM7/COROTATIONAL, a material with six nonlocal fields (its properties: test.cpp)
  const std::vector< double > gm7Props =
    { 2.5e4, 0.18, 1.5e-4, 110, 30, 100, 1e-4, 25.0, 1.0, 4.0, 36.0, 4.0, 0.4, 1.0, 2.4e-9, 3e-4, 2.25e-8 };

  // The tangent with held tangents as in checkTangentWithHeldTangents(), with six nonlocal fields: each has its own
  // columns, and with GE-NSNI, its own part of the stress gradient.
  void checkTangentWithSixNonlocalFields( const std::string& method )
  {
    const std::string     name = "GradientEnhanced6FiniteStrainSQCNIx" + method + "/3D/Hexa";
    Setup< 3, 6 >         s( name, vertices( "Hexa" ), volume( "Hexa" ), "GM7/COROTATIONAL", gm7Props, 1.0, 1.0 );
    const Eigen::VectorXd previous = increment< 3, 6 >( s.nNodes(), 2.4e-3, 2.4e-3 );
    const Eigen::VectorXd dQ       = increment< 3, 6 >( s.nNodes(), 2e-3, 2e-3 );
    s.holdTangentsOf( previous );
    const auto numK = numericalTangentAlong( [&]( const Eigen::VectorXd& q ) { return s.trial( q ).first; },
                                             dQ,
                                             []( int j ) { return j % 9 >= 3; },
                                             1e-6,
                                             1e-6 );
    checkTangent( name + ", held tangents", s.trial( dQ ).second, numK );
  }

  // The first gradient-enhanced material without the state `omega`: DH-NSNI refuses it, the others do not need it.
  void testMaterialWithoutDamageState()
  {
    auto make = [&]( const std::string& method ) {
      Setup< 3, 6 >( "GradientEnhanced6FiniteStrainSQCNIx" + method + "/3D/Hexa",
                     vertices( "Hexa" ),
                     volume( "Hexa" ),
                     "GM7/COROTATIONAL",
                     gm7Props );
    };
    make( "NSNI" );
    make( "GENSNI" );
    std::string message;
    try {
      make( "DHNSNI" );
    }
    catch ( const std::invalid_argument& e ) {
      message = e.what();
    }
    throwExceptionOnFailure( message.find( "omega" ) != std::string::npos,
                             "DH-NSNI takes a material without a damage, or does not say what is missing" );
  }

} // namespace

int main()
{
  std::vector< std::function< void() > > testFunctions = { testMaterialWithoutDamageState };
  for ( const std::string method : { "NSNI", "GENSNI" } )
    testFunctions.push_back( [=]() { checkTangentWithSixNonlocalFields( method ); } );
  for ( const std::string method : { "NSNI", "GENSNI", "DHNSNI" } ) {
    const std::string planeStrain  = "GradientEnhancedFiniteStrainSQCNIx" + method + "/PlaneStrain/Quad";
    const std::string solid        = "GradientEnhancedFiniteStrainSQCNI_Rx" + method + "/3D/Hexa";
    const std::string axisymmetric = "GradientEnhancedFiniteStrainSQCNIx" + method + "/Axisymmetric/Quad";
    for ( const std::string& name : { planeStrain, axisymmetric } ) {
      testFunctions.push_back( [=]() { checkTangentWithHeldTangents< 2 >( name ); } );
      testFunctions.push_back( [=]() { checkPasses< 2 >( name ); } );
      testFunctions.push_back( [=]() { checkExplicitScheme< 2 >( name ); } );
    }
    testFunctions.push_back( [=]() { checkTangentWithHeldTangents< 3 >( solid ); } );
    testFunctions.push_back( [=]() { checkPasses< 3 >( solid ); } );
    testFunctions.push_back( [=]() { checkExplicitScheme< 3 >( solid ); } );
    testFunctions.push_back( [=]() { checkWorkOfADamagedCycle< 2 >( planeStrain, method != "DHNSNI" ); } );
    testFunctions.push_back( [=]() { checkWorkOfADamagedCycle< 3 >( solid, method != "DHNSNI" ); } );
  }
  executeTestsAndCollectExceptions( testFunctions );
  return 0;
}
