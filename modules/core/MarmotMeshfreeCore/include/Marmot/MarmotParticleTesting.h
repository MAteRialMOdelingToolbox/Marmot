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

#include "Marmot/MarmotJournal.h"
#include "Marmot/MarmotParticle.h"
#include "Marmot/MarmotParticleStiffnessVisitors.h"
#include "Marmot/MarmotTesting.h"
#include <Eigen/Dense>
#include <cmath>
#include <functional>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

/**
 * @brief Helpers for the tests of particles.
 */
namespace Marmot::Testing {

  /**
   * @brief Set the properties of the stabilization of an NSNI particle (MarmotNSNIStressGradient.h), of those it has.
   * @param[in,out] particle The particle.
   * @param[in] relaxationTime "NSNI relaxation time" (none: not set).
   * @param[in] currentTangent "NSNI current tangent" (none: not set).
   */
  inline void setPropertiesOfNSNI( Marmot::Discretizations::Meshfree::Particle& particle,
                                   const std::optional< double >&               relaxationTime,
                                   const std::optional< double >&               currentTangent )
  {
    for ( const std::string& name : particle.getPropertyNames() ) {
      if ( name == "NSNI relaxation time" && relaxationTime )
        particle.setProperty( name, &*relaxationTime );
      if ( name == "NSNI current tangent" && currentTangent )
        particle.setProperty( name, &*currentTangent );
    }
  }

  /**
   * @brief The property "NSNI current tangent" with which a particle takes implicit increments.
   * @param[in] particleName Name of the particle.
   * @return 0 for a V-NSNI particle, which has no default in the implicit scheme; none, i.e. the default, for all
   * others.
   */
  inline std::optional< double > currentTangentOfTheImplicitScheme( const std::string& particleName )
  {
    return particleName.find( "xVNSNI/" ) != std::string::npos ? std::optional< double >( 0.0 ) : std::nullopt;
  }

  /**
   * @brief Let an NSNI particle hold the material tangents of a state, as a solver does that works in passes; for a
   * particle without the property "NSNI held tangent", nothing is done.
   * @param[in,out] particle The particle.
   * @param[in] ofState The value of the property: 1 for the last accepted state, 2 for the state evaluated last, 0 for
   * none.
   */
  inline void holdTangentsOfNSNI( Marmot::Discretizations::Meshfree::Particle& particle, double ofState )
  {
    for ( const std::string& name : particle.getPropertyNames() )
      if ( name == "NSNI held tangent" )
        particle.setProperty( name, &ofState );
  }

  /**
   * @brief The explicit internal force after an increment of a particle, which is not accepted.
   * @param[in,out] particle The particle.
   * @param[in] dQ The increment of its nodes, node-wise.
   * @param[in] dT The time increment, also the time at its end.
   * @return The force.
   */
  inline Eigen::VectorXd explicitForceAfterIncrement( Marmot::Discretizations::Meshfree::Particle& particle,
                                                      const Eigen::VectorXd&                       dQ,
                                                      double                                       dT )
  {
    Eigen::VectorXd force = Eigen::VectorXd::Zero( dQ.size() );
    particle.updatePhysicsExplicit( dQ.data(), dT, dT );
    particle.computePhysicsKernelsExplicit( force.data() );
    return force;
  }

  /**
   * @brief Check the bounds of @f$ |\boldsymbol{K}|\, \boldsymbol{W} @f$ and @f$ |\boldsymbol{C}|\, \boldsymbol{W}
   * @f$ of a particle, the damping @f$ \boldsymbol{C} @f$ that of its stabilization
   * (Marmot::Discretizations::Meshfree::addBoundOfAbsoluteStiffnessTimes()) against the stiffness it
   * describes for two time increments, @f$ \boldsymbol{K} + \boldsymbol{C} / \Delta t @f$: the bounds never lie below
   * the exact values, and the largest entry of each column of the bound of @f$ |\boldsymbol{K} + \boldsymbol{C}| @f$
   * (what the Collatz-Wielandt bound takes) is at most @p maxOverestimate times the exact one. The stiffness the
   * particle describes, assembled (Marmot::Discretizations::Meshfree::assembleStiffness()), is @p K.
   * @param name The name of the particle, for the messages.
   * @param particle The particle, at the state of @p K.
   * @param K The stiffness of the particle at a zero increment of unit time, column-major, nDof x nDof.
   * @param W The nonnegative weights, nDof x nColumns.
   * @param maxOverestimate The largest admissible ratio of the largest entries of a column.
   * @throws std::runtime_error (throwExceptionOnFailure()) if the bound fails either check.
   */
  inline void checkAbsoluteStiffnessBoundAgainstStiffness( const std::string&                           name,
                                                           Marmot::Discretizations::Meshfree::Particle& particle,
                                                           const Eigen::MatrixXd&                       K,
                                                           const Eigen::MatrixXd&                       W,
                                                           double maxOverestimate )
  {
    const int       nColumns       = static_cast< int >( W.cols() );
    Eigen::MatrixXd bound          = Eigen::MatrixXd::Zero( W.rows(), nColumns );
    Eigen::MatrixXd boundOfDamping = bound;
    Marmot::Discretizations::Meshfree::addBoundOfAbsoluteStiffnessTimes( particle,
                                                                         W.data(),
                                                                         nColumns,
                                                                         bound.data(),
                                                                         boundOfDamping.data(),
                                                                         1.0,
                                                                         1.0 );

    Eigen::MatrixXd assembled = Eigen::MatrixXd::Zero( K.rows(), K.cols() );
    Marmot::Discretizations::Meshfree::assembleStiffness( particle, assembled.data(), 1.0, 1.0 );
    throwExceptionOnFailure( ( assembled - K ).cwiseAbs().maxCoeff() <= 1e-13 * K.cwiseAbs().maxCoeff(),
                             name + ": the assembled stiffness is not the tangent of a zero increment" );

    // K + C / 2, over twice the time
    Eigen::MatrixXd overTwice = Eigen::MatrixXd::Zero( K.rows(), K.cols() );
    Marmot::Discretizations::Meshfree::assembleStiffness( particle, overTwice.data(), 1.0, 2.0 );
    const Eigen::MatrixXd ofStiffness = ( 2.0 * overTwice - K ).cwiseAbs() * W;
    const Eigen::MatrixXd ofDamping   = ( 2.0 * ( K - overTwice ) ).cwiseAbs() * W;
    const bool            isDamped    = name.find( "xVNSNI" ) != std::string::npos;
    throwExceptionOnFailure( isDamped ? boundOfDamping.maxCoeff() > 0.0 : boundOfDamping.cwiseAbs().maxCoeff() == 0.0,
                             name + ": a particle has a damping if and only if its stabilization is one" );

    const Eigen::MatrixXd exact = K.cwiseAbs() * W;
    for ( int c = 0; c < nColumns; c++ ) {
      const double largest = exact.col( c ).maxCoeff();
      throwExceptionOnFailure( ( bound.col( c ) - ofStiffness.col( c ) ).minCoeff() >= -1e-12 * largest,
                               Marmot::Utilities::MakeString()
                                 << name << ": the bound of |K| W lies below it in column " << c );
      throwExceptionOnFailure( ( boundOfDamping.col( c ) - ofDamping.col( c ) ).minCoeff() >= -1e-12 * largest,
                               Marmot::Utilities::MakeString()
                                 << name << ": the bound of |C| W lies below it in column " << c );
      const double overestimate = ( bound.col( c ) + boundOfDamping.col( c ) ).maxCoeff() / largest;
      throwExceptionOnFailure( overestimate <= maxOverestimate,
                               Marmot::Utilities::MakeString()
                                 << name << ": the bound of |K| W overestimates its largest entry of column " << c
                                 << " by " << overestimate );
    }
  }

  /**
   * @brief Whether a call throws std::logic_error, e.g. a particle that refuses a call it does not take.
   * @tparam Call A callable without arguments.
   * @param[in] call The call.
   * @return True if the call throws std::logic_error, false if it returns.
   */
  template < typename Call >
  bool throwsLogicError( Call&& call )
  {
    try {
      call();
    }
    catch ( const std::logic_error& ) {
      return true;
    }
    return false;
  }

  /**
   * @brief Check a deactivated particle (Particle::deactivate()) in an explicit increment, against the page
   * "Deactivated Particles" of the documentation.
   * @details The particle, active and with kernel functions assigned, is advanced by @p deformingIncrement and
   * accepted, so that its deformation gradient is not the identity, and deactivated. Then it is advanced by
   * @p increment over @p dT, with the shape functions it has, and accepted. The checks:
   * - its state `deactivated` is 0 before the deactivation and 1 after it;
   * - its material is not called: its state `deformation gradient` stays as it was, and its state `stress`, not zero
   *   before the deactivation, is zero;
   * - its own points (its vertices) move with the shape functions at its center, @f$ G_B = N_B @f$;
   * - it adds no internal force on the displacement rows, and no CWF correction on a face (`CWFCORRECTION`, if it has
   *   one), whereas the correction of the deformed active particle is not zero;
   * - it keeps its lumped inertia and its lumped damping;
   * - its lumped momentum is its lumped inertia times the increment at its center over @f$ \Delta t @f$, on the
   *   displacement rows (the first @f$ n_\mathrm{dim} @f$ dofs of a node) and on those of every other field, which it
   *   follows;
   * - it describes no stiffness on the displacement rows, and one on those of every other field: the bound of its
   *   absolute stiffness is zero and not zero there;
   * - its internal force changes over the increment by the stiffness it describes times the increment;
   * - it translates with its center: its center and its vertices move by
   *   @f$ \Delta\boldsymbol{u} = N_B\,\Delta\boldsymbol{q}_B @f$, with the shape functions at the center;
   * - it refuses an implicit increment.
   * @post The particle is deactivated, at the accepted state of @p increment.
   * @param[in] name The name of the particle, for the messages.
   * @param[in,out] particle The particle.
   * @param[in] deformingIncrement An increment of its nodes, node-wise, that deforms it.
   * @param[in] increment An increment of its nodes, node-wise, taken while it is deactivated. It should vary from node
   * to node, so that it has a gradient, which the deactivated particle discards.
   * @param[in] dT The time increment of each of the two increments.
   * @throws std::runtime_error (throwExceptionOnFailure()) if the particle fails a check.
   */
  inline void checkDeactivatedParticle( const std::string&                           name,
                                        Marmot::Discretizations::Meshfree::Particle& particle,
                                        const Eigen::VectorXd&                       deformingIncrement,
                                        const Eigen::VectorXd&                       increment,
                                        double                                       dT )
  {
    const int  nDim        = particle.getDimension();
    const int  nDofPerNode = particle.getNBaseDof();
    const auto nDof        = increment.size();
    const auto nNodes      = nDof / nDofPerNode;
    const int  nVertices   = particle.getNumberOfVertices();

    // the CWF correction of face 1, the traction of the particle's own stress, with its tangent
    const auto& faceLoads   = particle.getSupportedDistributedLoadTypes();
    const auto  cwf         = faceLoads.find( "CWFCORRECTION" );
    const bool  supportsCWF = cwf != faceLoads.end();
    const auto  cwfOfAFace  = [&]( Eigen::VectorXd& fExt, Eigen::MatrixXd& dExt_dQ ) {
      fExt    = Eigen::VectorXd::Zero( nDof );
      dExt_dQ = Eigen::MatrixXd::Zero( nDof, nDof );
      particle.computeDistributedLoad( cwf->second, 1, nullptr, fExt.data(), dExt_dQ.data(), dT, dT );
    };
    Eigen::VectorXd cwfForce;
    Eigen::MatrixXd cwfTangent;
    const auto      deactivatedState = [&]() { return particle.getStateView( "deactivated", 0 ).stateLocation[0]; };
    const auto      stateOf          = [&]( const std::string& stateName ) {
      const auto view = particle.getStateView( stateName, 0 );
      return Eigen::VectorXd( Eigen::Map< const Eigen::VectorXd >( view.stateLocation, view.stateSize ) );
    };

    // deform the active particle; it has a stress then, so that the check of the CWF correction below engages
    particle.updatePhysicsExplicit( deformingIncrement.data(), dT, dT );
    if ( supportsCWF ) {
      cwfOfAFace( cwfForce, cwfTangent );
      throwExceptionOnFailure( cwfForce.cwiseAbs().maxCoeff() > 0.0,
                               name + ": the CWF correction of a deformed active particle is zero" );
    }
    particle.acceptStateAndPosition();
    throwExceptionOnFailure( stateOf( "stress" ).cwiseAbs().maxCoeff() > 0.0,
                             name + ": the stress of a deformed active particle is zero" );

    // deactivate it
    throwExceptionOnFailure( !particle.isDeactivated() && deactivatedState() == 0,
                             name + ": a particle starts active" );
    particle.deactivate();
    throwExceptionOnFailure( particle.isDeactivated() && deactivatedState() == 1,
                             name + ": the state of a deactivated particle says so" );

    // what it is before its increment: its deformation gradient, its mass and damping, its center and vertices, and the
    // increment Delta u at its center, interpolated with the shape functions there
    const Eigen::VectorXd FBefore    = stateOf( "deformation gradient" );
    Eigen::VectorXd       massBefore = Eigen::VectorXd::Zero( nDof ), dampingBefore = massBefore;
    particle.computeLumpedInertia( massBefore.data() );
    particle.computeLumpedDamping( dampingBefore.data() );
    Eigen::VectorXd centerBefore( nDim ), N( nNodes );
    particle.getCenterCoordinates( centerBefore.data() );
    particle.getInterpolationVectorLinearizedAboutCenter( N.data(), centerBefore.data() );
    Eigen::MatrixXd verticesBefore( nDim, nVertices );
    particle.getVertexCoordinates( verticesBefore.data() );
    Eigen::VectorXd dqAtTheCenter = Eigen::VectorXd::Zero( nDofPerNode );
    for ( int B = 0; B < nNodes; B++ )
      dqAtTheCenter += N( B ) * increment.segment( B * nDofPerNode, nDofPerNode );
    const Eigen::VectorXd du = dqAtTheCenter.head( nDim );

    // its own points move with the shape functions at its center
    for ( int v = 0; v < nVertices; v++ ) {
      Eigen::VectorXd G( nNodes );
      particle.getInterpolationVectorLinearizedAboutCenter( G.data(), verticesBefore.col( v ).data() );
      throwExceptionOnFailure( ( G - N ).cwiseAbs().maxCoeff() <= 1e-14 * N.cwiseAbs().maxCoeff(),
                               name + ": a vertex of a deactivated particle does not move with its center" );
    }

    Eigen::VectorXd forceBefore = Eigen::VectorXd::Zero( nDof );
    particle.computePhysicsKernelsExplicit( forceBefore.data() );

    // its increment: no stress (its material is not called), no force, no CWF correction, its mass and damping, the
    // momentum of the translation
    particle.updatePhysicsExplicit( increment.data(), dT, dT );
    throwExceptionOnFailure( stateOf( "stress" ).cwiseAbs().maxCoeff() == 0.0,
                             name + ": a deactivated particle has a stress" );

    Eigen::VectorXd force = Eigen::VectorXd::Zero( nDof ), mass = force, damping = force, momentum = force;
    particle.computePhysicsKernelsExplicit( force.data() );

    // its residual has changed by its stiffness times the increment: it follows the other fields and their gradients,
    // its source stays, and it describes the stiffness it has
    Eigen::MatrixXd stiffness = Eigen::MatrixXd::Zero( nDof, nDof );
    Marmot::Discretizations::Meshfree::assembleStiffness( particle, stiffness.data(), dT, dT );
    const Eigen::VectorXd expectedForce = forceBefore + stiffness * increment;
    throwExceptionOnFailure( ( force - expectedForce ).cwiseAbs().maxCoeff() <=
                               1e-10 *
                                 ( forceBefore.cwiseAbs() + stiffness.cwiseAbs() * increment.cwiseAbs() ).maxCoeff(),
                             name + ": the residual of a deactivated particle does not follow its stiffness" );
    particle.computeLumpedInertia( mass.data() );
    particle.computeLumpedDamping( damping.data() );
    particle.computeLumpedMomentum( momentum.data() );
    const auto largestOnTheDisplacementRows = [&]( const Eigen::VectorXd& v ) {
      double largest = 0.0;
      for ( int B = 0; B < nNodes; B++ )
        largest = std::max( largest, v.segment( B * nDofPerNode, nDim ).cwiseAbs().maxCoeff() );
      return largest;
    };
    throwExceptionOnFailure( largestOnTheDisplacementRows( force ) == 0.0,
                             name + ": a deactivated particle has a force" );
    if ( supportsCWF ) {
      cwfOfAFace( cwfForce, cwfTangent );
      throwExceptionOnFailure( cwfForce.cwiseAbs().maxCoeff() == 0.0 && cwfTangent.cwiseAbs().maxCoeff() == 0.0,
                               name + ": the CWF correction of a deactivated particle is not zero" );
    }
    throwExceptionOnFailure( mass == massBefore, name + ": a deactivated particle does not keep its mass" );
    throwExceptionOnFailure( damping == dampingBefore, name + ": a deactivated particle does not keep its damping" );
    const double scaleOfTheMomentum = massBefore.cwiseAbs().maxCoeff() * dqAtTheCenter.cwiseAbs().maxCoeff() / dT;
    for ( int B = 0; B < nNodes; B++ )
      for ( int k = 0; k < nDofPerNode; k++ ) {
        const int    row      = B * nDofPerNode + k;
        const double expected = mass( row ) * dqAtTheCenter( k ) / dT;
        throwExceptionOnFailure( std::abs( momentum( row ) - expected ) <= 1e-12 * scaleOfTheMomentum,
                                 Marmot::Utilities::MakeString()
                                   << name << ": the momentum of a deactivated particle in row " << row << " is "
                                   << momentum( row ) << ", not " << expected );
      }

    // no stiffness but that of the averaging of the other fields
    const Eigen::VectorXd W     = Eigen::VectorXd::Ones( nDof );
    Eigen::VectorXd       bound = Eigen::VectorXd::Zero( nDof ), boundOfDamping = bound;
    Marmot::Discretizations::Meshfree::addBoundOfAbsoluteStiffnessTimes( particle,
                                                                         W.data(),
                                                                         1,
                                                                         bound.data(),
                                                                         boundOfDamping.data(),
                                                                         dT,
                                                                         dT );
    throwExceptionOnFailure( largestOnTheDisplacementRows( bound ) == 0.0 &&
                               largestOnTheDisplacementRows( boundOfDamping ) == 0.0,
                             name + ": a deactivated particle has a stiffness" );
    throwExceptionOnFailure( nDofPerNode == nDim || bound.cwiseAbs().maxCoeff() > 0.0,
                             name + ": a deactivated particle leaves the averaging of the nonlocal fields" );

    // accepted, it has translated by Delta u, its center and its vertices, and kept its deformation gradient
    particle.acceptStateAndPosition();
    throwExceptionOnFailure( stateOf( "deformation gradient" ) == FBefore,
                             name + ": the deformation gradient of a deactivated particle changes" );
    Eigen::VectorXd centerAfter( nDim );
    particle.getCenterCoordinates( centerAfter.data() );
    Eigen::MatrixXd verticesAfter( nDim, nVertices );
    particle.getVertexCoordinates( verticesAfter.data() );
    const double size = ( verticesBefore.colwise() - centerBefore ).cwiseAbs().maxCoeff() + du.cwiseAbs().maxCoeff();
    throwExceptionOnFailure( ( centerAfter - centerBefore - du ).cwiseAbs().maxCoeff() <= 1e-13 * ( 1.0 + size ),
                             name + ": a deactivated particle does not translate with the increment at its center" );
    throwExceptionOnFailure( ( ( verticesAfter - verticesBefore ).colwise() - du ).cwiseAbs().maxCoeff() <=
                               1e-13 * ( 1.0 + size ),
                             name + ": a deactivated particle does not keep its shape" );

    // no implicit increment
    throwExceptionOnFailure( throwsLogicError( [&]() {
                               Eigen::VectorXd fInt    = Eigen::VectorXd::Zero( nDof );
                               Eigen::MatrixXd tangent = Eigen::MatrixXd::Zero( nDof, nDof );
                               particle.computePhysicsKernels( increment.data(), fInt.data(), tangent.data(), dT, dT );
                             } ),
                             name + ": a deactivated particle takes an implicit increment" );
  }

  /**
   * @brief Check that a particle that describes its stiffness (Particle::describeStiffness()) is left as it was found,
   * in the middle of an increment: advanced by @p dQ and not yet accepted, so that its state holds the increment and
   * its material point keeps the response of it, both of which the zero increment of the description would overwrite.
   * The state variables, the bound of two descriptions in a row (addBoundOfAbsoluteStiffnessTimes()) and the explicit
   * internal force before and after a description, which reads the response the material point keeps, must be equal to
   * the last bit; also after a description whose visitor throws.
   * @param name The name of the particle, for the messages.
   * @param particle The particle, with kernel functions assigned.
   * @param stateVars Its state variables.
   * @param dQ The increment of its nodes, node-wise.
   * @throws std::runtime_error (throwExceptionOnFailure()) if the description changes the particle.
   */
  inline void checkDescribingTheStiffnessLeavesTheParticleUnchanged(
    const std::string&                           name,
    Marmot::Discretizations::Meshfree::Particle& particle,
    const std::vector< double >&                 stateVars,
    const Eigen::VectorXd&                       dQ )
  {
    const auto nDof = dQ.size();
    particle.updatePhysicsExplicit( dQ.data(), 1.0, 1.0 );

    const auto forceAndBound = [&]() {
      Eigen::VectorXd force = Eigen::VectorXd::Zero( nDof );
      particle.computePhysicsKernelsExplicit( force.data() );
      const Eigen::VectorXd W     = Eigen::VectorXd::Ones( nDof );
      Eigen::VectorXd       bound = Eigen::VectorXd::Zero( nDof ), boundOfDamping = bound;
      Marmot::Discretizations::Meshfree::addBoundOfAbsoluteStiffnessTimes( particle,
                                                                           W.data(),
                                                                           1,
                                                                           bound.data(),
                                                                           boundOfDamping.data(),
                                                                           1.0,
                                                                           1.0 );
      return std::make_pair( force, Eigen::VectorXd( bound + boundOfDamping ) );
    };

    const std::vector< double > stateBefore   = stateVars;
    const auto [forceBefore, boundBefore]     = forceAndBound();
    const std::vector< double > stateAfterOne = stateVars;
    const auto [forceAfterOne, boundAfterOne] = forceAndBound();
    const std::vector< double > stateAfterTwo = stateVars;

    throwExceptionOnFailure( stateAfterOne == stateBefore && stateAfterTwo == stateBefore,
                             name + ": describing the stiffness changes the state variables" );
    throwExceptionOnFailure( forceAfterOne == forceBefore,
                             name + ": describing the stiffness changes the internal force that follows it" );
    throwExceptionOnFailure( boundAfterOne == boundBefore,
                             name + ": a second description of the stiffness differs from the first" );

    // a visitor that throws at the first node, after the evaluation of the material point: put back all the same
    struct ThrowingVisitor : Marmot::Discretizations::Meshfree::StiffnessVisitor {
      void visitShapeFunctions( int, int, int, const double*, const double*, const double* ) override {}
      void visitStiffnessOfNode( int, const double*, const double*, const double* ) override
      {
        throw std::runtime_error( "the visitor refuses the node" );
      }
    } throwing;
    bool thrown = false;
    try {
      particle.describeStiffness( throwing, 1.0, 1.0 );
    }
    catch ( const std::runtime_error& ) {
      thrown = true;
    }
    Eigen::VectorXd forceAfterThrow = Eigen::VectorXd::Zero( nDof );
    particle.computePhysicsKernelsExplicit( forceAfterThrow.data() );
    throwExceptionOnFailure( thrown && stateVars == stateBefore && forceAfterThrow == forceBefore,
                             name + ": a description that throws does not leave the particle as it was" );
  }

  /**
   * @brief Check updateShapeFunctions() of a particle that has moved: it evaluates the shape functions anew, and it
   * evaluates the same as assigning the same kernel functions again.
   * @details The particle is advanced by the increment @p dQ and accepted (acceptStateAndPosition()), so that it moves,
   * keeping its kernel functions. The residual and the tangent of the trial increment @p dQ (computePhysicsKernels())
   * are then compared, after updateShapeFunctions() and after assignMeshfreeKernelFunctions() with @p kernelFunctions,
   * to the last bit; and with the residual before the update, which is of the shape functions of the old configuration
   * and must differ. The state variables are restored after every trial.
   * @param name The name of the particle, for the messages.
   * @param particle The particle, with @p kernelFunctions assigned.
   * @param kernelFunctions Its kernel functions.
   * @param stateVars Its state variables.
   * @param dQ An increment of its nodes, node-wise.
   * @throws std::runtime_error (throwExceptionOnFailure()) if the update does not evaluate the shape functions anew,
   * or evaluates other ones than the assignment.
   */
  inline void checkUpdatingTheShapeFunctionsEqualsAssigningTheKernelFunctionsAgain(
    const std::string&                                                             name,
    Marmot::Discretizations::Meshfree::Particle&                                   particle,
    const std::vector< const Marmot::Discretizations::Meshfree::KernelFunction* >& kernelFunctions,
    std::vector< double >&                                                         stateVars,
    const Eigen::VectorXd&                                                         dQ )
  {
    const auto nDof      = dQ.size();
    const auto increment = [&]() {
      Eigen::VectorXd residual = Eigen::VectorXd::Zero( nDof );
      Eigen::MatrixXd tangent  = Eigen::MatrixXd::Zero( nDof, nDof );
      particle.computePhysicsKernels( dQ.data(), residual.data(), tangent.data(), 1.0, 1.0 );
      return std::make_pair( residual, tangent );
    };
    const auto residualAndTangent = [&]() {
      const std::vector< double > accepted = stateVars;
      const auto                  result   = increment();
      stateVars                            = accepted;
      return result;
    };

    increment();
    particle.acceptStateAndPosition();

    const Eigen::VectorXd residualOfTheOldConfiguration = residualAndTangent().first;
    particle.updateShapeFunctions();
    const auto [residualUpdated, tangentUpdated] = residualAndTangent();
    particle.assignMeshfreeKernelFunctions( kernelFunctions );
    const auto [residualAssigned, tangentAssigned] = residualAndTangent();

    throwExceptionOnFailure( residualUpdated != residualOfTheOldConfiguration,
                             name + ": updateShapeFunctions() does not evaluate the shape functions anew" );
    throwExceptionOnFailure( residualUpdated == residualAssigned && tangentUpdated == tangentAssigned,
                             name + ": updateShapeFunctions() evaluates other shape functions than assigning the same "
                                    "kernel functions again" );
  }

  /**
   * @brief Check the stabilization of a V-NSNI particle (NSNI::ViscousStressGradient), a damping.
   * @details At given nodal velocities:
   *  - the force does not depend on the size of the time increment, and is the same in the implicit and in the explicit
   *    scheme;
   *  - without a relaxation time, the explicit scheme takes @f$ h / c @f$, and the implicit scheme refuses the
   * particle;
   *  - the state `NSNI work` is the work of the mean of the forces at both ends of the increments, and positive;
   *  - a particle that is given the state variables of another one (a checkpoint) continues as that one;
   *  - in a strongly deformed state, the damping matrix has no negative eigenvalue: no velocity gets energy from it.
   * @tparam Setup The test's particle with its kernel functions: `particle`, `stateVars`, `assignKernels()`,
   * `trial( dQ, dT )` (a pair, the force first) and `accept( dQ, dT )`.
   * @param[in] name Name of the particle, for the messages.
   * @param[in] makeSetup A new, undeformed particle of a relaxation time (none: the particle's own).
   * @param[in] velocities Nodal velocities, small enough that the increments of 1e-6 stay linear, and large enough that
   * the increment of the time 1 changes the tangent of the material.
   * @param[in] timeOfWave The time @f$ h / c @f$ of the particle.
   */
  template < typename Setup >
  void checkStabilizationIsADamping(
    const std::string&                                                          name,
    const std::function< std::unique_ptr< Setup >( std::optional< double > ) >& makeSetup,
    const Eigen::VectorXd&                                                      velocities,
    double                                                                      timeOfWave )
  {
    const double dT    = 1e-6;
    auto         force = [&]( std::optional< double > relaxationTime, double timeIncrement, bool isExplicit ) {
      const std::unique_ptr< Setup > s  = makeSetup( relaxationTime );
      const Eigen::VectorXd          dQ = velocities * timeIncrement;
      if ( !isExplicit )
        return Eigen::VectorXd( s->trial( dQ, timeIncrement ).first );
      return explicitForceAfterIncrement( *s->particle, dQ, timeIncrement );
    };
    auto stabilization = [&]( std::optional< double > relaxationTime, double timeIncrement, bool isExplicit ) {
      return Eigen::VectorXd( force( relaxationTime, timeIncrement, isExplicit ) -
                              force( 0.0, timeIncrement, isExplicit ) );
    };
    const Eigen::VectorXd ofUnitTime = stabilization( 1.0, dT, false );
    auto                  check = [&]( const Eigen::VectorXd& f, const Eigen::VectorXd& expected, const char* what ) {
      const double error = ( f - expected ).norm() / expected.norm();
      throwExceptionOnFailure( error < 1e-3, Marmot::Utilities::MakeString() << name << ": " << what << ", " << error );
    };
    check( stabilization( 1.0, 0.1 * dT, false ), ofUnitTime, "the damping depends on the time increment" );
    check( stabilization( 1.0, dT, true ), ofUnitTime, "the damping of the explicit scheme is another one" );
    check( stabilization( std::nullopt, dT, true ), timeOfWave * ofUnitTime, "the relaxation time is not h / c" );
    throwExceptionOnFailure( throwsLogicError( [&]() { force( std::nullopt, dT, false ); } ),
                             name + ": the implicit scheme takes a particle without a relaxation time" );

    // from rest, the first increment does half the work of the ones that follow
    const std::unique_ptr< Setup > s     = makeSetup( 1.0 );
    const double                   power = ofUnitTime.dot( velocities );
    throwExceptionOnFailure( power > 0.0, name + ": the damping creates energy" );
    for ( const double halves : { 1.0, 3.0 } ) {
      s->accept( velocities * dT, dT );
      const double work = *s->particle->getStateView( "NSNI work", 0 ).stateLocation;
      throwExceptionOnFailure( std::abs( work / ( 0.5 * halves * power * dT ) - 1.0 ) < 1e-3,
                               Marmot::Utilities::MakeString() << name << ": the work of the damping is " << work );
    }

    // large increments, so that the tangent of the last accepted state is another one than the undeformed one
    s->accept( velocities, 1.0 );
    const std::unique_ptr< Setup > resumed = makeSetup( 1.0 );
    std::copy( s->stateVars.begin(), s->stateVars.end(), resumed->stateVars.begin() );
    resumed->particle->acceptStateAndPosition();
    resumed->assignKernels();
    const Eigen::VectorXd next = 0.5 * velocities.reverse();
    throwExceptionOnFailure( resumed->trial( next, 1.0 ).first == s->trial( next, 1.0 ).first,
                             name + ": a particle resumed from its state variables is another one" );

    const std::unique_ptr< Setup > undamped = makeSetup( 0.0 );
    std::copy( s->stateVars.begin(), s->stateVars.end(), undamped->stateVars.begin() );
    undamped->particle->acceptStateAndPosition();
    undamped->assignKernels();
    const Eigen::VectorXd rest        = Eigen::VectorXd::Zero( velocities.size() );
    const Eigen::MatrixXd damping     = s->trial( rest, 1.0 ).second - undamped->trial( rest, 1.0 ).second;
    const Eigen::VectorXd eigenvalues = Eigen::SelfAdjointEigenSolver< Eigen::MatrixXd >(
                                          0.5 * ( damping + damping.transpose() ) )
                                          .eigenvalues();
    throwExceptionOnFailure( eigenvalues.maxCoeff() > 0.0 && eigenvalues.minCoeff() > -1e-10 * eigenvalues.maxCoeff(),
                             Marmot::Utilities::MakeString()
                               << name << ": the damping matrix has the eigenvalue " << eigenvalues.minCoeff()
                               << ", the largest one is " << eigenvalues.maxCoeff() );
  }

  /**
   * @brief Check the material tangent that damps a V-NSNI particle (NSNI::ViscousStressGradient), for a finite
   * increment of the undeformed particle that changes the tangent of its material.
   * @details With the property "NSNI current tangent" set to
   *  - 1: the force and the damping that bounds the critical time step do not depend on the tangent of the last
   *    accepted state; the implicit force is the explicit one.
   *  - 0: the bound follows the tangent of the last accepted state. The force is another one, and is the same as
   *    soon as this tangent is replaced by that of the current state.
   *
   * Not set, the explicit scheme takes the current tangent, and the implicit scheme refuses the particle.
   * @tparam nDim Spatial dimension.
   * @tparam Setup See checkStabilizationIsADamping().
   * @param[in] name Name of the particle, for the messages.
   * @param[in] makeSetup A new, undeformed particle with the given value of the property (none: not set).
   * @param[in] dQ Nodal increments.
   */
  template < int nDim, typename Setup >
  void checkMaterialTangentOfTheDamping(
    const std::string&                                                          name,
    const std::function< std::unique_ptr< Setup >( std::optional< double > ) >& makeSetup,
    const Eigen::VectorXd&                                                      dQ )
  {
    using Tangent  = Eigen::Matrix< double, nDim * nDim * nDim, nDim, Eigen::RowMajor >; // C_ijmM at ( ijm, M )
    using Tangents = Eigen::Map< Tangent >;

    auto acceptedTangent = []( Setup& s ) {
      return Tangents( s.particle->getStateView( "NSNI tangent", 0 ).stateLocation );
    };
    auto boundOfDamping = [&]( Setup& s ) {
      const Eigen::VectorXd W           = Eigen::VectorXd::Ones( dQ.size() );
      Eigen::VectorXd       ofStiffness = Eigen::VectorXd::Zero( dQ.size() ), ofDamping = ofStiffness;
      Marmot::Discretizations::Meshfree::addBoundOfAbsoluteStiffnessTimes( *s.particle,
                                                                           W.data(),
                                                                           1,
                                                                           ofStiffness.data(),
                                                                           ofDamping.data(),
                                                                           1.0,
                                                                           1.0 );
      return ofDamping;
    };

    // damped with the current tangent: without the tangent of the last accepted state, nothing changes
    const std::unique_ptr< Setup > withCurrent = makeSetup( 1.0 ), withZeroAcceptedTangent = makeSetup( 1.0 );
    acceptedTangent( *withZeroAcceptedTangent ).setZero();
    const Eigen::VectorXd damping = boundOfDamping( *withCurrent );
    throwExceptionOnFailure( damping.maxCoeff() > 0.0, name + ": the particle has no damping" );
    throwExceptionOnFailure( boundOfDamping( *withZeroAcceptedTangent ) == damping,
                             name + ": the bound of the damping depends on the tangent of the last accepted state" );
    const Eigen::VectorXd force = explicitForceAfterIncrement( *withCurrent->particle, dQ, 1.0 );
    throwExceptionOnFailure( explicitForceAfterIncrement( *withZeroAcceptedTangent->particle, dQ, 1.0 ) == force,
                             name + ": the damping depends on the tangent of the last accepted state" );
    throwExceptionOnFailure( ( makeSetup( 1.0 )->trial( dQ ).first - force ).norm() < 1e-10 * force.norm(),
                             name + ": the implicit damping with the current tangent is not the explicit one" );

    const std::unique_ptr< Setup > byDefault = makeSetup( std::nullopt );
    throwExceptionOnFailure( throwsLogicError( [&]() { byDefault->trial( dQ ); } ),
                             name + ": the implicit scheme takes a particle without the choice of the tangent" );
    throwExceptionOnFailure( explicitForceAfterIncrement( *byDefault->particle, dQ, 1.0 ) == force,
                             name + ": the default is not the current tangent" );

    // the tangent of the current state: the increment has left it in the state variables. Its last index is
    // referred to the start of the increment, C_ijml dY_M / dx_l; the particle was undeformed, so its deformation
    // gradient is that of the increment
    withCurrent->particle->acceptStateAndPosition();
    const Marmot::Utilities::StateView F = withCurrent->particle->getStateView( "deformation gradient", 0 );
    throwExceptionOnFailure( F.stateSize == 9, name + ": the deformation gradient is not a 3 x 3 state" );
    const Eigen::Matrix3d dx_dY = Eigen::Map< const Eigen::Matrix< double, 3, 3, Eigen::RowMajor > >( F.stateLocation );
    const Eigen::Matrix< double, nDim, nDim > dY_dx          = dx_dY.topLeftCorner( nDim, nDim ).inverse();
    const Tangent                             currentTangent = acceptedTangent( *withCurrent ) * dY_dx.transpose();

    const std::unique_ptr< Setup > withLastAccepted = makeSetup( 0.0 );
    const std::unique_ptr< Setup > undamped         = makeSetup( 0.0 );
    acceptedTangent( *undamped ).setZero();
    throwExceptionOnFailure( boundOfDamping( *withLastAccepted ).maxCoeff() > 0.0 &&
                               boundOfDamping( *undamped ).maxCoeff() == 0.0,
                             name +
                               ": the bound of the damping does not follow the tangent of the last accepted state" );
    throwExceptionOnFailure( ( currentTangent - acceptedTangent( *withLastAccepted ) ).norm() >
                               1e-3 * currentTangent.norm(),
                             name + ": the increment does not change the tangent, so this check tests nothing" );
    throwExceptionOnFailure( ( withLastAccepted->trial( dQ ).first - force ).norm() > 1e-6 * force.norm(),
                             name + ": the particle is not damped with the tangent of the last accepted state" );
    acceptedTangent( *withLastAccepted ) = currentTangent;
    const double error                   = ( withLastAccepted->trial( dQ ).first - force ).norm() / force.norm();
    throwExceptionOnFailure( error < 1e-10,
                             Marmot::Utilities::MakeString()
                               << name << ": the particle is not damped with the tangent of the current state, "
                               << error );
  }

  /**
   * @brief Check the stabilization of an NSNI particle (NSNI::SummedStressGradientOfDeformation), a stiffness: its
   * force after a deformation does not depend on the number of increments, and the deformation taken back leaves
   * neither force nor work.
   * @tparam Setup See checkStabilizationIsADamping().
   * @param[in] name Name of the particle, for the messages.
   * @param[in] makeSetup A new, undeformed particle: with its stabilization (true) or the same without it (false).
   * @param[in] dQ Nodal increments, small enough to stay linear.
   */
  template < typename Setup >
  void checkStabilizationIsAStiffness( const std::string&                                       name,
                                       const std::function< std::unique_ptr< Setup >( bool ) >& makeSetup,
                                       const Eigen::VectorXd&                                   dQ )
  {
    // the force of the last increment, after the others were accepted; with the work of all of them
    auto stabilization = [&]( const std::vector< double >& increments ) {
      Eigen::VectorXd f[2];
      double          work = 0.0;
      for ( const bool stabilized : { false, true } ) {
        const std::unique_ptr< Setup > s = makeSetup( stabilized );
        for ( size_t i = 0; i + 1 < increments.size(); i++ )
          s->accept( increments[i] * dQ );
        f[stabilized] = s->trial( increments.back() * dQ ).first;
        if ( stabilized ) {
          s->accept( increments.back() * dQ );
          work = *s->particle->getStateView( "NSNI work", 0 ).stateLocation;
        }
      }
      return std::make_pair( Eigen::VectorXd( f[1] - f[0] ), work );
    };
    const auto [force, work]             = stabilization( { 1.0 } );
    const auto [forceOfFour, workOfFour] = stabilization( { 0.1, 0.4, 0.2, 0.3 } );
    const auto [forceBack, workBack]     = stabilization( { 0.5, 0.5, -1.0 } );

    throwExceptionOnFailure( force.dot( dQ ) > 0.0 && std::abs( work / ( 0.5 * force.dot( dQ ) ) - 1.0 ) < 1e-3,
                             Marmot::Utilities::MakeString() << name << ": the work of the stabilization is " << work );
    throwExceptionOnFailure( ( forceOfFour - force ).norm() < 1e-3 * force.norm() &&
                               std::abs( workOfFour - work ) < 1e-3 * work,
                             name + ": the stabilization depends on the number of increments" );
    throwExceptionOnFailure( forceBack.norm() < 1e-3 * force.norm() && std::abs( workBack ) < 1e-3 * work,
                             name + ": the stabilization does not unload" );
  }

} // namespace Marmot::Testing
