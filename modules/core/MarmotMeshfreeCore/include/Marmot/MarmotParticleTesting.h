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
#include <Eigen/Core>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

/**
 * @brief Helpers for the tests of particles.
 */
namespace Marmot::Testing {

  /**
   * @brief Check the bound of @f$ |\boldsymbol{K}|\, \boldsymbol{W} @f$ of a particle
   * (Marmot::Discretizations::Meshfree::addBoundOfAbsoluteStiffnessTimes()) against its stiffness @f$ \boldsymbol{K}
   * @f$: the bound never lies below @f$ |\boldsymbol{K}|\, \boldsymbol{W} @f$, and the largest entry of each column
   * (what the Collatz-Wielandt bound takes) is at most @p maxOverestimate times the exact one. The stiffness the
   * particle describes, assembled (Marmot::Discretizations::Meshfree::assembleStiffness()), is @p K.
   * @param name The name of the particle, for the messages.
   * @param particle The particle, at the state of @p K.
   * @param K The stiffness of the particle at a zero increment, column-major, nDof x nDof.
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
    const int       nColumns = static_cast< int >( W.cols() );
    Eigen::MatrixXd bound    = Eigen::MatrixXd::Zero( W.rows(), nColumns );
    Marmot::Discretizations::Meshfree::addBoundOfAbsoluteStiffnessTimes( particle,
                                                                         W.data(),
                                                                         nColumns,
                                                                         bound.data(),
                                                                         1.0,
                                                                         1.0 );

    Eigen::MatrixXd assembled = Eigen::MatrixXd::Zero( K.rows(), K.cols() );
    Marmot::Discretizations::Meshfree::assembleStiffness( particle, assembled.data(), 1.0, 1.0 );
    throwExceptionOnFailure( ( assembled - K ).cwiseAbs().maxCoeff() <= 1e-13 * K.cwiseAbs().maxCoeff(),
                             name + ": the assembled stiffness is not the tangent of a zero increment" );

    const Eigen::MatrixXd exact = K.cwiseAbs() * W;
    for ( int c = 0; c < nColumns; c++ ) {
      const double largest = exact.col( c ).maxCoeff();
      throwExceptionOnFailure( ( bound.col( c ) - exact.col( c ) ).minCoeff() >= -1e-12 * largest,
                               Marmot::Utilities::MakeString()
                                 << name << ": the bound of |K| W lies below it in column " << c );
      const double overestimate = bound.col( c ).maxCoeff() / largest;
      throwExceptionOnFailure( overestimate <= maxOverestimate,
                               Marmot::Utilities::MakeString()
                                 << name << ": the bound of |K| W overestimates its largest entry of column " << c
                                 << " by " << overestimate );
    }
  }

  /**
   * @brief Check a deactivated particle (Particle::deactivate()) in an explicit increment. The particle, active and
   * with kernel functions assigned, is advanced by @p deformingIncrement and accepted, so that its deformation is not
   * the identity, and deactivated; then it is advanced by @p increment over @p dT and accepted, with the shape
   * functions it has. Its state says `deactivated`; it adds no internal force and describes no stiffness (the bound of
   * its absolute stiffness is zero); a CWF correction on its face (`CWFCORRECTION`, if it supports one), the traction
   * of its own stress, adds nothing, while that of the deformed active particle does; it keeps its lumped inertia and
   * its lumped damping; it moves rigidly with its center, by
   * @f$ \Delta\boldsymbol{u} = N_B\,\Delta\boldsymbol{q}_B @f$ with the shape functions at the center, its vertices
   * as its center (so its shape is kept); its lumped momentum is its lumped inertia times @f$ \Delta\boldsymbol{u} /
   * \Delta t @f$ on the rows of the first @f$ n_\mathrm{dim} @f$ dofs of a node, and zero on the rows of every other
   * field, which it carries unchanged; its own points move with the shape functions at its center
   * (getInterpolationVectorLinearizedAboutCenter()); and it refuses an implicit increment.
   * @param name The name of the particle, for the messages.
   * @param particle The particle.
   * @param deformingIncrement An increment of its nodes, node-wise, that deforms it.
   * @param increment An increment of its nodes, node-wise, with a gradient, taken while it is deactivated.
   * @param dT The time increment of @p increment.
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

    // the CWF correction of a face, the traction of the particle's own stress, with its tangent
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

    particle.updatePhysicsExplicit( deformingIncrement.data(), dT, dT );
    // the deformed active particle has a stress, so that the check of the deactivated particle below engages
    if ( supportsCWF ) {
      cwfOfAFace( cwfForce, cwfTangent );
      throwExceptionOnFailure( cwfForce.cwiseAbs().maxCoeff() > 0.0,
                               name + ": the CWF correction of a deformed active particle is zero" );
    }
    particle.acceptStateAndPosition();
    throwExceptionOnFailure( !particle.isDeactivated() &&
                               particle.getStateView( "deactivated", 0 ).stateLocation[0] == 0,
                             name + ": a particle starts active" );
    particle.deactivate();
    throwExceptionOnFailure( particle.isDeactivated() &&
                               particle.getStateView( "deactivated", 0 ).stateLocation[0] == 1,
                             name + ": the state of a deactivated particle says so" );

    Eigen::VectorXd massBefore = Eigen::VectorXd::Zero( nDof ), dampingBefore = massBefore;
    particle.computeLumpedInertia( massBefore.data() );
    particle.computeLumpedDamping( dampingBefore.data() );
    Eigen::VectorXd centerBefore( nDim ), N( nNodes );
    particle.getCenterCoordinates( centerBefore.data() );
    particle.getInterpolationVectorLinearizedAboutCenter( N.data(), centerBefore.data() );
    Eigen::MatrixXd verticesBefore( nDim, nVertices );
    particle.getVertexCoordinates( verticesBefore.data() );

    // the increment interpolated at the center
    Eigen::VectorXd du = Eigen::VectorXd::Zero( nDim );
    for ( int B = 0; B < nNodes; B++ )
      du += N( B ) * increment.segment( B * nDofPerNode, nDim );

    // its own points move with the shape functions at its center
    for ( int v = 0; v < nVertices; v++ ) {
      Eigen::VectorXd G( nNodes );
      particle.getInterpolationVectorLinearizedAboutCenter( G.data(), verticesBefore.col( v ).data() );
      throwExceptionOnFailure( ( G - N ).cwiseAbs().maxCoeff() <= 1e-14 * N.cwiseAbs().maxCoeff(),
                               name + ": a vertex of a deactivated particle does not move with its center" );
    }

    particle.updatePhysicsExplicit( increment.data(), dT, dT );

    Eigen::VectorXd force = Eigen::VectorXd::Zero( nDof ), mass = force, damping = force, momentum = force;
    particle.computePhysicsKernelsExplicit( force.data() );
    particle.computeLumpedInertia( mass.data() );
    particle.computeLumpedDamping( damping.data() );
    particle.computeLumpedMomentum( momentum.data() );
    throwExceptionOnFailure( force.cwiseAbs().maxCoeff() == 0.0, name + ": a deactivated particle has a force" );
    throwExceptionOnFailure( mass == massBefore, name + ": a deactivated particle does not keep its mass" );
    throwExceptionOnFailure( damping == dampingBefore, name + ": a deactivated particle does not keep its damping" );
    if ( supportsCWF ) {
      cwfOfAFace( cwfForce, cwfTangent );
      throwExceptionOnFailure( cwfForce.cwiseAbs().maxCoeff() == 0.0 && cwfTangent.cwiseAbs().maxCoeff() == 0.0,
                               name + ": the CWF correction of a deactivated particle is not zero" );
    }
    const double scaleOfTheMomentum = massBefore.cwiseAbs().maxCoeff() * du.cwiseAbs().maxCoeff() / dT;
    for ( int B = 0; B < nNodes; B++ )
      for ( int k = 0; k < nDofPerNode; k++ ) {
        const int    row      = B * nDofPerNode + k;
        const double expected = k < nDim ? mass( row ) * du( k ) / dT : 0.0;
        throwExceptionOnFailure( std::abs( momentum( row ) - expected ) <= 1e-12 * scaleOfTheMomentum,
                                 Marmot::Utilities::MakeString()
                                   << name << ": the momentum of a deactivated particle in row " << row << " is "
                                   << momentum( row ) << ", not " << expected );
      }

    const Eigen::VectorXd W     = Eigen::VectorXd::Ones( nDof );
    Eigen::VectorXd       bound = Eigen::VectorXd::Zero( nDof );
    Marmot::Discretizations::Meshfree::addBoundOfAbsoluteStiffnessTimes( particle, W.data(), 1, bound.data(), dT, dT );
    throwExceptionOnFailure( bound.cwiseAbs().maxCoeff() == 0.0, name + ": a deactivated particle has a stiffness" );

    particle.acceptStateAndPosition();
    Eigen::VectorXd centerAfter( nDim );
    particle.getCenterCoordinates( centerAfter.data() );
    Eigen::MatrixXd verticesAfter( nDim, nVertices );
    particle.getVertexCoordinates( verticesAfter.data() );
    const double size = ( verticesBefore.colwise() - centerBefore ).cwiseAbs().maxCoeff() + du.cwiseAbs().maxCoeff();
    throwExceptionOnFailure( ( centerAfter - centerBefore - du ).cwiseAbs().maxCoeff() <= 1e-13 * ( 1.0 + size ),
                             name + ": a deactivated particle does not move with the increment at its center" );
    throwExceptionOnFailure( ( ( verticesAfter - verticesBefore ).colwise() - du ).cwiseAbs().maxCoeff() <=
                               1e-13 * ( 1.0 + size ),
                             name + ": a deactivated particle does not keep its shape" );

    bool refused = false;
    try {
      Eigen::VectorXd fInt    = Eigen::VectorXd::Zero( nDof );
      Eigen::MatrixXd tangent = Eigen::MatrixXd::Zero( nDof, nDof );
      particle.computePhysicsKernels( increment.data(), fInt.data(), tangent.data(), dT, dT );
    }
    catch ( const std::logic_error& ) {
      refused = true;
    }
    throwExceptionOnFailure( refused, name + ": a deactivated particle takes an implicit increment" );
  }

  /**
   * @brief Check that a particle that describes its stiffness (Particle::describeStiffness()) is left as it was found,
   * in the middle of an increment: advanced by @p dQ and not yet accepted, so that its state holds the increment and
   * its material point keeps the response of it, both of which the zero increment of the description would overwrite.
   * The state variables, the bound of two descriptions in a row (addBoundOfAbsoluteStiffnessTimes()) and, for a
   * particle with the explicit path, the internal force before and after a description, which reads the response the
   * material point keeps, must be equal to the last bit; also after a description whose visitor throws.
   * @param name The name of the particle, for the messages.
   * @param particle The particle, with kernel functions assigned.
   * @param stateVars Its state variables.
   * @param dQ The increment of its nodes, node-wise.
   * @param explicitPath Whether the particle has the explicit path: it is advanced by updatePhysicsExplicit() and its
   * explicit internal force is compared; else it is advanced by computePhysicsKernels().
   * @throws std::runtime_error (throwExceptionOnFailure()) if the description changes the particle.
   */
  inline void checkDescribingTheStiffnessLeavesTheParticleUnchanged(
    const std::string&                           name,
    Marmot::Discretizations::Meshfree::Particle& particle,
    const std::vector< double >&                 stateVars,
    const Eigen::VectorXd&                       dQ,
    bool                                         explicitPath )
  {
    const auto nDof = dQ.size();
    if ( explicitPath )
      particle.updatePhysicsExplicit( dQ.data(), 1.0, 1.0 );
    else {
      Eigen::VectorXd force   = Eigen::VectorXd::Zero( nDof );
      Eigen::MatrixXd tangent = Eigen::MatrixXd::Zero( nDof, nDof );
      particle.computePhysicsKernels( dQ.data(), force.data(), tangent.data(), 1.0, 1.0 );
    }

    const auto forceAndBound = [&]() {
      Eigen::VectorXd force = Eigen::VectorXd::Zero( nDof );
      if ( explicitPath )
        particle.computePhysicsKernelsExplicit( force.data() );
      const Eigen::VectorXd W     = Eigen::VectorXd::Ones( nDof );
      Eigen::VectorXd       bound = Eigen::VectorXd::Zero( nDof );
      Marmot::Discretizations::Meshfree::addBoundOfAbsoluteStiffnessTimes( particle,
                                                                           W.data(),
                                                                           1,
                                                                           bound.data(),
                                                                           1.0,
                                                                           1.0 );
      return std::make_pair( force, bound );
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
    if ( explicitPath )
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

} // namespace Marmot::Testing
