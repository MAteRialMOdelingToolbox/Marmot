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
 * Alexandros Stathas alexandros.stathas@boku.ac.at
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

#include "Marmot/MarmotStabilizedPressureInterfaceMaterialHypoElastic.h"

#include "Marmot/MarmotExceptions.h"
#include "Marmot/MarmotMath.h"
#include "Marmot/MarmotTensor.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <optional>
#include <stdexcept>

namespace {

  /// maximum number of iterations of the local Newton solve for the normal-gradient jump
  constexpr int maxLocalIterations = 40;

  /// maximum number of trials of the line search of the local Newton solve
  constexpr int maxLineSearchTrials = 12;

  /// tolerance of the relative traction mismatch of the local Newton solve
  constexpr double localTolerance = 1.0e-10;

} // namespace

namespace Marmot::Materials {

  StabilizedPressureInterfaceMaterialHypoElastic::StabilizedPressureInterfaceMaterialHypoElastic(
    const std::string& materialName,
    const double*      matProperties_,
    int                nMaterialProperties_,
    int                materialNumber_ )
    : TwoFaceInterfaceMaterialHypoElastic( materialName, matProperties_, nMaterialProperties_, materialNumber_ )
  {
    const double E  = materialProperties[0];
    const double nu = materialProperties[1];

    if ( std::abs( 1.0 - 2.0 * nu ) < 1.0e-12 ) {
      throw std::invalid_argument( "StabilizedPressureInterfaceMaterialHypoElastic: nu = 0.5 (K infinite) is not "
                                   "supported." );
    }
    bulkModulus = E / ( 3.0 * ( 1.0 - 2.0 * nu ) );

    stateLayout.add( "pressure", 1 );
    stateLayout.finalize();
  }

  void StabilizedPressureInterfaceMaterialHypoElastic::computeStress( State&               state,
                                                                      Tangents&            tangents,
                                                                      const Deformation&   deformation,
                                                                      const TimeIncrement& timeIncrement )
  {
    const Layer              layer( deformation, h );
    const Matrix3x9RowMajor& Rt = layer.Rt;
    const Matrix9x3RowMajor& Bn = layer.Bn;
    // the deviatoric projector and the identity, both acting on tensors stored row by row; the projector is symmetric
    // in both index pairs, so the column-major storage of dDeviatoricStress_dStress is its row-wise matrix
    static const Matrix9dRowMajor Pdev = Eigen::Map< const Marmot::Math::Matrix9d >(
      Marmot::Math::Tensors::dDeviatoricStress_dStress.data() );
    static const Vector9d eI = Eigen::Map< const Vector9d >( Matrix3dRowMajor::Identity().eval().data() );

    double*      pressureStore = stateLayout.getPtr( state.stateVars, "pressure" );
    const double pressureTotal = pressureStore[0] + deformation.dPressure;

    struct LocalEvaluation {
      FaceTrials faces;
      Vector3d   r;
      double     rNorm = 0.0;
    };

    // The equilibrated stress is dev(sigma) - p I. The term -p I cancels in the difference of the two faces, so the
    // traction mismatch is that of the deviators.
    auto evaluateLocal = [&]( const Vector3d& zTrial ) {
      LocalEvaluation evaluation;
      evaluation.faces             = evaluateFaces( layer, zTrial, state.stateVars, timeIncrement );
      const Vector9d deviatorPlus  = Pdev * Eigen::Map< const Vector9d >( evaluation.faces.plus.stress.data() );
      const Vector9d deviatorMinus = Pdev * Eigen::Map< const Vector9d >( evaluation.faces.minus.stress.data() );
      evaluation.r                 = Rt * ( deviatorPlus - deviatorMinus );
      evaluation.rNorm             = evaluation.r.norm() /
                         std::max( 1.0, std::max( ( Rt * deviatorPlus ).norm(), ( Rt * deviatorMinus ).norm() ) );
      return evaluation;
    };
    auto rNorm = []( const LocalEvaluation& e ) { return e.rNorm; };

    // z enters the strain of both faces as an increment, like gBar, so the solve starts from zero. The committed z of
    // the previous increment is not a starting guess for this one: at a load reversal it has the wrong sign, and at a
    // zero increment it is applied as a strain increment to faces that should not move.
    Vector3d        z         = Vector3d::Zero();
    LocalEvaluation current   = evaluateLocal( z );
    bool            converged = current.rNorm <= localTolerance;

    for ( int iteration = 0; iteration < maxLocalIterations && !converged; ++iteration ) {
      const Matrix3dRowMajor Qplus  = Rt * ( Pdev * current.faces.plus.CFull ) * Bn;
      const Matrix3dRowMajor Qminus = Rt * ( Pdev * current.faces.minus.CFull ) * Bn;
      const Matrix3dRowMajor Qavg   = 0.5 * ( Qplus + Qminus );
      const Vector3d         dz     = Qavg.fullPivLu().solve( -current.r );

      auto step = Marmot::Math::backtrackingLineSearch(
        [&]( double stepLength ) { return std::optional< LocalEvaluation >( evaluateLocal( z + stepLength * dz ) ); },
        rNorm,
        current.rNorm,
        localTolerance,
        maxLineSearchTrials );

      // without an accepted step, the smallest trial step is taken nevertheless
      z += step.stepLength * dz;
      current   = step.accepted ? std::move( step.evaluation ) : evaluateLocal( z );
      converged = current.rNorm <= localTolerance;
    }

    if ( !converged ) {
      throw Marmot::Utilities::StressUpdateFailed( "StabilizedPressureInterfaceMaterialHypoElastic: local "
                                                   "traction-equilibrium solve did not converge." );
    }

    const FaceTrials& faces = current.faces;
    commitFaces( state.stateVars, z, faces );
    pressureStore[0] = pressureTotal;

    // the tangents of the deviatoric stress
    const Matrix9dRowMajor CTplus  = Pdev * faces.plus.CFull;
    const Matrix9dRowMajor CTminus = Pdev * faces.minus.CFull;

    const Matrix3dRowMajor   Qavg   = 0.5 * ( Rt * ( CTplus + CTminus ) * Bn );
    const CondensationBlocks blocks = condensationBlocks( layer, CTplus, CTminus );
    const Matrix21dRowMajor  Kcond  = blocks.px - blocks.pz * Qavg.fullPivLu().solve( blocks.rx );
    writeTangents( Kcond, tangents );

    // generalized stress of the equilibrated stress dev(sigma) - p I
    const Vector9d stressPlusTilde = Pdev * Eigen::Map< const Vector9d >( faces.plus.stress.data() ) -
                                     pressureTotal * eI;
    const Vector9d stressMinusTilde = Pdev * Eigen::Map< const Vector9d >( faces.minus.stress.data() ) -
                                      pressureTotal * eI;
    writeGeneralizedStress( generalizedStress( layer, stressPlusTilde, stressMinusTilde ),
                            state.generalizedForce,
                            state.surfaceStressPlus,
                            state.surfaceStressMinus );

    // Volumetric residual, independent of z. The law is incremental: mixing the strain increment with the total
    // pressure would underpredict p by the number of increments.
    const Matrix3dRowMajor GPlus  = layer.APlus + ( layer.gBar + 0.5 * z ) * layer.normal.transpose();
    const Matrix3dRowMajor GMinus = layer.AMinus + ( layer.gBar - 0.5 * z ) * layer.normal.transpose();
    state.volumetricResidual      = 0.5 * ( GPlus.trace() + GMinus.trace() ) + deformation.dPressure / bulkModulus;

    // d(p)/d(pressure) = -h/2 ( BxPlus^T e + BxMinus^T e ), purely geometric because dz/dp = 0
    const Vector21d dydp = -0.5 * h * ( layer.BxPlus.transpose() * eI + layer.BxMinus.transpose() * eI );
    Eigen::Map< Vector3d >( tangents.Q_wp.data() )  = dydp.segment< 3 >( 0 );
    Eigen::Map< Vector9d >( tangents.Q_App.data() ) = dydp.segment< 9 >( 3 );
    Eigen::Map< Vector9d >( tangents.Q_Amp.data() ) = dydp.segment< 9 >( 12 );

    // d(r_p)/d(x) = 1/2 e^T ( BxPlus + BxMinus ), purely geometric because d(r_p)/dz = 0
    const Eigen::Matrix< double, 1, 21 > drdx = 0.5 * ( eI.transpose() * ( layer.BxPlus + layer.BxMinus ) );
    Eigen::Map< Eigen::Matrix< double, 1, 3 > >( tangents.Q_pw.data() )  = drdx.block< 1, 3 >( 0, 0 );
    Eigen::Map< Eigen::Matrix< double, 1, 9 > >( tangents.Q_pAp.data() ) = drdx.block< 1, 9 >( 0, 3 );
    Eigen::Map< Eigen::Matrix< double, 1, 9 > >( tangents.Q_pAm.data() ) = drdx.block< 1, 9 >( 0, 12 );
    tangents.Q_pp                                                        = 1.0 / bulkModulus;
  }

} // namespace Marmot::Materials
