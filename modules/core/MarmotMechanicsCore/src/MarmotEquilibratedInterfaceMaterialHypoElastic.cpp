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

#include "Marmot/MarmotEquilibratedInterfaceMaterialHypoElastic.h"

#include "Marmot/MarmotMath.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <optional>
#include <type_traits>

namespace {

  /// maximum number of iterations of the local Newton solve for the normal-gradient jump
  constexpr int maxLocalIterations = 40;

  /// maximum number of trials of the line search of the local Newton solve
  constexpr int maxLineSearchTrials = 12;

  /// tolerance of the relative traction mismatch of the local Newton solve
  constexpr double localTolerance = 1.0e-10;

  /// tolerance of a vanishing direction of the gauge
  constexpr double directionTolerance = 1.0e-12;

  /**
   * @brief Ratio of the smallest to the largest singular value of the averaged acoustic tensor, below which the
   * layer counts as degenerate.
   *
   * Elastic and viscoelastic tangents sit at a ratio of 0.2857, near-perfect plasticity at 1e-7. Six decades
   * separate them, so the threshold is a separation and not a tuned constant.
   */
  constexpr double gaugeDegeneracyThreshold = 1.0e-6;

  /**
   * @brief Unit deviator of a stress.
   *
   * @param[in] sigma stress
   * @return the deviator divided by its norm, or zero for a vanishing deviator
   */
  Eigen::Matrix< double, 3, 3, Eigen::RowMajor > unitDeviator(
    const Eigen::Matrix< double, 3, 3, Eigen::RowMajor >& sigma )
  {
    using Matrix3dRowMajor = Eigen::Matrix< double, 3, 3, Eigen::RowMajor >;
    Matrix3dRowMajor d     = sigma;
    const double     m     = sigma.trace() / 3.0;
    d( 0, 0 ) -= m;
    d( 1, 1 ) -= m;
    d( 2, 2 ) -= m;
    const double norm = d.norm();
    return norm > 0.0 ? Matrix3dRowMajor( d / norm ) : Matrix3dRowMajor( Matrix3dRowMajor::Zero() );
  }

} // namespace

namespace Marmot::Materials {

  EquilibratedInterfaceMaterialHypoElastic::EquilibratedInterfaceMaterialHypoElastic( const std::string& materialName,
                                                                                      const double*      matProperties_,
                                                                                      int nMaterialProperties_,
                                                                                      int materialNumber_ )
    : TwoFaceInterfaceMaterialHypoElastic( materialName, matProperties_, nMaterialProperties_, materialNumber_ )
  {
    stateLayout.finalize();
  }

  void EquilibratedInterfaceMaterialHypoElastic::computeStress( State&               state,
                                                                Tangents&            tangents,
                                                                const Deformation&   deformation,
                                                                const TimeIncrement& timeIncrement )
  {
    const Layer     layer  = evaluateLayer( deformation );
    const Vector3d& normal = layer.normal;

    struct LocalEvaluation {
      FaceTrials faces;
      Vector3d   r;
      double     rNorm = 0.0;
    };

    // the traction mismatch of the faces at a normal-gradient jump
    auto evaluateLocal = [&]( const Vector3d& zTrial ) {
      LocalEvaluation evaluation;
      evaluation.faces      = evaluateFaces( layer, zTrial, state.stateVars, timeIncrement );
      const Vector3d tPlus  = evaluation.faces.plus.stress * normal;
      const Vector3d tMinus = evaluation.faces.minus.stress * normal;
      evaluation.r          = tPlus - tMinus;
      evaluation.rNorm      = evaluation.r.norm() / std::max( 1.0, std::max( tPlus.norm(), tMinus.norm() ) );
      return evaluation;
    };

    auto averagedAcousticTensor = [&]( const FaceTrials& faces ) {
      const Matrix3dRowMajor Qplus  = layer.Rt * faces.plus.CFull * layer.Bn;
      const Matrix3dRowMajor Qminus = layer.Rt * faces.minus.CFull * layer.Bn;
      return Matrix3dRowMajor( 0.5 * ( Qplus + Qminus ) );
    };

    // The local solve plays the role for the layer that a return map plays for a material point: it makes the
    // condensed state consistent. The reduction imposes the LINEARISED condition [dt_i] = 0, one solve with Qbar,
    // which is invertible. Near perfect plasticity the NONLINEAR condition t+(z) == t-(z) may have no solution:
    // both faces sit on the yield surface, their deviatoric tractions stop responding to z, and an initial deviatoric
    // difference cannot be removed by any z. The iteration then floors at a small residual, the best iterate is
    // accepted, and the global Newton iteration carries the remaining imbalance.
    Vector3d z = Eigen::Map< const Vector3d >( stateLayout.getPtr( state.stateVars, "normalGradientJump" ) );

    LocalEvaluation current = evaluateLocal( z );

    // Gauge on the undetermined component of g.
    //
    // Once both faces flow, Qbar loses its transverse stiffness, and the component of g along
    //
    //     m_i = 1/2 ( N+_ij + N-_ij ) n_j ,      N = dev(sigma) / ||dev(sigma)||
    //
    // is undetermined. The local solve is then bistable: it converges equally well to two states that differ by a
    // jump along m, and alternates between them from one global iteration to the next. The traction is the same on
    // both branches; the coupling blocks of the condensation, assembled from the two faces separately, are not, so
    // the global residual becomes discontinuous and the iteration stalls.
    //
    // Three details matter:
    //   - the TANGENTIAL part of m is constrained, so the constraint is purely deviatoric and never touches the
    //     volumetric response;
    //   - the direction comes from the material, not from a singular vector, whose sign is arbitrary and would
    //     make the gauge itself two-valued;
    //   - the constraint SET is fixed once per increment, see IncrementMemory.
    bool gaugeActive = current.faces.plus.stateChanged && current.faces.minus.stateChanged;
    if ( gaugeActive ) {
      const Matrix3dRowMajor                    QEntry = 0.5 * ( layer.Rt * current.faces.plus.CFull * layer.Bn +
                                              layer.Rt * current.faces.minus.CFull * layer.Bn );
      const Eigen::JacobiSVD< Eigen::Matrix3d > svd( ( Eigen::Matrix3d( QEntry ) ) );
      const Vector3d                            sv = svd.singularValues();
      gaugeActive                                  = sv( 0 ) > 0.0 && sv( 2 ) / sv( 0 ) < gaugeDegeneracyThreshold;
    }
    if ( state.incrementMemory ) {
      gaugeActive = state.incrementMemory->decide( timeIncrement.timeOld, gaugeActive );
    }

    Eigen::Matrix< double, 3, 2 > gaugeBasis = Eigen::Matrix< double, 3, 2 >::Zero();
    if ( gaugeActive ) {
      const Matrix3dRowMajor flowPlus  = unitDeviator( current.faces.plus.stress );
      const Matrix3dRowMajor flowMinus = unitDeviator( current.faces.minus.stress );
      Vector3d               direction = Matrix3dRowMajor( 0.5 * ( flowPlus + flowMinus ) ) * normal;
      if ( direction.norm() <= 1.0e-10 )
        direction = flowPlus * normal;               // exactly antipodal faces
      direction -= direction.dot( normal ) * normal; // tangential: the constraint is deviatoric
      if ( direction.norm() > directionTolerance ) {
        const Vector3d gaugeDirection = direction.normalized();
        const Vector3d trial          = ( std::abs( gaugeDirection[0] ) < 0.9 ) ? Vector3d::UnitX() : Vector3d::UnitY();
        gaugeBasis.col( 0 )           = ( trial - trial.dot( gaugeDirection ) * gaugeDirection ).normalized();
        gaugeBasis.col( 1 )           = gaugeDirection.cross( gaugeBasis.col( 0 ) ).normalized();
        z -= gaugeDirection.dot( z ) * gaugeDirection; // start on the gauge surface
        current = evaluateLocal( z );
      }
      else {
        gaugeActive = false;
      }
    }

    // the norm of the part of the residual that the iteration can remove
    auto solvableNorm = [&]( const LocalEvaluation& e ) {
      return gaugeActive ? ( gaugeBasis.transpose() * e.r ).norm() /
                             std::max( 1.0,
                                       std::max( ( e.faces.plus.stress * normal ).norm(),
                                                 ( e.faces.minus.stress * normal ).norm() ) )
                         : e.rNorm;
    };

    // Qbar^-1 b, restricted to the two directions the layer still resists if the gauge is active; the near-null one
    // is never inverted
    auto solveAcousticTensor = [&]( const Matrix3dRowMajor& Qavg, const auto& b ) {
      using Result = std::decay_t< decltype( b ) >;
      if ( gaugeActive ) {
        const Eigen::Matrix2d restrictedQ = gaugeBasis.transpose() * Qavg * gaugeBasis;
        return Result( gaugeBasis * restrictedQ.fullPivLu().solve( ( gaugeBasis.transpose() * b ).eval() ) );
      }
      return Result( Qavg.fullPivLu().solve( b ) );
    };

    Vector3d        bestZ    = z;
    LocalEvaluation bestEval = current;

    for ( int iteration = 0; iteration < maxLocalIterations && solvableNorm( current ) > localTolerance; ++iteration ) {
      const Vector3d dz = solveAcousticTensor( averagedAcousticTensor( current.faces ), Vector3d( -current.r ) );

      // Backtracking: a full step can overshoot when a trial state crosses a yield-surface kink, so only a step that
      // reduces the residual is accepted.
      auto step = Marmot::Math::backtrackingLineSearch(
        [&]( double stepLength ) { return std::optional< LocalEvaluation >( evaluateLocal( z + stepLength * dz ) ); },
        solvableNorm,
        solvableNorm( current ),
        localTolerance,
        maxLineSearchTrials );
      if ( !step.accepted )
        break;

      z += step.stepLength * dz;
      current = std::move( step.evaluation );
      if ( solvableNorm( current ) < solvableNorm( bestEval ) ) {
        bestEval = current;
        bestZ    = z;
      }
    }

    z       = bestZ;
    current = bestEval;

    const FaceTrials& faces = current.faces;
    commitFaces( state.stateVars, z, faces );

    // The tangent must condense through the subspace the solve used, or it stops being the derivative of the
    // residual the element returns.
    const CondensationBlocks blocks    = condensationBlocks( layer, faces.plus.CFull, faces.minus.CFull );
    const Matrix3x21RowMajor QavgInvRx = solveAcousticTensor( averagedAcousticTensor( faces ), blocks.rx );
    const Matrix21dRowMajor  Kcond     = blocks.px - blocks.pz * QavgInvRx;
    writeTangents( Kcond, tangents );

    const Vector21d p = generalizedStress( layer,
                                           Eigen::Map< const Vector9d >( faces.plus.stress.data() ),
                                           Eigen::Map< const Vector9d >( faces.minus.stress.data() ) );
    writeGeneralizedStress( p, state.generalizedForce, state.surfaceStressPlus, state.surfaceStressMinus );
  }

} // namespace Marmot::Materials
