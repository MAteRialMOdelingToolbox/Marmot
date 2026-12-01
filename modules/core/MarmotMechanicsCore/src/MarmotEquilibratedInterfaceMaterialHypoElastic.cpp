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

#include "Marmot/MarmotFastorTensorBasics.h"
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
    using namespace Marmot::Math::Tensors::FastorIndices;
    using Marmot::Math::Matrix3d;
    using Marmot::Math::Vector3d;
    using Marmot::Math::Tensors::deviatoric;
    using Marmot::Math::Tensors::mapEigenToFastor;

    const Layer     layer( deformation, h );
    const Tensor3d& normal = layer.normal;

    struct LocalEvaluation {
      FaceTrials faces;
      Tensor3d   r;
      double     rNorm = 0.0;
    };

    // the traction mismatch of the faces at a normal-gradient jump
    auto evaluateLocal = [&]( const Tensor3d& zTrial ) {
      LocalEvaluation evaluation;
      evaluation.faces      = evaluateFaces( layer, zTrial, state.stateVars, timeIncrement );
      const Tensor3d tPlus  = Fastor::einsum< ij, j, to_i >( evaluation.faces.plus.stress, normal );
      const Tensor3d tMinus = Fastor::einsum< ij, j, to_i >( evaluation.faces.minus.stress, normal );
      evaluation.r          = tPlus - tMinus;
      evaluation.rNorm      = Fastor::norm( evaluation.r ) /
                         std::max( 1.0, std::max( Fastor::norm( tPlus ), Fastor::norm( tMinus ) ) );
      return evaluation;
    };

    auto averagedAcousticTensor = [&]( const FaceTrials& faces ) {
      return Tensor33d( 0.5 * ( acousticTensor( layer, faces.plus.C ) + acousticTensor( layer, faces.minus.C ) ) );
    };

    // The local solve plays the role for the layer that a return map plays for a material point: it makes the
    // condensed state consistent. The reduction imposes the LINEARISED condition [dt_i] = 0, one solve with Qbar,
    // which is invertible. Near perfect plasticity the NONLINEAR condition t+(z) == t-(z) may have no solution:
    // both faces sit on the yield surface, their deviatoric tractions stop responding to z, and an initial deviatoric
    // difference cannot be removed by any z. The iteration then floors at a small residual, the best iterate is
    // accepted, and the global Newton iteration carries the remaining imbalance.
    Tensor3d z( stateLayout.getPtr( state.stateVars, "normalGradientJump" ) );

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
      const Eigen::JacobiSVD< Matrix3d > svd(
        ( Matrix3d( mapEigenToFastor( averagedAcousticTensor( current.faces ) ) ) ) );
      const Vector3d sv = svd.singularValues();
      gaugeActive       = sv( 0 ) > 0.0 && sv( 2 ) / sv( 0 ) < gaugeDegeneracyThreshold;
    }
    if ( state.incrementMemory ) {
      gaugeActive = state.incrementMemory->decide( timeIncrement.timeOld, gaugeActive );
    }

    // the unit deviator of a stress, zero for a vanishing deviator
    auto flowDirection = []( const Tensor33d& sigma ) {
      const Tensor33d dev  = deviatoric( sigma );
      const double    norm = Fastor::norm( dev );
      return norm > 0.0 ? Tensor33d( dev / norm ) : Tensor33d( 0.0 );
    };

    Eigen::Matrix< double, 3, 2 > gaugeBasis = Eigen::Matrix< double, 3, 2 >::Zero();
    if ( gaugeActive ) {
      const Tensor33d flowPlus  = flowDirection( current.faces.plus.stress );
      const Tensor33d flowMinus = flowDirection( current.faces.minus.stress );
      Tensor3d        direction = Fastor::einsum< ij, j, to_i >( Tensor33d( 0.5 * ( flowPlus + flowMinus ) ), normal );
      if ( Fastor::norm( direction ) <= 1.0e-10 )
        direction = Fastor::einsum< ij, j, to_i >( flowPlus, normal );     // exactly antipodal faces
      direction = direction - Fastor::inner( direction, normal ) * normal; // tangential: the constraint is deviatoric
      if ( Fastor::norm( direction ) > directionTolerance ) {
        // the plane normal to the gauge direction, in which the layer still resists
        Vector3d       gaugeDirection = mapEigenToFastor( direction );
        const Matrix3d frame          = Marmot::Math::orthonormalCoordinateSystem( gaugeDirection );
        gaugeBasis                    = frame.rightCols< 2 >();
        const Tensor3d gauge( gaugeDirection.data() );
        z       = z - Fastor::inner( gauge, z ) * gauge; // start on the gauge surface
        current = evaluateLocal( z );
      }
      else {
        gaugeActive = false;
      }
    }

    // the norm of the part of the residual that the iteration can remove
    auto solvableNorm = [&]( const LocalEvaluation& e ) {
      if ( !gaugeActive )
        return e.rNorm;
      const Tensor3d tPlus  = Fastor::einsum< ij, j, to_i >( e.faces.plus.stress, normal );
      const Tensor3d tMinus = Fastor::einsum< ij, j, to_i >( e.faces.minus.stress, normal );
      return ( gaugeBasis.transpose() * mapEigenToFastor( e.r ) ).norm() /
             std::max( 1.0, std::max( Fastor::norm( tPlus ), Fastor::norm( tMinus ) ) );
    };

    // Qbar^-1 b, restricted to the two directions the layer still resists if the gauge is active; the near-null one
    // is never inverted
    auto solveAcousticTensor = [&]( const Tensor33d& Qavg, const auto& b ) {
      using Result         = std::decay_t< decltype( b ) >;
      const Matrix3d QavgE = mapEigenToFastor( Qavg );
      if ( gaugeActive ) {
        const Eigen::Matrix2d restrictedQ = gaugeBasis.transpose() * QavgE * gaugeBasis;
        return Result( gaugeBasis * restrictedQ.fullPivLu().solve( ( gaugeBasis.transpose() * b ).eval() ) );
      }
      return Result( QavgE.fullPivLu().solve( b ) );
    };

    Tensor3d        bestZ    = z;
    LocalEvaluation bestEval = current;

    for ( int iteration = 0; iteration < maxLocalIterations && solvableNorm( current ) > localTolerance; ++iteration ) {
      const Vector3d dzE = solveAcousticTensor( averagedAcousticTensor( current.faces ),
                                                Vector3d( -mapEigenToFastor( current.r ) ) );
      const Tensor3d dz( dzE.data() );

      // Backtracking: a full step can overshoot when a trial state crosses a yield-surface kink, so only a step that
      // reduces the residual is accepted.
      auto step = Marmot::Math::backtrackingLineSearch(
        [&]( double stepLength ) {
          return std::optional< LocalEvaluation >( evaluateLocal( Tensor3d( z + stepLength * dz ) ) );
        },
        solvableNorm,
        solvableNorm( current ),
        localTolerance,
        maxLineSearchTrials );
      if ( !step.accepted )
        break;

      z       = z + step.stepLength * dz;
      current = std::move( step.evaluation );
      if ( solvableNorm( current ) < solvableNorm( bestEval ) ) {
        bestEval = current;
        bestZ    = z;
      }
    }

    const FaceTrials& faces = bestEval.faces;
    commitFaces( state.stateVars, bestZ, faces );

    // The tangent must condense through the subspace the solve used, or it stops being the derivative of the
    // residual the element returns.
    const CondensationBlocks blocks    = condensationBlocks( layer, faces.plus.C, faces.minus.C );
    const Matrix3x21RowMajor QavgInvRx = solveAcousticTensor( averagedAcousticTensor( faces ), blocks.rx );
    writeTangents( blocks.px - blocks.pz * QavgInvRx, tangents );

    writeGeneralizedStress( generalizedStress( layer, faces.plus.stress, faces.minus.stress ),
                            state.generalizedForce,
                            state.surfaceStressPlus,
                            state.surfaceStressMinus );
  }

} // namespace Marmot::Materials
