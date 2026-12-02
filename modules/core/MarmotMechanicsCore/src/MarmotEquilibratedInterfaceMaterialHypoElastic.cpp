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
#include <optional>

namespace {

  /// maximum number of iterations of the local Newton solve for the normal-gradient jump
  constexpr int maxLocalIterations = 40;

  /// maximum number of trials of the line search of the local Newton solve
  constexpr int maxLineSearchTrials = 12;

  /// tolerance of the relative traction mismatch of the local Newton solve
  constexpr double localTolerance = 1.0e-10;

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
    auto rNorm = []( const LocalEvaluation& e ) { return e.rNorm; };

    // the averaged acoustic tensor Qbar, the Jacobian of the traction mismatch with respect to z
    auto averagedAcousticTensor = [&]( const FaceTrials& faces ) {
      return Matrix3d( mapEigenToFastor(
        Tensor33d( 0.5 * ( acousticTensor( layer, faces.plus.C ) + acousticTensor( layer, faces.minus.C ) ) ) ) );
    };

    // The local solve plays the role for the layer that a return map plays for a material point: it makes the
    // condensed state consistent. The reduction imposes the LINEARISED condition [dt_i] = 0, one solve with Qbar,
    // which is invertible. Near perfect plasticity the NONLINEAR condition t+(z) == t-(z) may have no solution:
    // both faces sit on the yield surface, their deviatoric tractions stop responding to z, and an initial deviatoric
    // difference cannot be removed by any z. The iteration then floors at a small residual, the best iterate is
    // accepted, and the global Newton iteration carries the remaining imbalance.
    Tensor3d        z( stateLayout.getPtr( state.stateVars, "normalGradientJumpIncrement" ) );
    LocalEvaluation current  = evaluateLocal( z );
    Tensor3d        bestZ    = z;
    LocalEvaluation bestEval = current;

    for ( int iteration = 0; iteration < maxLocalIterations && current.rNorm > localTolerance; ++iteration ) {
      const Vector3d dzE = averagedAcousticTensor( current.faces ).fullPivLu().solve( -mapEigenToFastor( current.r ) );
      const Tensor3d dz( dzE.data() );

      // Backtracking: a full step can overshoot when a trial state crosses a yield-surface kink, so only a step that
      // reduces the residual is accepted.
      auto step = Marmot::Math::backtrackingLineSearch(
        [&]( double stepLength ) {
          return std::optional< LocalEvaluation >( evaluateLocal( Tensor3d( z + stepLength * dz ) ) );
        },
        rNorm,
        current.rNorm,
        localTolerance,
        maxLineSearchTrials );
      if ( !step.accepted )
        break;

      z       = z + step.stepLength * dz;
      current = std::move( step.evaluation );
      if ( current.rNorm < bestEval.rNorm ) {
        bestEval = current;
        bestZ    = z;
      }
    }

    const FaceTrials& faces = bestEval.faces;
    commitFaces( state.stateVars, bestZ, faces );

    const CondensationBlocks blocks = condensationBlocks( layer, faces.plus.C, faces.minus.C );
    writeTangents( blocks.px - blocks.pz * averagedAcousticTensor( faces ).fullPivLu().solve( blocks.rx ), tangents );

    writeGeneralizedStress( generalizedStress( layer, faces.plus.stress, faces.minus.stress ),
                            state.generalizedForce,
                            state.surfaceStressPlus,
                            state.surfaceStressMinus );
  }

} // namespace Marmot::Materials
