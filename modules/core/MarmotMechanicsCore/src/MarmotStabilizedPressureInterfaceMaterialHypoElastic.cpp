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
#include "Marmot/MarmotFastorTensorBasics.h"
#include "Marmot/MarmotMath.h"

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
    using namespace Marmot::Math::Tensors::FastorIndices;
    using Marmot::Math::Matrix3d;
    using Marmot::Math::Vector3d;
    using Marmot::Math::Vector9d;
    using Marmot::Math::Tensors::deviatoric;
    using Marmot::Math::Tensors::mapEigenToFastor;
    using Marmot::Math::Tensors::FastorTensors::Spatial3D::Deviatoric;
    using Marmot::Math::Tensors::FastorTensors::Spatial3D::I;

    const Layer layer( deformation, h );

    double*      pressureStore = stateLayout.getPtr( state.stateVars, "pressure" );
    const double pressureTotal = pressureStore[0] + deformation.dPressure;

    struct LocalEvaluation {
      FaceTrials faces;
      Tensor3d   r;
      double     rNorm = 0.0;
    };

    // The equilibrated stress is dev(sigma) - p I. The term -p I cancels in the difference of the two faces, so the
    // traction mismatch is that of the deviators.
    auto evaluateLocal = [&]( const Tensor3d& zTrial ) {
      LocalEvaluation evaluation;
      evaluation.faces      = evaluateFaces( layer, zTrial, state.stateVars, timeIncrement );
      const Tensor3d tPlus  = Fastor::einsum< ij, j, to_i >( deviatoric( evaluation.faces.plus.stress ), layer.normal );
      const Tensor3d tMinus = Fastor::einsum< ij, j, to_i >( deviatoric( evaluation.faces.minus.stress ),
                                                             layer.normal );
      evaluation.r          = tPlus - tMinus;
      evaluation.rNorm      = Fastor::norm( evaluation.r ) /
                         std::max( 1.0, std::max( Fastor::norm( tPlus ), Fastor::norm( tMinus ) ) );
      return evaluation;
    };
    auto rNorm = []( const LocalEvaluation& e ) { return e.rNorm; };

    // the tangent of the deviatoric stress
    auto deviatoricTangent = []( const Tensor3333d& C ) {
      return Tensor3333d( Fastor::einsum< ijmn, mnkl, to_ijkl >( Deviatoric, C ) );
    };
    auto averagedAcousticTensor = [&]( const FaceTrials& faces ) {
      return Matrix3d(
        mapEigenToFastor( Tensor33d( 0.5 * ( acousticTensor( layer, deviatoricTangent( faces.plus.C ) ) +
                                             acousticTensor( layer, deviatoricTangent( faces.minus.C ) ) ) ) ) );
    };

    // z enters the strain of both faces as an increment, like gBar, so the solve starts from zero. The committed z of
    // the previous increment is not a starting guess for this one: at a load reversal it has the wrong sign, and at a
    // zero increment it is applied as a strain increment to faces that should not move.
    Tensor3d        z( 0.0 );
    LocalEvaluation current   = evaluateLocal( z );
    bool            converged = current.rNorm <= localTolerance;

    for ( int iteration = 0; iteration < maxLocalIterations && !converged; ++iteration ) {
      const Vector3d dzE = averagedAcousticTensor( current.faces ).fullPivLu().solve( -mapEigenToFastor( current.r ) );
      const Tensor3d dz( dzE.data() );

      auto step = Marmot::Math::backtrackingLineSearch(
        [&]( double stepLength ) {
          return std::optional< LocalEvaluation >( evaluateLocal( Tensor3d( z + stepLength * dz ) ) );
        },
        rNorm,
        current.rNorm,
        localTolerance,
        maxLineSearchTrials );

      // without an accepted step, the smallest trial step is taken nevertheless
      z         = z + step.stepLength * dz;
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

    const CondensationBlocks blocks = condensationBlocks( layer,
                                                          deviatoricTangent( faces.plus.C ),
                                                          deviatoricTangent( faces.minus.C ) );
    writeTangents( blocks.px - blocks.pz * averagedAcousticTensor( faces ).fullPivLu().solve( blocks.rx ), tangents );

    // generalized stress of the equilibrated stress dev(sigma) - p I
    writeGeneralizedStress( generalizedStress( layer,
                                               Tensor33d( deviatoric( faces.plus.stress ) - pressureTotal * I ),
                                               Tensor33d( deviatoric( faces.minus.stress ) - pressureTotal * I ) ),
                            state.generalizedForce,
                            state.surfaceStressPlus,
                            state.surfaceStressMinus );

    // Volumetric residual, independent of z. The law is incremental: mixing the strain increment with the total
    // pressure would underpredict p by the number of increments.
    const Tensor33d GPlus = layer.APlus +
                            Fastor::einsum< i, j, to_ij >( Tensor3d( layer.gBar + 0.5 * z ), layer.normal );
    const Tensor33d GMinus = layer.AMinus +
                             Fastor::einsum< i, j, to_ij >( Tensor3d( layer.gBar - 0.5 * z ), layer.normal );
    state.volumetricResidual = 0.5 * ( Fastor::trace( GPlus ) + Fastor::trace( GMinus ) ) +
                               deformation.dPressure / bulkModulus;

    // d(p)/d(pressure) = -h/2 ( BxPlus^T + BxMinus^T ) vec(I) and d(r_p)/d(x) = 1/2 vec(I)^T ( BxPlus + BxMinus ),
    // purely geometric because dz/dp = 0 and d(r_p)/dz = 0
    const Eigen::Map< const Vector9d > eI( I.data() );
    const Vector21d                    dydp = -0.5 * h * ( layer.BxPlus + layer.BxMinus ).transpose() * eI;
    const Eigen::Matrix< double, 1, nGeneralizedStrain > drdx = 0.5 * eI.transpose() * ( layer.BxPlus + layer.BxMinus );

    mapEigenToFastor( tangents.Q_wp )               = dydp.segment< 3 >( 0 );
    Eigen::Map< Vector9d >( tangents.Q_App.data() ) = dydp.segment< 9 >( offsetAPlus );
    Eigen::Map< Vector9d >( tangents.Q_Amp.data() ) = dydp.segment< 9 >( offsetAMinus );
    mapEigenToFastor( tangents.Q_pw )               = drdx.segment< 3 >( 0 ).transpose();
    Eigen::Map< Vector9d >( tangents.Q_pAp.data() ) = drdx.segment< 9 >( offsetAPlus ).transpose();
    Eigen::Map< Vector9d >( tangents.Q_pAm.data() ) = drdx.segment< 9 >( offsetAMinus ).transpose();
    tangents.Q_pp                                   = 1.0 / bulkModulus;
  }

} // namespace Marmot::Materials
