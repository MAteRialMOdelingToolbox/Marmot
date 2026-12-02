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

#include "Marmot/MarmotTwoFaceInterfaceMaterialHypoElastic.h"

#include "Marmot/MarmotFastorTensorBasics.h"
#include "Marmot/MarmotInterfaceMaterialHelperFunctions.h"
#include "Marmot/MarmotMath.h"
#include "Marmot/MarmotTypedefs.h"
#include "Marmot/MarmotVoigt.h"

#include <Eigen/Dense>

#include <algorithm>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

  /// tolerance of the geometry of the connector and of the interface normal
  constexpr double geometryTolerance = 1.0e-12;

  /// maximum number of iterations of the local solve for the normal-gradient jump
  constexpr int maxLocalIterations = 40;

  /// maximum number of trials of the line search of the local solve
  constexpr int maxLineSearchTrials = 12;

  /// tolerance of the relative traction mismatch of the local solve
  constexpr double localTolerance = 1.0e-10;

  /// step length of the last trial of the line search, taken if no trial reduces the residual
  constexpr double smallestTrialStep = 1.0 / ( 1 << maxLineSearchTrials );

} // namespace

namespace Marmot::Materials {

  TwoFaceInterfaceMaterialHypoElastic::TwoFaceInterfaceMaterialHypoElastic( const std::string& materialName,
                                                                            const double*      matProperties_,
                                                                            int                nMaterialProperties_,
                                                                            int                materialNumber_ )
    : InterfaceLayerMaterialHypoElastic( matProperties_, nMaterialProperties_, materialNumber_ ),
      plusMaterial(
        InterfaceMaterialHelperFunctions::createBaseMaterial( materialName, baseMaterialProperties, materialNumber_ ) ),
      minusMaterial(
        InterfaceMaterialHelperFunctions::createBaseMaterial( materialName, baseMaterialProperties, materialNumber_ ) )
  {
    if ( h <= 0.0 ) {
      throw std::invalid_argument( "TwoFaceInterfaceMaterialHypoElastic requires h > 0." );
    }

    stateLayout.add( "materialStateVarsPlus", plusMaterial->getNumberOfRequiredStateVars() );
    stateLayout.add( "materialStateVarsMinus", minusMaterial->getNumberOfRequiredStateVars() );
    // the z of the last increment, an output: the local solve starts from z = 0
    stateLayout.add( "normalGradientJumpIncrement", 3 );
    // Each face carries its own committed Cauchy stress, from which its base material continues in the next
    // increment. The stress of a face cannot be recovered from the generalized stress, see the documentation.
    stateLayout.add( "stressPlus", 6 );
    stateLayout.add( "stressMinus", 6 );
  }

  void TwoFaceInterfaceMaterialHypoElastic::setCharacteristicElementLength( double length )
  {
    characteristicElementLength = length;
    plusMaterial->setCharacteristicElementLength( length );
    minusMaterial->setCharacteristicElementLength( length );
  }

  Marmot::Utilities::StateView TwoFaceInterfaceMaterialHypoElastic::getStateView( const std::string& stateName,
                                                                                  double*            stateVars ) const
  {
    if ( stateLayout.contains( stateName ) )
      return stateLayout.getStateView( stateVars, stateName );

    const std::size_t n = stateName.size();
    if ( n > 4 && stateName.ends_with( "Plus" ) )
      return plusMaterial->getStateView( stateName.substr( 0, n - 4 ),
                                         stateLayout.getPtr( stateVars, "materialStateVarsPlus" ) );
    if ( n > 5 && stateName.ends_with( "Minus" ) )
      return minusMaterial->getStateView( stateName.substr( 0, n - 5 ),
                                          stateLayout.getPtr( stateVars, "materialStateVarsMinus" ) );
    return stateLayout.getStateView( stateVars, stateName );
  }

  void TwoFaceInterfaceMaterialHypoElastic::initializeYourself( double* stateVars, int nStateVars )
  {
    std::fill( stateVars, stateVars + nStateVars, 0.0 );

    plusMaterial->initializeYourself( stateLayout.getPtr( stateVars, "materialStateVarsPlus" ),
                                      plusMaterial->getNumberOfRequiredStateVars() );
    minusMaterial->initializeYourself( stateLayout.getPtr( stateVars, "materialStateVarsMinus" ),
                                       minusMaterial->getNumberOfRequiredStateVars() );
  }

  double TwoFaceInterfaceMaterialHypoElastic::getDensity()
  {
    return plusMaterial->getDensity( nullptr );
  }

  TwoFaceInterfaceMaterialHypoElastic::Layer::Layer( const Deformation& deformation, double thickness )
    : normal( deformation.normal ),
      normalSeparation( thickness ),
      tangentialSeparation( 0.0 ),
      APlus( Fastor::reshape< 3, 3 >(
        Marmot::Math::Tensors::FastorTensors::Tensor9d( deformation.dSurfaceStrain( Fastor::seq( 0, 9 ) ) ) ) ),
      AMinus( Fastor::reshape< 3, 3 >( Marmot::Math::Tensors::FastorTensors::Tensor9d(
        deformation.dSurfaceStrain( Fastor::seq( 9, Fastor::last ) ) ) ) )
  {
    using namespace Marmot::Math::Tensors::FastorIndices;
    using Marmot::Math::Tensors::mapEigenToFastor;
    using Marmot::Math::Tensors::FastorTensors::Spatial3D::I;
    using Marmot::Math::Tensors::FastorTensors::Spatial3D::I4;

    const double normalNorm = Fastor::norm( normal );
    if ( normalNorm <= geometryTolerance ) {
      throw std::invalid_argument( "TwoFaceInterfaceMaterialHypoElastic: interface normal is zero." );
    }
    normal = normal / normalNorm;

    // the connector between the faces; coincident faces are separated by the thickness along the normal
    const Tensor3d& connector = deformation.connector;
    if ( Fastor::norm( connector ) > geometryTolerance ) {
      normalSeparation = Fastor::inner( connector, normal );
      if ( normalSeparation <= geometryTolerance ) {
        throw std::invalid_argument( "TwoFaceInterfaceMaterialHypoElastic: the connector from the face - to the face + "
                                     "must have a positive normal component." );
      }
      tangentialSeparation = connector - normalSeparation * normal;
    }
    const double ell = normalSeparation;

    const Tensor3d w = Tensor3d( deformation.dU( Fastor::seq( 0, 3 ) ) ) -
                       Tensor3d( deformation.dU( Fastor::seq( 3, Fastor::last ) ) );
    const Tensor33d ABar = 0.5 * ( APlus + AMinus );
    gBar                 = ( w - Fastor::einsum< ij, j, to_i >( ABar, tangentialSeparation ) ) / ell;

    // Rt_(i,jk) = delta_ij n_k and Bn_(ij,k) = delta_ik n_j
    Rt = Fastor::reshape< 3, 9 >( Tensor333d( Fastor::einsum< ij, k, to_ijk >( I, normal ) ) );
    Bn = Fastor::reshape< 9, 3 >( Tensor333d( Fastor::einsum< ik, j, to_ijk >( I, normal ) ) );

    // G+ = A+ + (gBar + z/2) (x) n and G- = A- + (gBar - z/2) (x) n, as maps of x = (w, A+, A-) at z = 0. The
    // surface gradient of a face enters through A - (A d_tau) (x) n / ell, the map I4 - delta_ik n_j d_tau_l / ell.
    const Tensor93d   Bw   = Bn / ell;
    const Tensor3333d Asrf = I4 -
                             Tensor3333d( Fastor::einsum< ik, j, l, to_ijkl >( I, normal, tangentialSeparation ) ) /
                               ell;
    const Tensor99d I9             = Fastor::reshape< 9, 9 >( I4 );
    const Tensor99d halfIPlusAsrf  = 0.5 * ( I9 + Fastor::reshape< 9, 9 >( Asrf ) );
    const Tensor99d halfAsrfMinusI = 0.5 * ( Fastor::reshape< 9, 9 >( Asrf ) - I9 );

    BxPlus                                   = Matrix9x21RowMajor::Zero();
    BxMinus                                  = Matrix9x21RowMajor::Zero();
    BxPlus.block< 9, 3 >( 0, 0 )             = mapEigenToFastor( Bw );
    BxPlus.block< 9, 9 >( 0, offsetAPlus )   = mapEigenToFastor( halfIPlusAsrf );
    BxPlus.block< 9, 9 >( 0, offsetAMinus )  = mapEigenToFastor( halfAsrfMinusI );
    BxMinus.block< 9, 3 >( 0, 0 )            = mapEigenToFastor( Bw );
    BxMinus.block< 9, 9 >( 0, offsetAPlus )  = mapEigenToFastor( halfAsrfMinusI );
    BxMinus.block< 9, 9 >( 0, offsetAMinus ) = mapEigenToFastor( halfIPlusAsrf );
  }

  TwoFaceInterfaceMaterialHypoElastic::FaceTrials TwoFaceInterfaceMaterialHypoElastic::evaluateFaces(
    const Layer&         layer,
    const Tensor3d&      z,
    double*              stateVars,
    const TimeIncrement& timeIncrement ) const
  {
    using namespace Marmot::ContinuumMechanics;
    using namespace Marmot::Math::Tensors::FastorIndices;
    using Marmot::Math::Tensors::mapEigenToFastor;
    using Marmot::Math::Tensors::symmetric;

    // the base materials expect the current time, i.e. the time at the end of the increment
    const MaterialHypoElastic::timeInfo timeInfo{ timeIncrement.timeOld + timeIncrement.dT, timeIncrement.dT };

    // A trial restarts from a scratch copy of the state at the beginning of the increment, so that the state is
    // never accumulated across the evaluations of a local iteration.
    auto evaluateFace = [&]( MaterialHypoElastic& material,
                             const char*          stateName,
                             const char*          stressName,
                             const Tensor3d&      g,
                             const Tensor33d&     A ) {
      const double* oldStateVars = stateLayout.getPtr( stateVars, stateName );
      const int     nStateVars   = material.getNumberOfRequiredStateVars();

      FaceTrial trial;
      trial.trialStateVars.assign( oldStateVars, oldStateVars + nStateVars );

      const Marmot::Math::mConstVector6d stressOldVoigt( stateLayout.getPtr( stateVars, stressName ) );

      const Tensor33d              G                    = A + Fastor::einsum< i, j, to_ij >( g, layer.normal );
      const Marmot::Math::Vector6d strainIncrementVoigt = Voigt::strainToVoigt( mapEigenToFastor( symmetric( G ) ) );

      Marmot::Math::Matrix6d       tangentVoigt = Marmot::Math::Matrix6d::Zero();
      MaterialHypoElastic::state3D baseState{ stressOldVoigt, 0.0, 0.0, trial.trialStateVars.data() };

      material.computeStress( baseState, tangentVoigt, strainIncrementVoigt, timeInfo );

      mapEigenToFastor( trial.stress ) = Voigt::voigtToStress( baseState.stress );

      // the stress depends on the symmetric part of the gradient only, so d(sigma_ij)/d(G_kl) is the stiffness tensor
      trial.C = Voigt::voigtToStiffness( tangentVoigt );

      return trial;
    };

    FaceTrials faces;
    faces.plus  = evaluateFace( *plusMaterial,
                               "materialStateVarsPlus",
                               "stressPlus",
                               Tensor3d( layer.gBar + 0.5 * z ),
                               layer.APlus );
    faces.minus = evaluateFace( *minusMaterial,
                                "materialStateVarsMinus",
                                "stressMinus",
                                Tensor3d( layer.gBar - 0.5 * z ),
                                layer.AMinus );
    return faces;
  }

  void TwoFaceInterfaceMaterialHypoElastic::commitFaces( double*           stateVars,
                                                         const Tensor3d&   z,
                                                         const FaceTrials& faces ) const
  {
    using namespace Marmot::ContinuumMechanics;
    using Marmot::Math::Tensors::mapEigenToFastor;
    using Marmot::Math::Tensors::symmetric;
    using Marmot::Math::Tensors::FastorTensors::TensorMap3d;

    TensorMap3d( stateLayout.getPtr( stateVars, "normalGradientJumpIncrement" ) ) = z;

    std::copy( faces.plus.trialStateVars.begin(),
               faces.plus.trialStateVars.end(),
               stateLayout.getPtr( stateVars, "materialStateVarsPlus" ) );
    std::copy( faces.minus.trialStateVars.begin(),
               faces.minus.trialStateVars.end(),
               stateLayout.getPtr( stateVars, "materialStateVarsMinus" ) );

    // each face's own Cauchy stress, from which the next increment restarts
    Marmot::Math::mVector6d( stateLayout.getPtr( stateVars, "stressPlus" ) ) = Voigt::stressToVoigt(
      Marmot::Math::Matrix3d( mapEigenToFastor( symmetric( faces.plus.stress ) ) ) );
    Marmot::Math::mVector6d( stateLayout.getPtr( stateVars, "stressMinus" ) ) = Voigt::stressToVoigt(
      Marmot::Math::Matrix3d( mapEigenToFastor( symmetric( faces.minus.stress ) ) ) );
  }

  TwoFaceInterfaceMaterialHypoElastic::Tensor33d TwoFaceInterfaceMaterialHypoElastic::acousticTensor(
    const Layer&       layer,
    const Tensor3333d& C )
  {
    using namespace Marmot::Math::Tensors::FastorIndices;
    return Fastor::einsum< ijkl, j, l, to_ik >( C, layer.normal, layer.normal );
  }

  TwoFaceInterfaceMaterialHypoElastic::CondensationBlocks TwoFaceInterfaceMaterialHypoElastic::condensationBlocks(
    const Layer&       layer,
    const Tensor3333d& CPlus,
    const Tensor3333d& CMinus ) const
  {
    using Marmot::Math::Tensors::mapEigenToFastor;

    const double sideThickness = 0.5 * h;
    const auto   Cp            = mapEigenToFastor( CPlus );
    const auto   Cm            = mapEigenToFastor( CMinus );
    const auto   Bn            = mapEigenToFastor( layer.Bn );

    return CondensationBlocks{ mapEigenToFastor( layer.Rt ) * ( Cp * layer.BxPlus - Cm * layer.BxMinus ),
                               sideThickness * ( layer.BxPlus.transpose() * Cp * layer.BxPlus +
                                                 layer.BxMinus.transpose() * Cm * layer.BxMinus ),
                               0.5 * sideThickness *
                                 ( layer.BxPlus.transpose() * Cp * Bn - layer.BxMinus.transpose() * Cm * Bn ) };
  }

  TwoFaceInterfaceMaterialHypoElastic::EquilibratedFaces TwoFaceInterfaceMaterialHypoElastic::solveTractionEquilibrium(
    const Layer&         layer,
    double*              stateVars,
    const TimeIncrement& timeIncrement,
    const Tensor3333d&   tractionProjection ) const
  {
    using namespace Marmot::Math::Tensors::FastorIndices;
    using Marmot::Math::Matrix3d;
    using Marmot::Math::Vector3d;
    using Marmot::Math::Tensors::mapEigenToFastor;

    struct LocalEvaluation {
      FaceTrials faces;
      Tensor3d   r;
      double     rNorm = 0.0;
    };

    // the traction (P : sigma) n of a face
    auto traction = [&]( const Tensor33d& stress ) {
      return Tensor3d(
        Fastor::einsum< ij, j, to_i >( Tensor33d( Fastor::einsum< ijkl, kl, to_ij >( tractionProjection, stress ) ),
                                       layer.normal ) );
    };

    // the traction mismatch of the faces at an increment of the normal-gradient jump
    auto evaluateLocal = [&]( const Tensor3d& zTrial ) {
      LocalEvaluation evaluation;
      evaluation.faces      = evaluateFaces( layer, zTrial, stateVars, timeIncrement );
      const Tensor3d tPlus  = traction( evaluation.faces.plus.stress );
      const Tensor3d tMinus = traction( evaluation.faces.minus.stress );
      evaluation.r          = tPlus - tMinus;
      evaluation.rNorm      = Fastor::norm( evaluation.r ) /
                         std::max( 1.0, std::max( Fastor::norm( tPlus ), Fastor::norm( tMinus ) ) );
      return evaluation;
    };
    auto rNorm = []( const LocalEvaluation& e ) { return e.rNorm; };

    Tensor3d        z( 0.0 );
    LocalEvaluation current  = evaluateLocal( z );
    Tensor3d        bestZ    = z;
    LocalEvaluation bestEval = current;

    auto newtonCorrection = [&]( const LocalEvaluation& evaluation ) {
      const Matrix3d Q   = averagedAcousticTensor( layer, evaluation.faces, tractionProjection );
      const Vector3d dzE = Q.fullPivLu().solve( -mapEigenToFastor( evaluation.r ) );
      return Tensor3d( dzE.data() );
    };

    for ( int iteration = 0; iteration < maxLocalIterations && current.rNorm > localTolerance; ++iteration ) {
      const Tensor3d dz = newtonCorrection( current );

      auto step = Marmot::Math::backtrackingLineSearch(
        [&]( double stepLength ) {
          return std::optional< LocalEvaluation >( evaluateLocal( Tensor3d( z + stepLength * dz ) ) );
        },
        rNorm,
        current.rNorm,
        localTolerance,
        maxLineSearchTrials );

      if ( step.accepted ) {
        z       = z + step.stepLength * dz;
        current = std::move( step.evaluation );
      }
      else {
        // Near a kink of the yield surface the residual need not decrease along the Newton direction, although
        // the iteration converges past the kink. The smallest trial step is taken nevertheless; the best iterate is
        // kept, so that this can only improve the result.
        z       = z + smallestTrialStep * dz;
        current = evaluateLocal( z );
      }
      if ( current.rNorm < bestEval.rNorm ) {
        bestEval = current;
        bestZ    = z;
      }
    }

    // One more Newton step from a converged iterate reaches round-off. Without it the solution would vary within
    // the tolerance with the path of the iteration, and the global Newton method would see this as noise.
    if ( bestEval.rNorm <= localTolerance && bestEval.rNorm > 0.0 ) {
      const Tensor3d  zPolished    = bestZ + newtonCorrection( bestEval );
      LocalEvaluation evalPolished = evaluateLocal( zPolished );
      if ( evalPolished.rNorm < bestEval.rNorm ) {
        bestEval = std::move( evalPolished );
        bestZ    = zPolished;
      }
    }

    return EquilibratedFaces{ bestZ, std::move( bestEval.faces ) };
  }

  Marmot::Math::Matrix3d TwoFaceInterfaceMaterialHypoElastic::averagedAcousticTensor(
    const Layer&       layer,
    const FaceTrials&  faces,
    const Tensor3333d& tractionProjection )
  {
    using Marmot::Math::Tensors::mapEigenToFastor;
    return Marmot::Math::Matrix3d( mapEigenToFastor(
      Tensor33d( 0.5 * ( acousticTensor( layer, projectedTangent( tractionProjection, faces.plus.C ) ) +
                         acousticTensor( layer, projectedTangent( tractionProjection, faces.minus.C ) ) ) ) ) );
  }

  TwoFaceInterfaceMaterialHypoElastic::Tensor3333d TwoFaceInterfaceMaterialHypoElastic::projectedTangent(
    const Tensor3333d& tractionProjection,
    const Tensor3333d& C )
  {
    using namespace Marmot::Math::Tensors::FastorIndices;
    return Fastor::einsum< ijmn, mnkl, to_ijkl >( tractionProjection, C );
  }

  TwoFaceInterfaceMaterialHypoElastic::Matrix21dRowMajor TwoFaceInterfaceMaterialHypoElastic::condensedTangent(
    const Layer&       layer,
    const FaceTrials&  faces,
    const Tensor3333d& tractionProjection ) const
  {
    const CondensationBlocks blocks = condensationBlocks( layer,
                                                          projectedTangent( tractionProjection, faces.plus.C ),
                                                          projectedTangent( tractionProjection, faces.minus.C ) );
    return blocks.px -
           blocks.pz * averagedAcousticTensor( layer, faces, tractionProjection ).fullPivLu().solve( blocks.rx );
  }

  TwoFaceInterfaceMaterialHypoElastic::Vector21d TwoFaceInterfaceMaterialHypoElastic::generalizedStress(
    const Layer&     layer,
    const Tensor33d& stressPlus,
    const Tensor33d& stressMinus ) const
  {
    const Eigen::Map< const Marmot::Math::Vector9d > sigmaPlus( stressPlus.data() );
    const Eigen::Map< const Marmot::Math::Vector9d > sigmaMinus( stressMinus.data() );
    return 0.5 * h * ( layer.BxPlus.transpose() * sigmaPlus + layer.BxMinus.transpose() * sigmaMinus );
  }

  void TwoFaceInterfaceMaterialHypoElastic::writeGeneralizedStress( const Vector21d& p,
                                                                    Tensor3d&        generalizedForce,
                                                                    Tensor33d&       surfaceStressPlus,
                                                                    Tensor33d&       surfaceStressMinus )
  {
    generalizedForce   = Tensor3d( p.data() );
    surfaceStressPlus  = Tensor33d( p.data() + offsetAPlus );
    surfaceStressMinus = Tensor33d( p.data() + offsetAMinus );
  }

  void TwoFaceInterfaceMaterialHypoElastic::writeTangents( const Matrix21dRowMajor& K, Tangents& tangents )
  {
    using Marmot::Math::Tensors::mapEigenToFastor;
    using Marmot::Math::Tensors::FastorTensors::TensorMap93d;

    constexpr int p = offsetAPlus, m = offsetAMinus;

    mapEigenToFastor( tangents.Q_ww )  = K.block< 3, 3 >( 0, 0 );
    mapEigenToFastor( tangents.Q_wAp ) = K.block< 3, 9 >( 0, p );
    mapEigenToFastor( tangents.Q_wAm ) = K.block< 3, 9 >( 0, m );

    // the blocks of the stress of a face with respect to the jump are 9x3 matrices, stored as third order tensors
    mapEigenToFastor( TensorMap93d( tangents.Q_Apw.data() ) ) = K.block< 9, 3 >( p, 0 );
    mapEigenToFastor( tangents.Q_ApAp )                       = K.block< 9, 9 >( p, p );
    mapEigenToFastor( tangents.Q_ApAm )                       = K.block< 9, 9 >( p, m );

    mapEigenToFastor( TensorMap93d( tangents.Q_Amw.data() ) ) = K.block< 9, 3 >( m, 0 );
    mapEigenToFastor( tangents.Q_AmAp )                       = K.block< 9, 9 >( m, p );
    mapEigenToFastor( tangents.Q_AmAm )                       = K.block< 9, 9 >( m, m );
  }

} // namespace Marmot::Materials
