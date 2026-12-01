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

#include "Marmot/MarmotMaterialHypoElasticFactory.h"
#include "Marmot/MarmotTensor.h"
#include "Marmot/MarmotTypedefs.h"
#include "Marmot/MarmotUtils.h"
#include "Marmot/MarmotVoigt.h"

#include <Eigen/Dense>

#include <algorithm>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

  /// tolerance of the geometry of the connector and of the interface normal
  constexpr double geometryTolerance = 1.0e-12;

  /**
   * @brief Map vec(A) to vec(A) - vec((A d_tau) (x) n) / normalSeparation, the surface gradient of a face corrected
   * by the tangential offset of the connector.
   *
   * @param[in] normal unit normal of the interface
   * @param[in] tangentialSeparation tangential part of the connector
   * @param[in] normalSeparation normal separation of the two faces
   * @return the 9x9 map
   */
  Eigen::Matrix< double, 9, 9, Eigen::RowMajor > surfaceToGradient( const Eigen::Vector3d& normal,
                                                                    const Eigen::Vector3d& tangentialSeparation,
                                                                    double                 normalSeparation )
  {
    Eigen::Matrix< double, 9, 9, Eigen::RowMajor > map = Eigen::Matrix< double, 9, 9, Eigen::RowMajor >::Zero();

    for ( int k = 0; k < 3; ++k ) {
      for ( int l = 0; l < 3; ++l ) {
        for ( int b = 0; b < 3; ++b ) {
          const double identityPart   = l == b ? 1.0 : 0.0;
          map( 3 * k + l, 3 * k + b ) = identityPart - tangentialSeparation( b ) * normal( l ) / normalSeparation;
        }
      }
    }

    return map;
  }

} // namespace

namespace Marmot::Materials {

  TwoFaceInterfaceMaterialHypoElastic::TwoFaceInterfaceMaterialHypoElastic( const std::string& materialName,
                                                                            const double*      matProperties_,
                                                                            int                nMaterialProperties_,
                                                                            int                materialNumber_ )
    : materialNumber( materialNumber_ ),
      materialProperties( matProperties_ ),
      nMaterialProperties( nMaterialProperties_ ),
      h( Marmot::Utilities::checkedMaterialProperty( matProperties_, nMaterialProperties_, 2 ) )
  {
    if ( h <= 0.0 ) {
      throw std::invalid_argument( "TwoFaceInterfaceMaterialHypoElastic requires h > 0." );
    }

    baseMaterialProperties.reserve( nMaterialProperties - 1 );
    baseMaterialProperties.push_back( materialProperties[0] );
    baseMaterialProperties.push_back( materialProperties[1] );
    baseMaterialProperties.insert( baseMaterialProperties.end(),
                                   materialProperties + 3,
                                   materialProperties + nMaterialProperties );

    for ( auto* face : { &topMaterial, &bottomMaterial } ) {
      face->reset( Marmot::Registry::MaterialHypoElasticFactory::createMaterial( materialName,
                                                                                 baseMaterialProperties.data(),
                                                                                 static_cast< int >(
                                                                                   baseMaterialProperties.size() ),
                                                                                 materialNumber ) );
      if ( !*face ) {
        throw std::invalid_argument( "Unknown base material for TwoFaceInterfaceMaterialHypoElastic: " + materialName );
      }
    }

    stateLayout.add( "topMaterialStateVars", topMaterial->getNumberOfRequiredStateVars() );
    stateLayout.add( "bottomMaterialStateVars", bottomMaterial->getNumberOfRequiredStateVars() );
    stateLayout.add( "normalGradientJump", 3 );
    // Each face carries its own committed Cauchy stress. Recovering them instead from the single generalized force is
    // exact only where t+ == t- holds identically; any residual splits the two faces and compounds over increments.
    stateLayout.add( "stressPlus", 6 );
    stateLayout.add( "stressMinus", 6 );
  }

  void TwoFaceInterfaceMaterialHypoElastic::setCharacteristicElementLength( double length )
  {
    characteristicElementLength = length;
    topMaterial->setCharacteristicElementLength( length );
    bottomMaterial->setCharacteristicElementLength( length );
  }

  Marmot::Utilities::StateView TwoFaceInterfaceMaterialHypoElastic::getStateView( const std::string& stateName,
                                                                                  double*            stateVars ) const
  {
    const std::size_t n = stateName.size();
    if ( n > 3 && stateName.compare( n - 3, 3, "Top" ) == 0 )
      return topMaterial->getStateView( stateName.substr( 0, n - 3 ),
                                        stateLayout.getPtr( stateVars, "topMaterialStateVars" ) );
    if ( n > 6 && stateName.compare( n - 6, 6, "Bottom" ) == 0 )
      return bottomMaterial->getStateView( stateName.substr( 0, n - 6 ),
                                           stateLayout.getPtr( stateVars, "bottomMaterialStateVars" ) );
    return stateLayout.getStateView( stateVars, stateName );
  }

  void TwoFaceInterfaceMaterialHypoElastic::initializeYourself( double* stateVars, int nStateVars )
  {
    std::fill( stateVars, stateVars + nStateVars, 0.0 );

    topMaterial->initializeYourself( stateLayout.getPtr( stateVars, "topMaterialStateVars" ),
                                     topMaterial->getNumberOfRequiredStateVars() );
    bottomMaterial->initializeYourself( stateLayout.getPtr( stateVars, "bottomMaterialStateVars" ),
                                        bottomMaterial->getNumberOfRequiredStateVars() );
  }

  double TwoFaceInterfaceMaterialHypoElastic::getDensity()
  {
    return topMaterial->getDensity( nullptr );
  }

  TwoFaceInterfaceMaterialHypoElastic::Layer TwoFaceInterfaceMaterialHypoElastic::evaluateLayer(
    const Deformation& deformation ) const
  {
    using Marmot::Math::Tensors::contractionOperator;
    using Marmot::Math::Tensors::dyadicProductOperator;

    Layer layer;

    layer.normal            = Eigen::Map< const Vector3d >( deformation.normal.data() );
    const double normalNorm = layer.normal.norm();
    if ( normalNorm <= geometryTolerance ) {
      throw std::invalid_argument( "TwoFaceInterfaceMaterialHypoElastic: interface normal is zero." );
    }
    layer.normal /= normalNorm;

    // the connector between the faces; coincident faces are separated by the thickness along the normal
    const Eigen::Map< const Vector3d > separation( deformation.separationVector.data() );
    if ( separation.norm() <= geometryTolerance ) {
      layer.normalSeparation     = h;
      layer.tangentialSeparation = Vector3d::Zero();
    }
    else {
      layer.normalSeparation = separation.dot( layer.normal );
      if ( layer.normalSeparation <= geometryTolerance ) {
        throw std::invalid_argument( "TwoFaceInterfaceMaterialHypoElastic: the top-bottom connector must have a "
                                     "positive normal component." );
      }
      layer.tangentialSeparation = separation - layer.normalSeparation * layer.normal;
    }
    const double ell = layer.normalSeparation;

    const Eigen::Map< const Vector3d > dUPlus( deformation.dU.data() );
    const Eigen::Map< const Vector3d > dUMinus( deformation.dU.data() + 3 );
    const Vector3d                     w = dUPlus - dUMinus;

    layer.APlus                 = Eigen::Map< const Matrix3dRowMajor >( deformation.dSurfaceStrain.data() );
    layer.AMinus                = Eigen::Map< const Matrix3dRowMajor >( deformation.dSurfaceStrain.data() + 9 );
    const Matrix3dRowMajor ABar = 0.5 * ( layer.APlus + layer.AMinus );

    layer.gBar = ( w - ABar * layer.tangentialSeparation ) / ell;

    layer.Rt = contractionOperator( layer.normal );
    layer.Bn = dyadicProductOperator( layer.normal );

    // G+ = A+ + (gBar + z/2) (x) n and G- = A- + (gBar - z/2) (x) n, as maps of x = (w, A+, A-) at z = 0
    const Matrix9x3RowMajor Bw                = dyadicProductOperator( Vector3d( layer.normal / ell ) );
    const Matrix9dRowMajor  Asrf              = surfaceToGradient( layer.normal, layer.tangentialSeparation, ell );
    const Matrix9dRowMajor  I9                = Matrix9dRowMajor::Identity();
    const Matrix9dRowMajor  half_I_plus_Asrf  = 0.5 * ( I9 + Asrf );
    const Matrix9dRowMajor  half_Asrf_minus_I = 0.5 * ( Asrf - I9 );

    layer.BxPlus                         = Matrix9x21RowMajor::Zero();
    layer.BxMinus                        = Matrix9x21RowMajor::Zero();
    layer.BxPlus.block< 9, 3 >( 0, 0 )   = Bw;
    layer.BxPlus.block< 9, 9 >( 0, 3 )   = half_I_plus_Asrf;
    layer.BxPlus.block< 9, 9 >( 0, 12 )  = half_Asrf_minus_I;
    layer.BxMinus.block< 9, 3 >( 0, 0 )  = Bw;
    layer.BxMinus.block< 9, 9 >( 0, 3 )  = half_Asrf_minus_I;
    layer.BxMinus.block< 9, 9 >( 0, 12 ) = half_I_plus_Asrf;

    return layer;
  }

  TwoFaceInterfaceMaterialHypoElastic::FaceTrials TwoFaceInterfaceMaterialHypoElastic::evaluateFaces(
    const Layer&         layer,
    const Vector3d&      z,
    double*              stateVars,
    const TimeIncrement& timeIncrement ) const
  {
    using namespace Marmot::ContinuumMechanics;

    // the base materials expect the current time, i.e. the time at the end of the increment
    const MaterialHypoElastic::timeInfo timeInfo{ timeIncrement.timeOld + timeIncrement.dT, timeIncrement.dT };

    // A trial restarts from a scratch copy of the state at the beginning of the increment, so that the state is
    // never accumulated across the evaluations of a local iteration.
    auto evaluateFace = [&]( MaterialHypoElastic&    material,
                             const char*             stateName,
                             const char*             stressName,
                             const Vector3d&         g,
                             const Matrix3dRowMajor& A ) {
      const double* oldStateVars = stateLayout.getPtr( stateVars, stateName );
      const int     nStateVars   = material.getNumberOfRequiredStateVars();

      FaceTrial trial;
      trial.trialStateVars.assign( oldStateVars, oldStateVars + nStateVars );

      const Marmot::Math::Vector6d stressOldVoigt = Eigen::Map< const Marmot::Math::Vector6d >(
        stateLayout.getPtr( stateVars, stressName ) );
      const Matrix3dRowMajor stressOld = Eigen::Matrix3d( Voigt::voigtToStress( stressOldVoigt ) );
      const Eigen::Matrix3d  stressOldSym( 0.5 * ( stressOld + stressOld.transpose() ) );

      const Matrix3dRowMajor       G                    = A + g * layer.normal.transpose();
      const Matrix3dRowMajor       strainIncrement      = 0.5 * ( G + G.transpose() );
      const Marmot::Math::Vector6d strainIncrementVoigt = Voigt::strainToVoigt( strainIncrement );

      Marmot::Math::Matrix6d       tangentVoigt = Marmot::Math::Matrix6d::Zero();
      MaterialHypoElastic::state3D baseState{ Voigt::stressToVoigt( stressOldSym ),
                                              0.0,
                                              0.0,
                                              trial.trialStateVars.data() };

      material.computeStress( baseState, tangentVoigt, strainIncrementVoigt, timeInfo );

      trial.stress = Eigen::Matrix3d( Voigt::voigtToStress( baseState.stress ) );

      // the stress depends on the symmetric part of the gradient only, so d(sigma_ij)/d(G_kl) is the stiffness tensor
      const Tensor3333d stiffness = Voigt::voigtToStiffness( tangentVoigt );
      trial.CFull                 = Marmot::Math::Tensors::mapEigenToFastor( stiffness );

      // An elastic step leaves the internal variables untouched. This is material-agnostic, but not a plasticity
      // test on its own: a viscoelastic material updates its Kelvin strains every increment.
      trial.stateChanged = !std::equal( trial.trialStateVars.begin(), trial.trialStateVars.end(), oldStateVars );

      return trial;
    };

    FaceTrials faces;
    faces.plus  = evaluateFace( *topMaterial, "topMaterialStateVars", "stressPlus", layer.gBar + 0.5 * z, layer.APlus );
    faces.minus = evaluateFace( *bottomMaterial,
                                "bottomMaterialStateVars",
                                "stressMinus",
                                layer.gBar - 0.5 * z,
                                layer.AMinus );
    return faces;
  }

  void TwoFaceInterfaceMaterialHypoElastic::commitFaces( double*           stateVars,
                                                         const Vector3d&   z,
                                                         const FaceTrials& faces ) const
  {
    using namespace Marmot::ContinuumMechanics;

    Eigen::Map< Vector3d >( stateLayout.getPtr( stateVars, "normalGradientJump" ) ) = z;

    std::copy( faces.plus.trialStateVars.begin(),
               faces.plus.trialStateVars.end(),
               stateLayout.getPtr( stateVars, "topMaterialStateVars" ) );
    std::copy( faces.minus.trialStateVars.begin(),
               faces.minus.trialStateVars.end(),
               stateLayout.getPtr( stateVars, "bottomMaterialStateVars" ) );

    // each face's own Cauchy stress, from which the next increment restarts
    const Eigen::Matrix3d plusSym( 0.5 * ( faces.plus.stress + faces.plus.stress.transpose() ) );
    const Eigen::Matrix3d minusSym( 0.5 * ( faces.minus.stress + faces.minus.stress.transpose() ) );
    Eigen::Map< Marmot::Math::Vector6d >( stateLayout.getPtr( stateVars, "stressPlus" ) ) = Voigt::stressToVoigt(
      plusSym );
    Eigen::Map< Marmot::Math::Vector6d >( stateLayout.getPtr( stateVars, "stressMinus" ) ) = Voigt::stressToVoigt(
      minusSym );
  }

  TwoFaceInterfaceMaterialHypoElastic::CondensationBlocks TwoFaceInterfaceMaterialHypoElastic::condensationBlocks(
    const Layer&            layer,
    const Matrix9dRowMajor& CPlus,
    const Matrix9dRowMajor& CMinus ) const
  {
    const double            sideThickness = 0.5 * h;
    const Matrix9x3RowMajor BzPlus        = 0.5 * layer.Bn;
    const Matrix9x3RowMajor BzMinus       = -0.5 * layer.Bn;

    // the blocks are constructed from their expressions, not assigned: Eigen evaluates an assigned product through
    // a temporary of another storage order, which rounds differently
    return CondensationBlocks{ layer.Rt * ( CPlus * layer.BxPlus - CMinus * layer.BxMinus ),
                               sideThickness * ( layer.BxPlus.transpose() * CPlus * layer.BxPlus +
                                                 layer.BxMinus.transpose() * CMinus * layer.BxMinus ),
                               sideThickness * ( layer.BxPlus.transpose() * CPlus * BzPlus +
                                                 layer.BxMinus.transpose() * CMinus * BzMinus ) };
  }

  TwoFaceInterfaceMaterialHypoElastic::Vector21d TwoFaceInterfaceMaterialHypoElastic::generalizedStress(
    const Layer&    layer,
    const Vector9d& stressPlus,
    const Vector9d& stressMinus ) const
  {
    return 0.5 * h * ( layer.BxPlus.transpose() * stressPlus + layer.BxMinus.transpose() * stressMinus );
  }

  void TwoFaceInterfaceMaterialHypoElastic::writeGeneralizedStress( const Vector21d& p,
                                                                    Tensor3d&        generalizedForce,
                                                                    Tensor33d&       surfaceStressPlus,
                                                                    Tensor33d&       surfaceStressMinus )
  {
    generalizedForce   = Tensor3d( p.data() );
    surfaceStressPlus  = Tensor33d( p.data() + 3 );
    surfaceStressMinus = Tensor33d( p.data() + 12 );
  }

  void TwoFaceInterfaceMaterialHypoElastic::writeTangents( const Matrix21dRowMajor& K, Tangents& tangents )
  {
    using Marmot::Math::Tensors::mapEigenToFastor;

    mapEigenToFastor( tangents.Q_ww )  = K.block< 3, 3 >( 0, 0 );
    mapEigenToFastor( tangents.Q_wAp ) = K.block< 3, 9 >( 0, 3 );
    mapEigenToFastor( tangents.Q_wAm ) = K.block< 3, 9 >( 0, 12 );

    // the blocks of the stress of a face with respect to the jump are 9x3 matrices, stored as third order tensors
    Eigen::Map< Matrix9x3RowMajor >( tangents.Q_Apw.data() ) = K.block< 9, 3 >( 3, 0 );
    mapEigenToFastor( tangents.Q_ApAp )                      = K.block< 9, 9 >( 3, 3 );
    mapEigenToFastor( tangents.Q_ApAm )                      = K.block< 9, 9 >( 3, 12 );

    Eigen::Map< Matrix9x3RowMajor >( tangents.Q_Amw.data() ) = K.block< 9, 3 >( 12, 0 );
    mapEigenToFastor( tangents.Q_AmAp )                      = K.block< 9, 9 >( 12, 3 );
    mapEigenToFastor( tangents.Q_AmAm )                      = K.block< 9, 9 >( 12, 12 );
  }

} // namespace Marmot::Materials
