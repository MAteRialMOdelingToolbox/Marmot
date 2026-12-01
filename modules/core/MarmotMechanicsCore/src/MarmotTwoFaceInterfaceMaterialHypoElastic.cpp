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

} // namespace

namespace Marmot::Materials {

  TwoFaceInterfaceMaterialHypoElastic::TwoFaceInterfaceMaterialHypoElastic( const std::string& materialName,
                                                                            const double*      matProperties_,
                                                                            int                nMaterialProperties_,
                                                                            int                materialNumber_ )
    : materialNumber( materialNumber_ ),
      materialProperties( matProperties_ ),
      nMaterialProperties( nMaterialProperties_ ),
      h( Marmot::Utilities::checkedMaterialProperty( matProperties_, nMaterialProperties_, 2 ) ),
      baseMaterialProperties(
        InterfaceMaterialHelperFunctions::baseMaterialProperties( matProperties_, nMaterialProperties_ ) ),
      topMaterial(
        InterfaceMaterialHelperFunctions::createBaseMaterial( materialName, baseMaterialProperties, materialNumber_ ) ),
      bottomMaterial(
        InterfaceMaterialHelperFunctions::createBaseMaterial( materialName, baseMaterialProperties, materialNumber_ ) )
  {
    if ( h <= 0.0 ) {
      throw std::invalid_argument( "TwoFaceInterfaceMaterialHypoElastic requires h > 0." );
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
    const Tensor3d& separation = deformation.separationVector;
    if ( Fastor::norm( separation ) > geometryTolerance ) {
      normalSeparation = Fastor::inner( separation, normal );
      if ( normalSeparation <= geometryTolerance ) {
        throw std::invalid_argument( "TwoFaceInterfaceMaterialHypoElastic: the top-bottom connector must have a "
                                     "positive normal component." );
      }
      tangentialSeparation = separation - normalSeparation * normal;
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

    BxPlus                         = Matrix9x21RowMajor::Zero();
    BxMinus                        = Matrix9x21RowMajor::Zero();
    BxPlus.block< 9, 3 >( 0, 0 )   = mapEigenToFastor( Bw );
    BxPlus.block< 9, 9 >( 0, 3 )   = mapEigenToFastor( halfIPlusAsrf );
    BxPlus.block< 9, 9 >( 0, 12 )  = mapEigenToFastor( halfAsrfMinusI );
    BxMinus.block< 9, 3 >( 0, 0 )  = mapEigenToFastor( Bw );
    BxMinus.block< 9, 9 >( 0, 3 )  = mapEigenToFastor( halfAsrfMinusI );
    BxMinus.block< 9, 9 >( 0, 12 ) = mapEigenToFastor( halfIPlusAsrf );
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

      // An elastic step leaves the internal variables untouched. This is material-agnostic, but not a plasticity
      // test on its own: a viscoelastic material updates its Kelvin strains every increment.
      trial.stateChanged = !std::equal( trial.trialStateVars.begin(), trial.trialStateVars.end(), oldStateVars );

      return trial;
    };

    FaceTrials faces;
    faces.plus  = evaluateFace( *topMaterial,
                               "topMaterialStateVars",
                               "stressPlus",
                               Tensor3d( layer.gBar + 0.5 * z ),
                               layer.APlus );
    faces.minus = evaluateFace( *bottomMaterial,
                                "bottomMaterialStateVars",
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

    TensorMap3d( stateLayout.getPtr( stateVars, "normalGradientJump" ) ) = z;

    std::copy( faces.plus.trialStateVars.begin(),
               faces.plus.trialStateVars.end(),
               stateLayout.getPtr( stateVars, "topMaterialStateVars" ) );
    std::copy( faces.minus.trialStateVars.begin(),
               faces.minus.trialStateVars.end(),
               stateLayout.getPtr( stateVars, "bottomMaterialStateVars" ) );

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
    surfaceStressPlus  = Tensor33d( p.data() + 3 );
    surfaceStressMinus = Tensor33d( p.data() + 12 );
  }

  void TwoFaceInterfaceMaterialHypoElastic::writeTangents( const Matrix21dRowMajor& K, Tangents& tangents )
  {
    using Marmot::Math::Tensors::mapEigenToFastor;
    using Marmot::Math::Tensors::FastorTensors::TensorMap93d;

    mapEigenToFastor( tangents.Q_ww )  = K.block< 3, 3 >( 0, 0 );
    mapEigenToFastor( tangents.Q_wAp ) = K.block< 3, 9 >( 0, 3 );
    mapEigenToFastor( tangents.Q_wAm ) = K.block< 3, 9 >( 0, 12 );

    // the blocks of the stress of a face with respect to the jump are 9x3 matrices, stored as third order tensors
    mapEigenToFastor( TensorMap93d( tangents.Q_Apw.data() ) ) = K.block< 9, 3 >( 3, 0 );
    mapEigenToFastor( tangents.Q_ApAp )                       = K.block< 9, 9 >( 3, 3 );
    mapEigenToFastor( tangents.Q_ApAm )                       = K.block< 9, 9 >( 3, 12 );

    mapEigenToFastor( TensorMap93d( tangents.Q_Amw.data() ) ) = K.block< 9, 3 >( 12, 0 );
    mapEigenToFastor( tangents.Q_AmAp )                       = K.block< 9, 9 >( 12, 3 );
    mapEigenToFastor( tangents.Q_AmAm )                       = K.block< 9, 9 >( 12, 12 );
  }

} // namespace Marmot::Materials
