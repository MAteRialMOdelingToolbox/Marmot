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

#include "Marmot/MarmotFastorTensorBasics.h"

#include <Eigen/Dense>

#include <cmath>
#include <stdexcept>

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

    stateLayout.finalize();
  }

  void StabilizedPressureInterfaceMaterialHypoElastic::computeStress( State&               state,
                                                                      Tangents&            tangents,
                                                                      const Deformation&   deformation,
                                                                      const TimeIncrement& timeIncrement )
  {
    using namespace Marmot::Math::Tensors::FastorIndices;
    using Marmot::Math::Vector9d;
    using Marmot::Math::Tensors::deviatoric;
    using Marmot::Math::Tensors::mapEigenToFastor;
    using Marmot::Math::Tensors::FastorTensors::Spatial3D::Deviatoric;
    using Marmot::Math::Tensors::FastorTensors::Spatial3D::I;

    const Layer layer( deformation, h );

    // the term -p I cancels in the traction mismatch of the faces, so the deviator is in equilibrium
    const auto [z, faces] = solveTractionEquilibrium( layer, state.stateVars, timeIncrement, Deviatoric );

    commitFaces( state.stateVars, z, faces );
    writeTangents( condensedTangent( layer, faces, Deviatoric ), tangents );

    // generalized stress of the equilibrated stress dev(sigma) - p I
    const double p = deformation.pressure;
    writeGeneralizedStress( generalizedStress( layer,
                                               Tensor33d( deviatoric( faces.plus.stress ) - p * I ),
                                               Tensor33d( deviatoric( faces.minus.stress ) - p * I ) ),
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
