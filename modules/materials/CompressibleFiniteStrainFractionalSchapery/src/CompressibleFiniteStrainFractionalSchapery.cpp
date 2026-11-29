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

#include "Marmot/CompressibleFiniteStrainFractionalSchapery.h"
#include "Marmot/MarmotAutomaticDifferentiationForFastor.h"
#include "Marmot/MarmotAutomaticDifferentiationTypes.h"
#include "Marmot/MarmotDeformationMeasures.h"
#include "Marmot/MarmotEnergyDensityFunctions.h"
#include "Marmot/MarmotFastorTensorBasics.h"
#include "Marmot/MarmotFiniteStrainViscoelasticity.h"
#include "Marmot/MarmotMaterialFiniteStrain.h"
#include "Marmot/MarmotMath.h"
#include "Marmot/MarmotStressMeasures.h"
#include <Fastor/expressions/linalg_ops/unary_trans_op.h>
#include <Fastor/tensor/Tensor.h>
#include <Fastor/tensor_algebra/einsum_explicit.h>
#include <Fastor/tensor_algebra/indicial.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <stdexcept>
#include <tuple>

namespace Marmot::Materials {

  using namespace Fastor;
  using namespace Marmot::Math::Tensors::FastorIndices;
  using namespace Marmot::Math::Tensors::FastorTensors;

  CompressibleFiniteStrainFractionalSchapery::CompressibleFiniteStrainFractionalSchapery(
    const double* materialProperties,
    int           nMaterialProperties,
    int           materialLabel )
    : MaterialFiniteStrain( materialProperties, nMaterialProperties, materialLabel ),
      hyperelasticBase( static_cast< HyperelasticBase >( materialProperties[0] ) ),
      onlyShearCreep( materialProperties[1] ),
      elasticProperties( &materialProperties[2], nElasticPropertiesMap.at( hyperelasticBase ) ),
      alpha( materialProperties[2 + nElasticPropertiesMap.at( hyperelasticBase )] ),
      tau0( materialProperties[3 + nElasticPropertiesMap.at( hyperelasticBase )] ),
      g_inf( materialProperties[4 + nElasticPropertiesMap.at( hyperelasticBase )] ),
      a1( materialProperties[5 + nElasticPropertiesMap.at( hyperelasticBase )] ),
      a2( materialProperties[6 + nElasticPropertiesMap.at( hyperelasticBase )] ),
      b_S( materialProperties[7 + nElasticPropertiesMap.at( hyperelasticBase )] )
  {
    initializeFractionalSpectrum();
    initializeStateLayout();
  }

  void CompressibleFiniteStrainFractionalSchapery::initializeFractionalSpectrum()
  {
    // Discretize the continuous fractional power-law spectrum over 5 logarithmic decades around tau0
    const double alpha_safe = std::clamp( alpha, 0.01, 0.99 );
    const double tau0_safe  = std::max( tau0, 1e-4 );
    const double g_inf_safe = std::clamp( g_inf, 0.01, 0.99 );

    // Spanning 5 decades: 1e-2 * tau0, 1e-1 * tau0, tau0, 1e1 * tau0, 1e2 * tau0
    const double factors[nFractionalModes] = { 0.01, 0.1, 1.0, 10.0, 100.0 };
    double       sumWeight                 = 0.0;
    double       weights[nFractionalModes];

    fractionalSpectrum.nMaxwell = nFractionalModes;
    fractionalSpectrum.tau.resize( nFractionalModes );
    fractionalSpectrum.gamma.resize( nFractionalModes );

    for ( int m = 0; m < nFractionalModes; ++m ) {
      fractionalSpectrum.tau[m] = std::max( tau0_safe * factors[m], 1e-6 );
      // Power-law spectral distribution: weight_m ~ (tau_m / tau0)^(-alpha)
      weights[m] = std::pow( factors[m], -alpha_safe );
      sumWeight += weights[m];
    }

    // the weights of the modes sum up to 1 - g_inf, which leaves g_inf for the equilibrium response
    fractionalSpectrum.sumGamma = 1.0 - g_inf_safe;
    for ( int m = 0; m < nFractionalModes; ++m ) {
      fractionalSpectrum.gamma[m] = fractionalSpectrum.sumGamma * ( weights[m] / sumWeight );
    }
  }

  double CompressibleFiniteStrainFractionalSchapery::getDensity( const double* stateVars ) const
  {
    (void)stateVars;
    const int nRequired = 2 + nElasticPropertiesMap.at( hyperelasticBase ) + 6;
    if ( nMaterialProperties > nRequired ) {
      return materialProperties[nMaterialProperties - 1];
    }
    return 0.0;
  }

  std::tuple< double, Tensor33d, Tensor3333d > CompressibleFiniteStrainFractionalSchapery::
    computeEnergyDensityAndDerivatives( const Tensor33d& C ) const
  {
    using namespace Marmot::ContinuumMechanics::Elasticity::EnergyDensityFunctions;
    using Dual = Marmot::Math::Differentiation::Automatic::HessianDual< 9 >;

    // every base is the sum of its isochoric part and the volumetric penalty potential, with closed-form
    // derivatives, except PenceGouNeoHooke, which is differentiated automatically
    const auto& par = elasticProperties;

    switch ( hyperelasticBase ) {
    case NeoHooke:
      return SecondOrder::DecoupledPotential( C, Isochoric::NeoHooke{ par[0] }, Volumetric::Penalty{ par[1] } );
    case Yeoh:
      return SecondOrder::DecoupledPotential( C,
                                              Isochoric::Yeoh{ par[0], par[1], par[2] },
                                              Volumetric::Penalty{ par[3] } );
    case PenceGouNeoHooke:
      return Marmot::Math::Differentiation::Automatic::SecondOrder::d2f_dT2<
        3 >( [K = par[0],
              G = par[1]]( const Tensor33t< Dual >& C_ad ) -> Dual { return PenceGouPotentialB< Dual >( C_ad, K, G ); },
             C );
    case MooneyRivlin:
      return SecondOrder::DecoupledPotential( C,
                                              Isochoric::MooneyRivlin{ par[0], par[1] },
                                              Volumetric::Penalty{ par[2] } );
    case ArrudaBoyce:
      return SecondOrder::DecoupledPotential( C,
                                              Isochoric::ArrudaBoyce8Chain{ par[0], par[1] },
                                              Volumetric::Penalty{ par[2] } );
    default:
      throw std::runtime_error(
        "CompressibleFiniteStrainFractionalSchapery::computeEnergyDensityAndDerivatives: Unknown hyperelastic base." );
    }
  }

  void CompressibleFiniteStrainFractionalSchapery::computeStress( ConstitutiveResponse< 3 >& response,
                                                                  AlgorithmicModuli< 3 >&    tangents,
                                                                  const Deformation< 3 >&    deformation,
                                                                  const TimeIncrement&       timeIncrement ) const
  {
    const auto& F = deformation.F;

    using namespace Marmot::ContinuumMechanics;
    const Tensor33d C = Kinematics::DeformationMeasures::rightCauchyGreen( F );

    const auto [psi_, dPsi_dC, d2Psi_dCdC] = computeEnergyDensityAndDerivatives( C );

    // Instantaneous PK2 stress
    const Tensor33d PK2zero = 2. * dPsi_dC;

    // Split into volumetric and isochoric/deviatoric parts
    const Tensor33d PK2vol = ( onlyShearCreep / 3.0 ) * trace( PK2zero ) * Spatial3D::I;
    const Tensor33d PK2iso = PK2zero - PK2vol;

    // First invariant of unimodular C
    const double detC        = determinant( C );
    const double J23         = std::cbrt( std::max( detC, 1e-12 ) );
    const double Ibar1       = trace( C ) / J23;
    const double trC_minus_3 = std::max( Ibar1 - 3.0, 0.0 );

    // Schapery nonlinear strain functions
    const double g1 = std::max( 1.0 + a1 * trC_minus_3, 0.01 );
    const double g2 = std::max( 1.0 + a2 * trC_minus_3, 0.01 );
    const double aS = std::clamp( std::exp( -b_S * trC_minus_3 ), 1e-6, 1e6 );

    // Reduced time increment
    const double d_psi = ( timeIncrement.dT > 0.0 ) ? ( timeIncrement.dT / aS ) : 0.0;

    // Effective driving stress
    const Tensor33d S_eff = g2 * PK2iso;

    // Old effective stress from state variables
    TensorMap33d    S_eff_old = stateLayout.getAs< TensorMap33d >( response.stateVars, "S0_old" );
    const Tensor33d dS_eff    = S_eff - S_eff_old;
    std::memcpy( S_eff_old.data(), S_eff.data(), 9 * sizeof( double ) );

    double* creepStateVars = stateLayout.getPtr( response.stateVars, "creepStateVars" );

    // Algorithmic tangent operator dPK2 / dE
    const Tensor3333d dPK2_dE    = 4. * d2Psi_dCdC;
    const Tensor3333d dPK2vol_dE = onlyShearCreep / 3.0 *
                                   outer( Spatial3D::I, einsum< ijkl, kl >( dPK2_dE, Spatial3D::I ) );
    const Tensor3333d dPK2iso_dE = dPK2_dE - dPK2vol_dE;

    // Generalized Maxwell update of the effective stress in reduced time: returns g_inf * S_eff plus the stresses of
    // the modes, and the tangent scaled accordingly
    const double g_inf_eq   = 1.0 - fractionalSpectrum.sumGamma;
    Tensor33d    S_maxwell  = S_eff;
    Tensor3333d  dS_maxwell = g2 * dPK2iso_dE;
    Viscoelasticity::evaluateGeneralizedMaxwellModel( S_maxwell,
                                                      dS_maxwell,
                                                      dS_eff,
                                                      d_psi,
                                                      fractionalSpectrum,
                                                      creepStateVars );

    // Nonequilibrium part: the Maxwell stress without its equilibrium share
    const Tensor33d   S_neq     = S_maxwell - g_inf_eq * S_eff;
    const Tensor3333d dS_neq_dE = dS_maxwell - g_inf_eq * g2 * dPK2iso_dE;

    // Assemble total PK2 stress: volumetric + equilibrium isochoric + nonequilibrium isochoric
    const Tensor33d   PK2           = evaluate( PK2vol + g_inf_eq * PK2iso + g1 * S_neq );
    const Tensor3333d dPK2_total_dE = evaluate( dPK2vol_dE + g_inf_eq * dPK2iso_dE + g1 * dS_neq_dE );

    response.elasticEnergyDensity = psi_;

    // Push forward to the Kirchhoff stress and the algorithmic tangent operator dtau / dF
    const Tensor3333d dPK2_total_dC = 0.5 * dPK2_total_dE;
    std::tie( response.tau,
              tangents.dTau_dF )    = StressMeasures::FirstOrder::KirchhoffStressAndTangentFromPK2( PK2,
                                                                                                 dPK2_total_dC,
                                                                                                 F );
  }

} // namespace Marmot::Materials
