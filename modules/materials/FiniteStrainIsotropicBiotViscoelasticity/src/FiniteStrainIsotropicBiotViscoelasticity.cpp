#include "Marmot/FiniteStrainIsotropicBiotViscoelasticity.h"
#include "Marmot/MarmotAutomaticDifferentiationForFastor.h"
#include "Marmot/MarmotAutomaticDifferentiationTypes.h"
#include "Marmot/MarmotDeformationMeasures.h"
#include "Marmot/MarmotEigenSystems.h"
#include "Marmot/MarmotEnergyDensityFunctions.h"
#include "Marmot/MarmotFastorTensorBasics.h"
#include "Marmot/MarmotFiniteStrainViscoelasticity.h"
#include "Marmot/MarmotMaterialFiniteStrain.h"
#include "Marmot/MarmotStressMeasures.h"
#include <Fastor/expressions/linalg_ops/unary_trans_op.h>
#include <Fastor/tensor/Tensor.h>
#include <Fastor/tensor_algebra/einsum_explicit.h>
#include <Fastor/tensor_algebra/indicial.h>
#include <stdexcept>
#include <string>

namespace Marmot::Materials {

  using namespace Marmot;
  using namespace Fastor;
  using namespace Marmot::Math::Tensors::FastorIndices;
  using namespace Marmot::Math::Tensors::FastorTensors;

  double FiniteStrainIsotropicBiotViscoelasticity::getDensity( const double* stateVars ) const
  {
    if ( nMaterialProperties <= indexDensity )
      throw std::runtime_error( std::string( __PRETTY_FUNCTION__ ) + ": no density given, it is material property " +
                                std::to_string( indexDensity + 1 ) + "." );
    return materialProperties[indexDensity];
  }
  FiniteStrainIsotropicBiotViscoelasticity::FiniteStrainIsotropicBiotViscoelasticity( const double* materialProperties,
                                                                                      int           nMaterialProperties,
                                                                                      int           materialLabel )
    : Marmot::Materials::MaterialFiniteStrainAD( materialProperties, nMaterialProperties, materialLabel ),
      K( materialProperties[0] ),
      G( materialProperties[1] ),
      maxwellProperties(
        ContinuumMechanics::Viscoelasticity::createMaxwellProperties( static_cast< int >( materialProperties[2] ),
                                                                      &materialProperties[3] ) ),
      indexDensity( 3 + 2 * maxwellProperties.nMaxwell ),
      initialCompliance( Marmot::Math::Tensors::makeOtherScalarType< ADScalar< 3 > >(
        Marmot::Math::Tensors::invertMinorSymmetricFourthOrderTensor( std::get< 2 >(
          ContinuumMechanics::Elasticity::EnergyDensityFunctions::SecondOrder::BiotNeoHooke( evaluate( Spatial3D::I ),
                                                                                             K,
                                                                                             G ) ) ) ) )

  {
    initializeStateLayout();
  }

  void FiniteStrainIsotropicBiotViscoelasticity::computeStressAD( ConstitutiveResponseAD< 3 >& response,
                                                                  const DeformationAD< 3 >&    deformation,
                                                                  const TimeIncrement&         timeIncrement ) const
  {

    using scalar  = ADScalar< 3 >;
    const auto& F = deformation.F;

    using namespace ContinuumMechanics;

    // compute Cauchy-Green deformation
    const Tensor33t< scalar > C = Marmot::ContinuumMechanics::Kinematics::DeformationMeasures::rightCauchyGreen( F );

    // compute eigenvalues and eigenvectors of C
    auto [lam, Q] = Math::computeEigenSystemJacobi( C );
    Tensor33t< scalar > principalStretch( 0. );
    for ( int i = 0; i < 3; ++i ) {
      principalStretch( i, i ) = sqrt( lam( i ) );
    }

    // compute the right stretch tensor U
    const Tensor33t< scalar > U = Q % principalStretch % transpose( Q );

    // compute Biot stress and its derivative with respect to the right stretch tensor
    auto [psi,
          S_biot,
          dS_biot_dU] = Marmot::ContinuumMechanics::Elasticity::EnergyDensityFunctions::SecondOrder::BiotNeoHooke( U,
                                                                                                                   K,
                                                                                                                   G );

    // retrieve Biot stress from the previous increment
    Tensor33d S_biot_old( stateLayout.getPtr( response.stateVars, "S0_old" ) );

    // compute the increment in Biot stress
    const Tensor33t< scalar > dS_biot = S_biot - Marmot::Math::Tensors::makeOtherScalarType< scalar >( S_biot_old );
    memcpy( stateLayout.getPtr( response.stateVars, "S0_old" ),
            Marmot::Math::Tensors::makeReal( S_biot ).data(),
            9 * sizeof( double ) );

    // add viscoelastic contribution to Biot stress using the generalized Maxwell model
    ContinuumMechanics::Viscoelasticity::evaluateGeneralizedMaxwellModel< scalar >( S_biot,
                                                                                    dS_biot_dU,
                                                                                    initialCompliance,
                                                                                    dS_biot,
                                                                                    timeIncrement.dT,
                                                                                    maxwellProperties,
                                                                                    stateLayout
                                                                                      .getPtr( response.stateVars,
                                                                                               "creepStateVars" ) );

    // compute the second Piola-Kirchhoff stress from the Biot stress
    Tensor33t< scalar > S_biot_rotated = transpose( Q ) % S_biot % Q;
    Tensor33t< scalar > PK2_rotated( 0 );

    for ( int i = 0; i < 3; ++i ) {
      for ( int j = 0; j < 3; ++j ) {
        PK2_rotated( i, j ) = 2.0 * S_biot_rotated( i, j ) / ( principalStretch( i, i ) + principalStretch( j, j ) );
      }
    }
    Tensor33t< scalar > PK2 = Q % PK2_rotated % transpose( Q );

    // push forward the second Piola-Kirchhoff stress to get the Kirchhoff stress
    const Tensor33t< scalar > tau = Marmot::ContinuumMechanics::StressMeasures::KirchhoffStressFromPK2( PK2, F );
    response.tau                  = tau;
    response.elasticEnergyDensity = Math::Tensors::makeReal( psi );
  }
} // namespace Marmot::Materials
