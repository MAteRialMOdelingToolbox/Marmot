#include "Marmot/CompressibleFiniteStrainLinearViscoelasticity.h"
#include "Marmot/MarmotAutomaticDifferentiationForFastor.h"
#include "Marmot/MarmotAutomaticDifferentiationTypes.h"
#include "Marmot/MarmotDeformationMeasures.h"
#include "Marmot/MarmotEnergyDensityFunctions.h"
#include "Marmot/MarmotFastorTensorBasics.h"
#include "Marmot/MarmotFiniteStrainViscoelasticity.h"
#include "Marmot/MarmotJournal.h"
#include "Marmot/MarmotMaterialFiniteStrain.h"
#include "Marmot/MarmotStressMeasures.h"
#include <Fastor/expressions/linalg_ops/unary_trans_op.h>
#include <Fastor/tensor/Tensor.h>
#include <Fastor/tensor_algebra/einsum_explicit.h>
#include <Fastor/tensor_algebra/indicial.h>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>

namespace Marmot::Materials {

  using namespace Marmot;
  using namespace Fastor;
  using namespace Marmot::Math::Tensors::FastorIndices;
  using namespace Marmot::Math::Tensors::FastorTensors;

  double CompressibleFiniteStrainLinearViscoelasticity::getDensity( const double* stateVars ) const
  {
    if ( nMaterialProperties <= indexDensity )
      throw std::runtime_error( std::string( __PRETTY_FUNCTION__ ) + ": no density given, it is material property " +
                                std::to_string( indexDensity + 1 ) + "." );
    return materialProperties[indexDensity];
  }

  namespace {

    /* Minor-symmetric part of a fourth-order tensor, 1/4 ( H_ijkl + H_jikl + H_ijlk + H_jilk ). */
    template < typename T >
    Tensor3333t< T > minorSymmetricPart( const Tensor3333t< T >& H )
    {
      Tensor3333t< T > HSym;
      for ( int i = 0; i < 3; i++ )
        for ( int j = i; j < 3; j++ )
          for ( int k = 0; k < 3; k++ )
            for ( int l = k; l < 3; l++ ) {
              const T symmetrized = .25 * ( H( i, j, k, l ) + H( j, i, k, l ) + H( i, j, l, k ) + H( j, i, l, k ) );
              HSym( i, j, k, l )  = symmetrized;
              HSym( j, i, k, l )  = symmetrized;
              HSym( i, j, l, k )  = symmetrized;
              HSym( j, i, l, k )  = symmetrized;
            }
      return HSym;
    }

    /* Energy density and its first three derivatives w.r.t. a symmetric C from a closed-form SecondOrder potential
     * (energy, dPsi/dC, d2Psi/dCdC; generic in the scalar type). The third derivative is the derivative of the
     * closed-form second derivative by first-order dual numbers, which takes 6 evaluations (one per independent
     * entry of C) instead of the 6 x 81 evaluations of third-order dual numbers on the plain potential.
     *
     * The potentials are functions of a general (not necessarily symmetric) C, so their derivatives w.r.t. the
     * independent entries C_ij and C_ji differ (e.g. tr(C C) gives d2/dC01dC01 = 0 but d2/dC01dC10 = 2). Only the
     * symmetric part acts on symmetric increments of C: all derivatives are those of Psi( sym( C ) ), i.e. projected
     * onto their minor-symmetric parts. */
    template < typename SecondOrderPotential >
    std::tuple< double, Tensor33d, Tensor3333d, Tensor333333d > differentiateSecondOrderPotential(
      const SecondOrderPotential& potential,
      const Tensor33d&            C )
    {
      // the value parts of every dual evaluation are the energy density and its first derivative at C
      double    psi = 0.;
      Tensor33d dPsi_dC;

      const auto
        [d2Psi_dCdC, d3Psi_dCdCdC] =
          Marmot::
            Math::
              Differentiation::
                Automatic::
                  dF_dSymmetricT(
                    [&potential, &psi, &dPsi_dC]( const Tensor33t< Marmot::Math::Differentiation::Automatic::dual >&
                                                    C_ad ) {
                      const auto [psi_ad, dPsi_dC_ad, d2Psi_dCdC_ad] = potential( C_ad );
                      psi = Marmot::Math::Differentiation::Automatic::value( psi_ad );
                      for ( int i = 0; i < 3; i++ )
                        for ( int j = 0; j < 3; j++ )
                          dPsi_dC( i, j ) = .5 *
                                            ( Marmot::Math::Differentiation::Automatic::value( dPsi_dC_ad( i, j ) ) +
                                              Marmot::Math::Differentiation::Automatic::value( dPsi_dC_ad( j, i ) ) );
                      return minorSymmetricPart( d2Psi_dCdC_ad );
                    },
                    C );

      return { psi, dPsi_dC, d2Psi_dCdC, d3Psi_dCdCdC };
    }

    /* Evaluate a closed-form SecondOrder potential at double precision and symmetrize its derivatives w.r.t. C. */
    template < typename SecondOrderPotential >
    std::tuple< double, Tensor33d, Tensor3333d > evaluateSecondOrderPotential( const SecondOrderPotential& potential,
                                                                               const Tensor33d&            C )
    {
      const auto [psi, dPsi_dC_raw, d2Psi_dCdC_raw] = potential( C );
      Tensor33d dPsi_dC;
      for ( int i = 0; i < 3; i++ )
        for ( int j = 0; j < 3; j++ )
          dPsi_dC( i, j ) = 0.5 * ( dPsi_dC_raw( i, j ) + dPsi_dC_raw( j, i ) );
      return { psi, dPsi_dC, minorSymmetricPart( d2Psi_dCdC_raw ) };
    }

    /* Combine separate isochoric and volumetric SecondOrder potentials according to onlyShearCreep.
     * When onlyShearCreep == 1, the volumetric third derivative is not needed and is skipped. */
    template < typename IsochoricPotential, typename VolumetricPotential >
    std::tuple< double, Tensor33d, Tensor3333d, Tensor33d, Tensor3333d, Tensor333333d > splitDecoupledPotentials(
      const IsochoricPotential&  isoPotential,
      const VolumetricPotential& volPotential,
      const Tensor33d&           C,
      const double               onlyShearCreep )
    {
      const auto [psiIso, dPsiIso_dC, d2PsiIso_dCdC, d3PsiIso_dCdCdC] = differentiateSecondOrderPotential( isoPotential,
                                                                                                           C );
      if ( onlyShearCreep == 1.0 ) {
        const auto [psiVol, dPsiVol_dC, d2PsiVol_dCdC] = evaluateSecondOrderPotential( volPotential, C );
        return { psiIso + psiVol,
                 2. * dPsiVol_dC,
                 4. * d2PsiVol_dCdC,
                 2. * dPsiIso_dC,
                 4. * d2PsiIso_dCdC,
                 8. * d3PsiIso_dCdCdC };
      }

      const auto [psiVol, dPsiVol_dC, d2PsiVol_dCdC, d3PsiVol_dCdCdC] = differentiateSecondOrderPotential( volPotential,
                                                                                                           C );
      const double oneMinusFlag                                       = 1.0 - onlyShearCreep;
      return { psiIso + psiVol,
               ( 2. * onlyShearCreep ) * dPsiVol_dC,
               ( 4. * onlyShearCreep ) * d2PsiVol_dCdC,
               2. * ( dPsiIso_dC + oneMinusFlag * dPsiVol_dC ),
               4. * ( d2PsiIso_dCdC + oneMinusFlag * d2PsiVol_dCdC ),
               8. * ( d3PsiIso_dCdCdC + oneMinusFlag * d3PsiVol_dCdCdC ) };
    }

    /* Material-deviatoric PK2 stress S_dev = DEV[S_0] = G ( I - (I_1 / 3) C^{-1} ) and its material tangent
     * dS_dev/dE for Coupled::StandardNeoHooke, both strictly independent of K (and lambda). */
    template < typename T >
    std::pair< Tensor33t< T >, Tensor3333t< T > > standardNeoHookeMaterialDeviatoric( const Tensor33t< T >& C,
                                                                                      const double          G )
    {
      const T              I1      = trace( C );
      const Tensor33t< T > CInv    = inverse( C );
      const Tensor33t< T > I       = Marmot::Math::Tensors::makeOtherScalarType< T >( Spatial3D::I );
      const T              I1Over3 = I1 / 3.0;
      Tensor33t< T >       SDev;
      Tensor3333t< T >     dSDev_dE;
      const double         GOver3 = G / 3.0;
      for ( int i = 0; i < 3; i++ )
        for ( int j = 0; j < 3; j++ ) {
          SDev( i, j ) = G * ( I( i, j ) - I1Over3 * CInv( i, j ) );
          for ( int k = 0; k < 3; k++ )
            for ( int l = 0; l < 3; l++ )
              dSDev_dE( i, j, k, l ) = GOver3 * ( I1 * ( CInv( i, k ) * CInv( j, l ) + CInv( i, l ) * CInv( j, k ) ) -
                                                  2.0 * CInv( i, j ) * I( k, l ) );
        }
      return { SDev, dSDev_dE };
    }

    /* Material-volumetric PK2 stress S_vol = 1/3 (S_0 : C) C^{-1} = p_eff C^{-1} and its material tangent
     * dS_vol/dE for Coupled::StandardNeoHooke, where p_eff = G/3 (I_1 - 3) + lambda/2 (J^2 - 1). */
    template < typename T >
    std::pair< Tensor33t< T >, Tensor3333t< T > > standardNeoHookeMaterialVolumetric( const Tensor33t< T >& C,
                                                                                      const double          K,
                                                                                      const double          G )
    {
      const double         lambda = K - 2.0 / 3.0 * G;
      const T              I1     = trace( C );
      const T              J2     = determinant( C );
      const Tensor33t< T > CInv   = inverse( C );
      const Tensor33t< T > I      = Marmot::Math::Tensors::makeOtherScalarType< T >( Spatial3D::I );
      const T              pEff   = ( G / 3.0 ) * ( I1 - 3.0 ) + 0.5 * lambda * ( J2 - 1.0 );
      Tensor33t< T >       SVol;
      Tensor3333t< T >     dSVol_dE;
      for ( int i = 0; i < 3; i++ )
        for ( int j = 0; j < 3; j++ ) {
          SVol( i, j ) = pEff * CInv( i, j );
          for ( int k = 0; k < 3; k++ )
            for ( int l = 0; l < 3; l++ )
              dSVol_dE( i, j, k, l ) = ( 2.0 * G / 3.0 ) * CInv( i, j ) * I( k, l ) +
                                       lambda * J2 * CInv( i, j ) * CInv( k, l ) -
                                       pEff * ( CInv( i, k ) * CInv( j, l ) + CInv( i, l ) * CInv( j, k ) );
        }
      return { SVol, dSVol_dE };
    }
  } // namespace

  std::tuple< double,
              Marmot::Math::Tensors::FastorTensors::Tensor33d,
              Marmot::Math::Tensors::FastorTensors::Tensor3333d,
              Marmot::Math::Tensors::FastorTensors::Tensor333333d >
  CompressibleFiniteStrainLinearViscoelasticity::computeEnergyDensityAndDerivatives(
    const Marmot::Math::Tensors::FastorTensors::Tensor33d& C ) const
  {

    // every base uses its full compressible potential with the parameters in the order of its interface
    // -- see the class docs.
    namespace EDF   = ContinuumMechanics::Elasticity::EnergyDensityFunctions;
    const auto& par = elasticProperties;

    switch ( hyperelasticBase ) {
    case NeoHooke:
      return differentiateSecondOrderPotential(
        [K = par( 0 ), G = par( 1 )]( const auto& C_ad ) {
          return EDF::SecondOrder::CoupledPotential( C_ad, EDF::Coupled::StandardNeoHooke{ K, G } );
        },
        C );
    case Yeoh:
      return differentiateSecondOrderPotential(
        [C1 = par( 0 ), C2 = par( 1 ), C3 = par( 2 ), D1 = par( 3 )]( const auto& C_ad ) {
          return EDF::SecondOrder::YeohPotential( C_ad, C1, C2, C3, D1 );
        },
        C );
    case PenceGouNeoHooke:
      return differentiateSecondOrderPotential( [K = par( 0 ), G = par( 1 )](
                                                  const auto&
                                                    C_ad ) { return EDF::SecondOrder::PenceGouPotentialB( C_ad, K, G ); },
                                                C );
    case MooneyRivlin:
      return differentiateSecondOrderPotential(
        [C1 = par( 0 ), C2 = par( 1 ), D1 = par( 2 )]( const auto& C_ad ) {
          return EDF::SecondOrder::MooneyRivlinPotential( C_ad, C1, C2, D1 );
        },
        C );
    case ArrudaBoyce:
      return differentiateSecondOrderPotential(
        [mu = par( 0 ), lambdaL = par( 1 ), D1 = par( 2 )]( const auto& C_ad ) {
          return EDF::SecondOrder::ArrudaBoyce8ChainPotential( C_ad, mu, lambdaL, D1 );
        },
        C );
    default:
      throw std::runtime_error( "CompressibleFiniteStrainLinearViscoelasticity::computeEnergyDensityAndDerivatives: "
                                "Unknown hyperelastic base." );
    }
  }

  CompressibleFiniteStrainLinearViscoelasticity::VolumetricDeviatoricSplit CompressibleFiniteStrainLinearViscoelasticity::
    computeVolumetricDeviatoricSplit( const Marmot::Math::Tensors::FastorTensors::Tensor33d& C ) const
  {
    if ( onlyShearCreep == 0.0 ) {
      const auto [psi_, dPsi_dC, d2Psi_dCdC, d3Psi_dCdCdC] = computeEnergyDensityAndDerivatives( C );
      return { psi_, Tensor33d( 0.0 ), Tensor3333d( 0.0 ), 2. * dPsi_dC, 4. * d2Psi_dCdC, 8. * d3Psi_dCdCdC };
    }

    namespace EDF   = ContinuumMechanics::Elasticity::EnergyDensityFunctions;
    const auto& par = elasticProperties;

    switch ( hyperelasticBase ) {
    case NeoHooke: {
      const double K   = par( 0 );
      const double G   = par( 1 );
      const double psi = EDF::CoupledPotential( C, EDF::Coupled::StandardNeoHooke{ K, G } );

      Tensor33d PK2devRaw;
      const auto
        [dPK2devRaw_dE, d_dPK2devRaw_dE_dC] =
          Marmot::
            Math::
              Differentiation::
                Automatic::
                  dF_dSymmetricT(
                    [G, &PK2devRaw]( const Tensor33t< Marmot::Math::Differentiation::Automatic::dual >& C_ad ) {
                      const auto [SDev_ad, dSDev_dE_ad] = standardNeoHookeMaterialDeviatoric( C_ad, G );
                      for ( int i = 0; i < 3; i++ )
                        for ( int j = 0; j < 3; j++ )
                          PK2devRaw( i, j ) = Marmot::Math::Differentiation::Automatic::value( SDev_ad( i, j ) );
                      return dSDev_dE_ad;
                    },
                    C );
      const Tensor333333d d2PK2devRaw_dEdE = 2.0 * d_dPK2devRaw_dE_dC;

      if ( onlyShearCreep == 1.0 ) {
        const auto [PK2volRaw, dPK2volRaw_dE] = standardNeoHookeMaterialVolumetric( C, K, G );
        return { psi, PK2volRaw, dPK2volRaw_dE, PK2devRaw, dPK2devRaw_dE, d2PK2devRaw_dEdE };
      }

      Tensor33d PK2volRaw;
      const auto
        [dPK2volRaw_dE, d_dPK2volRaw_dE_dC] =
          Marmot::
            Math::
              Differentiation::
                Automatic::
                  dF_dSymmetricT(
                    [K, G, &PK2volRaw]( const Tensor33t< Marmot::Math::Differentiation::Automatic::dual >& C_ad ) {
                      const auto [SVol_ad, dSVol_dE_ad] = standardNeoHookeMaterialVolumetric( C_ad, K, G );
                      for ( int i = 0; i < 3; i++ )
                        for ( int j = 0; j < 3; j++ )
                          PK2volRaw( i, j ) = Marmot::Math::Differentiation::Automatic::value( SVol_ad( i, j ) );
                      return dSVol_dE_ad;
                    },
                    C );
      const Tensor333333d d2PK2volRaw_dEdE = 2.0 * d_dPK2volRaw_dE_dC;
      const double        oneMinusFlag     = 1.0 - onlyShearCreep;
      return { psi,
               onlyShearCreep * PK2volRaw,
               onlyShearCreep * dPK2volRaw_dE,
               PK2devRaw + oneMinusFlag * PK2volRaw,
               dPK2devRaw_dE + oneMinusFlag * dPK2volRaw_dE,
               d2PK2devRaw_dEdE + oneMinusFlag * d2PK2volRaw_dEdE };
    }
    case Yeoh: {
      const auto [psi, PK2vol, dPK2vol_dE, PK2dev, dPK2dev_dE, d2PK2dev_dEdE] =
        splitDecoupledPotentials( [C1 = par( 0 ), C2 = par( 1 ), C3 = par( 2 )](
                                    const auto&
                                      C_ad ) { return EDF::Isochoric::SecondOrder::YeohPotential( C_ad, C1, C2, C3 ); },
                                  [kappa = 2. / par( 3 )]( const auto& C_ad ) {
                                    return EDF::Volumetric::SecondOrder::OgdenPotential( C_ad, kappa, -2. );
                                  },
                                  C,
                                  onlyShearCreep );
      return { psi, PK2vol, dPK2vol_dE, PK2dev, dPK2dev_dE, d2PK2dev_dEdE };
    }
    case PenceGouNeoHooke: {
      const auto [psi, PK2vol, dPK2vol_dE, PK2dev, dPK2dev_dE, d2PK2dev_dEdE] =
        splitDecoupledPotentials( [G = par( 1 )](
                                    const auto&
                                      C_ad ) { return EDF::Isochoric::SecondOrder::NeoHookePotential( C_ad, G ); },
                                  [K = par( 0 )]( const auto& C_ad ) {
                                    return EDF::Volumetric::SecondOrder::DollSchweizerhofPotential( C_ad, K, 1.0, 3.0 );
                                  },
                                  C,
                                  onlyShearCreep );
      return { psi, PK2vol, dPK2vol_dE, PK2dev, dPK2dev_dE, d2PK2dev_dEdE };
    }
    case MooneyRivlin: {
      const auto [psi, PK2vol, dPK2vol_dE, PK2dev, dPK2dev_dE, d2PK2dev_dEdE] = splitDecoupledPotentials(
        [C1 = par( 0 ), C2 = par( 1 )]( const auto& C_ad ) {
          return EDF::Isochoric::SecondOrder::MooneyRivlinPotential( C_ad, C1, C2 );
        },
        [kappa = 2. / par( 2 )]( const auto& C_ad ) {
          return EDF::Volumetric::SecondOrder::OgdenPotential( C_ad, kappa, -2. );
        },
        C,
        onlyShearCreep );
      return { psi, PK2vol, dPK2vol_dE, PK2dev, dPK2dev_dE, d2PK2dev_dEdE };
    }
    case ArrudaBoyce: {
      const auto [psi, PK2vol, dPK2vol_dE, PK2dev, dPK2dev_dE, d2PK2dev_dEdE] = splitDecoupledPotentials(
        [mu = par( 0 ), lambdaL = par( 1 )]( const auto& C_ad ) {
          return EDF::Isochoric::SecondOrder::ArrudaBoyce8ChainPotential( C_ad, mu, lambdaL );
        },
        [kappa = 2. / par( 2 )]( const auto& C_ad ) {
          return EDF::Volumetric::SecondOrder::OgdenPotential( C_ad, kappa, -2. );
        },
        C,
        onlyShearCreep );
      return { psi, PK2vol, dPK2vol_dE, PK2dev, dPK2dev_dE, d2PK2dev_dEdE };
    }
    default:
      throw std::runtime_error( "CompressibleFiniteStrainLinearViscoelasticity::computeVolumetricDeviatoricSplit: "
                                "Unknown hyperelastic base." );
    }
  }

  double CompressibleFiniteStrainLinearViscoelasticity::initialShearModulus() const
  {
    // G0 = 2 ( dPsi/dIbar1 + dPsi/dIbar2 ) at C = I
    const auto& par = elasticProperties;

    switch ( hyperelasticBase ) {
    case NeoHooke:
    case PenceGouNeoHooke: return par( 1 );
    case Yeoh: return 2. * par( 0 );
    case MooneyRivlin: return 2. * ( par( 0 ) + par( 1 ) );
    case ArrudaBoyce: {
      // tends to mu for lambdaL -> infinity
      const double lambdaL2 = par( 1 ) * par( 1 );
      return par( 0 ) * ( 3. * lambdaL2 - 1. ) / ( 3. * ( lambdaL2 - 1. ) );
    }
    default:
      throw std::runtime_error( "CompressibleFiniteStrainLinearViscoelasticity::initialShearModulus: "
                                "Unknown hyperelastic base." );
    }
  }

  double CompressibleFiniteStrainLinearViscoelasticity::initialBulkModulus() const
  {
    // K0 = d2U/dJ2 at J = 1
    const auto& par = elasticProperties;

    switch ( hyperelasticBase ) {
    case NeoHooke:
    case PenceGouNeoHooke: return par( 0 );
    case Yeoh: return 2. / par( 3 );
    case MooneyRivlin:
    case ArrudaBoyce: return 2. / par( 2 );
    default:
      throw std::runtime_error( "CompressibleFiniteStrainLinearViscoelasticity::initialBulkModulus: "
                                "Unknown hyperelastic base." );
    }
  }

  CompressibleFiniteStrainLinearViscoelasticity::CompressibleFiniteStrainLinearViscoelasticity(
    const double* materialProperties,
    int           nMaterialProperties,
    int           materialLabel )
    : Marmot::Materials::MaterialFiniteStrain( materialProperties, nMaterialProperties, materialLabel ),
      hyperelasticBase( static_cast< HyperelasticBase >( materialProperties[0] ) ),
      onlyShearCreep( materialProperties[1] ),
      elasticProperties(
        Eigen::Map< const Eigen::VectorXd >( &materialProperties[2], nElasticPropertiesMap.at( hyperelasticBase ) ) ),
      maxwellProperties(
        ContinuumMechanics::Viscoelasticity::
          createMaxwellProperties( static_cast< int >(
                                     materialProperties[2 + nElasticPropertiesMap.at( hyperelasticBase )] ),
                                   &materialProperties[3 + nElasticPropertiesMap.at( hyperelasticBase )] ) ),
      indexDensity( 3 + nElasticPropertiesMap.at( hyperelasticBase ) + 2 * maxwellProperties.nMaxwell )
  {

    if ( hyperelasticBase == ArrudaBoyce && !( elasticProperties[1] > 1.0 ) )
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__ << ": ArrudaBoyce locking stretch lambdaL must be > 1, got "
                                   << elasticProperties[1] );

    // the initial stiffness dPK2/dE at C = I is isotropic: K0 I(x)I + 2 G0 Dev, hence the compliance is
    // 1/(9 K0) I(x)I + 1/(2 G0) Dev; with shear creep only, the deviatoric part alone is needed
    if ( onlyShearCreep == 1.0 )
      initialCompliance = .5 / initialShearModulus() * Spatial3D::I4;
    else
      initialCompliance = .5 / initialShearModulus() * Spatial3D::DeviatoricSymmetric +
                          1. / ( 9. * initialBulkModulus() ) * Spatial3D::IHyd;

    initializeStateLayout();
  }

  void CompressibleFiniteStrainLinearViscoelasticity::computeStress( ConstitutiveResponse< 3 >& response,
                                                                     AlgorithmicModuli< 3 >&    tangents,
                                                                     const Deformation< 3 >&    deformation,
                                                                     const TimeIncrement&       timeIncrement ) const
  {
    // map to deformation gradient
    const auto& F = deformation.F;

    using namespace ContinuumMechanics;
    // compute Cauchy-Green deformation
    const Tensor33d C = Marmot::ContinuumMechanics::Kinematics::DeformationMeasures::rightCauchyGreen( F );

    // compute volumetric and isochoric/material-deviatoric PK2 stress split and tangents w.r.t. E
    auto [psi_, PK2vol, dPK2vol_dE, PK2dev, dPK2dev_dE, d2PK2dev_dEdE] = computeVolumetricDeviatoricSplit( C );

    // compute increment in initial viscoelastic PK2 stress part
    TensorMap33d    PK2dev_old = stateLayout.getAs< TensorMap33d >( response.stateVars, "S0_old" );
    const Tensor33d dPK2dev    = PK2dev - PK2dev_old;

    // update old PK2dev for next increment
    memcpy( PK2dev_old.data(), PK2dev.data(), 9 * sizeof( double ) );

    // add viscoelastic contribution to (isochoric/material-deviatoric if onlyShearCreep) PK2 stress
    ContinuumMechanics::Viscoelasticity::evaluateGeneralizedMaxwellModel( PK2dev,
                                                                          dPK2dev_dE,
                                                                          d2PK2dev_dEdE,
                                                                          initialCompliance,
                                                                          dPK2dev,
                                                                          timeIncrement.dT,
                                                                          maxwellProperties,
                                                                          stateLayout.getPtr( response.stateVars,
                                                                                              "creepStateVars" ) );
    // compute total PK2 stress
    const Tensor33d PK2 = evaluate( PK2vol + PK2dev );

    // compute Kirchhoff stress from PK2 stress and tangent operator dtau / dF, with dPK2/dC = 1/2 dPK2/dE
    const Tensor3333d dPK2_dC                  = 0.5 * ( dPK2vol_dE + dPK2dev_dE );
    std::tie( response.tau, tangents.dTau_dF ) = Marmot::ContinuumMechanics::StressMeasures::FirstOrder::
      KirchhoffStressAndTangentFromPK2( PK2, dPK2_dC, F );
    response.elasticEnergyDensity = psi_; // TODO: replace by actual elastic energy density
  }
} // namespace Marmot::Materials
