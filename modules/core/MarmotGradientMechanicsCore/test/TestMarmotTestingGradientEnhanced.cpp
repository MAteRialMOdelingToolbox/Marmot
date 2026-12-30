#include "Marmot/MarmotElasticity.h"
#include "Marmot/MarmotMaterialGeneralGradientEnhancedHypoElastic.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/MarmotTestingGradientEnhanced.h"
#include "Marmot/MarmotVoigt.h"
#include <cmath>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

using namespace Marmot::Testing;
using Marmot::Math::Matrix6d;
using Marmot::Math::Vector6d;

namespace {

  const Matrix6d C = Marmot::ContinuumMechanics::Elasticity::Isotropic::stiffnessTensor( 20000., 0.25 );

  // Test-only material with a scalar nonlocal damage driver K: the stress increment exp(-K) C dStrain and the local
  // driving force KLocal = strain : strain / 2 are invariant, or, with nonInvariant, KLocal = strain_11, which is not.
  class ScalarToyMaterial : public Marmot::Materials::MaterialGradientEnhancedHypoElastic< 1 > {
  public:
    ScalarToyMaterial( bool nonInvariant_ )
      : Marmot::Materials::MaterialGradientEnhancedHypoElastic< 1 >( nullptr, 0, 1 ), nonInvariant( nonInvariant_ )
    {
      stateLayout.add( "strain", 6 );
      stateLayout.finalize();
    }

    void computeStress( response& res, tangents& tan, const increment& inc ) const override
    {
      Eigen::Map< Vector6d > strain( res.stateVars );
      strain += inc.dStrain;
      const double intact = std::exp( -inc.K( 0 ) );
      res.stress += intact * C * inc.dStrain;
      tan.dStressddStrain = intact * C;
      tan.dStressddK      = -intact * C * inc.dStrain;
      res.c( 0 )          = 1.0;
      if ( nonInvariant ) {
        res.KLocal( 0 )     = strain( 0 );
        tan.dKLocalddStrain = Eigen::Matrix< double, 1, 6 >::Unit( 0 );
      }
      else {
        // the derivative with respect to the engineering shear strains are the tensor shear components
        const Eigen::Matrix3d e = Marmot::ContinuumMechanics::Voigt::voigtToStrain< double >( Vector6d( strain ) );
        res.KLocal( 0 )         = 0.5 * ( e.array() * e.array() ).sum();
        tan.dKLocalddStrain << e( 0, 0 ), e( 1, 1 ), e( 2, 2 ), e( 0, 1 ), e( 0, 2 ), e( 1, 2 );
      }
    }

    double                getDensity( const double* ) const override { return 1.0; }
    std::vector< double > getNonlocalViscosity( const double* ) const override { return { 0.0 }; }

  private:
    const bool nonInvariant;
  };

  // Test-only material with a nonlocal strain K: the stress increment C (dStrain - dK / 2) and KLocal = strain, both
  // invariant if K rotates like the strain.
  class StrainToyMaterial : public Marmot::Materials::MaterialGradientEnhancedHypoElastic< 6 > {
  public:
    StrainToyMaterial() : Marmot::Materials::MaterialGradientEnhancedHypoElastic< 6 >( nullptr, 0, 1 )
    {
      stateLayout.add( "strain", 6 );
      stateLayout.finalize();
    }

    void computeStress( response& res, tangents& tan, const increment& inc ) const override
    {
      Eigen::Map< Vector6d > strain( res.stateVars );
      strain += inc.dStrain;
      res.stress += C * ( inc.dStrain - 0.5 * inc.dK );
      tan.dStressddStrain = C;
      tan.dStressddK      = -0.5 * C;
      res.KLocal          = strain;
      tan.dKLocalddStrain = Matrix6d::Identity();
      res.c               = Vector6d::Ones();
    }

    double                getDensity( const double* ) const override { return 1.0; }
    std::vector< double > getNonlocalViscosity( const double* ) const override { return std::vector< double >( 6 ); }
  };

  std::vector< Eigen::Vector< double, 6 > > nonlocalStrainPath()
  {
    const auto strain = turbokreiselStrainPath( 1e-3 );
    return { strain.begin(), strain.end() };
  }

} // namespace

void testInvariantMaterialPasses()
{
  ScalarToyMaterial material( false );
  throwExceptionOnFailure( spinTurbokreisel< 1 >( material,
                                                  turbokreiselStrainPath( 1e-3 ),
                                                  turbokreiselNonlocalPath< 1 >( 0.5 ),
                                                  0.1,
                                                  1e-12,
                                                  1e-12 ),
                           "an isotropic material failed in " + std::string( __PRETTY_FUNCTION__ ) );
}

// the stress of the material is invariant, its local driving force is not: the test must catch it in the driving
// force and in its tangent
void testNonInvariantDrivingForceFails()
{
  ScalarToyMaterial material( true );
  const auto        errors = measureTurbokreisel< 1 >( material,
                                                turbokreiselStrainPath( 1e-3 ),
                                                turbokreiselNonlocalPath< 1 >( 0.5 ),
                                                0.1 );
  throwExceptionOnFailure( errors.stress < 1e-12 && errors.tangent < 1e-12,
                           "the stress of the material should be invariant in " + std::string( __PRETTY_FUNCTION__ ) );
  throwExceptionOnFailure( errors.drivingForce > 0.1 && errors.coupling > 0.1,
                           "a driving force that is not invariant was not detected in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// a nonlocal strain must rotate like the strain: as scalars, the same material fails
void testNonlocalStrainRotates()
{
  StrainToyMaterial material;
  throwExceptionOnFailure( spinTurbokreisel< 6 >( material,
                                                  turbokreiselStrainPath( 1e-3 ),
                                                  nonlocalStrainPath(),
                                                  0.1,
                                                  1e-12,
                                                  1e-12,
                                                  NonlocalVariables::Strain ),
                           "a material with a nonlocal strain failed in " + std::string( __PRETTY_FUNCTION__ ) );
  throwExceptionOnFailure( !spinTurbokreisel< 6 >( material,
                                                   turbokreiselStrainPath( 1e-3 ),
                                                   nonlocalStrainPath(),
                                                   0.1,
                                                   1e-6,
                                                   1e-6,
                                                   NonlocalVariables::Scalars ),
                           "a nonlocal strain taken as scalars passed in " + std::string( __PRETTY_FUNCTION__ ) );
}

void testNonlocalStrainNeedsSixVariables()
{
  ScalarToyMaterial material( false );
  bool              threw = false;
  try {
    measureTurbokreisel< 1 >( material,
                              turbokreiselStrainPath( 1e-3 ),
                              turbokreiselNonlocalPath< 1 >( 0.5 ),
                              0.1,
                              NonlocalVariables::Strain );
  }
  catch ( const std::invalid_argument& ) {
    threw = true;
  }
  throwExceptionOnFailure( threw,
                           "one nonlocal variable taken as a strain passed in " + std::string( __PRETTY_FUNCTION__ ) );
}

void testPathsOfDifferentLengthFail()
{
  ScalarToyMaterial material( false );
  throwExceptionOnFailure( !spinTurbokreisel< 1 >( material,
                                                   turbokreiselStrainPath( 1e-3, 10 ),
                                                   turbokreiselNonlocalPath< 1 >( 0.5, 11 ),
                                                   0.1 ),
                           "paths of different lengths passed in " + std::string( __PRETTY_FUNCTION__ ) );
  throwExceptionOnFailure( !spinTurbokreisel< 1 >( material, {}, {}, 0.1 ),
                           "empty paths passed in " + std::string( __PRETTY_FUNCTION__ ) );
}

void testPathsAndRotations()
{
  const auto strain = turbokreiselStrainPath( 2.0, 13 );
  throwExceptionOnFailure( strain.size() == 13, "wrong number of increments in " + std::string( __PRETTY_FUNCTION__ ) );
  // the end of the strain path is m A: the part B is removed again
  throwExceptionOnFailure( checkIfEqual( strain.back()( 0 ), 2.0, 1e-14 ) &&
                             checkIfEqual( strain.back()( 1 ), -0.8, 1e-14 ),
                           "the strain path does not end at m A in " + std::string( __PRETTY_FUNCTION__ ) );

  const auto nonlocal = turbokreiselNonlocalPath< 6 >( 2.0, 13 );
  // N_K(1) = m (1 + K/10); it rises beyond its end value and is unloaded at the end
  throwExceptionOnFailure( checkIfEqual( nonlocal.back()( 0 ), 2.0, 1e-14 ) &&
                             checkIfEqual( nonlocal.back()( 5 ), 3.0, 1e-14 ),
                           "the nonlocal path does not end at m (1 + K/10) in " + std::string( __PRETTY_FUNCTION__ ) );
  throwExceptionOnFailure( nonlocal[6]( 0 ) > nonlocal.back()( 0 ) && nonlocal[11]( 0 ) > nonlocal.back()( 0 ),
                           "the nonlocal path is not unloaded at its end in " + std::string( __PRETTY_FUNCTION__ ) );

  const auto rotations = turbokreiselRotations();
  throwExceptionOnFailure( rotations.size() == 100,
                           "wrong number of rotations in " + std::string( __PRETTY_FUNCTION__ ) );
  for ( const auto& Q : rotations )
    throwExceptionOnFailure( checkIfEqual( Eigen::MatrixXd( Q * Q.transpose() ),
                                           Eigen::MatrixXd( Eigen::Matrix3d::Identity() ),
                                           1e-14 ) &&
                               checkIfEqual( Q.determinant(), 1.0, 1e-14 ),
                             "a coordinate system is not a rotation in " + std::string( __PRETTY_FUNCTION__ ) );
}

int main()
{
  auto tests = std::vector< std::function< void() > >{
    testInvariantMaterialPasses,
    testNonInvariantDrivingForceFails,
    testNonlocalStrainRotates,
    testNonlocalStrainNeedsSixVariables,
    testPathsOfDifferentLengthFail,
    testPathsAndRotations,
  };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
