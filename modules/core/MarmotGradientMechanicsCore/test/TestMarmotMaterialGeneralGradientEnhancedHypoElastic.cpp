#include "Marmot/MarmotElasticity.h"
#include "Marmot/MarmotExceptions.h"
#include "Marmot/MarmotJournal.h"
#include "Marmot/MarmotMaterialGeneralGradientEnhancedHypoElastic.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/MarmotTypedefs.h"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

using namespace Marmot;
using namespace Marmot::Testing;

namespace {

  using Mat1 = Marmot::Materials::MaterialGradientEnhancedHypoElastic< 1 >;

  // ---------------------------------------------------------------------------------------------
  // A minimal test-only material whose out-of-plane stress component (index 2) is a positive
  // constant, independent of strain, with a correspondingly zero tangent for that component. No
  // real, registered material behaves like this (dStress/dStrain is always non-singular for a
  // physically sound hypoelastic law), so this stand-in is the only practical way to deterministically
  // exercise computePlaneStress()'s failure branch: the cutback/failure throw when the iteration
  // cannot drive sigma_zz to zero (here: its tangent is singular and sigma_zz is outside its range).
  // ---------------------------------------------------------------------------------------------
  class NeverConvergingPlaneStressMaterial : public Mat1 {
  public:
    using Mat1::Mat1;

    void initializeStateLayout()
    {
      stateLayout.add( "dummy", 1 );
      stateLayout.finalize();
    }

    void computeStress( response& res, tangents& tan, const increment& inc ) const override
    {
      res.stress      = Marmot::Math::Vector6d::Zero();
      res.stress( 2 ) = 5.0; // never zero, and independent of inc.dStrain
      res.KLocal( 0 ) = 0.0;
      res.c( 0 )      = 1.0;

      tan.dStressddStrain.setZero(); // dSigma_zz/dEps_zz == 0 -> singular tangent
      tan.dStressddK.setZero();
      tan.dKLocalddStrain.setZero();
      tan.dKLocalddK.setZero();
      tan.dcddK.setZero();
      tan.d2cddK2.setZero();
    }

    double getDensity( const double* ) const override { return 0.0; }

    std::vector< double > getNonlocalViscosity( const double* ) const override { return { 0.0 }; }
  };

  std::pair< NeverConvergingPlaneStressMaterial, std::vector< double > > makeNeverConvergingMaterial()
  {
    NeverConvergingPlaneStressMaterial mat( nullptr, 0, 1 );
    mat.initializeStateLayout();
    std::vector< double > stateVars( mat.getNumberOfRequiredStateVars(), 0.0 );
    return { std::move( mat ), std::move( stateVars ) };
  }

  /* A material degraded by the NON-LOCAL FIELD alone, which is how gradient-enhanced damage
   * models are built -- `omega` is a function of the variable handed to computeStress(), not a
   * state the material carries, and GCDP is exactly this at its default m = 1. The field being an
   * INPUT is what makes the query worth a test: without it, the answer is the virgin one however
   * damaged the point is.
   */
  class FieldDegradedMaterial : public Marmot::Materials::MaterialGradientEnhancedHypoElastic< 1 > {
  public:
    static constexpr double stiffness = 30000.0;
    static constexpr double density_  = 3e-9;

    FieldDegradedMaterial( const double* props, int nProps, int matNumber )
      : Marmot::Materials::MaterialGradientEnhancedHypoElastic< 1 >( props, nProps, matNumber )
    {
    }

    void computeStress( response& res, tangents& tan, const increment& inc ) const override
    {
      const double omega = std::min( 0.99, std::max( 0.0, inc.K( 0 ) ) );

      tan.dStressddStrain.setZero();
      for ( int i = 0; i < 6; i++ )
        tan.dStressddStrain( i, i ) = ( 1.0 - omega ) * stiffness;

      res.stress.setZero();
      res.KLocal.setZero();
      res.c.setZero();
    }

    double getDensity( const double* ) const override { return density_; }

    std::vector< double > getNonlocalViscosity( const double* ) const override { return { 1e-4 }; }
  };

  double expectedWaveSpeed( double omega )
  {
    return std::sqrt( ( 1.0 - omega ) * FieldDegradedMaterial::stiffness / FieldDegradedMaterial::density_ );
  }

  FieldDegradedMaterial::response virginResponse( std::vector< double >& stateVars )
  {
    FieldDegradedMaterial::response res;
    res.stress.setZero();
    res.KLocal.setZero();
    res.c.setZero();
    res.stateVars            = stateVars.data();
    res.elasticEnergyDensity = 0.0;
    res.dissipation          = 0.0;
    return res;
  }

  /* Without an explicit field the query must return the UNDAMAGED wave speed. This is the
   * reference the bulk viscosity's optional damage degradation is measured against, so it has to
   * be the virgin one by construction rather than by whenever it happened to be captured -- on a
   * restart, at a refinement, or on an element that enters explicit dynamics already damaged.
   */
  void testDefaultQueryIsTheUndamagedWaveSpeed()
  {
    const std::vector< double > props{ 0.0 };
    FieldDegradedMaterial       mat( props.data(), 1, 1 );
    std::vector< double >       stateVars( mat.getNumberOfRequiredStateVars(), 0.0 );
    auto                        res = virginResponse( stateVars );

    throwExceptionOnFailure( checkIfEqual( mat.getMaximumWaveSpeed( res ), expectedWaveSpeed( 0.0 ), 1e-10 ),
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__ << ": the default query is not the undamaged wave speed" );
  }

  /* And with a field it must follow it. This is the regression: the default implementation used to
   * zero inc.K unconditionally, so every query returned the virgin speed, the degradation factor
   * c/c_0 was identically 1.0, and the whole 'bulk viscosity damage degradation' property was
   * inert in any analysis whose damage is driven by the non-local field.
   */
  void testQueryFollowsTheNonlocalField()
  {
    const std::vector< double > props{ 0.0 };
    FieldDegradedMaterial       mat( props.data(), 1, 1 );
    std::vector< double >       stateVars( mat.getNumberOfRequiredStateVars(), 0.0 );
    auto                        res = virginResponse( stateVars );

    const double c0 = mat.getMaximumWaveSpeed( res );

    for ( const double omega : { 0.1, 0.5, 0.75, 0.99 } ) {
      Eigen::Vector< double, 1 > K;
      K( 0 ) = omega;

      const double c = mat.getMaximumWaveSpeed( res, K );

      throwExceptionOnFailure( checkIfEqual( c, expectedWaveSpeed( omega ), 1e-10 ),
                               Marmot::Utilities::MakeString()
                                 << __PRETTY_FUNCTION__ << ": the wave speed at a non-local field of " << omega
                                 << " is " << c << ", expected " << expectedWaveSpeed( omega ) );

      throwExceptionOnFailure( c < c0,
                               Marmot::Utilities::MakeString()
                                 << __PRETTY_FUNCTION__ << ": a damaged point reports the virgin wave "
                                 << "speed, so the bulk viscosity's degradation factor would be 1.0" );

      // (c/c_0)^2 is exactly (1 - omega) for this material, which is what the degradation
      // exponent n = 2 reproduces.
      throwExceptionOnFailure( checkIfEqual( ( c / c0 ) * ( c / c0 ), 1.0 - omega, 1e-10 ),
                               Marmot::Utilities::MakeString()
                                 << __PRETTY_FUNCTION__ << ": (c/c_0)^2 is not 1 - omega" );
    }
  }

  /* The reference and the current query differ in the non-local field and in nothing else, so
   * their ratio measures damage alone -- including on a material whose state variables have been
   * carried in from somewhere else, which a restart does.
   */
  void testReferenceIsIndependentOfTheCarriedState()
  {
    const std::vector< double > props{ 0.0 };
    FieldDegradedMaterial       mat( props.data(), 1, 1 );

    std::vector< double > virginStateVars( mat.getNumberOfRequiredStateVars(), 0.0 );
    std::vector< double > carriedStateVars( mat.getNumberOfRequiredStateVars(), 7.0 );

    auto virginRes  = virginResponse( virginStateVars );
    auto carriedRes = virginResponse( carriedStateVars );

    throwExceptionOnFailure( checkIfEqual( mat.getMaximumWaveSpeed( virginRes ),
                                           mat.getMaximumWaveSpeed( carriedRes ),
                                           1e-10 ),
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__ << ": the undamaged reference depends on the carried state" );
  }

  /* A material that reads a micro-inertia out of its properties and returns it through the base
   * class's validation, which is how every material in this stack is expected to answer.
   */
  class MicroInertiaMaterial : public Marmot::Materials::MaterialGradientEnhancedHypoElastic< 1 > {
  public:
    static constexpr double viscosity = 1e-4;

    MicroInertiaMaterial( const double* props, int nProps, int matNumber )
      : Marmot::Materials::MaterialGradientEnhancedHypoElastic< 1 >( props, nProps, matNumber )
    {
    }

    void computeStress( response&, tangents&, const increment& ) const override {}

    double getDensity( const double* ) const override { return 3e-9; }

    std::vector< double > getNonlocalViscosity( const double* ) const override { return { viscosity }; }

    std::vector< double > getNonlocalMicroInertia( const double* stateVars ) const override
    {
      return validatedNonlocalMicroInertia( { materialProperties[0] }, stateVars );
    }
  };

  /* The micro-inertia is zero unless a material provides one, and that is not merely a default but
   * the whole compatibility story: every material written before this interface existed keeps a
   * first-order non-local field, integrated by its viscosity alone, without being touched.
   */
  void testMicroInertiaIsZeroForAMaterialThatProvidesNone()
  {
    const std::vector< double > props{ 0.0 };
    FieldDegradedMaterial       mat( props.data(), 1, 1 );

    const auto m_k = mat.getNonlocalMicroInertia( nullptr );

    throwExceptionOnFailure( m_k.size() == 1,
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__ << ": the default must return one entry per non-local variable" );
    throwExceptionOnFailure( m_k[0] == 0.0,
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__ << ": the default micro-inertia is " << m_k[0] << ", not zero" );
  }

  /* m_k and eta are ONE parameter: above eta^2/4 the zeroth-order reaction mode is underdamped and
   * the regularisation rings, which looks exactly like the mesh-scale oscillation the gradient
   * enhancement exists to remove. Nothing could check this while the micro-inertia was an element
   * property and the viscosity a material one -- the two never met in the same object.
   */
  void testMicroInertiaIsBoundedByTheViscosity()
  {
    const double admissible = 0.25 * MicroInertiaMaterial::viscosity * MicroInertiaMaterial::viscosity;

    const auto accepts = []( double m_k ) {
      const std::vector< double > props{ m_k };
      MicroInertiaMaterial        mat( props.data(), 1, 1 );
      try {
        return mat.getNonlocalMicroInertia( nullptr )[0] == m_k;
      }
      catch ( const std::invalid_argument& ) {
        return false;
      }
    };

    // The recommended value is the largest admissible one, so the bound has to accept it exactly.
    throwExceptionOnFailure( accepts( admissible ),
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__ << ": eta^2/4 = " << admissible
                               << " was rejected, which is the value the documentation recommends" );
    throwExceptionOnFailure( accepts( 0.5 * admissible ),
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__ << ": an admissible micro-inertia was rejected" );
    throwExceptionOnFailure( accepts( 0.0 ),
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__ << ": a zero micro-inertia was rejected" );

    throwExceptionOnFailure( !accepts( 2.0 * admissible ),
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__
                               << ": a micro-inertia of twice eta^2/4 was accepted; the reaction mode "
                                  "rings there" );
    throwExceptionOnFailure( !accepts( -admissible ),
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__ << ": a negative micro-inertia was accepted" );
    throwExceptionOnFailure( !accepts( std::numeric_limits< double >::quiet_NaN() ),
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__ << ": a non-finite micro-inertia was accepted" );
  }

  /* Isotropic linear elasticity with a local driving variable that weights the strain increment components
   * differently, KLocal = w . dStrain, and stores the last strain increment it saw: in uniaxial stress the free
   * strains enter KLocal, so KLocal tells which 3D strain the last evaluation saw.
   */
  class WeightedStrainElasticMaterial : public Mat1 {
  public:
    static constexpr double E  = 30000.0;
    static constexpr double nu = 0.2;
    // weights of eps_11, eps_22, eps_33, gamma_12, gamma_13, gamma_23 in the local driving variable
    inline static const Marmot::Math::Vector6d weights = ( Marmot::Math::Vector6d() << 1.0, 0.5, 0.25, 0.3, 0.2, 0.1 )
                                                           .finished();

    using Mat1::Mat1;

    void initializeStateLayout()
    {
      stateLayout.add( "last strain increment", 6 );
      stateLayout.finalize();
    }

    void computeStress( response& res, tangents& tan, const increment& inc ) const override
    {
      tan.dStressddStrain = Marmot::ContinuumMechanics::Elasticity::Isotropic::stiffnessTensor( E, nu );
      res.stress += tan.dStressddStrain * inc.dStrain;
      res.KLocal( 0 )                                       = weights.dot( inc.dStrain );
      res.c( 0 )                                            = 1.0;
      tan.dKLocalddStrain.row( 0 )                          = weights.transpose();
      Eigen::Map< Marmot::Math::Vector6d >( res.stateVars ) = inc.dStrain;
    }

    double getDensity( const double* ) const override { return 0.0; }

    std::vector< double > getNonlocalViscosity( const double* ) const override { return { 0.0 }; }
  };

  Mat1::increment axialStrainIncrement( double dStrain11 )
  {
    Mat1::increment inc;
    inc.dStrain      = Marmot::Math::Vector6d::Zero();
    inc.dStrain( 0 ) = dStrain11;
    inc.K( 0 )       = 0.0;
    inc.dK( 0 )      = 0.0;
    inc.time         = 0.0;
    inc.dT           = 1.0;
    return inc;
  }

} // namespace

// ---------------------------------------------------------------------------------------------
// computeUniaxialStress(): for isotropic elasticity, sigma_11 = E deps_11, all other stresses vanish, and the converged
// 3D strain increment has the lateral strains -nu deps_11 and no shear; the explicit variant gives the same response.
// ---------------------------------------------------------------------------------------------
void testComputeUniaxialStressOfAnIsotropicElasticMaterial()
{
  using Material = WeightedStrainElasticMaterial;
  Material mat( nullptr, 0, 1 );
  mat.initializeStateLayout();

  const double          dStrain11 = 1e-3;
  const Mat1::increment inc       = axialStrainIncrement( dStrain11 );

  // from a prestressed state: the iteration starts from the stress of the start of the increment
  const Marmot::Math::Vector6d stressOld = ( Marmot::Math::Vector6d() << 2.0, 0., 0., 0., 0., 0. ).finished();

  auto update = [&]( bool withTangents ) {
    std::vector< double > stateVars( mat.getNumberOfRequiredStateVars(), 0.0 );
    Mat1::response        res{ stressOld, {}, {}, stateVars.data(), 0., 0. };
    Mat1::tangents        tan;
    if ( withTangents )
      mat.computeUniaxialStress( res, tan, inc );
    else
      mat.computeUniaxialStressExplicit( res, inc );
    return std::make_tuple( res.stress, res.KLocal( 0 ), Marmot::Math::Vector6d( stateVars.data() ), tan );
  };

  const auto [stress, KLocal, dStrain, tan] = update( true );

  Marmot::Math::Vector6d expectedStress = stressOld;
  expectedStress( 0 ) += Material::E * dStrain11;
  Marmot::Math::Vector6d expectedStrain = Marmot::Math::Vector6d::Zero();
  expectedStrain << dStrain11, -Material::nu * dStrain11, -Material::nu * dStrain11, 0., 0., 0.;

  throwExceptionOnFailure( ( stress - expectedStress ).cwiseAbs().maxCoeff() <= 1e-12 * expectedStress( 0 ),
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__ << ": the stress is not uniaxial, E deps_11" );
  throwExceptionOnFailure( ( dStrain - expectedStrain ).cwiseAbs().maxCoeff() <= 1e-14,
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__
                                                           << ": the last 3D strain increment is not that of "
                                                              "uniaxial stress" );
  throwExceptionOnFailure( checkIfEqual( KLocal, Material::weights.dot( expectedStrain ), 1e-14 ),
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__
                                                           << ": the local driving variable is not that of the "
                                                              "converged 3D strain" );
  throwExceptionOnFailure( tan.dStressddStrain ==
                             Marmot::ContinuumMechanics::Elasticity::Isotropic::stiffnessTensor( Material::E,
                                                                                                 Material::nu ),
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__ << ": the tangents are not those of the 3D state" );

  const auto [stressExplicit, KLocalExplicit, dStrainExplicit, tanUnused] = update( false );
  throwExceptionOnFailure( stressExplicit == stress && KLocalExplicit == KLocal,
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__ << ": computeUniaxialStressExplicit() differs" );
}

// ---------------------------------------------------------------------------------------------
// computeUniaxialStress(): throws Marmot::Utilities::StressUpdateFailed if sigma_33 cannot be driven to zero, and
// leaves the response and the state variables at the start of the increment.
// ---------------------------------------------------------------------------------------------
void testComputeUniaxialStressThrowsWhenItCannotConverge()
{
  auto [mat, stateVars] = makeNeverConvergingMaterial();
  stateVars[0]          = 7.0;

  const Marmot::Math::Vector6d stressOld = Marmot::Math::Vector6d::Constant( 0.5 );
  Mat1::response               res{ stressOld, {}, {}, stateVars.data(), 0.25, 0.125 };
  Mat1::tangents               tan;

  bool threw = false;
  try {
    mat.computeUniaxialStress( res, tan, axialStrainIncrement( 1e-3 ) );
  }
  catch ( const Marmot::Utilities::StressUpdateFailed& ) {
    threw = true;
  }
  throwExceptionOnFailure( threw,
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__
                                                           << ": computeUniaxialStress() must throw "
                                                              "StressUpdateFailed when it cannot converge" );
  throwExceptionOnFailure( res.stress == stressOld && res.elasticEnergyDensity == 0.25 && res.dissipation == 0.125 &&
                             stateVars[0] == 7.0,
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__
                             << ": the response or the state variables were not reset after the failure" );
}

// ---------------------------------------------------------------------------------------------
// computePlaneStress(): must throw Marmot::Utilities::StressUpdateFailed after exhausting its cutback attempts when
// the out-of-plane stress can never be driven to zero: its tangent (dStressddStrain(2,2) == 0) is
// singular and sigma_zz is outside its range, which must throw rather than propagate a NaN/inf strain correction.
// ---------------------------------------------------------------------------------------------
void testComputePlaneStressThrowsWhenItCannotConverge()
{
  auto [mat, stateVars] = makeNeverConvergingMaterial();

  Mat1::increment inc;
  inc.dStrain      = Marmot::Math::Vector6d::Zero();
  inc.dStrain( 0 ) = 1e-3;
  inc.K( 0 )       = 0.0;
  inc.dK( 0 )      = 0.0;
  inc.time         = 0.0;
  inc.dT           = 1.0;

  Mat1::response res{};
  Mat1::tangents tan;
  res.stress    = Marmot::Math::Vector6d::Zero();
  res.KLocal    = Eigen::Vector< double, 1 >::Zero();
  res.c         = Eigen::Vector< double, 1 >::Zero();
  res.stateVars = stateVars.data();

  bool threw = false;
  try {
    mat.computePlaneStress( res, tan, inc );
  }
  catch ( const Marmot::Utilities::StressUpdateFailed& ) {
    threw = true;
  }
  throwExceptionOnFailure( threw,
                           "computePlaneStress() must throw Marmot::Utilities::StressUpdateFailed when it cannot "
                           "converge in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// ---------------------------------------------------------------------------------------------
// getMaximumWaveSpeed(): must return 0 (rather than dividing by zero / returning NaN) when the
// material reports zero density.
// ---------------------------------------------------------------------------------------------
void testGetMaximumWaveSpeedReturnsZeroForZeroDensity()
{
  auto [mat, stateVars] = makeNeverConvergingMaterial();

  Mat1::response res{};
  res.stress    = Marmot::Math::Vector6d::Zero();
  res.KLocal    = Eigen::Vector< double, 1 >::Zero();
  res.c         = Eigen::Vector< double, 1 >::Zero();
  res.stateVars = stateVars.data();

  const double waveSpeed = mat.getMaximumWaveSpeed( res );
  throwExceptionOnFailure( waveSpeed == 0.0,
                           "getMaximumWaveSpeed() must return 0 for zero density in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// ---------------------------------------------------------------------------------------------
// getMaximumWaveSpeed(): must tolerate a null state-variable pointer / zero state-variable count
// (e.g. a material with no state variables at all) rather than attempting to copy through it.
// ---------------------------------------------------------------------------------------------
void testGetMaximumWaveSpeedToleratesNullStateVars()
{
  NeverConvergingPlaneStressMaterial mat( nullptr, 0, 1 );
  // Deliberately skip initializeStateLayout(): zero state variables, matching a null stateVars
  // pointer in the response, which is the scenario the null-pointer guard in getMaximumWaveSpeed()
  // is there to handle.
  mat.stateLayout.finalize();

  Mat1::response res{};
  res.stress    = Marmot::Math::Vector6d::Zero();
  res.KLocal    = Eigen::Vector< double, 1 >::Zero();
  res.c         = Eigen::Vector< double, 1 >::Zero();
  res.stateVars = nullptr;

  const double waveSpeed = mat.getMaximumWaveSpeed( res );
  throwExceptionOnFailure( waveSpeed == 0.0,
                           "getMaximumWaveSpeed() must tolerate a null state-variable pointer in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// ---------------------------------------------------------------------------------------------
int main()
{
  const std::vector< std::function< void() > > tests = {
    testComputePlaneStressThrowsWhenItCannotConverge,
    testComputeUniaxialStressOfAnIsotropicElasticMaterial,
    testComputeUniaxialStressThrowsWhenItCannotConverge,
    testGetMaximumWaveSpeedReturnsZeroForZeroDensity,
    testGetMaximumWaveSpeedToleratesNullStateVars,
    testDefaultQueryIsTheUndamagedWaveSpeed,
    testQueryFollowsTheNonlocalField,
    testReferenceIsIndependentOfTheCarriedState,
    testMicroInertiaIsZeroForAMaterialThatProvidesNone,
    testMicroInertiaIsBoundedByTheViscosity,
  };

  executeTestsAndCollectExceptions( tests );
  return 0;
}
