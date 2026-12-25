#include "Marmot/MarmotExceptions.h"
#include "Marmot/MarmotJournal.h"
#include "Marmot/MarmotMaterialGeneralGradientEnhancedHypoElastic.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/MarmotTypedefs.h"
#include <Eigen/Dense>
#include <algorithm>
#include <array>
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

} // namespace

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

/* The free stress sigma_33 changes with the non-local field, but no strain can compensate it (zero stiffness 33): the
 * tangents cannot be condensed, while the stress update itself is fine at K = 0.
 */
class UncondensablePlaneStressMaterial : public Mat1 {
public:
  UncondensablePlaneStressMaterial() : Mat1( nullptr, 0, 1 ) { stateLayout.finalize(); }

  void computeStress( response& res, tangents& tan, const increment& inc ) const override
  {
    tan.dStressddStrain         = 100. * Marmot::Math::Matrix6d::Identity();
    tan.dStressddStrain( 2, 2 ) = 0.;
    tan.dStressddK              = Marmot::Math::Vector6d::Unit( 2 );
    tan.dKLocalddStrain.setZero();
    tan.dKLocalddK.setZero();
    tan.dcddK.setZero();

    res.stress = tan.dStressddStrain * inc.dStrain + tan.dStressddK * inc.K;
    res.KLocal.setZero();
    res.c.setOnes();
  }

  double getDensity( const double* ) const override { return 0.; }

  std::vector< double > getNonlocalViscosity( const double* ) const override { return { 0. }; }
};

// the explicit update needs no tangents, so it must not fail where only their condensation does
void testComputePlaneStressExplicitDoesNotCondense()
{
  const UncondensablePlaneStressMaterial material;

  Mat1::increment inc{};
  inc.dStrain << 1e-3, -2e-3, 0., 5e-4, 0., 0.;
  inc.K.setZero();
  inc.dK.setZero();

  double         noStateVars = 0.;
  Mat1::response res{};
  res.stress.setZero();
  res.stateVars = &noStateVars;

  material.computePlaneStressExplicit( res, inc );
  Marmot::Math::Vector6d expected;
  expected << 0.1, -0.2, 0., 0.05, 0., 0.;
  throwExceptionOnFailure( checkIfEqual( Eigen::MatrixXd( res.stress ), Eigen::MatrixXd( expected ), 1e-14 ),
                           "computePlaneStressExplicit(): wrong stress." );

  bool threw = false;
  try {
    Mat1::tangents tan;
    res.stress.setZero();
    material.computePlaneStress( res, tan, inc );
  }
  catch ( const Marmot::Utilities::StressUpdateFailed& ) {
    threw = true;
  }
  throwExceptionOnFailure( threw, "computePlaneStress() must throw if the tangents cannot be condensed." );
}

/* A smooth law without state in which stress, local driving variables and interaction parameters of two fields depend
 * on all strains and on both fields.
 */
class CoupledTwoFieldMaterial : public Marmot::Materials::MaterialGradientEnhancedHypoElastic< 2 > {
public:
  CoupledTwoFieldMaterial() : MaterialGradientEnhancedHypoElastic< 2 >( nullptr, 0, 1 )
  {
    stateLayout.finalize();
    for ( int i = 0; i < 6; i++ ) {
      for ( int j = 0; j < 6; j++ )
        C( i, j ) = ( i == j ? 5. : 0. ) + std::cos( 1.1 * ( i + j ) );
      for ( int n = 0; n < 2; n++ ) {
        stressOfField( i, n )  = std::sin( 1.3 * i + 2.1 * n + 0.4 );
        drivingWeight( n, i )  = std::cos( 0.9 * i + 1.7 * n + 0.2 );
        gradientWeight( n, i ) = std::sin( 0.7 * i + 0.8 * n + 1.1 );
      }
    }
  }

  void computeStress( response& res, tangents& tan, const increment& inc ) const override
  {
    const double          degradation     = std::exp( -inc.K( 0 ) - 0.5 * inc.K( 1 ) );
    const Eigen::Vector2d driving         = drivingWeight * inc.dStrain;
    const Eigen::Vector2d gradient        = gradientWeight * inc.dStrain;
    const Eigen::Vector2d dDegradation_dK = Eigen::Vector2d( -1., -0.5 ) * degradation;

    res.stress          = degradation * C * inc.dStrain + stressOfField * inc.K;
    tan.dStressddStrain = degradation * C;
    tan.dStressddK      = C * inc.dStrain * dDegradation_dK.transpose() + stressOfField;

    for ( int n = 0; n < 2; n++ ) {
      const int m = 1 - n;

      res.KLocal( n )              = driving( n ) * ( 1. + inc.K( m ) ) + inc.K( n ) * inc.K( n );
      tan.dKLocalddStrain.row( n ) = drivingWeight.row( n ) * ( 1. + inc.K( m ) );
      tan.dKLocalddK( n, m )       = driving( n );
      tan.dKLocalddK( n, n )       = 2. * inc.K( n );

      res.c( n )              = 1. + gradient( n ) * gradient( n ) + inc.K( m );
      tan.dcddStrain.row( n ) = 2. * gradient( n ) * gradientWeight.row( n );
      tan.dcddK( n, m )       = 1.;
      tan.dcddK( n, n )       = 0.;
    }
  }

  double getDensity( const double* ) const override { return 0.; }

  std::vector< double > getNonlocalViscosity( const double* ) const override { return { 0., 0. }; }

private:
  Marmot::Math::Matrix6d        C;
  Eigen::Matrix< double, 6, 2 > stressOfField;
  Eigen::Matrix< double, 2, 6 > drivingWeight;
  Eigen::Matrix< double, 2, 6 > gradientWeight;
};

// computePlaneStress(): the tangents are the total derivatives with respect to the in-plane strain and the fields
void testPlaneStressTangentsAreCondensed()
{
  using Material = CoupledTwoFieldMaterial;
  const Material material;
  double         noStateVars = 0.;

  // response (stress, KLocal, c) to the variables (strains 11, 22, 12, fields)
  using Variables = Eigen::Vector< double, 5 >;
  using Response  = Eigen::Vector< double, 10 >;

  const auto evaluate = [&]( const Variables& x, Material::tangents& tan ) {
    Material::increment inc{};
    inc.dStrain << x( 0 ), x( 1 ), 0., x( 2 ), 0., 0.;
    inc.K = x.tail< 2 >();
    inc.dK.setZero();
    Material::response res{};
    res.stateVars = &noStateVars;
    material.computePlaneStress( res, tan, inc );
    return ( Response() << res.stress, res.KLocal, res.c ).finished();
  };

  Variables x;
  x << 0.02, -0.03, 0.04, 0.1, 0.2;
  Material::tangents tan;
  const Response     y = evaluate( x, tan );
  throwExceptionOnFailure( std::abs( y( 2 ) ) + std::abs( y( 4 ) ) + std::abs( y( 5 ) ) < 1e-11,
                           "computePlaneStress(): the free stresses are not zero." );

  const std::array< int, 3 >     inPlane = { 0, 1, 3 };
  Eigen::Matrix< double, 10, 5 > analytical;
  analytical << tan.dStressddStrain( Eigen::placeholders::all, inPlane ), tan.dStressddK,
    tan.dKLocalddStrain( Eigen::placeholders::all, inPlane ), tan.dKLocalddK,
    tan.dcddStrain( Eigen::placeholders::all, inPlane ), tan.dcddK;

  Eigen::Matrix< double, 10, 5 > numerical;
  const double                   h = 1e-5;
  for ( int j = 0; j < 5; j++ ) {
    Material::tangents ignored;
    numerical.col( j ) = ( evaluate( x + h * Variables::Unit( j ), ignored ) -
                           evaluate( x - h * Variables::Unit( j ), ignored ) ) /
                         ( 2. * h );
  }
  throwExceptionOnFailure( checkIfEqual( Eigen::MatrixXd( analytical ), Eigen::MatrixXd( numerical ), 1e-7 ),
                           "computePlaneStress(): the tangents are not the total derivatives in plane stress." );

  for ( const int free : { 2, 4, 5 } )
    throwExceptionOnFailure( tan.dStressddStrain.col( free ).isZero( 0. ) &&
                               tan.dKLocalddStrain.col( free ).isZero( 0. ) && tan.dcddStrain.col( free ).isZero( 0. ),
                             "computePlaneStress(): the tangents depend on the free strains." );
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
    testComputePlaneStressExplicitDoesNotCondense,
    testPlaneStressTangentsAreCondensed,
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
