#include "Marmot/AT2PhaseField.h"
#include "Marmot/MarmotElasticity.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/MarmotTestingGradientEnhanced.h"
#include "Marmot/MarmotTypedefs.h"
#include <Eigen/Dense>
#include <algorithm>
#include <vector>

using namespace Marmot::Testing;
using namespace Marmot::Materials;
using namespace Marmot;

// ─────────────────────────────────────────────────────────────────────────────
// Helper: create a fresh material + zero-initialised state variable vector.
// Material properties: E, nu, Gc, l
// ─────────────────────────────────────────────────────────────────────────────
static std::pair< AT2PhaseField, std::vector< double > > makeMaterial( const std::vector< double >& props )
{
  AT2PhaseField mat( props.data(), static_cast< int >( props.size() ), 1 );

  int                   nStateVars = mat.getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVars, 0.0 );
  return { std::move( mat ), std::move( stateVars ) };
}

// Convenience typedef
using Mat1 = Marmot::Materials::MaterialGradientEnhancedHypoElastic< 1 >;
using Res1 = Mat1::response;
using Tan1 = Mat1::tangents;
using Inc1 = Mat1::increment;

// ─────────────────────────────────────────────────────────────────────────────
// Test 1 – Undamaged elastic response (phi = 0)
// Expected: stress = C:eps, KLocal = (2l/Gc)*H, c = l^2
// ─────────────────────────────────────────────────────────────────────────────
void testUndamagedElasticResponse()
{
  const double                E = 20000., nu = 0.25, Gc = 2.7, l = 0.01;
  const std::vector< double > properties = std::vector< double >{ E, nu, Gc, l };
  auto [mat, stateVars]                  = makeMaterial( properties );

  const Marmot::Math::Matrix6d C = ContinuumMechanics::Elasticity::Isotropic::stiffnessTensor( E, nu );

  // Apply a uniaxial strain increment, no phase-field
  Marmot::Math::Vector6d dEps      = Marmot::Math::Vector6d::Zero();
  dEps( 0 )                        = 1e-3;
  const Marmot::Math::Vector6d eps = dEps; // starting from zero strain

  Res1 res;
  Tan1 tan;
  Inc1 inc;
  inc.dStrain = dEps;
  inc.K( 0 )  = 0.0; // phi = 0
  inc.dK( 0 ) = 0.0;
  inc.time    = 0.0;
  inc.dT      = 1.0;

  res.stress    = Marmot::Math::Vector6d::Zero();
  res.KLocal    = Eigen::Vector< double, 1 >::Zero();
  res.c         = Eigen::Vector< double, 1 >::Zero();
  res.stateVars = stateVars.data();

  mat.computeStress( res, tan, inc );

  // ── stress should equal C:eps ──
  const Marmot::Math::Vector6d stressExpected = C * eps;
  throwExceptionOnFailure( checkIfEqual< double >( res.stress, stressExpected, 1e-10 ),
                           "undamaged stress != C:eps in " + std::string( __PRETTY_FUNCTION__ ) );

  // ── gradient coefficient c = l^2 ──
  throwExceptionOnFailure( checkIfEqual( res.c( 0 ), l * l, 1e-15 ),
                           "c != l^2 in " + std::string( __PRETTY_FUNCTION__ ) );

  // ── KLocal = (2l/Gc)*(1-phi)*H  with phi=0 and H = psiPlus ──
  const double psiPlus      = 0.5 * eps.dot( C * eps );
  const double KLocalExpect = ( 2. * l / Gc ) * 1.0 * psiPlus;
  throwExceptionOnFailure( checkIfEqual( res.KLocal( 0 ), KLocalExpect, 1e-10 ),
                           "KLocal mismatch in " + std::string( __PRETTY_FUNCTION__ ) );
}

// ─────────────────────────────────────────────────────────────────────────────
// Test 2 – Degraded stress with phi = 0.5
// Expected: stress = (1-phi)^2 * C:eps = 0.25 * C:eps
// ─────────────────────────────────────────────────────────────────────────────
void testDegradedStress()
{

  const double                E = 20000., nu = 0.25, Gc = 2.7, l = 0.01;
  const std::vector< double > properties = std::vector< double >{ E, nu, Gc, l };
  auto [mat, stateVars]                  = makeMaterial( properties );

  const Marmot::Math::Matrix6d C = ContinuumMechanics::Elasticity::Isotropic::stiffnessTensor( E, nu );

  Marmot::Math::Vector6d dEps = Marmot::Math::Vector6d::Zero();
  dEps( 0 )                   = 1e-3;

  const double phi = 0.5;
  const double g   = ( 1. - phi ) * ( 1. - phi ); // = 0.25

  Res1 res;
  Tan1 tan;
  Inc1 inc;
  inc.dStrain = dEps;
  inc.K( 0 )  = phi;
  inc.dK( 0 ) = 0.0;
  inc.time    = 0.0;
  inc.dT      = 1.0;

  res.stress    = Marmot::Math::Vector6d::Zero();
  res.KLocal    = Eigen::Vector< double, 1 >::Zero();
  res.c         = Eigen::Vector< double, 1 >::Zero();
  res.stateVars = stateVars.data();

  mat.computeStress( res, tan, inc );

  const Marmot::Math::Vector6d stressExpected = g * ( C * dEps );
  throwExceptionOnFailure( checkIfEqual< double >( res.stress, stressExpected, 1e-10 ),
                           "degraded stress != g*C:eps in " + std::string( __PRETTY_FUNCTION__ ) );

  // KLocal should use (1-phi) factor
  const double psiPlus      = 0.5 * dEps.dot( C * dEps );
  const double KLocalExpect = ( 2. * l / Gc ) * ( 1. - phi ) * psiPlus;
  throwExceptionOnFailure( checkIfEqual( res.KLocal( 0 ), KLocalExpect, 1e-10 ),
                           "KLocal mismatch for phi=0.5 in " + std::string( __PRETTY_FUNCTION__ ) );
}

// ─────────────────────────────────────────────────────────────────────────────
// Test 3 – Irreversibility of the crack-driving force history variable H
// Apply a large strain (step 1), then a smaller strain (step 2).
// H must not decrease.
// ─────────────────────────────────────────────────────────────────────────────
void testIrreversibility()
{
  const double                E = 20000., nu = 0.25, Gc = 2.7, l = 0.01;
  const std::vector< double > properties = std::vector< double >{ E, nu, Gc, l };
  auto [mat, stateVars]                  = makeMaterial( properties );

  // Step 1: large strain
  Marmot::Math::Vector6d dEps1 = Marmot::Math::Vector6d::Zero();
  dEps1( 0 )                   = 2e-3;

  {
    Res1 res;
    Tan1 tan;
    Inc1 inc;
    inc.dStrain   = dEps1;
    inc.K( 0 )    = 0.0;
    inc.dK( 0 )   = 0.0;
    inc.time      = 0.0;
    inc.dT        = 1.0;
    res.stress    = Marmot::Math::Vector6d::Zero();
    res.KLocal    = Eigen::Vector< double, 1 >::Zero();
    res.c         = Eigen::Vector< double, 1 >::Zero();
    res.stateVars = stateVars.data();
    mat.computeStress( res, tan, inc );
  }

  // Capture H after step 1 from the state variable vector
  const double& H_after1 = stateVars[0]; // "maxCrackDrivingForce" is the first state var

  // Step 2: smaller strain increment that brings total strain back down
  Marmot::Math::Vector6d dEps2 = Marmot::Math::Vector6d::Zero();
  dEps2( 0 )                   = -1e-3; // unloading: total strain becomes 1e-3

  {
    Res1 res;
    Tan1 tan;
    Inc1 inc;
    inc.dStrain   = dEps2;
    inc.K( 0 )    = 0.0;
    inc.dK( 0 )   = 0.0;
    inc.time      = 1.0;
    inc.dT        = 1.0;
    res.stress    = Marmot::Math::Vector6d::Zero();
    res.KLocal    = Eigen::Vector< double, 1 >::Zero();
    res.c         = Eigen::Vector< double, 1 >::Zero();
    res.stateVars = stateVars.data();
    mat.computeStress( res, tan, inc );
  }

  const double& H_after2 = stateVars[0];

  // H must not decrease
  throwExceptionOnFailure( H_after2 >= H_after1 - 1e-15,
                           "irreversibility violated: H decreased on unloading in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// ─────────────────────────────────────────────────────────────────────────────
// Test 4 – Tangent consistency (numerical vs. analytical)
// Compare dStressddStrain, dStressddK, dKLocalddStrain, dKLocalddK
// using centred finite differences.
// ─────────────────────────────────────────────────────────────────────────────
void testTangentConsistency()
{
  const double                E = 20000., nu = 0.25, Gc = 2.7, l = 0.01;
  const std::vector< double > properties = std::vector< double >{ E, nu, Gc, l };
  auto [mat, stateVars]                  = makeMaterial( properties );

  const std::vector< double >
    stateVarsOld = stateVars; // capture original state variables to reset after each perturbation

  const double phi = 0.3;
  const double dK  = 0.0;

  // Base increment
  Marmot::Math::Vector6d dEps = Marmot::Math::Vector6d::Zero();
  dEps( 0 )                   = 1e-3;
  dEps( 3 )                   = 5e-4;

  // Compute base response and analytical tangent
  auto evalAt = [&]( const Marmot::Math::Vector6d& dE,
                     double                        K_val,
                     std::vector< double >&        sv ) -> std::pair< Marmot::Math::Vector6d, double > {
    Res1 res;
    Tan1 tan;
    Inc1 inc;
    inc.dStrain   = dE;
    inc.K( 0 )    = K_val;
    inc.dK( 0 )   = dK;
    inc.time      = 0.0;
    inc.dT        = 1.0;
    res.stress    = Marmot::Math::Vector6d::Zero();
    res.KLocal    = Eigen::Vector< double, 1 >::Zero();
    res.c         = Eigen::Vector< double, 1 >::Zero();
    res.stateVars = sv.data();
    mat.computeStress( res, tan, inc );
    return { res.stress, res.KLocal( 0 ) };
  };

  // Get analytical tangent at base point
  Res1 resBase;
  Tan1 tanBase;
  Inc1 incBase;
  incBase.dStrain   = dEps;
  incBase.K( 0 )    = phi;
  incBase.dK( 0 )   = dK;
  incBase.time      = 0.0;
  incBase.dT        = 1.0;
  resBase.stress    = Marmot::Math::Vector6d::Zero();
  resBase.KLocal    = Eigen::Vector< double, 1 >::Zero();
  resBase.c         = Eigen::Vector< double, 1 >::Zero();
  resBase.stateVars = stateVars.data();
  mat.computeStress( resBase, tanBase, incBase );

  const double h = 1e-7; // finite-difference step

  // ── dStressddStrain ──
  for ( int j = 0; j < 6; j++ ) {
    Marmot::Math::Vector6d dEp = dEps, dEm = dEps;
    dEp( j ) += h;
    dEm( j ) -= h;
    stateVars     = stateVarsOld; // reset state variables before each perturbation to avoid accumulation of changes
    auto [sp, kp] = evalAt( dEp, phi, stateVars );
    stateVars     = stateVarsOld; // reset again before the second perturbation
    auto [sm, km] = evalAt( dEm, phi, stateVars );
    const Marmot::Math::Vector6d dSdE_num = ( sp - sm ) / ( 2. * h );
    const Marmot::Math::Vector6d dSdE_ana = tanBase.dStressddStrain.col( j );
    throwExceptionOnFailure( checkIfEqual< double >( dSdE_ana, dSdE_num, 1e-5 ),
                             "dStressddStrain col " + std::to_string( j ) + " mismatch in " +
                               std::string( __PRETTY_FUNCTION__ ) );
  }

  // ── dStressddK (col 0) ──
  stateVars                             = stateVarsOld; // reset state variables before perturbation
  auto [sp, kp]                         = evalAt( dEps, phi + h, stateVars );
  stateVars                             = stateVarsOld; // reset again before second perturbation
  auto [sm, km]                         = evalAt( dEps, phi - h, stateVars );
  const Marmot::Math::Vector6d dSdK_num = ( sp - sm ) / ( 2. * h );
  const Marmot::Math::Vector6d dSdK_ana = tanBase.dStressddK.col( 0 );
  throwExceptionOnFailure( checkIfEqual< double >( dSdK_ana, dSdK_num, 1e-5 ),
                           "dStressddK mismatch in " + std::string( __PRETTY_FUNCTION__ ) );

  // ── dKLocalddStrain (row 0) ──
  for ( int j = 0; j < 6; j++ ) {
    Marmot::Math::Vector6d dEp = dEps, dEm = dEps;
    dEp( j ) += h;
    dEm( j ) -= h;
    stateVars             = stateVarsOld; // reset state variables before each perturbation
    auto [spe, kpe]       = evalAt( dEp, phi, stateVars );
    stateVars             = stateVarsOld; // reset again before second perturbation
    auto [sme, kme]       = evalAt( dEm, phi, stateVars );
    const double dKdE_num = ( kpe - kme ) / ( 2. * h );
    const double dKdE_ana = tanBase.dKLocalddStrain( 0, j );
    throwExceptionOnFailure( checkIfEqual( dKdE_ana, dKdE_num, 1e-5 ),
                             "dKLocalddStrain col " + std::to_string( j ) + " mismatch in " +
                               std::string( __PRETTY_FUNCTION__ ) );
  }

  // ── dKLocalddK (0,0) ──
  {
    stateVars             = stateVarsOld; // reset state variables before perturbation
    auto [spe, kpe]       = evalAt( dEps, phi + h, stateVars );
    stateVars             = stateVarsOld; // reset again before second perturbation
    auto [sme, kme]       = evalAt( dEps, phi - h, stateVars );
    const double dKdK_num = ( kpe - kme ) / ( 2. * h );
    const double dKdK_ana = tanBase.dKLocalddK( 0, 0 );
    throwExceptionOnFailure( checkIfEqual( dKdK_ana, dKdK_num, 1e-5 ),
                             "dKLocalddK mismatch in " + std::string( __PRETTY_FUNCTION__ ) );
  }
}
// ─────────────────────────────────────────────────────────────────────────────
// Test 5 – computeStressExplicit() (base class default): must match computeStress()
// with the tangents discarded, for the very same increment and starting state.
// ─────────────────────────────────────────────────────────────────────────────
void testComputeStressExplicitMatchesComputeStress()
{
  const double                E = 20000., nu = 0.25, Gc = 2.7, l = 0.01;
  const std::vector< double > properties = std::vector< double >{ E, nu, Gc, l };

  auto [matA, stateVarsA] = makeMaterial( properties );
  auto [matB, stateVarsB] = makeMaterial( properties );

  Marmot::Math::Vector6d dEps = Marmot::Math::Vector6d::Zero();
  dEps( 0 )                   = 1e-3;
  dEps( 3 )                   = 2e-4;

  Inc1 inc;
  inc.dStrain = dEps;
  inc.K( 0 )  = 0.2;
  inc.dK( 0 ) = 0.0;
  inc.time    = 0.0;
  inc.dT      = 1.0;

  Res1 resA;
  Tan1 tanA;
  resA.stress    = Marmot::Math::Vector6d::Zero();
  resA.KLocal    = Eigen::Vector< double, 1 >::Zero();
  resA.c         = Eigen::Vector< double, 1 >::Zero();
  resA.stateVars = stateVarsA.data();
  matA.computeStress( resA, tanA, inc );

  Res1 resB;
  resB.stress    = Marmot::Math::Vector6d::Zero();
  resB.KLocal    = Eigen::Vector< double, 1 >::Zero();
  resB.c         = Eigen::Vector< double, 1 >::Zero();
  resB.stateVars = stateVarsB.data();
  matB.computeStressExplicit( resB, inc );

  throwExceptionOnFailure( checkIfEqual< double >( resA.stress, resB.stress, 1e-14 ) &&
                             checkIfEqual( resA.KLocal( 0 ), resB.KLocal( 0 ), 1e-14 ) &&
                             checkIfEqual( resA.c( 0 ), resB.c( 0 ), 1e-14 ),
                           "computeStressExplicit() must match computeStress() ignoring the tangents in " +
                             std::string( __PRETTY_FUNCTION__ ) );
  throwExceptionOnFailure( checkIfEqual( stateVarsA[0], stateVarsB[0], 1e-14 ),
                           "computeStressExplicit() must update state variables identically to computeStress() in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// ─────────────────────────────────────────────────────────────────────────────
// Test 6 – computePlaneStress()/computePlaneStressExplicit() (base class default):
// for this material, dStress/dStrain = g(phi)*C is constant throughout the
// iteration (phi is held fixed), so the plane-stress condensation is an exactly
// linear problem and must converge to sigma_zz == 0 with the classical plane-
// stress-condensed stiffness relating sigma_xx to eps_xx.
// ─────────────────────────────────────────────────────────────────────────────
void testComputePlaneStressConvergesToZeroOutOfPlaneStress()
{
  const double                E = 20000., nu = 0.25, Gc = 2.7, l = 0.01;
  const std::vector< double > properties = std::vector< double >{ E, nu, Gc, l };
  auto [mat, stateVars]                  = makeMaterial( properties );

  Marmot::Math::Vector6d dEps = Marmot::Math::Vector6d::Zero();
  dEps( 0 )                   = 1e-3; // eps_xx only; eps_yy stays fixed at 0, eps_zz (index 2) is solved for

  Inc1 inc;
  inc.dStrain = dEps;
  inc.K( 0 )  = 0.0; // phi = 0 (undamaged)
  inc.dK( 0 ) = 0.0;
  inc.time    = 0.0;
  inc.dT      = 1.0;

  Res1 res{};
  Tan1 tan;
  res.stress    = Marmot::Math::Vector6d::Zero();
  res.KLocal    = Eigen::Vector< double, 1 >::Zero();
  res.c         = Eigen::Vector< double, 1 >::Zero();
  res.stateVars = stateVars.data();

  mat.computePlaneStress( res, tan, inc );

  throwExceptionOnFailure( std::abs( res.stress( 2 ) ) < 1e-8,
                           "computePlaneStress() did not converge to sigma_zz == 0 in " +
                             std::string( __PRETTY_FUNCTION__ ) );

  // Static condensation of the elastic stiffness (eliminating eps_zz via sigma_zz=0, with eps_yy
  // held fixed at 0): sigma_xx = (C_xx,xx - C_xx,zz^2/C_zz,zz) * eps_xx. This is *not* the familiar
  // E*eps_xx plane-stress modulus, since that additionally assumes eps_yy is free rather than fixed.
  const Marmot::Math::Matrix6d C                = ContinuumMechanics::Elasticity::Isotropic::stiffnessTensor( E, nu );
  const double                 condensedModulus = C( 0, 0 ) - C( 0, 2 ) * C( 2, 0 ) / C( 2, 2 );
  const double                 sigmaXXExpected  = condensedModulus * dEps( 0 );
  throwExceptionOnFailure( checkIfEqual( res.stress( 0 ), sigmaXXExpected, 1e-6 ),
                           "computePlaneStress() sigma_xx does not match the statically condensed stiffness in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

void testComputePlaneStressExplicitMatchesComputePlaneStress()
{
  const double                E = 20000., nu = 0.25, Gc = 2.7, l = 0.01;
  const std::vector< double > properties = std::vector< double >{ E, nu, Gc, l };

  auto [matA, stateVarsA] = makeMaterial( properties );
  auto [matB, stateVarsB] = makeMaterial( properties );

  Marmot::Math::Vector6d dEps = Marmot::Math::Vector6d::Zero();
  dEps( 0 )                   = 1e-3;

  Inc1 inc;
  inc.dStrain = dEps;
  inc.K( 0 )  = 0.0;
  inc.dK( 0 ) = 0.0;
  inc.time    = 0.0;
  inc.dT      = 1.0;

  Res1 resA{};
  Tan1 tanA;
  resA.stress    = Marmot::Math::Vector6d::Zero();
  resA.KLocal    = Eigen::Vector< double, 1 >::Zero();
  resA.c         = Eigen::Vector< double, 1 >::Zero();
  resA.stateVars = stateVarsA.data();
  matA.computePlaneStress( resA, tanA, inc );

  Res1 resB{};
  resB.stress    = Marmot::Math::Vector6d::Zero();
  resB.KLocal    = Eigen::Vector< double, 1 >::Zero();
  resB.c         = Eigen::Vector< double, 1 >::Zero();
  resB.stateVars = stateVarsB.data();
  matB.computePlaneStressExplicit( resB, inc );

  throwExceptionOnFailure( checkIfEqual< double >( resA.stress, resB.stress, 1e-10 ),
                           "computePlaneStressExplicit() must match computePlaneStress() ignoring the tangents in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// ─────────────────────────────────────────────────────────────────────────────
// Test 7 – getMaximumWaveSpeed() (base class default): sqrt(max(C_ii)/rho), with
// C_ii the diagonal of the algorithmic tangent at zero strain increment (i.e. the
// undamaged elastic stiffness, since AT2PhaseField's tangent doesn't depend on
// the (zero) strain increment itself).
// ─────────────────────────────────────────────────────────────────────────────
void testGetMaximumWaveSpeedMatchesClosedForm()
{
  const double                E = 20000., nu = 0.25, Gc = 2.7, l = 0.01, rho = 2400.;
  const std::vector< double > properties = std::vector< double >{ E, nu, Gc, l, rho };
  auto [mat, stateVars]                  = makeMaterial( properties );

  const Marmot::Math::Matrix6d C = ContinuumMechanics::Elasticity::Isotropic::stiffnessTensor( E, nu );

  Res1 res{};
  res.stress    = Marmot::Math::Vector6d::Zero();
  res.KLocal    = Eigen::Vector< double, 1 >::Zero();
  res.c         = Eigen::Vector< double, 1 >::Zero();
  res.stateVars = stateVars.data();

  const double waveSpeed = mat.getMaximumWaveSpeed( res );

  const double maxDiag  = C.diagonal().maxCoeff();
  const double expected = std::sqrt( maxDiag / rho );
  throwExceptionOnFailure( checkIfEqual( waveSpeed, expected, 1e-8 ),
                           "getMaximumWaveSpeed() does not match sqrt(max(C_ii)/rho) in " +
                             std::string( __PRETTY_FUNCTION__ ) );

  // getMaximumWaveSpeed() must not mutate the caller's state variables (it operates on a copy).
  throwExceptionOnFailure( stateVars[0] == 0.0,
                           "getMaximumWaveSpeed() must not mutate the caller's state variables in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// ─────────────────────────────────────────────────────────────────────────────
// Test 8 – initializeYourself() (base class default): zeroes all state variables.
// ─────────────────────────────────────────────────────────────────────────────
void testInitializeYourselfZeroesStateVars()
{
  const double                E = 20000., nu = 0.25, Gc = 2.7, l = 0.01;
  const std::vector< double > properties = std::vector< double >{ E, nu, Gc, l };
  auto [mat, stateVars]                  = makeMaterial( properties );

  std::fill( stateVars.begin(), stateVars.end(), 42.0 );
  mat.initializeYourself( stateVars.data(), static_cast< int >( stateVars.size() ) );

  throwExceptionOnFailure( std::all_of( stateVars.begin(), stateVars.end(), []( double v ) { return v == 0.0; } ),
                           "initializeYourself() must zero all state variables in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// ─────────────────────────────────────────────────────────────────────────────
// Test 9 – getStateView() (base class default): delegates to the state layout
// and must return a view aliasing the correct slice of the state vector.
// ─────────────────────────────────────────────────────────────────────────────
void testGetStateViewReturnsAliasingView()
{
  const double                E = 20000., nu = 0.25, Gc = 2.7, l = 0.01;
  const std::vector< double > properties = std::vector< double >{ E, nu, Gc, l };
  auto [mat, stateVars]                  = makeMaterial( properties );

  const Marmot::Utilities::StateView view = mat.getStateView( "maxCrackDrivingForce", stateVars.data() );

  throwExceptionOnFailure( view.stateSize == 1,
                           "getStateView() returned the wrong size in " + std::string( __PRETTY_FUNCTION__ ) );

  *view.stateLocation = 7.5;
  throwExceptionOnFailure( stateVars[0] == 7.5,
                           "getStateView() must alias the underlying state vector, not copy it, in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// ─────────────────────────────────────────────────────────────────────────────
// Coordinate invariance ("Turbokreisel"): the strain path in 100 rotated coordinate systems, with the phase field
// growing and partly relieved
void testCoordinateInvariance()
{
  const std::vector< double > properties = { 20000., 0.25, 2.7, 0.01 };
  AT2PhaseField               material( properties.data(), static_cast< int >( properties.size() ), 1 );
  throwExceptionOnFailure( spinTurbokreisel< 1 >( material,
                                                  turbokreiselStrainPath( 1e-3 ),
                                                  turbokreiselNonlocalPath< 1 >( 0.3 ),
                                                  0.05,
                                                  1e-12,
                                                  1e-12 ),
                           "the material is not isotropic in " + std::string( __PRETTY_FUNCTION__ ) );
}

int main()
{
  const std::vector< std::function< void() > > tests = {
    testUndamagedElasticResponse,
    testDegradedStress,
    testIrreversibility,
    testTangentConsistency,
    testComputeStressExplicitMatchesComputeStress,
    testComputePlaneStressConvergesToZeroOutOfPlaneStress,
    testComputePlaneStressExplicitMatchesComputePlaneStress,
    testGetMaximumWaveSpeedMatchesClosedForm,
    testInitializeYourselfZeroesStateVars,
    testGetStateViewReturnsAliasingView,
    testCoordinateInvariance,
  };

  executeTestsAndCollectExceptions( tests );
  return 0;
}
