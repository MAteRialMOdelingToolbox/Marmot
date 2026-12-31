#include "Marmot/CompressibleFiniteStrainLinearViscoelasticity.h"
#include "Marmot/MarmotAutomaticDifferentiationForFastor.h"
#include "Marmot/MarmotDeformationMeasures.h"
#include "Marmot/MarmotEnergyDensityFunctions.h"
#include "Marmot/MarmotFastorTensorBasics.h"
#include "Marmot/MarmotMaterialPointSolverFiniteStrain.h"
#include "Marmot/MarmotMath.h"
#include "Marmot/MarmotStressMeasures.h"
#include "Marmot/MarmotTesting.h"
#include <functional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace Marmot::Testing;
using namespace Marmot::Materials;
using namespace Marmot::Math::Tensors::FastorTensors;
using namespace Marmot::Math::Tensors::FastorIndices;
using namespace Marmot::ContinuumMechanics;

namespace {

  /* The largest absolute entry of a Fastor tensor. Fastor::max( Fastor::abs( t ) ) is not used: its SIMD vector has no
   * maximum() for AVX-512, so the test did not compile for such a target (e.g. -march=znver4). */
  template < size_t... dims >
  double maxAbsoluteEntry( const Fastor::Tensor< double, dims... >& t )
  {
    return Eigen::Map< const Eigen::VectorXd >( t.data(), t.size() ).cwiseAbs().maxCoeff();
  }

} // namespace

// -----------------------------------------------------------------------
// Material property helpers
// -----------------------------------------------------------------------

// Layout: [hyperelasticBase, onlyShearCreep, <elastic params of the base potential...>, nMaxwell, (gamma1, tau1, ...)]
// hyperelasticBase: 0=NeoHooke (K, G), 1=Yeoh (C1, C2, C3, D1), 2=MooneyRivlin (C1, C2, D1),
// 3=PenceGouNeoHooke (K, G), 4=ArrudaBoyce (mu, lambdaL, D1)

// The elastic NeoHooke tests run for both onlyShearCreep=0 (full creep) and onlyShearCreep=1, since the flag
// selects different initial-stiffness paths in the constructor.
static std::vector< double > getElasticNeoHookeProps( double onlyShearCreep )
{
  // NeoHooke, K=3500, G=1500, nMaxwell=0
  return { 0.0, onlyShearCreep, 3500.0, 1500.0, 0.0 };
}

static std::vector< double > getViscoelasticNeoHookeFullCreepProps()
{
  // NeoHooke, full creep (onlyShearCreep off), K=3500, G=1500, nMaxwell=1, gamma=0.3, tau=10
  return { 0.0, 0.0, 3500.0, 1500.0, 1.0, 0.3, 10.0 };
}

static std::vector< double > getViscoelasticNeoHookeProps()
{
  // NeoHooke, onlyShearCreep on, K=3500, G=1500, nMaxwell=1, gamma=0.3, tau=10
  return { 0.0, 1.0, 3500.0, 1500.0, 1.0, 0.3, 10.0 };
}

// Layout: [hyperelasticBase=4 (ArrudaBoyce), onlyShearCreep, mu, lambdaL, D1, nMaxwell]
static std::vector< double > getElasticArrudaBoyceProps()
{
  // ArrudaBoyce, full creep flag off, mu=1500, lambdaL=3.0, D1=2/3500 (bulk modulus 3500), nMaxwell=0
  return { 4.0, 0.0, 1500.0, 3.0, 2.0 / 3500.0, 0.0 };
}

// Layout: [hyperelasticBase=4 (ArrudaBoyce), onlyShearCreep, mu, lambdaL, D1, nMaxwell, gamma1, tau1]
static std::vector< double > getViscoelasticArrudaBoyceShearCreepProps()
{
  // ArrudaBoyce, onlyShearCreep on, mu=1500, lambdaL=3.0, D1=2/3500, nMaxwell=1, gamma=0.3, tau=10
  return { 4.0, 1.0, 1500.0, 3.0, 2.0 / 3500.0, 1.0, 0.3, 10.0 };
}

static std::vector< double > getElasticPenceGouNeoHookeProps()
{
  // PenceGouNeoHooke, full creep flag off, K=3500, G=1500, nMaxwell=0
  return { 3.0, 0.0, 3500.0, 1500.0, 0.0 };
}

// Helper to create a single-step deformation solver
static Marmot::Materials::MaterialPointSolverFiniteStrain makeSolver( const std::string&     matName,
                                                                      std::vector< double >& matProps )
{
  auto solveropts = Marmot::Materials::MaterialPointSolverFiniteStrain::SolverOptions();
  return Marmot::Materials::MaterialPointSolverFiniteStrain( matName,
                                                             matProps.data(),
                                                             static_cast< int >( matProps.size() ),
                                                             solveropts );
}

// Apply a single displacement-controlled step
static Marmot::Materials::MaterialPointSolverFiniteStrain::Step makeStep( const Tensor33d& gradUIncrement,
                                                                          double           timeStart,
                                                                          double           timeEnd,
                                                                          double           dT )
{
  Marmot::Materials::MaterialPointSolverFiniteStrain::Step step;
  step.gradUIncrementTarget        = gradUIncrement;
  step.stressIncrementTarget       = Tensor33d( 0.0 );
  step.isGradUComponentControlled  = Tensor33t< bool >( true );
  step.isStressComponentControlled = Tensor33t< bool >( false );
  step.timeStart                   = timeStart;
  step.timeEnd                     = timeEnd;
  step.dTStart                     = dT;
  step.dTMax                       = dT;
  return step;
}

// -----------------------------------------------------------------------
// Tests
// -----------------------------------------------------------------------

// Test I-1: F=I gives zero Kirchhoff stress for elastic NeoHooke
void testUndeformedResponse( double onlyShearCreep )
{
  const std::string matName  = "COMPRESSIBLEFINITESTRAINLINEARVISCOELASTICITY";
  auto              matProps = getElasticNeoHookeProps( onlyShearCreep );
  auto              solver   = makeSolver( matName, matProps );

  solver.addStep( makeStep( Tensor33d( 0.0 ), 0.0, 1.0, 1.0 ) );
  solver.solve();

  Tensor33d stressTarget( 0.0 );
  throwExceptionOnFailure( checkIfEqual( solver.getHistory().back().stress, stressTarget, 1e-10 ),
                           "I-1: Undeformed configuration - stress should be zero in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// Test I-2: Uniaxial stretch F_11=1.1 matches NeoHooke reference (elastic, nMaxwell=0)
void testUniaxialElasticResponse( double onlyShearCreep )
{
  const std::string matName  = "COMPRESSIBLEFINITESTRAINLINEARVISCOELASTICITY";
  auto              matProps = getElasticNeoHookeProps( onlyShearCreep );
  auto              solver   = makeSolver( matName, matProps );

  Tensor33d gradU( 0.0 );
  gradU( 0, 0 ) = 0.1; // F_11 = 1.1
  solver.addStep( makeStep( gradU, 0.0, 1.0, 1.0 ) );
  solver.solve();

  auto finalStress = solver.getHistory().back().stress;

  // Reference: NeoHooke K=3500, G=1500, F=diag(1.1,1,1): tau = G (b - I) + lambda/2 (J^2 - 1) I
  Tensor33d stressTarget( 0.0 );
  stressTarget( 0, 0 ) = 577.5;
  stressTarget( 1, 1 ) = 262.5;
  stressTarget( 2, 2 ) = 262.5;

  throwExceptionOnFailure( checkIfEqual( finalStress, stressTarget, 1e-4 ),
                           "I-2: Uniaxial elastic response failed in " + std::string( __PRETTY_FUNCTION__ ) );
}

// Test I-3: Kirchhoff stress tensor is symmetric for arbitrary deformation
void testStressTensorSymmetry( double onlyShearCreep )
{
  const std::string matName  = "COMPRESSIBLEFINITESTRAINLINEARVISCOELASTICITY";
  auto              matProps = getElasticNeoHookeProps( onlyShearCreep );
  auto              solver   = makeSolver( matName, matProps );

  Tensor33d gradU( 0.0 );
  gradU( 0, 0 ) = 0.01;
  gradU( 0, 1 ) = 0.06;
  gradU( 0, 2 ) = -0.03;
  gradU( 1, 0 ) = 0.06;
  gradU( 1, 1 ) = 0.02;
  gradU( 1, 2 ) = 0.04;
  gradU( 2, 0 ) = -0.03;
  gradU( 2, 1 ) = 0.04;
  gradU( 2, 2 ) = -0.05;
  solver.addStep( makeStep( gradU, 0.0, 1.0, 1.0 ) );
  solver.solve();

  auto tau = solver.getHistory().back().stress;
  throwExceptionOnFailure( checkIfEqual( tau, Fastor::transpose( tau ), 1e-10 ),
                           "I-3: Stress symmetry failed in " + std::string( __PRETTY_FUNCTION__ ) );
}

// Test I-4: Pure rotation gives zero Kirchhoff stress
void testPureRotationZeroStress( double onlyShearCreep )
{
  const std::string matName  = "COMPRESSIBLEFINITESTRAINLINEARVISCOELASTICITY";
  auto              matProps = getElasticNeoHookeProps( onlyShearCreep );

  for ( int phi_deg = 0; phi_deg <= 180; phi_deg += 30 ) {
    const double phi = Marmot::Math::degToRad( phi_deg );

    Tensor33d F( 0.0 );
    F( 0, 0 ) = cos( phi );
    F( 0, 1 ) = -sin( phi );
    F( 1, 0 ) = sin( phi );
    F( 1, 1 ) = cos( phi );
    F( 2, 2 ) = 1.0;

    auto solver = makeSolver( matName, matProps );
    solver.addStep( makeStep( F - Spatial3D::I, 0.0, 1.0, 1.0 ) );
    solver.solve();

    throwExceptionOnFailure( checkIfEqual( solver.getHistory().back().stress, Tensor33d( 0.0 ), 1e-10 ),
                             "I-4: Pure rotation (phi=" + std::to_string( phi_deg ) + ") should give zero stress in " +
                               std::string( __PRETTY_FUNCTION__ ) );
  }
}

// Test I-5: Objectivity: tau(Q*F) = Q * tau(F) * Q^T
void testObjectivity( double onlyShearCreep )
{
  const std::string matName  = "COMPRESSIBLEFINITESTRAINLINEARVISCOELASTICITY";
  auto              matProps = getElasticNeoHookeProps( onlyShearCreep );

  Tensor33d F( 0.0 );
  F( 0, 0 ) = 1.01;
  F( 0, 1 ) = 0.06;
  F( 0, 2 ) = -0.03;
  F( 1, 0 ) = 0.06;
  F( 1, 1 ) = 1.02;
  F( 1, 2 ) = 0.04;
  F( 2, 0 ) = -0.03;
  F( 2, 1 ) = 0.04;
  F( 2, 2 ) = 0.95;

  auto solverRef = makeSolver( matName, matProps );
  solverRef.addStep( makeStep( F - Spatial3D::I, 0.0, 1.0, 1.0 ) );
  solverRef.solve();
  Tensor33d tauRef = solverRef.getHistory().back().stress;

  for ( int phi_deg = 30; phi_deg <= 180; phi_deg += 30 ) {
    const double phi = Marmot::Math::degToRad( phi_deg );

    Tensor33d Q( 0.0 );
    Q( 0, 0 ) = cos( phi );
    Q( 0, 1 ) = -sin( phi );
    Q( 1, 0 ) = sin( phi );
    Q( 1, 1 ) = cos( phi );
    Q( 2, 2 ) = 1.0;

    Tensor33d F_rot  = einsum< ik, kj, to_ij >( Q, F );
    auto      solver = makeSolver( matName, matProps );
    solver.addStep( makeStep( F_rot - Spatial3D::I, 0.0, 1.0, 1.0 ) );
    solver.solve();
    Tensor33d tauRot = solver.getHistory().back().stress;

    // Expected: tau_rot = Q * tau_ref * Q^T
    Tensor33d tauExpected = einsum< iI, IJ, jJ, to_ij >( Q, tauRef, Q );

    throwExceptionOnFailure( checkIfEqual( tauRot, tauExpected, 1e-8 ),
                             "I-5: Objectivity failed for phi=" + std::to_string( phi_deg ) + " in " +
                               std::string( __PRETTY_FUNCTION__ ) );
  }
}

// Test I-6: Viscoelastic relaxation — long-term stress approaches (1-gamma)*sigma_elastic
void testViscoelasticRelaxation()
{
  const std::string matName  = "COMPRESSIBLEFINITESTRAINLINEARVISCOELASTICITY";
  auto              matProps = getViscoelasticNeoHookeProps();
  auto              solver   = makeSolver( matName, matProps );

  // Step 1: Apply instantaneous deformation (tiny time so almost no relaxation)
  Tensor33d gradU( 0.0 );
  gradU( 0, 0 ) = 0.1; // F_11 = 1.1
  solver.addStep( makeStep( gradU, 0.0, 1e-4, 1e-4 ) );

  // Step 2: Hold deformation for 1000 >> tau=10 (fully relaxed)
  solver.addStep( makeStep( Tensor33d( 0.0 ), 1e-4, 1000.0, 100.0 ) );

  solver.solve();

  auto stressRelaxed = solver.getHistory().back().stress;

  // onlyShearCreep=1: only the material-deviatoric part DEV[PK2_0] relaxes, PK2vol = 1/3 (PK2_0 : C) C^{-1}
  // stays at its instantaneous value -- equivalently tau_final = tau_vol + (1-gamma) tau_dev with gamma=0.3.
  // For NeoHooke K=3500, G=1500, F=diag(1.1,1,1): tau_0 = diag(577.5, 262.5, 262.5), tr(tau_0)/3 = 367.5,
  // tau_dev = diag(210, -105, -105), so tau_final = diag(514.5, 294.0, 294.0) with exact tr(tau_final) = tr(tau_0).
  Tensor33d stressTarget( 0.0 );
  stressTarget( 0, 0 ) = 514.5;
  stressTarget( 1, 1 ) = 294.0;
  stressTarget( 2, 2 ) = 294.0;

  throwExceptionOnFailure( checkIfEqual( stressRelaxed, stressTarget, 1.0 ),
                           "I-6: Viscoelastic relaxation - long-term stress wrong in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// Test I-7: Substepped variant gives the same result as the regular variant
void testSubsteppedConsistency( double onlyShearCreep )
{
  auto matPropsElas = getElasticNeoHookeProps( onlyShearCreep );

  Tensor33d gradU( 0.0 );
  gradU( 0, 0 ) = 0.05;
  gradU( 1, 1 ) = 0.02;
  gradU( 2, 2 ) = -0.01;

  auto step = makeStep( gradU, 0.0, 1.0, 1.0 );

  // Regular variant
  auto solverRegular = makeSolver( "COMPRESSIBLEFINITESTRAINLINEARVISCOELASTICITY", matPropsElas );
  solverRegular.addStep( step );
  solverRegular.solve();
  Tensor33d stressRegular = solverRegular.getHistory().back().stress;

  // Substepped variant
  std::vector< double > matPropsSub;
  matPropsSub.push_back( 1.0 ); // one substep
  for ( auto& prop : matPropsElas ) {
    matPropsSub.push_back( prop );
  }
  auto solverSub = makeSolver( "COMPRESSIBLEFINITESTRAINLINEARVISCOELASTICITY_SUBSTEPPED", matPropsSub );
  solverSub.addStep( step );
  solverSub.solve();
  Tensor33d stressSub = solverSub.getHistory().back().stress;

  throwExceptionOnFailure( checkIfEqual( stressRegular, stressSub, 1e-8 ),
                           "I-7: Substepped variant gives different result than regular variant in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// Test I-8: F=I gives zero Kirchhoff stress for elastic ArrudaBoyce
void testArrudaBoyceUndeformedResponse()
{
  const std::string matName  = "COMPRESSIBLEFINITESTRAINLINEARVISCOELASTICITY";
  auto              matProps = getElasticArrudaBoyceProps();
  auto              solver   = makeSolver( matName, matProps );

  solver.addStep( makeStep( Tensor33d( 0.0 ), 0.0, 1.0, 1.0 ) );
  solver.solve();

  Tensor33d stressTarget( 0.0 );
  throwExceptionOnFailure( checkIfEqual( solver.getHistory().back().stress, stressTarget, 1e-10 ),
                           "I-8: ArrudaBoyce undeformed configuration - stress should be zero in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// Test I-9: ArrudaBoyce response matches the shared core-header potential directly,
// end-to-end through this material's dual3rd-based
// computeEnergyDensityAndDerivatives wiring and its shared
// D1-based volumetric term (shared with Yeoh and MooneyRivlin) -- NOT a check of the potential
// formula itself (that is covered by
// TestMarmotEnergyDensityFunctions), but of the switch-case dispatch and
// derivative pipeline added for this base in this material.
void testArrudaBoyceMatchesSharedPotential()
{
  const std::string matName  = "COMPRESSIBLEFINITESTRAINLINEARVISCOELASTICITY";
  auto              matProps = getElasticArrudaBoyceProps();
  const double      mu = matProps[2], lambdaL = matProps[3], D1 = matProps[4];
  auto              solver = makeSolver( matName, matProps );

  Tensor33d F = Spatial3D::I;
  F( 0, 0 ) += 0.08;
  F( 1, 1 ) -= 0.02;
  F( 2, 2 ) -= 0.015;
  F( 0, 1 ) = 0.01;

  solver.addStep( makeStep( F - Spatial3D::I, 0.0, 1.0, 1.0 ) );
  solver.solve();
  Tensor33d tau = solver.getHistory().back().stress;

  const Tensor33d C = Marmot::ContinuumMechanics::Kinematics::DeformationMeasures::rightCauchyGreen( F );
  double          psiIso;
  Tensor33d       dPsiIso_dC;
  std::tie( psiIso, dPsiIso_dC ) = Marmot::ContinuumMechanics::Elasticity::EnergyDensityFunctions::Isochoric::
    FirstOrder::ArrudaBoyce8ChainPotential< double >( C, mu, lambdaL );

  const double    detC       = Fastor::determinant( C );
  const Tensor33d CInv       = Fastor::inverse( C );
  const Tensor33d dPsiVol_dC = ( ( detC - 1. ) / ( 2. * D1 ) ) * CInv;

  const Tensor33d PK2       = 2. * ( dPsiIso_dC + dPsiVol_dC );
  const Tensor33d tauTarget = einsum< iI, IJ, jJ, to_ij >( F, PK2, F );

  throwExceptionOnFailure( checkIfEqual( tau, tauTarget, 1e-6 ),
                           "I-9: ArrudaBoyce stress does not match the shared potential's directly-assembled "
                           "target in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// Test I-10: F=I gives zero Kirchhoff stress for elastic PenceGouNeoHooke (exercises the hyperelasticBase branches
// of computeEnergyDensityAndDerivatives other than the default NeoHooke one, e.g. the third-derivative computation
// via Marmot::Math::Differentiation::Automatic::ThirdOrder::d3f_dT3)
void testUndeformedResponsePenceGouNeoHooke()
{
  const std::string matName  = "COMPRESSIBLEFINITESTRAINLINEARVISCOELASTICITY";
  auto              matProps = getElasticPenceGouNeoHookeProps();
  auto              solver   = makeSolver( matName, matProps );

  solver.addStep( makeStep( Tensor33d( 0.0 ), 0.0, 1.0, 1.0 ) );
  solver.solve();

  Tensor33d stressTarget( 0.0 );
  throwExceptionOnFailure( checkIfEqual( solver.getHistory().back().stress, stressTarget, 1e-10 ),
                           "I-10: Undeformed configuration (PenceGouNeoHooke) - stress should be zero in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// Test I-11: Triaxial stretch for PenceGouNeoHooke matches an independently computed reference (PK2 = 2*dPsi/dC via
// Marmot::ContinuumMechanics::Elasticity::EnergyDensityFunctions::FirstOrder::PenceGouPotentialB, converted to
// Kirchhoff stress)
void testTriaxialResponsePenceGouNeoHookeMatchesAnalytical()
{
  const std::string matName  = "COMPRESSIBLEFINITESTRAINLINEARVISCOELASTICITY";
  auto              matProps = getElasticPenceGouNeoHookeProps();
  auto              solver   = makeSolver( matName, matProps );

  Tensor33d gradU( 0.0 );
  gradU( 0, 0 ) = 0.1;
  gradU( 1, 1 ) = -0.05;
  gradU( 2, 2 ) = 0.02;
  solver.addStep( makeStep( gradU, 0.0, 1.0, 1.0 ) );
  solver.solve();

  auto finalStress = solver.getHistory().back().stress;

  const double K = matProps[2];
  const double G = matProps[3];
  Tensor33d    F = gradU + Spatial3D::I;
  Tensor33d    C = Marmot::ContinuumMechanics::Kinematics::DeformationMeasures::rightCauchyGreen( F );

  auto [psi,
        dPsi_dC] = Marmot::ContinuumMechanics::Elasticity::EnergyDensityFunctions::FirstOrder::PenceGouPotentialB( C,
                                                                                                                   K,
                                                                                                                   G );
  Tensor33d PK2  = 2. * dPsi_dC;
  Tensor33d stressTarget = Marmot::ContinuumMechanics::StressMeasures::KirchhoffStressFromPK2( PK2, F );

  throwExceptionOnFailure( checkIfEqual( finalStress, stressTarget, 1e-4 ),
                           "I-11: Triaxial PenceGouNeoHooke response doesn't match the analytical reference in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// Test I-12: Arruda-Boyce viscoelastic shear creep with onlyShearCreep=1 exercises the
// closed-form infinitesimal shear modulus branch G0 = mu/3 + 2*mu/(3*(1-1/lambdaL^2)) in
// initialCompliance = 0.5/G0 * I4.
// For a small simple-shear step (gamma12 << 1):
// 1) The instantaneous response matches the purely elastic Arruda-Boyce response and the
//    small-shear analytic shear stress G0 * gamma12, which directly validates that
//    initialCompliance : initialTangent = I4 (an erroneous G0=mu would produce a ~2.5% discrepancy).
// 2) The fully relaxed hold (t = 1000 >> tau) relaxes to (1 - gamma) * G0 * gamma12.
void testArrudaBoyceViscoelasticShearCreep()
{
  const std::string matName  = "COMPRESSIBLEFINITESTRAINLINEARVISCOELASTICITY";
  auto              matProps = getViscoelasticArrudaBoyceShearCreepProps();
  const double      mu       = matProps[2];
  const double      lambdaL  = matProps[3];
  const double      gamma    = matProps[6];
  const double      tau      = matProps[7];
  auto              solver   = makeSolver( matName, matProps );

  const double w0 = 1.0 - 1.0 / ( lambdaL * lambdaL );
  const double G0 = mu / 3.0 + 2.0 * mu / ( 3.0 * w0 );

  const double gamma12 = 1e-4;
  Tensor33d    gradU( 0.0 );
  gradU( 0, 1 ) = gamma12;

  // Step 1: Instantaneous loading step (dt << tau)
  solver.addStep( makeStep( gradU, 0.0, 1e-6, 1e-6 ) );

  // Step 2: Fully relaxed hold (t = 100 * tau >> tau)
  solver.addStep( makeStep( Tensor33d( 0.0 ), 1e-6, 100.0 * tau, 10.0 * tau ) );

  solver.solve();

  const auto& history = solver.getHistory();
  Tensor33d   tauInstant( 0.0 );
  for ( const auto& h : history ) {
    if ( std::abs( h.time - 1e-6 ) < 1e-12 ) {
      tauInstant = h.stress;
      break;
    }
  }
  const Tensor33d tauRelaxed = history.back().stress;

  const double targetInstant = G0 * gamma12;
  const double targetRelaxed = ( 1.0 - gamma ) * G0 * gamma12;

  // 1. Instantaneous shear stress must match analytic G0 * gamma12
  // (guards against initialCompliance using mu instead of G0, which would produce ~2.5% discrepancy)
  throwExceptionOnFailure( std::abs( tauInstant( 0, 1 ) - targetInstant ) < 1e-6,
                           "I-12: ArrudaBoyce shear-creep instantaneous shear stress does not match analytic G0 target "
                           "in " +
                             std::string( __PRETTY_FUNCTION__ ) );

  // 2. Relaxed shear stress must match (1 - gamma) * G0 * gamma12
  throwExceptionOnFailure( std::abs( tauRelaxed( 0, 1 ) - targetRelaxed ) < 1e-6,
                           "I-12: ArrudaBoyce shear-creep relaxed shear stress does not match target in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// Test I-13: full creep (onlyShearCreep=0) with NeoHooke -- the whole PK2 stress relaxes, so the long-term
// stress is (1-gamma) times the instantaneous elastic response of testUniaxialElasticResponse. Exercises the
// constructor's inversion of the autodiff-based initial stiffness, which requires minor-symmetric tangents.
void testFullCreepViscoelasticRelaxation()
{
  const std::string matName  = "COMPRESSIBLEFINITESTRAINLINEARVISCOELASTICITY";
  auto              matProps = getViscoelasticNeoHookeFullCreepProps();
  auto              solver   = makeSolver( matName, matProps );

  Tensor33d gradU( 0.0 );
  gradU( 0, 0 ) = 0.1; // F_11 = 1.1
  solver.addStep( makeStep( gradU, 0.0, 1e-4, 1e-4 ) );
  solver.addStep( makeStep( Tensor33d( 0.0 ), 1e-4, 1000.0, 100.0 ) );
  solver.solve();

  const double gamma = 0.3;
  Tensor33d    stressTarget( 0.0 );
  stressTarget( 0, 0 ) = ( 1.0 - gamma ) * 577.5;
  stressTarget( 1, 1 ) = ( 1.0 - gamma ) * 262.5;
  stressTarget( 2, 2 ) = ( 1.0 - gamma ) * 262.5;

  throwExceptionOnFailure( checkIfEqual( solver.getHistory().back().stress, stressTarget, 1.0 ),
                           "I-13: Full-creep viscoelastic relaxation - long-term stress wrong in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// Test I-14: for every hyperelastic base the analytical initial shear modulus G0 defines the deviatoric
// part of the initial stiffness dPK2/dE = 4 d2Psi/dCdC at C = I: Dev : dPK2/dE : Dev = 2 G0 Dev. This is
// what justifies initialCompliance = 0.5/G0 * I4 for onlyShearCreep = 1. The analytical full-creep compliance
// 1/(2 G0) Dev + 1/(9 K0) I(x)I must equal the inverse of that initial stiffness.
void testAnalyticalInitialShearModulusMatchesInitialStiffness()
{
  struct Exposed : CompressibleFiniteStrainLinearViscoelasticity {
    using CompressibleFiniteStrainLinearViscoelasticity::CompressibleFiniteStrainLinearViscoelasticity;
    using CompressibleFiniteStrainLinearViscoelasticity::computeEnergyDensityAndDerivatives;
    using CompressibleFiniteStrainLinearViscoelasticity::initialBulkModulus;
    using CompressibleFiniteStrainLinearViscoelasticity::initialCompliance;
    using CompressibleFiniteStrainLinearViscoelasticity::initialShearModulus;
  };

  // [hyperelasticBase, onlyShearCreep, <elastic params>, nMaxwell], expected G0
  const std::vector< std::pair< std::vector< double >, double > > cases = {
    { { 0.0, 1.0, 3500.0, 1500.0, 0.0 }, 1500.0 },                                   // NeoHooke: G
    { { 1.0, 1.0, 700.0, -50.0, 20.0, 2.0 / 3500.0, 0.0 }, 1400.0 },                 // Yeoh: 2 C1
    { { 2.0, 1.0, 500.0, 200.0, 2.0 / 3500.0, 0.0 }, 1400.0 },                       // MooneyRivlin: 2 (C1 + C2)
    { { 3.0, 1.0, 3500.0, 1500.0, 0.0 }, 1500.0 },                                   // PenceGouNeoHooke: G
    { { 4.0, 1.0, 1500.0, 3.0, 2.0 / 3500.0, 0.0 }, 1500.0 * 26.0 / ( 3.0 * 8.0 ) }, // ArrudaBoyce, lambdaL = 3
  };

  const Tensor3333d& Dev = Spatial3D::DeviatoricSymmetric;

  for ( const auto& [matProps, G0Expected] : cases ) {
    const Exposed material( matProps.data(), static_cast< int >( matProps.size() ), 0 );
    const double  G0 = material.initialShearModulus();

    throwExceptionOnFailure( checkIfEqual( G0, G0Expected, 1e-10 * G0Expected ),
                             "I-14: unexpected analytical initial shear modulus for base " +
                               std::to_string( static_cast< int >( matProps[0] ) ) + " in " +
                               std::string( __PRETTY_FUNCTION__ ) );

    const Tensor3333d initialStiffness = 4. * std::get< 2 >( material.computeEnergyDensityAndDerivatives(
                                                Fastor::evaluate( Spatial3D::I ) ) );
    const Tensor3333d
      deviatoricStiffness = Fastor::einsum< ijmn, mnKL >( Dev, Fastor::einsum< ijmn, mnKL >( initialStiffness, Dev ) );
    const Tensor3333d difference = deviatoricStiffness - 2. * G0 * Dev;

    throwExceptionOnFailure( maxAbsoluteEntry( difference ) < 1e-9 * G0,
                             "I-14: deviatoric initial stiffness is not 2 G0 Dev for base " +
                               std::to_string( static_cast< int >( matProps[0] ) ) + " in " +
                               std::string( __PRETTY_FUNCTION__ ) );

    // full creep: same parameters with onlyShearCreep = 0
    auto fullCreepProps = matProps;
    fullCreepProps[1]   = 0.0;
    const Exposed     fullCreepMaterial( fullCreepProps.data(), static_cast< int >( fullCreepProps.size() ), 0 );
    const Tensor3333d complianceDifference = fullCreepMaterial.initialCompliance -
                                             Marmot::Math::Tensors::invertMinorSymmetricFourthOrderTensor(
                                               initialStiffness );

    throwExceptionOnFailure( maxAbsoluteEntry( complianceDifference ) < 1e-9 / G0,
                             "I-14: analytical full-creep compliance is not the inverse of the initial stiffness "
                             "for base " +
                               std::to_string( static_cast< int >( matProps[0] ) ) + " in " +
                               std::string( __PRETTY_FUNCTION__ ) );
  }
}

// Test I-15: the elastic Yeoh and MooneyRivlin responses are the stresses of the shared compressible potentials,
// tau = F (2 dPsi/dC) F^T, for full creep and shear creep only.
void testYeohAndMooneyRivlinMatchSharedPotentials( double onlyShearCreep )
{
  namespace EDF = Marmot::ContinuumMechanics::Elasticity::EnergyDensityFunctions;

  const std::string matName = "COMPRESSIBLEFINITESTRAINLINEARVISCOELASTICITY";
  const double      C1 = 700.0, C2 = -50.0, C3 = 20.0, D1 = 2.0 / 3500.0;

  Tensor33d F = Spatial3D::I;
  F( 0, 0 ) += 0.08;
  F( 1, 1 ) -= 0.02;
  F( 2, 2 ) -= 0.015;
  F( 0, 1 )         = 0.01;
  const Tensor33d C = Marmot::ContinuumMechanics::Kinematics::DeformationMeasures::rightCauchyGreen( F );

  const auto checkStress = [&]( std::vector< double > matProps, const Tensor33d& dPsi_dC, const std::string& base ) {
    auto solver = makeSolver( matName, matProps );
    solver.addStep( makeStep( F - Spatial3D::I, 0.0, 1.0, 1.0 ) );
    solver.solve();
    const Tensor33d tau       = solver.getHistory().back().stress;
    const Tensor33d PK2       = 2. * dPsi_dC;
    const Tensor33d tauTarget = einsum< iI, IJ, jJ, to_ij >( F, PK2, F );

    throwExceptionOnFailure( checkIfEqual( tau, tauTarget, 1e-6 ),
                             "I-15: " + base + " stress does not match the shared potential in " +
                               std::string( __PRETTY_FUNCTION__ ) );
  };

  // Yeoh: [1, onlyShearCreep, C1, C2, C3, D1, nMaxwell]
  checkStress( { 1.0, onlyShearCreep, C1, C2, C3, D1, 0.0 },
               std::get< 1 >( EDF::FirstOrder::YeohPotential< double >( C, C1, C2, C3, D1 ) ),
               "Yeoh" );

  // MooneyRivlin: [2, onlyShearCreep, C1, C2, D1, nMaxwell]
  const double C2MooneyRivlin = 200.0;
  checkStress( { 2.0, onlyShearCreep, C1, C2MooneyRivlin, D1, 0.0 },
               std::get< 1 >( EDF::FirstOrder::MooneyRivlinPotential< double >( C, C1, C2MooneyRivlin, D1 ) ),
               "MooneyRivlin" );
}

// Test I-16: energy density and its first three derivatives w.r.t. C equal those of the plain potential obtained
// with ThirdDerivativeDual numbers, for every hyperelastic base.
void testEnergyDensityDerivativesMatchThirdOrderAutodiff()
{
  namespace EDF = Marmot::ContinuumMechanics::Elasticity::EnergyDensityFunctions;
  using Marmot::Math::Differentiation::Automatic::ThirdOrder::d3f_dT3;
  using DualTensor = Tensor33t< Marmot::Math::Differentiation::Automatic::ThirdDerivativeDual< 9 > >;

  struct Exposed : CompressibleFiniteStrainLinearViscoelasticity {
    using CompressibleFiniteStrainLinearViscoelasticity::CompressibleFiniteStrainLinearViscoelasticity;
    using CompressibleFiniteStrainLinearViscoelasticity::computeEnergyDensityAndDerivatives;
  };

  Tensor33d F = Spatial3D::I;
  F( 0, 0 ) += 0.08;
  F( 1, 1 ) -= 0.02;
  F( 2, 2 ) -= 0.015;
  F( 0, 1 )         = 0.03;
  F( 1, 2 )         = -0.02;
  const Tensor33d C = Marmot::ContinuumMechanics::Kinematics::DeformationMeasures::rightCauchyGreen( F );

  const double K = 3500., G = 1500., C1 = 700., C2 = -50., C3 = 20., C2MooneyRivlin = 200., mu = 1500., lambdaL = 3.;
  const double D1 = 2. / K;

  using Potential = std::function< Marmot::Math::Differentiation::Automatic::ThirdDerivativeDual< 9 >(
    const DualTensor& ) >;
  const std::vector< std::pair< std::vector< double >, Potential > > cases = {
    { { 0., 0., K, G, 0. },
      [=]( const DualTensor& C_ ) {
        return EDF::CoupledPotential( C_, EDF::Coupled::StandardNeoHooke{ K, G } );
      } },
    { { 1., 0., C1, C2, C3, D1, 0. },
      [=]( const DualTensor& C_ ) { return EDF::YeohPotential( C_, C1, C2, C3, D1 ); } },
    { { 2., 0., C1, C2MooneyRivlin, D1, 0. },
      [=]( const DualTensor& C_ ) { return EDF::MooneyRivlinPotential( C_, C1, C2MooneyRivlin, D1 ); } },
    { { 3., 0., K, G, 0. }, [=]( const DualTensor& C_ ) { return EDF::PenceGouPotentialB( C_, K, G ); } },
    { { 4., 0., mu, lambdaL, D1, 0. },
      [=]( const DualTensor& C_ ) { return EDF::ArrudaBoyce8ChainPotential( C_, mu, lambdaL, D1 ); } },
  };

  for ( const auto& [matProps, potential] : cases ) {
    const Exposed material( matProps.data(), static_cast< int >( matProps.size() ), 0 );
    const auto [psi, dPsi_dC, d2Psi_dCdC, d3Psi_dCdCdC] = material.computeEnergyDensityAndDerivatives( C );

    const Potential potentialOfSymmetricPart = [&potential]( const DualTensor& C_ ) {
      DualTensor CSym;
      for ( int i = 0; i < 3; i++ )
        for ( int j = 0; j < 3; j++ )
          CSym( i, j ) = 0.5 * ( C_( i, j ) + C_( j, i ) );
      return potential( CSym );
    };
    const auto [psiRef, dPsiRef, d2PsiRef, d3PsiRef] = d3f_dT3< 3 >( potentialOfSymmetricPart, C );

    // The reference holds the derivatives of Psi( sym( C ) ), i.e. the minor-symmetric parts, which is what the
    // material returns.
    const Tensor333333d& d3Psi = d3Psi_dCdCdC;

    const Tensor33d     difference1 = dPsi_dC - dPsiRef;
    const Tensor3333d   difference2 = d2Psi_dCdC - d2PsiRef;
    const Tensor333333d difference3 = d3Psi - d3PsiRef;

    throwExceptionOnFailure( std::abs( psi - psiRef ) < 1e-10 * K && maxAbsoluteEntry( difference1 ) < 1e-10 * K &&
                               maxAbsoluteEntry( difference2 ) < 1e-10 * K &&
                               maxAbsoluteEntry( difference3 ) < 1e-9 * K,
                             "I-16: energy density derivatives do not match third-order autodiff for base " +
                               std::to_string( static_cast< int >( matProps[0] ) ) + " in " +
                               std::string( __PRETTY_FUNCTION__ ) );
  }
}

// The density is the optional property following the Maxwell pairs; without it, getDensity() throws rather than
// return a Maxwell parameter.
void testDensityFollowsMaxwellPairs()
{
  std::vector< double > withDensity = getViscoelasticNeoHookeProps();
  withDensity.push_back( 2400. );
  const CompressibleFiniteStrainLinearViscoelasticity mat( withDensity.data(),
                                                           static_cast< int >( withDensity.size() ),
                                                           1 );
  throwExceptionOnFailure( checkIfEqual( mat.getDensity( nullptr ), 2400., 1e-14 ),
                           "density is not the property following the Maxwell pairs in " +
                             std::string( __PRETTY_FUNCTION__ ) );

  for ( const auto& withoutDensity :
        std::vector< std::vector< double > >{ getViscoelasticNeoHookeProps(), getElasticNeoHookeProps( 0. ) } ) {
    const CompressibleFiniteStrainLinearViscoelasticity matWithoutDensity( withoutDensity.data(),
                                                                           static_cast< int >( withoutDensity.size() ),
                                                                           1 );
    bool                                                threw = false;
    try {
      matWithoutDensity.getDensity( nullptr );
    }
    catch ( const std::runtime_error& ) {
      threw = true;
    }
    throwExceptionOnFailure( threw,
                             "getDensity() without density did not throw in " + std::string( __PRETTY_FUNCTION__ ) );
  }
}

// Test I-18: with onlyShearCreep=1 at finite strain, hydrostatic Kirchhoff stress trace is strictly preserved
// during full relaxation for all five hyperelastic bases (no spurious volumetric relaxation from an Euclidean
// trace split in the reference configuration), and for decoupled bases at large uniaxial stretch with near-total
// shear relaxation the relaxed axial stress matches the exact equilibrium decoupled response and is insensitive
// to bulk modulus K.
void testVolumetricIsochoricSplitAllBases()
{
  const std::string matName = "COMPRESSIBLEFINITESTRAINLINEARVISCOELASTICITY";
  const double      gamma   = 0.99;
  const double      tau     = 1.0;

  // Finite non-isochoric triaxial deformation (J != 1, large anisotropic stretch)
  Tensor33d gradU( 0.0 );
  gradU( 0, 0 ) = 0.40;
  gradU( 1, 1 ) = -0.10;
  gradU( 2, 2 ) = -0.05;
  gradU( 0, 1 ) = 0.08;

  // All 5 bases with K=5000, G~100, onlyShearCreep=1, nMaxwell=1 (gamma=0.99, tau=1)
  const double                                                         K     = 5000.0;
  const double                                                         D1    = 2.0 / K;
  const std::vector< std::pair< std::string, std::vector< double > > > cases = {
    { "NeoHooke", { 0.0, 1.0, K, 100.0, 1.0, gamma, tau } },
    { "Yeoh", { 1.0, 1.0, 50.0, 5.0, 1.0, D1, 1.0, gamma, tau } },
    { "MooneyRivlin", { 2.0, 1.0, 35.0, 15.0, D1, 1.0, gamma, tau } },
    { "PenceGouNeoHooke", { 3.0, 1.0, K, 100.0, 1.0, gamma, tau } },
    { "ArrudaBoyce", { 4.0, 1.0, 100.0, 3.0, D1, 1.0, gamma, tau } },
  };

  for ( const auto& [name, props] : cases ) {
    auto matPropsElastic = props;
    // Set nMaxwell = 0 to get the exact instantaneous elastic Kirchhoff stress tau0
    const int nElasticProps = static_cast< int >( props.size() ) - 5;
    matPropsElastic.resize( static_cast< std::size_t >( 3 + nElasticProps ) );
    matPropsElastic[static_cast< std::size_t >( 2 + nElasticProps )] = 0.0;

    auto solverEl = makeSolver( matName, matPropsElastic );
    solverEl.addStep( makeStep( gradU, 0.0, 1.0, 1.0 ) );
    solverEl.solve();
    const Tensor33d tau0 = solverEl.getHistory().back().stress;

    auto propsCopy = props;
    auto solverVis = makeSolver( matName, propsCopy );
    solverVis.addStep( makeStep( gradU, 0.0, 1e-4, 1e-4 ) );
    solverVis.addStep( makeStep( Tensor33d( 0.0 ), 1e-4, 100.0 * tau, 10.0 * tau ) );
    solverVis.solve();
    const Tensor33d tauRelaxed = solverVis.getHistory().back().stress;

    // Exact material volumetric-deviatoric split implies tau_relaxed = tau_vol + (1 - gamma) tau_dev
    const double    p0        = Fastor::trace( tau0 ) / 3.0;
    const Tensor33d tauTarget = p0 * Spatial3D::I + ( 1.0 - gamma ) * ( tau0 - p0 * Spatial3D::I );
    const double    scale     = Fastor::max( Fastor::abs( tau0 ) );

    throwExceptionOnFailure( checkIfEqual( tauRelaxed, tauTarget, 1e-4 * scale ),
                             "I-18: relaxed Kirchhoff stress does not preserve volumetric-deviatoric split for " +
                               name + " in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  // Uniaxial tension (stress-free lateral faces) at 40% stretch with g_inf = 1e-3 and huge K contrast:
  // with the old Euclidean trace split, PK2vol polluted axial stress proportionally to K; with the exact
  // decoupled split, relaxed uniaxial stress approaches (1 - gamma) * G * (lambda^2 - 1/lambda) independent of K.
  const double lambda    = 1.4;
  const double G         = 10.0;
  const double gammaHigh = 0.999;
  const double tauRef    = ( 1.0 - gammaHigh ) * G * ( lambda * lambda - 1.0 / lambda );
  for ( const double KTest : { 500.0, 50000.0 } ) {
    std::vector< double > props  = { 3.0, 1.0, KTest, G, 1.0, gammaHigh, 1.0 }; // PenceGouNeoHooke
    auto                  solver = makeSolver( matName, props );

    auto makeUniaxialStep = []( double dF11, double t0, double t1, double dt ) {
      Marmot::Materials::MaterialPointSolverFiniteStrain::Step step;
      step.gradUIncrementTarget                = Tensor33d( 0.0 );
      step.gradUIncrementTarget( 0, 0 )        = dF11;
      step.stressIncrementTarget               = Tensor33d( 0.0 );
      step.isGradUComponentControlled          = Tensor33t< bool >( true );
      step.isGradUComponentControlled( 1, 1 )  = false;
      step.isGradUComponentControlled( 2, 2 )  = false;
      step.isStressComponentControlled         = Tensor33t< bool >( false );
      step.isStressComponentControlled( 1, 1 ) = true;
      step.isStressComponentControlled( 2, 2 ) = true;
      step.timeStart                           = t0;
      step.timeEnd                             = t1;
      step.dTStart                             = dt;
      step.dTMax                               = dt;
      return step;
    };

    solver.addStep( makeUniaxialStep( lambda - 1.0, 0.0, 1.0, 0.1 ) );
    solver.addStep( makeUniaxialStep( 0.0, 1.0, 100.0, 10.0 ) );
    solver.solve();
    const double tau11 = solver.getHistory().back().stress( 0, 0 );

    throwExceptionOnFailure( std::abs( tau11 - tauRef ) < 1e-2 * tauRef,
                             "I-18: uniaxial relaxed stress polluted by bulk modulus K=" + std::to_string( KTest ) +
                               " (got " + std::to_string( tau11 ) + ", expected " + std::to_string( tauRef ) + ") in " +
                               std::string( __PRETTY_FUNCTION__ ) );
  }
}

// Test I-19: algorithmic tangent dTau/dF matches central finite differences for all five hyperelastic bases
// and both full-creep (onlyShearCreep=0) and shear-only-creep (onlyShearCreep=1) modes at finite strain.
void testAlgorithmicTangentMatchesFiniteDifference()
{
  const double                                                         K         = 3500.0;
  const double                                                         D1        = 2.0 / K;
  const std::vector< std::pair< std::string, std::vector< double > > > baseCases = {
    { "NeoHooke", { 0.0, 0.0, K, 1500.0, 2.0, 0.3, 0.5, 0.25, 5.0 } },
    { "Yeoh", { 1.0, 0.0, 700.0, -50.0, 20.0, D1, 2.0, 0.3, 0.5, 0.25, 5.0 } },
    { "MooneyRivlin", { 2.0, 0.0, 500.0, 200.0, D1, 2.0, 0.3, 0.5, 0.25, 5.0 } },
    { "PenceGouNeoHooke", { 3.0, 0.0, K, 1500.0, 2.0, 0.3, 0.5, 0.25, 5.0 } },
    { "ArrudaBoyce", { 4.0, 0.0, 1500.0, 3.0, D1, 2.0, 0.3, 0.5, 0.25, 5.0 } },
  };

  // Two-step non-diagonal finite deformation history so creep state variables are non-zero
  Tensor33d F1 = Spatial3D::I;
  F1( 0, 0 )   = 1.12;
  F1( 1, 1 )   = 0.94;
  F1( 2, 2 )   = 0.97;
  F1( 0, 1 )   = 0.05;
  F1( 1, 2 )   = -0.03;

  Tensor33d F2 = F1;
  F2( 0, 0 ) += 0.08;
  F2( 1, 1 ) -= 0.03;
  F2( 2, 2 ) -= 0.02;
  F2( 0, 2 ) = 0.04;
  F2( 2, 0 ) = -0.02;

  const double eps = 1e-7;

  for ( const auto& [name, baseProps] : baseCases ) {
    for ( const double onlyShearCreep : { 0.0, 1.0 } ) {
      auto props = baseProps;
      props[1]   = onlyShearCreep;

      const CompressibleFiniteStrainLinearViscoelasticity mat( props.data(), static_cast< int >( props.size() ), 1 );
      std::vector< double > state1( static_cast< std::size_t >( mat.getNumberOfRequiredStateVars() ), 0.0 );
      // Step 1 to populate state
      {
        MaterialFiniteStrain::ConstitutiveResponse< 3 > resp{ Tensor33d( 0.0 ), 0.0, 0.0, state1.data() };
        MaterialFiniteStrain::AlgorithmicModuli< 3 >    mod{ Tensor3333d( 0.0 ) };
        mat.computeStress( resp, mod, { F1 }, { 0.0, 0.4 } );
      }

      // Step 2: analytic tangent at F2
      auto                                            state2 = state1;
      MaterialFiniteStrain::ConstitutiveResponse< 3 > resp2{ Tensor33d( 0.0 ), 0.0, 0.0, state2.data() };
      MaterialFiniteStrain::AlgorithmicModuli< 3 >    mod2{ Tensor3333d( 0.0 ) };
      mat.computeStress( resp2, mod2, { F2 }, { 0.4, 0.6 } );

      // Central finite-difference tangent dTau/dF
      Tensor3333d dTau_dF_fd( 0.0 );
      for ( int k = 0; k < 3; k++ ) {
        for ( int l = 0; l < 3; l++ ) {
          Tensor33d Fp = F2;
          Tensor33d Fm = F2;
          Fp( k, l ) += eps;
          Fm( k, l ) -= eps;

          auto                                            stateP = state1;
          auto                                            stateM = state1;
          MaterialFiniteStrain::ConstitutiveResponse< 3 > respP{ Tensor33d( 0.0 ), 0.0, 0.0, stateP.data() };
          MaterialFiniteStrain::ConstitutiveResponse< 3 > respM{ Tensor33d( 0.0 ), 0.0, 0.0, stateM.data() };
          MaterialFiniteStrain::AlgorithmicModuli< 3 >    modTmp{ Tensor3333d( 0.0 ) };
          mat.computeStress( respP, modTmp, { Fp }, { 0.4, 0.6 } );
          mat.computeStress( respM, modTmp, { Fm }, { 0.4, 0.6 } );

          for ( int i = 0; i < 3; i++ )
            for ( int j = 0; j < 3; j++ )
              dTau_dF_fd( i, j, k, l ) = ( respP.tau( i, j ) - respM.tau( i, j ) ) / ( 2.0 * eps );
        }
      }

      const double maxAbs = Fastor::max( Fastor::abs( dTau_dF_fd ) );
      const double maxErr = Fastor::max( Fastor::abs( mod2.dTau_dF - dTau_dF_fd ) );
      throwExceptionOnFailure( maxErr < 1e-6 * maxAbs,
                               "I-19: algorithmic tangent mismatch for " + name +
                                 " (onlyShearCreep=" + std::to_string( static_cast< int >( onlyShearCreep ) ) +
                                 ", relErr=" + std::to_string( maxErr / maxAbs ) + ") in " +
                                 std::string( __PRETTY_FUNCTION__ ) );
    }
  }
}

// runs a test for full creep (onlyShearCreep=0) and shear creep only (onlyShearCreep=1)
static std::function< void() > forBothCreepModes( void ( *test )( double ) )
{
  return [test]() {
    for ( const double onlyShearCreep : { 0.0, 1.0 } )
      test( onlyShearCreep );
  };
}

int main()
{
  auto tests = std::vector< std::function< void() > >{
    forBothCreepModes( testUndeformedResponse ),              // I-1: F=I gives zero stress
    forBothCreepModes( testUniaxialElasticResponse ),         // I-2: Uniaxial elastic stretch reference values
    forBothCreepModes( testStressTensorSymmetry ),            // I-3: Kirchhoff stress symmetry
    forBothCreepModes( testPureRotationZeroStress ),          // I-4: Pure rotation gives zero stress
    forBothCreepModes( testObjectivity ),                     // I-5: Objectivity tau(Q*F) = Q*tau(F)*Q^T
    testViscoelasticRelaxation,                               // I-6: Viscoelastic relaxation
    forBothCreepModes( testSubsteppedConsistency ),           // I-7: Substepped == regular
    testArrudaBoyceUndeformedResponse,                        // I-8: ArrudaBoyce F=I gives zero stress
    testArrudaBoyceMatchesSharedPotential,                    // I-9: ArrudaBoyce matches shared potential
    testUndeformedResponsePenceGouNeoHooke,                   // I-10: F=I gives zero stress (PenceGouNeoHooke)
    testTriaxialResponsePenceGouNeoHookeMatchesAnalytical,    // I-11: PenceGouNeoHooke matches analytical reference
    testArrudaBoyceViscoelasticShearCreep,                    // I-12: ArrudaBoyce viscoelastic shear creep
    testFullCreepViscoelasticRelaxation,                      // I-13: full creep (onlyShearCreep=0) relaxation
    testAnalyticalInitialShearModulusMatchesInitialStiffness, // I-14: analytical G0 for every base
    forBothCreepModes( testYeohAndMooneyRivlinMatchSharedPotentials ), // I-15: Yeoh, MooneyRivlin stress
    testEnergyDensityDerivativesMatchThirdOrderAutodiff,               // I-16: derivatives vs third-order autodiff
    testDensityFollowsMaxwellPairs,                                    // I-17: optional density after the Maxwell pairs
    testVolumetricIsochoricSplitAllBases,                              // I-18: exact vol-iso split for all bases
    testAlgorithmicTangentMatchesFiniteDifference,                     // I-19: FD tangent check for all bases
  };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
