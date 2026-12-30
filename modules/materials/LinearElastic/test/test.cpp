#include "Marmot/LinearElastic.h"
#include "Marmot/MarmotMaterialFiniteStrainFactory.h"
#include "Marmot/MarmotMaterialPointSolverHypoElastic.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/MarmotTestingFiniteStrain.h"
#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <functional>
#include <memory>
#include <string>
#include <vector>

// Use namespaces for brevity
using namespace Marmot::Testing;
using namespace Marmot::Materials;

// Function to test the isotropic material response for a normal strain increment
void testMaterialResponse()
{
  // Define material parameters (Young's modulus and Poisson's ratio)
  std::vector< double > materialProperties = { 20000, 0.25 };

  auto        solveropts = Marmot::Materials::MaterialPointSolverHypoElastic::SolverOptions();
  std::string matName    = "LINEARELASTIC";
  auto        solver     = Marmot::Materials::MaterialPointSolverHypoElastic( matName,
                                                                   &materialProperties[0],
                                                                   static_cast< int >( materialProperties.size() ),
                                                                   solveropts );

  // define step: apply normal strain increment
  Marmot::Materials::MaterialPointSolverHypoElastic::Step step;
  step.isStrainComponentControlled = { true, true, true, true, true, true };
  step.isStressComponentControlled = { false, false, false, false, false, false };
  step.stressIncrementTarget       = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
  step.strainIncrementTarget       = { 0.001, 0., 0., 0., 0.0, 0.0 };

  // add step to solver
  solver.addStep( step );
  // solve
  solver.solve();
  // read history
  auto history = solver.getHistory();
  // get computed stress
  Marmot::Math::Vector6d stress = history.back().stress;

  // Define the expected stress values for the applied strain increment
  Eigen::Matrix< double, 6, 1 > stressTarget;
  stressTarget << 24., 8., 8., 0., 0., 0.;

  // Compare the computed stress to the expected stress and throw an exception if they differ
  throwExceptionOnFailure( checkIfEqual< double >( stress, stressTarget, 1e-10 ),
                           "Stress computation failed for normal strain in " + std::string( __PRETTY_FUNCTION__ ) );
}

// Function to test the isotropic material response for a shear strain increment
void testShearMaterialResponse()
{

  // Define material parameters (Young's modulus and Poisson's ratio)
  std::vector< double > materialProperties = { 20000, 0.25 };

  auto        solveropts = Marmot::Materials::MaterialPointSolverHypoElastic::SolverOptions();
  std::string matName    = "LINEARELASTIC";
  auto        solver     = Marmot::Materials::MaterialPointSolverHypoElastic( matName,
                                                                   &materialProperties[0],
                                                                   static_cast< int >( materialProperties.size() ),
                                                                   solveropts );

  // define step: apply normal strain increment
  Marmot::Materials::MaterialPointSolverHypoElastic::Step step;
  step.isStrainComponentControlled = { true, true, true, true, true, true };
  step.isStressComponentControlled = { false, false, false, false, false, false };
  step.stressIncrementTarget       = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
  step.strainIncrementTarget       = { 0.0, 0., 0., 0.001, 0.001, 0.001 };

  // add step to solver
  solver.addStep( step );
  // solve
  solver.solve();
  // read history
  auto history = solver.getHistory();
  // get computed stress
  Marmot::Math::Vector6d stress = history.back().stress;

  // Define the expected stress values for the applied strain increment
  Eigen::Matrix< double, 6, 1 > stressTargetShear;
  stressTargetShear << 0., 0., 0., 8., 8., 8.;

  // Compare the computed stress to the expected stress and throw an exception if they differ
  throwExceptionOnFailure( checkIfEqual< double >( stress, stressTargetShear, 1e-10 ),
                           "Stress computation failed for shear strain in " + std::string( __PRETTY_FUNCTION__ ) );
}

// Function to test the transversely isotropic material response for a normal strain increment
void testTransverseIsotropicMaterialResponse()
{
  // Define material parameters for transverse isotropy:
  // - E1: Longitudinal Young's modulus
  // - E2: Transverse Young's modulus
  // - nu12: Poisson's ratio in the 1-2 plane
  // - nu23: Poisson's ratio in the 2-3 plane
  // - G12: Shear modulus in the 1-2 plane
  std::vector< double > materialProperties = { 20000, 10000, 0.25, 0.3, 4000, 1, 0, 0, 0, 0, 1 };

  auto        solveropts = Marmot::Materials::MaterialPointSolverHypoElastic::SolverOptions();
  std::string matName    = "LINEARELASTIC";
  auto        solver     = Marmot::Materials::MaterialPointSolverHypoElastic( matName,
                                                                   &materialProperties[0],
                                                                   static_cast< int >( materialProperties.size() ),
                                                                   solveropts );

  // define step: apply normal strain increment
  Marmot::Materials::MaterialPointSolverHypoElastic::Step step;
  step.isStrainComponentControlled = { true, true, true, true, true, true };
  step.isStressComponentControlled = { false, false, false, false, false, false };
  step.stressIncrementTarget       = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
  step.strainIncrementTarget       = { 0.001, 0., 0., 0., 0.0, 0.0 };

  // add step to solver
  solver.addStep( step );
  // solve
  solver.solve();
  // read history
  auto history = solver.getHistory();
  // get computed stress
  Marmot::Math::Vector6d stress = history.back().stress;

  // Define the expected stress values for the applied strain increment
  Eigen::Matrix< double, 6, 1 > stressTarget_transverseIsotropic;
  stressTarget_transverseIsotropic << 21.96078431372549, 3.9215686274509802, 3.9215686274509802, 0., 0., 0.;

  // Compare the computed stress to the expected stress and throw an exception if they differ
  throwExceptionOnFailure( checkIfEqual< double >( stress, stressTarget_transverseIsotropic, 1e-10 ),
                           "Stress computation failed for transverse isotropic material in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// Function to test the transversely isotropic material response for a shear strain increment
void testTransverseIsotropicShearMaterialResponse()
{
  // Define material parameters for transverse isotropy:
  // - E1: Longitudinal Young's modulus
  // - E2: Transverse Young's modulus
  // - nu12: Poisson's ratio in the 1-2 plane
  // - nu23: Poisson's ratio in the 2-3 plane
  // - G12: Shear modulus in the 1-2 plane
  std::vector< double > materialProperties = { 20000, 10000, 0.25, 0.3, 4000, 1, 0, 0, 0, 1, 0 };

  auto        solveropts = Marmot::Materials::MaterialPointSolverHypoElastic::SolverOptions();
  std::string matName    = "LINEARELASTIC";
  auto        solver     = Marmot::Materials::MaterialPointSolverHypoElastic( matName,
                                                                   &materialProperties[0],
                                                                   static_cast< int >( materialProperties.size() ),
                                                                   solveropts );

  // define step: apply normal strain increment
  Marmot::Materials::MaterialPointSolverHypoElastic::Step step;
  step.isStrainComponentControlled = { true, true, true, true, true, true };
  step.isStressComponentControlled = { false, false, false, false, false, false };
  step.stressIncrementTarget       = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
  step.strainIncrementTarget       = { 0.0, 0., 0., 0.001, 0.001, 0.001 };

  // add step to solver
  solver.addStep( step );
  // solve
  solver.solve();
  // read history
  auto history = solver.getHistory();
  // get computed stress
  Marmot::Math::Vector6d stress = history.back().stress;

  // Define the expected stress values for the applied shear strain increment
  Eigen::Matrix< double, 6, 1 > stressTargetShear_transverseIsotropic;
  stressTargetShear_transverseIsotropic << 0., 0., 0., 4., 4., 3.846153846153847;

  // Compare the computed stress to the expected stress and throw an exception if they differ
  throwExceptionOnFailure( checkIfEqual< double >( stress, stressTargetShear_transverseIsotropic, 1e-10 ),
                           "Stress computation failed for transverse isotropic material in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// Function to test the orthotropic material response for a normal strain increment
void testOrthotropicMaterialResponse()
{
  // Define material parameters for orthotropy:
  // - E1: Longitudinal Young's modulus
  // - E2: Transverse Young's modulus
  // - E3: Young's modulus in the third direction
  // - nu12: Poisson's ratio in the 1-2 plane
  // - nu23: Poisson's ratio in the 2-3 plane
  // - nu13: Poisson's ratio in the 1-3 plane
  // - G12: Shear modulus in the 1-2 plane
  // - G23: Shear modulus in the 2-3 plane
  // - G13: Shear modulus in the 1-3 plane
  std::vector< double > materialProperties =
    { 20000., 10000., 15000., 0.25, 0.3, 0.35, 4000, 5000, 6000, 1, 0, 0, 0, 1, 0 };

  auto        solveropts = Marmot::Materials::MaterialPointSolverHypoElastic::SolverOptions();
  std::string matName    = "LINEARELASTIC";
  auto        solver     = Marmot::Materials::MaterialPointSolverHypoElastic( matName,
                                                                   &materialProperties[0],
                                                                   static_cast< int >( materialProperties.size() ),
                                                                   solveropts );

  // define step: apply normal strain increment
  Marmot::Materials::MaterialPointSolverHypoElastic::Step step;
  step.isStrainComponentControlled = { true, true, true, true, true, true };
  step.isStressComponentControlled = { false, false, false, false, false, false };
  step.stressIncrementTarget       = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
  step.strainIncrementTarget       = { 0.001, 0., 0., 0., 0.0, 0.0 };

  // add step to solver
  solver.addStep( step );
  // solve
  solver.solve();
  // read history
  auto history = solver.getHistory();
  // get computed stress
  Marmot::Math::Vector6d stress = history.back().stress;
  // Define the expected stress values for the applied strain increment
  Eigen::Matrix< double, 6, 1 > stressTarget_orthotropic;
  stressTarget_orthotropic << 24.62633451957296, 5.800711743772242, 9.074733096085410, 0., 0., 0.;

  // Compare the computed stress to the expected stress and throw an exception if they differ
  throwExceptionOnFailure( checkIfEqual< double >( stress, stressTarget_orthotropic, 1e-10 ),
                           "Stress computation failed for orthotropic material in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// Function to test the orthotropic material response for a shear strain increment
void testOrthotropicShearMaterialResponse()
{
  // Define material parameters for orthotropy:
  // - E1: Longitudinal Young's modulus
  // - E2: Transverse Young's modulus
  // - E3: Young's modulus in the third direction
  // - nu12: Poisson's ratio in the 1-2 plane
  // - nu23: Poisson's ratio in the 2-3 plane
  // - nu13: Poisson's ratio in the 1-3 plane
  // - G12: Shear modulus in the 1-2 plane
  // - G23: Shear modulus in the 2-3 plane
  // - G13: Shear modulus in the 1-3 plane
  std::vector< double > materialProperties =
    { 20000, 10000, 15000, 0.25, 0.3, 0.35, 4000, 5000, 6000, 1, 0, 0, 0, 1, 0 };

  auto        solveropts = Marmot::Materials::MaterialPointSolverHypoElastic::SolverOptions();
  std::string matName    = "LINEARELASTIC";
  auto        solver     = Marmot::Materials::MaterialPointSolverHypoElastic( matName,
                                                                   &materialProperties[0],
                                                                   static_cast< int >( materialProperties.size() ),
                                                                   solveropts );

  // define step: apply normal strain increment
  Marmot::Materials::MaterialPointSolverHypoElastic::Step step;
  step.isStrainComponentControlled = { true, true, true, true, true, true };
  step.isStressComponentControlled = { false, false, false, false, false, false };
  step.stressIncrementTarget       = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
  step.strainIncrementTarget       = { 0.0, 0., 0., 0.001, 0.001, 0.001 };

  // add step to solver
  solver.addStep( step );
  // solve
  solver.solve();
  // read history
  auto history = solver.getHistory();
  // get computed stress
  Marmot::Math::Vector6d stress = history.back().stress;
  // Define the expected stress values for the applied strain increment
  Eigen::Matrix< double, 6, 1 > stressTargetShear_orthotropic;
  stressTargetShear_orthotropic << 0., 0., 0., 4., 6., 5.;

  // Compare the computed stress to the expected stress and throw an exception if they differ
  throwExceptionOnFailure( checkIfEqual< double >( stress, stressTargetShear_orthotropic, 1e-10 ),
                           "Stress computation failed for orthotropic material in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// Function to test the orthotropic material response for a normal strain increment
void testOrthotropicMaterialResponseRotation()
{
  // Define material parameters for orthotropy:
  // - E1: Longitudinal Young's modulus
  // - E2: Transverse Young's modulus
  // - E3: Young's modulus in the third direction
  // - nu12: Poisson's ratio in the 1-2 plane
  // - nu23: Poisson's ratio in the 2-3 plane
  // - nu13: Poisson's ratio in the 1-3 plane
  // - G12: Shear modulus in the 1-2 plane
  // - G23: Shear modulus in the 2-3 plane
  // - G13: Shear modulus in the 1-3 plane
  std::vector< double > materialProperties =
    { 1000, 30, 30, 0.009, 0, 0, 50, 50, 50, 0.906307787, 0.422618262, 0, -0.422618262, 0.906307787, 0 };

  auto        solveropts = Marmot::Materials::MaterialPointSolverHypoElastic::SolverOptions();
  std::string matName    = "LINEARELASTIC";
  auto        solver     = Marmot::Materials::MaterialPointSolverHypoElastic( matName,
                                                                   &materialProperties[0],
                                                                   static_cast< int >( materialProperties.size() ),
                                                                   solveropts );

  // define step: apply normal strain increment
  Marmot::Materials::MaterialPointSolverHypoElastic::Step step;
  step.isStrainComponentControlled = { true, true, true, true, true, true };
  step.isStressComponentControlled = { false, false, false, false, false, false };
  step.stressIncrementTarget       = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
  step.strainIncrementTarget       = { -2.4e-4, -3.9e-4, 0., 1.76e-3, 0., 0. };

  // add step to solver
  solver.addStep( step );
  // solve
  solver.solve();
  // read history
  auto history = solver.getHistory();
  // get computed stress
  Marmot::Math::Vector6d stress = history.back().stress;

  // Define the expected st ress values for the applied strain increment
  Eigen::Matrix< double, 6, 1 > stressTarget_orthotropic;
  stressTarget_orthotropic << 2.898786736584660e-01, 8.616047561468707e-02, 0., 2.004527953677034e-01, 0., 0.;

  // Compare the computed stress to the expected stress and throw an exception if they differ
  throwExceptionOnFailure( checkIfEqual< double >( stress, stressTarget_orthotropic, 1e-8 ),
                           "Stress computation failed for orthotropic material in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// Function to test getDensity for isotropic material
void testGetDensityIsotropic()
{
  // Define material parameters (Young's modulus, Poisson's ratio and Density)
  const double materialProperties[3] = { 20000, 0.25, 10 };
  const int    nMaterialProperties   = 3;

  auto mat = Marmot::Materials::LinearElastic( materialProperties, nMaterialProperties, 1 );

  // Defined density at start (materialProperties[3])
  double expectedDensityI = 10;

  // Compare the retrieved density with the given number
  throwExceptionOnFailure( checkIfEqual( mat.getDensity( nullptr ), expectedDensityI, 1e-10 ),
                           "Density retrieval failed for isotropic material in " + std::string( __PRETTY_FUNCTION__ ) );
}

// Function to test getDensity for transversely isotropic material
void testGetDensityTransverselyIsotropic()
{
  // Define material parameters for transverse isotropy:
  // - E1: Longitudinal Young's modulus
  // - E2: Transverse Young's modulus
  // - nu12: Poisson's ratio in the 1-2 plane
  // - nu23: Poisson's ratio in the 2-3 plane
  // - G12: Shear modulus in the 1-2 plane
  const double materialProperties[12] = { 20000, 10000, 0.25, 0.3, 4000, 1, 0, 0, 0, 0, 1, 10 };
  const int    nMaterialProperties    = 12;

  auto mat = Marmot::Materials::LinearElastic( materialProperties, nMaterialProperties, 1 );

  // Defined density at start (materialProperties[3])
  double expectedDensityTI = 10;

  // Compare the retrieved density with the given number
  throwExceptionOnFailure( checkIfEqual( mat.getDensity( nullptr ), expectedDensityTI, 1e-10 ),
                           "Density retrieval failed for isotropic material in " + std::string( __PRETTY_FUNCTION__ ) );
}

// Function to test getDensity for transversely isotropic material
void testGetDensityOrthotropic()
{
  // Define material parameters for orthotropy:
  // - E1: Longitudinal Young's modulus
  // - E2: Transverse Young's modulus
  // - E3: Young's modulus in the third direction
  // - nu12: Poisson's ratio in the 1-2 plane
  // - nu23: Poisson's ratio in the 2-3 plane
  // - nu13: Poisson's ratio in the 1-3 plane
  // - G12: Shear modulus in the 1-2 plane
  // - G23: Shear modulus in the 2-3 plane
  // - G13: Shear modulus in the 1-3 plane
  const double materialProperties[16] =
    { 1000, 30, 30, 0.009, 0, 0, 50, 0, 0, 0.906307787, 0.422618262, 0, -0.422618262, 0.906307787, 0, 10 };
  const int nMaterialProperties = 16;

  auto mat = Marmot::Materials::LinearElastic( materialProperties, nMaterialProperties, 1 );

  // Defined density at start (materialProperties[3])
  double expectedDensityO = 10;

  // Compare the retrieved density with the given number
  throwExceptionOnFailure( checkIfEqual( mat.getDensity( nullptr ), expectedDensityO, 1e-10 ),
                           "Density retrieval failed for isotropic material in " + std::string( __PRETTY_FUNCTION__ ) );
}

// ─────────────────────────────────────────────────────────────────────────────
// The following tests exercise Marmot::Materials::MaterialHypoElastic's default (base-class)
// implementations, none of which LinearElastic overrides: computeStressExplicit,
// computePlaneStress, computeUniaxialStress, getMaximumWaveSpeed, getStateView,
// initializeYourself and setCharacteristicElementLength.
// ─────────────────────────────────────────────────────────────────────────────

namespace {
  std::array< double, 2 >          isotropicProps_ = { 20000., 0.25 };
  Marmot::Materials::LinearElastic makeIsotropicMaterial()
  {
    return { isotropicProps_.data(), 2, 1 };
  }
} // namespace

void testComputeStressExplicitMatchesComputeStress()
{
  using namespace Marmot;
  auto matA = makeIsotropicMaterial();
  auto matB = makeIsotropicMaterial();

  Marmot::Math::Vector6d dStrain = Marmot::Math::Vector6d::Zero();
  dStrain( 0 )                   = 1e-3;
  dStrain( 3 )                   = 2e-4;

  Marmot::Materials::MaterialHypoElastic::timeInfo timeInfo{ 0., 1. };

  Marmot::Materials::MaterialHypoElastic::state3D stateA;
  Marmot::Math::Matrix6d                          tanA;
  // LinearElastic re-declares computeStress() under `protected`, so call it through the base
  // class (as production code always does, via a Marmot::Materials::MaterialHypoElastic*).
  Marmot::Materials::MaterialHypoElastic& matABase = matA;
  matABase.computeStress( stateA, tanA, dStrain, timeInfo );

  Marmot::Materials::MaterialHypoElastic::state3D stateB;
  matB.computeStressExplicit( stateB, dStrain, timeInfo );

  throwExceptionOnFailure( checkIfEqual< double >( stateA.stress, stateB.stress, 1e-12 ),
                           "computeStressExplicit() must match computeStress() ignoring the tangent in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

void testComputePlaneStressMatchesClassicalPlaneStressLaw()
{
  using namespace Marmot;
  auto mat = makeIsotropicMaterial();

  const double E = isotropicProps_[0], nu = isotropicProps_[1];

  Marmot::Math::Vector3d dStrain2D;
  dStrain2D << 1e-3, 0.5e-3, 2e-4; // eps_xx, eps_yy, gamma_xy

  Marmot::Materials::MaterialHypoElastic::timeInfo timeInfo{ 0., 1. };
  Marmot::Materials::MaterialHypoElastic::state2D  state2D;
  Marmot::Math::Matrix3d                           tan2D;

  mat.computePlaneStress( state2D, tan2D, dStrain2D, timeInfo );

  // Classical isotropic plane-stress law (sigma_zz = 0, both eps_xx and eps_yy prescribed):
  //   sigma_xx = E/(1-nu^2) * (eps_xx + nu*eps_yy)
  //   sigma_yy = E/(1-nu^2) * (eps_yy + nu*eps_xx)
  //   sigma_xy = G * gamma_xy
  const double           planeStressModulus = E / ( 1. - nu * nu );
  const double           G                  = E / ( 2. * ( 1. + nu ) );
  Marmot::Math::Vector3d expected;
  expected << planeStressModulus * ( dStrain2D( 0 ) + nu * dStrain2D( 1 ) ),
    planeStressModulus * ( dStrain2D( 1 ) + nu * dStrain2D( 0 ) ), G * dStrain2D( 2 );

  throwExceptionOnFailure( checkIfEqual< double >( state2D.stress, expected, 1e-6 ),
                           "computePlaneStress() does not match the classical isotropic plane-stress law in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

void testComputeUniaxialStressMatchesE()
{
  using namespace Marmot;
  auto mat = makeIsotropicMaterial();

  const double E         = isotropicProps_[0];
  const double dStrain1D = 1e-3;

  Marmot::Materials::MaterialHypoElastic::timeInfo timeInfo{ 0., 1. };
  Marmot::Materials::MaterialHypoElastic::state1D  state1D;
  double                                           tan1D;

  mat.computeUniaxialStress( state1D, tan1D, dStrain1D, timeInfo );

  throwExceptionOnFailure( checkIfEqual( state1D.stress, E * dStrain1D, 1e-6 ),
                           "computeUniaxialStress() does not reduce to sigma = E*eps in " +
                             std::string( __PRETTY_FUNCTION__ ) );
  throwExceptionOnFailure( checkIfEqual( tan1D, E, 1e-6 ),
                           "computeUniaxialStress() tangent does not reduce to E in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

void testGetMaximumWaveSpeedMatchesPWaveModulus()
{
  using namespace Marmot;
  const std::array< double, 3 > props = { 20000., 0.25, 2400. };
  auto                          mat   = Marmot::Materials::LinearElastic( props.data(), 3, 1 );

  const double E = props[0], nu = props[1], rho = props[2];
  const double mu       = E / ( 2. * ( 1. + nu ) );
  const double lambda   = E * nu / ( ( 1. + nu ) * ( 1. - 2. * nu ) );
  const double expected = std::sqrt( ( lambda + 2. * mu ) / rho );

  Marmot::Materials::MaterialHypoElastic::state3D state;
  const double                                    waveSpeed = mat.getMaximumWaveSpeed( state );

  throwExceptionOnFailure( checkIfEqual( waveSpeed, expected, 1e-5 ),
                           "getMaximumWaveSpeed() does not match sqrt((lambda+2*mu)/rho) in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

void testGetStateViewThrowsForMaterialWithNoStateVars()
{
  auto mat = makeIsotropicMaterial();

  bool threw = false;
  try {
    mat.getStateView( "anything", nullptr );
  }
  catch ( const std::runtime_error& ) {
    threw = true;
  }
  throwExceptionOnFailure( threw,
                           "getStateView() must throw for a material with no registered state variables in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

void testInitializeYourselfZeroesStateVars()
{
  auto                  mat = makeIsotropicMaterial();
  std::vector< double > stateVars( 3, 42.0 );
  mat.initializeYourself( stateVars.data(), static_cast< int >( stateVars.size() ) );

  throwExceptionOnFailure( std::all_of( stateVars.begin(), stateVars.end(), []( double v ) { return v == 0.0; } ),
                           "initializeYourself() must zero all state variables in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

void testSetCharacteristicElementLengthIsStored()
{
  auto mat = makeIsotropicMaterial();
  mat.setCharacteristicElementLength( 0.5 );
  throwExceptionOnFailure( mat.characteristicElementLength == 0.5,
                           "setCharacteristicElementLength() must store the given length in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

void testElasticEnergyDensityOfNonProportionalStrainPath()
{
  // The strain energy of linear elasticity depends only on the final strain, W = 1/2 eps : C : eps
  // = 1/2 ( lambda tr(eps)^2 + 2 mu eps : eps ), whatever the path. A non-proportional path in several increments
  // checks the accumulation from a non-zero stress at the start of each increment.
  using namespace Marmot;
  auto                                             mat     = makeIsotropicMaterial();
  Marmot::Materials::MaterialHypoElastic&          matBase = mat;
  const double                                     E = isotropicProps_[0], nu = isotropicProps_[1];
  const double                                     lambda = E * nu / ( ( 1. + nu ) * ( 1. - 2. * nu ) );
  const double                                     mu     = E / ( 2. * ( 1. + nu ) );
  Marmot::Materials::MaterialHypoElastic::timeInfo timeInfo{ 0., 1. };

  Marmot::Math::Vector6d legA, legB; // engineering shear strains
  legA << 1e-3, -2e-4, 3e-4, 4e-4, 0., -1e-4;
  legB << -5e-4, 6e-4, 0., -2e-4, 5e-4, 3e-4;

  Marmot::Materials::MaterialHypoElastic::state3D state;
  Marmot::Math::Matrix6d                          tangent;
  Marmot::Math::Vector6d                          strain = Marmot::Math::Vector6d::Zero();
  for ( const auto& [leg, nIncrements] : { std::pair{ legA, 4 }, std::pair{ legB, 7 } } )
    for ( int i = 0; i < nIncrements; i++ ) {
      const Marmot::Math::Vector6d dStrain = leg / nIncrements;
      matBase.computeStress( state, tangent, dStrain, timeInfo );
      strain += dStrain;
    }

  const double trace           = strain.head< 3 >().sum();
  const double strainDotStrain = strain.head< 3 >().squaredNorm() + 0.5 * strain.tail< 3 >().squaredNorm();
  const double expected        = 0.5 * ( lambda * trace * trace + 2. * mu * strainDotStrain );

  throwExceptionOnFailure( checkIfEqual( state.elasticEnergyDensity, expected, 1e-12 ),
                           "elastic energy density must be 1/2 eps : C : eps after a non-proportional strain path in " +
                             std::string( __PRETTY_FUNCTION__ ) );
  throwExceptionOnFailure( checkIfEqual( state.dissipation, 0.0, 1e-15 ),
                           "linear elasticity must not dissipate in " + std::string( __PRETTY_FUNCTION__ ) );
}

void testElasticEnergyDensityOfPlaneStressStrainPath()
{
  // In plane stress, sigma_zz = 0, so W = 1/2 ( sigma_xx eps_xx + sigma_yy eps_yy + tau_xy gamma_xy ) with the plane
  // stress law; the energy passes through the plane stress wrapper of MaterialHypoElastic.
  using namespace Marmot;
  auto                                             mat = makeIsotropicMaterial();
  const double                                     E = isotropicProps_[0], nu = isotropicProps_[1];
  Marmot::Materials::MaterialHypoElastic::timeInfo timeInfo{ 0., 1. };

  Marmot::Math::Vector3d legA, legB; // eps_xx, eps_yy, gamma_xy
  legA << 1e-3, 2e-4, -3e-4;
  legB << -4e-4, 5e-4, 6e-4;

  Marmot::Materials::MaterialHypoElastic::state2D state;
  Marmot::Math::Matrix3d                          tangent;
  Marmot::Math::Vector3d                          strain = Marmot::Math::Vector3d::Zero();
  for ( const auto& [leg, nIncrements] : { std::pair{ legA, 3 }, std::pair{ legB, 5 } } )
    for ( int i = 0; i < nIncrements; i++ ) {
      const Marmot::Math::Vector3d dStrain = leg / nIncrements;
      mat.computePlaneStress( state, tangent, dStrain, timeInfo );
      strain += dStrain;
    }

  Marmot::Math::Matrix3d C;
  C << 1., nu, 0., nu, 1., 0., 0., 0., 0.5 * ( 1. - nu );
  C *= E / ( 1. - nu * nu );
  const double expected = 0.5 * strain.dot( C * strain );

  throwExceptionOnFailure( checkIfEqual( state.elasticEnergyDensity, expected, 1e-12 ),
                           "plane stress elastic energy density must be 1/2 eps : C : eps in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// The material keeps its own copy of the properties: changing or releasing the caller's array after the construction
// changes nothing.
void testMaterialOwnsItsProperties()
{
  std::vector< double >                  props = { 20000., 0.25, 10. };
  const Marmot::Materials::LinearElastic mat( props.data(), static_cast< int >( props.size() ), 1 );
  const std::vector< double >            referenceProps = props;
  const Marmot::Materials::LinearElastic reference( referenceProps.data(),
                                                    static_cast< int >( referenceProps.size() ),
                                                    1 );
  std::fill( props.begin(), props.end(), -1e30 );

  Marmot::Math::Vector6d dStrain = Marmot::Math::Vector6d::Zero();
  dStrain( 0 )                   = 1e-3;
  dStrain( 3 )                   = 2e-4;
  const Marmot::Materials::MaterialHypoElastic::timeInfo timeInfo{ 0., 1. };

  Marmot::Materials::MaterialHypoElastic::state3D state, stateReference;
  Marmot::Math::Matrix6d                          tangent, tangentReference;
  static_cast< const Marmot::Materials::MaterialHypoElastic& >( mat ).computeStress( state,
                                                                                     tangent,
                                                                                     dStrain,
                                                                                     timeInfo );
  static_cast< const Marmot::Materials::MaterialHypoElastic& >( reference )
    .computeStress( stateReference, tangentReference, dStrain, timeInfo );

  throwExceptionOnFailure( checkIfEqual< double >( state.stress, stateReference.stress, 1e-12 ) &&
                             checkIfEqual< double >( tangent, tangentReference, 1e-12 ) &&
                             checkIfEqual( mat.getDensity( nullptr ), 10., 1e-14 ),
                           "the material reads the caller's property array after its construction in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

// Frame indifference ("Turbokreisel"): superimposed rigid rotations that grow in every increment rotate the stress and
// the tangent exactly, or, for integrations that are objective only in the limit of small increments, with errors
// that vanish at the expected rate.
void testFrameIndifference()
{
  struct Case {
    std::string           name;
    std::vector< double > properties;
    double                magnitude;    // of the deformation path
    double                totalTime;    // of the deformation path, in 20 increments
    double                stressTol;    // relative; for an objective integration
    double                tangentTol;   // relative; for an objective integration
    double                minimumOrder; // instead of the tolerances, if > 0
  };
  const std::vector< Case > cases = {   // Hughes-Winget: objective to first order
                                      { "LINEARELASTIC/HUGHES-WINGET", { 20000, 0.25 }, 0.2, 2.0, 0, 0, 0.8 } };

  for ( const auto& c : cases ) {
    std::unique_ptr< Marmot::Materials::MaterialFiniteStrain > material(
      Marmot::Registry::MaterialFiniteStrainFactory::createMaterial( c.name,
                                                                     c.properties.data(),
                                                                     static_cast< int >( c.properties.size() ),
                                                                     1 ) );
    if ( c.minimumOrder > 0 ) {
      const double order = Marmot::Testing::turbokreiselConvergenceOrder( *material, c.magnitude, 20, c.totalTime );
      throwExceptionOnFailure( order > c.minimumOrder,
                               Marmot::Utilities::MakeString()
                                 << c.name << ": the frame-indifference errors converge with order " << order << " < "
                                 << c.minimumOrder << " in " << __PRETTY_FUNCTION__ );
    }
    else
      throwExceptionOnFailure( Marmot::Testing::spinTurbokreisel( *material,
                                                                  Marmot::Testing::turbokreiselDeformationPath(
                                                                    c.magnitude ),
                                                                  c.totalTime / 20,
                                                                  c.stressTol,
                                                                  c.tangentTol ),
                               c.name + " is not frame-indifferent in " + std::string( __PRETTY_FUNCTION__ ) );
  }
}

int main()
{

  auto tests = std::vector< std::function< void() > >{
    testMaterialResponse,                         // test for normal strain
    testShearMaterialResponse,                    // test for shear strain
    testTransverseIsotropicMaterialResponse,      // test for transverse isotropic normal strain
    testTransverseIsotropicShearMaterialResponse, // test for transverse isotropic shear strain
    testOrthotropicMaterialResponse,              // test for orthotropic normal strain
    testOrthotropicShearMaterialResponse,         // test for orthotropic shear strain
    testOrthotropicMaterialResponseRotation,      // test for orthotropic normal strain with rotation
    testGetDensityIsotropic,                      // test for density retrieval for isotropic case
    testGetDensityTransverselyIsotropic,          // test for density retrieval for transversely isotropic case
    testGetDensityOrthotropic,                    // test for density retrieval for orthotropic case
    testComputeStressExplicitMatchesComputeStress,
    testComputePlaneStressMatchesClassicalPlaneStressLaw,
    testComputeUniaxialStressMatchesE,
    testGetMaximumWaveSpeedMatchesPWaveModulus,
    testGetStateViewThrowsForMaterialWithNoStateVars,
    testInitializeYourselfZeroesStateVars,
    testSetCharacteristicElementLengthIsStored,
    testElasticEnergyDensityOfNonProportionalStrainPath,
    testElasticEnergyDensityOfPlaneStressStrainPath,
    testMaterialOwnsItsProperties,
    testFrameIndifference,
  };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
