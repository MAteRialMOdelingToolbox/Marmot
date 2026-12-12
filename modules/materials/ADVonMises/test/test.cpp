#include "Marmot/ADVonMises.h"
#include "Marmot/MarmotElasticity.h"
#include "Marmot/MarmotJournal.h"
#include "Marmot/MarmotMaterialPointSolverHypoElastic.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/MarmotTypedefs.h"

using namespace Marmot::Testing;
using namespace Marmot::Materials;

void testADVonMisesCoordinateInvariance()
{
  // material properties
  std::vector< double > materialProperties = { 210000., 0.3, 200., 2100., 20., 20 };
  auto                  solveropts         = Marmot::Materials::MaterialPointSolverHypoElastic::SolverOptions();
  std::string           matName            = "ADVONMISES";
  auto                  solver             = Marmot::Materials::MaterialPointSolverHypoElastic( matName,
                                                                   &materialProperties[0],
                                                                   static_cast< int >( materialProperties.size() ),
                                                                   solveropts );

  Marmot::Materials::MaterialPointSolverHypoElastic::Step step;

  step.isStrainComponentControlled = { true, true, true, true, true, true };
  step.isStressComponentControlled = { false, false, false, false, false, false };
  step.stressIncrementTarget       = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
  step.strainIncrementTarget       = { 0.01, 0., 0., 0., 0.03, 0.0 };

  step.dTStart = 1.0;

  solver.addStep( step );

  // check coordinate invariance
  throwExceptionOnFailure( spinTurbokreisel( solver, 1e-10, 1e-8 ), "Turbokreisel failed!" );
}

void testADVonMises()
{
  // material properties
  std::vector< double > materialProperties = { 210000., 0.3, 200., 2100., 20., 20 };
  auto                  solveropts         = Marmot::Materials::MaterialPointSolverHypoElastic::SolverOptions();
  std::string           matName            = "ADVONMISES";

  // create material point solver instance
  auto solver = Marmot::Materials::MaterialPointSolverHypoElastic( matName,
                                                                   &materialProperties[0],
                                                                   static_cast< int >( materialProperties.size() ),
                                                                   solveropts );

  // define a step
  Marmot::Materials::MaterialPointSolverHypoElastic::Step step;

  // define step parameters
  step.isStrainComponentControlled = { true, true, true, true, true, true };
  step.isStressComponentControlled = { false, false, false, false, false, false };
  step.stressIncrementTarget       = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
  step.strainIncrementTarget       = { 0.00839244, 0.00089344, -0.00703916, 0.00013635, 0.00160548, 0.00572825 };
  step.dTStart                     = 1.0;

  // add step to solver
  solver.addStep( step );

  solver.solve();

  // read history
  auto history = solver.getHistory();
  // reference solution
  const Marmot::Math::Vector6d stressTarget =
    { 511.262747695, 395.408929527, 272.856322779, 1.0532516407, 12.4017194288, 44.2485420671 };

  // compare solutions
  throwExceptionOnFailure( checkIfEqual< double >( history.back().stress, stressTarget, 1e-9 ),
                           "comparison with reference solution failed" );
}

// energies against the closed forms psi = 1/2 sigma : Cel^-1 : sigma and D = sum sigma^{n+1} : dEpsP, over loading and
// elastic unloading; returns the final state
Marmot::Materials::MaterialHypoElastic::state3D checkADVonMisesEnergies(
  const std::vector< double >& materialProperties,
  double&                      kappa )
{
  using namespace Marmot;
  using namespace Marmot::Math;
  using namespace Marmot::Utilities;

  const ADVonMises           material( materialProperties.data(), static_cast< int >( materialProperties.size() ), 0 );
  const MaterialHypoElastic& base = material;
  const Matrix6d CelInv           = ContinuumMechanics::Elasticity::Isotropic::complianceTensor( materialProperties[0],
                                                                                       materialProperties[1] );
  const Vector6d direction        = ( Vector6d() << 1., -0.3, -0.2, 0.1, 0.4, -0.2 ).finished();
  const MaterialHypoElastic::timeInfo tInfo{ 0.0, 1.0 };

  MaterialHypoElastic::state3D state;
  kappa                       = 0.;
  state.stateVars             = &kappa;
  double dissipationReference = 0.;
  for ( int i = 0; i < 60; i++ ) {
    const Vector6d dStrain   = ( i < 50 ? 1e-4 : -2e-5 ) * direction;
    const Vector6d stressOld = state.stress;
    Matrix6d       tangent;
    base.computeStress( state, tangent, dStrain, tInfo );

    // plastic work sigma_{n+1} : dEpsP, with the plastic strain increment from the elastic law
    dissipationReference += state.stress.dot( dStrain - CelInv * ( state.stress - stressOld ) );

    throwExceptionOnFailure( checkIfEqual( state.elasticEnergyDensity,
                                           0.5 * state.stress.dot( CelInv * state.stress ),
                                           1e-10 ),
                             MakeString() << "elastic energy density wrong in increment " << i );
    throwExceptionOnFailure( checkIfEqual( state.dissipation, dissipationReference, 1e-9 ),
                             MakeString() << "dissipation wrong in increment " << i );
  }
  throwExceptionOnFailure( kappa > 0. && state.dissipation > 0., "insufficient plastic flow in the energy test" );
  return state;
}

void testADVonMisesEnergies()
{
  double kappa = 0.;
  // hardening
  checkADVonMisesEnergies( { 210000., 0.3, 200., 2100., 20., 20. }, kappa );
  // exponential softening fy = 200 - 150 (1 - exp(-500 kappa))
  checkADVonMisesEnergies( { 210000., 0.3, 200., 0., -150., 500. }, kappa );
}

// for a softening law, the yield stress is floored at zero: beyond zero strength, the material flows without deviatoric
// stress, and a purely volumetric increment from zero deviatoric stress is elastic
void testADVonMisesZeroStrength()
{
  using namespace Marmot;
  using namespace Marmot::Math;

  // linear softening fy = 200 - 70000 kappa, beyond zero strength at kappa = 200 / 70000
  const std::vector< double > props = { 210000., 0.3, 200., -70000., 0., 1. };
  double                      kappa = 0.;
  const auto                  state = checkADVonMisesEnergies( props, kappa );
  throwExceptionOnFailure( kappa > 200. / 70000., "zero strength not reached" );
  throwExceptionOnFailure( ( ContinuumMechanics::Voigt::IDev * state.stress ).norm() < 1e-9 * 200.,
                           "deviatoric stress beyond zero strength" );

  const ADVonMises             material( props.data(), static_cast< int >( props.size() ), 0 );
  const MaterialHypoElastic&   base = material;
  MaterialHypoElastic::state3D volumetricState;
  double                       kappaBeyondZeroStrength = 1.;
  Matrix6d                     tangent;
  volumetricState.stateVars = &kappaBeyondZeroStrength;
  base.computeStress( volumetricState, tangent, ( Vector6d() << 1e-4, 1e-4, 1e-4, 0., 0., 0. ).finished(), { 0., 1. } );
  throwExceptionOnFailure( volumetricState.stress.allFinite() && tangent.allFinite() && kappaBeyondZeroStrength == 1.,
                           "volumetric increment at zero strength is not elastic" );
}

int main()
{
  std::vector< std::function< void() > > tests = { testADVonMisesCoordinateInvariance,
                                                   testADVonMises,
                                                   testADVonMisesEnergies,
                                                   testADVonMisesZeroStrength };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
