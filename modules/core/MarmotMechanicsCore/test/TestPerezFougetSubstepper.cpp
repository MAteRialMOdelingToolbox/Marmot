#include "Marmot/MarmotElasticity.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/PerezFougetSubstepperMarkII.h"
#include "Marmot/PerezFougetSubstepperTime.h"
#include <functional>
#include <string>
#include <vector>

using namespace Marmot;
using namespace Marmot::Testing;
using namespace Marmot::ContinuumMechanics::Algorithms;

namespace {

  constexpr double initialStepSize   = 1.0;
  constexpr double minimumStepSize   = 0.1;
  constexpr double scaleUpFactor     = 2.0;
  constexpr double scaleDownFactor   = 0.5;
  constexpr int    nPassesToIncrease = 2;

  /* A failed subincrement is retried at half the size: 1, 0.5, 0.25, 0.125 are admissible, 0.0625 falls below the
   * minimum step size of 0.1, and decreaseSubstepSize() must say so -- it is the only way the caller learns that the
   * subincrementation has failed.
   */
  template < typename Substepper >
  void checkThatDecreasingBelowTheMinimumStepSizeFails( Substepper& substepper, const std::string& name )
  {
    for ( double expectedSize : { 1.0, 0.5, 0.25, 0.125 } ) {
      throwExceptionOnFailure( checkIfEqual( substepper.getNextSubstep(), expectedSize ),
                               name + ": unexpected subincrement size" );
      const bool canContinue = substepper.decreaseSubstepSize();
      throwExceptionOnFailure( canContinue == ( expectedSize * scaleDownFactor >= minimumStepSize ),
                               name + ": decreaseSubstepSize() after a subincrement of " +
                                 std::to_string( expectedSize ) + " returned " + std::to_string( canContinue ) );
    }
  }

  void testMarkIIFailsBelowTheMinimumStepSize()
  {
    const Math::Matrix6d       Cel = ContinuumMechanics::Elasticity::Isotropic::stiffnessTensor( 30000.0, 0.2 );
    PerezFougetSubstepper< 7 > substepper( initialStepSize,
                                           minimumStepSize,
                                           scaleUpFactor,
                                           scaleDownFactor,
                                           nPassesToIncrease,
                                           Cel );
    checkThatDecreasingBelowTheMinimumStepSizeFails( substepper, "PerezFougetSubstepper (Mark II)" );
  }

  void testTimeFailsBelowTheMinimumStepSize()
  {
    PerezFougetSubstepperTime< 7 > substepper( initialStepSize,
                                               minimumStepSize,
                                               scaleUpFactor,
                                               scaleDownFactor,
                                               nPassesToIncrease );
    checkThatDecreasingBelowTheMinimumStepSizeFails( substepper, "PerezFougetSubstepperTime" );
  }

  /* An increment split into subincrements of 0.5, 0.25, 0.25 after one failure, each finished elastically or with
   * an identity Jacobian (a return mapping that did nothing), must give the elastic stiffness: the subincrement sizes
   * add up to one.
   */
  void testMarkIIAssemblesTheElasticStiffnessOverSubincrements()
  {
    const Math::Matrix6d       Cel = ContinuumMechanics::Elasticity::Isotropic::stiffnessTensor( 30000.0, 0.2 );
    PerezFougetSubstepper< 7 > substepper( initialStepSize,
                                           minimumStepSize,
                                           scaleUpFactor,
                                           scaleDownFactor,
                                           nPassesToIncrease,
                                           Cel );

    substepper.getNextSubstep();
    throwExceptionOnFailure( substepper.decreaseSubstepSize(), "a decrease to 0.5 must be admissible" );

    int nSubsteps = 0;
    while ( !substepper.isFinished() ) {
      substepper.getNextSubstep();
      if ( nSubsteps++ % 2 == 0 )
        substepper.finishElasticSubstep();
      else
        substepper.finishSubstep( PerezFougetSubstepper< 7 >::TangentSizedMatrix::Identity() );
    }

    throwExceptionOnFailure( checkIfEqual( Eigen::MatrixXd( substepper.consistentStiffness() ),
                                           Eigen::MatrixXd( Cel ),
                                           1e-10 ),
                             "the subincrements of an elastic increment do not give the elastic stiffness" );
  }

} // namespace

int main()
{
  auto tests = std::vector< std::function< void() > >{
    testMarkIIFailsBelowTheMinimumStepSize,
    testTimeFailsBelowTheMinimumStepSize,
    testMarkIIAssemblesTheElasticStiffnessOverSubincrements,
  };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
