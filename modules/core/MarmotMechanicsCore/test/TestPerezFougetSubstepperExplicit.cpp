#include "Marmot/MarmotElasticity.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/PerezFougetSubstepperExplicitMarkII.h"
#include <functional>
#include <string>
#include <vector>

using namespace Marmot;
using namespace Marmot::Testing;
using namespace Marmot::ContinuumMechanics::Algorithms;

namespace {

  /* A failed subincrement is retried at half the size: 1, 0.5, 0.25, 0.125 are admissible, 0.0625 falls below the
   * minimum step size of 0.1, and decreaseSubstepSize() must say so -- it is the only way the caller learns that the
   * subincrementation has failed. (The explicit Mark II substepper shares its class name with the implicit one, so it
   * is tested in a translation unit of its own.)
   */
  void testExplicitMarkIIFailsBelowTheMinimumStepSize()
  {
    const Math::Matrix6d       Cel = ContinuumMechanics::Elasticity::Isotropic::stiffnessTensor( 30000.0, 0.2 );
    PerezFougetSubstepper< 7 > substepper( 1.0, 0.1, 2.0, 0.5, 2, Cel );

    for ( double expectedSize : { 1.0, 0.5, 0.25, 0.125 } ) {
      throwExceptionOnFailure( checkIfEqual( substepper.getNextSubstep(), expectedSize ),
                               "unexpected subincrement size" );
      const bool canContinue = substepper.decreaseSubstepSize();
      throwExceptionOnFailure( canContinue == ( expectedSize * 0.5 >= 0.1 ),
                               "decreaseSubstepSize() after a subincrement of " + std::to_string( expectedSize ) +
                                 " returned " + std::to_string( canContinue ) );
    }
  }

} // namespace

int main()
{
  auto tests = std::vector< std::function< void() > >{
    testExplicitMarkIIFailsBelowTheMinimumStepSize,
  };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
