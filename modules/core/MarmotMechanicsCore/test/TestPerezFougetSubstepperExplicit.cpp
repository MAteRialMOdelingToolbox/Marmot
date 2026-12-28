#include "Marmot/MarmotElasticity.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/PerezFougetSubstepperExplicitMarkII.h"
#include "SubstepperTestUtilities.h"
#include <functional>
#include <vector>

using namespace Marmot;
using namespace Marmot::Testing;
using namespace Marmot::ContinuumMechanics::Algorithms;

namespace {

  // The explicit Mark II substepper shares its class name with the implicit one, so it is tested in a translation unit
  // of its own.
  void testExplicitMarkIIFailsBelowTheMinimumStepSize()
  {
    const Math::Matrix6d       Cel = ContinuumMechanics::Elasticity::Isotropic::stiffnessTensor( 30000.0, 0.2 );
    PerezFougetSubstepper< 7 > substepper( initialStepSize,
                                           minimumStepSize,
                                           scaleUpFactor,
                                           scaleDownFactor,
                                           nPassesToIncrease,
                                           Cel );
    checkThatReducingBelowTheMinimumStepSizeFails(
      substepper, [&] { return substepper.decreaseSubstepSize(); }, "PerezFougetSubstepper (explicit Mark II)" );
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
