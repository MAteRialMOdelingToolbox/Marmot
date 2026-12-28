#include "Marmot/AdaptiveSubstepper.h"
#include "Marmot/AdaptiveSubstepperExplicit.h"
#include "Marmot/MarmotElasticity.h"
#include "Marmot/MarmotTesting.h"
#include "SubstepperTestUtilities.h"
#include <functional>
#include <string>
#include <vector>

using namespace Marmot;
using namespace Marmot::Testing;
using namespace Marmot::ContinuumMechanics::Algorithms;

namespace {

  constexpr double maxScaleUpFactor          = 10.0;
  constexpr double integrationErrorTolerance = 1e-3;

  using Implicit = AdaptiveSubstepper< 7, 1 >;
  using Explicit = AdaptiveSubstepperExplicit< 7, 1 >;

  template < typename Substepper >
  Substepper makeSubstepper( double initialSize, double minimumSize )
  {
    static const Math::Matrix6d Cel = ContinuumMechanics::Elasticity::Isotropic::stiffnessTensor( 30000.0, 0.2 );

    Substepper substepper( initialSize,
                           minimumSize,
                           maxScaleUpFactor,
                           scaleDownFactor,
                           integrationErrorTolerance,
                           nPassesToIncrease,
                           Cel );
    substepper.setConvergedProgress( Math::Vector6d::Zero(), typename Substepper::IntegrationStateVector( 0.0 ) );
    return substepper;
  }

  /// finish a subincrement with the given stress and an identity Jacobian
  bool finish( Implicit& substepper, const Math::Vector6d& stress )
  {
    return substepper.finishSubstep( stress,
                                     Implicit::TangentSizedMatrix::Identity(),
                                     Implicit::IntegrationStateVector( 0.0 ) );
  }

  /// finish a subincrement with the given stress and identity Jacobians
  bool finish( Explicit& substepper, const Math::Vector6d& stress )
  {
    return substepper.finishSubstep( stress,
                                     Explicit::TangentSizedMatrix::Identity(),
                                     Explicit::TangentSizedMatrix::Identity(),
                                     Explicit::IntegrationStateVector( 0.0 ) );
  }

  template < typename Substepper >
  void testDiscardFailsBelowTheMinimumStepSize()
  {
    auto substepper = makeSubstepper< Substepper >( initialStepSize, minimumStepSize );
    checkThatReducingBelowTheMinimumStepSizeFails(
      substepper, [&] { return substepper.discardSubstep(); }, std::string( __PRETTY_FUNCTION__ ) );
  }

  template < typename Substepper >
  void testRepeatFailsBelowTheMinimumStepSize()
  {
    auto substepper = makeSubstepper< Substepper >( initialStepSize, minimumStepSize );
    checkThatReducingBelowTheMinimumStepSizeFails(
      substepper, [&] { return substepper.repeatSubstep( scaleDownFactor ); }, std::string( __PRETTY_FUNCTION__ ) );
  }

  /* The full step and the two half steps differ by much more than the tolerance, so the subincrement is repeated with a
   * smaller size. The error estimate asks for a tenth of the size, which is below the minimum: the substepper continues
   * with the minimum size, and this is not a failure. The sizes are chosen such that 0.05 / 0.38 * 0.38 is smaller than
   * 0.05 by rounding.
   */
  template < typename Substepper >
  void testLargeIntegrationErrorContinuesWithTheMinimumStepSize()
  {
    const double minimumSize = 0.05;
    auto         substepper  = makeSubstepper< Substepper >( 0.38, minimumSize );

    const Math::Vector6d stressFullStep  = Math::Vector6d::Zero();
    const Math::Vector6d stressHalfSteps = Math::Vector6d::Ones();
    for ( const auto& stress : { stressFullStep, stressHalfSteps, stressHalfSteps } ) {
      substepper.getNextSubstep();
      throwExceptionOnFailure( finish( substepper, stress ),
                               std::string( __PRETTY_FUNCTION__ ) + ": the substepper reports a failure" );
    }

    throwExceptionOnFailure( substepper.getNextSubstep() == minimumSize,
                             std::string( __PRETTY_FUNCTION__ ) + ": the next size is not the minimum size" );
  }

} // namespace

int main()
{
  auto tests = std::vector< std::function< void() > >{
    testDiscardFailsBelowTheMinimumStepSize< Implicit >,
    testDiscardFailsBelowTheMinimumStepSize< Explicit >,
    testRepeatFailsBelowTheMinimumStepSize< Implicit >,
    testRepeatFailsBelowTheMinimumStepSize< Explicit >,
    testLargeIntegrationErrorContinuesWithTheMinimumStepSize< Implicit >,
    testLargeIntegrationErrorContinuesWithTheMinimumStepSize< Explicit >,
  };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
