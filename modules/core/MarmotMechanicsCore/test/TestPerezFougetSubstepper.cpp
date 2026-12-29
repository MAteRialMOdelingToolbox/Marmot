#include "Marmot/MarmotElasticity.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/PerezFougetSubstepperMarkII.h"
#include "Marmot/PerezFougetSubstepperTime.h"
#include "SubstepperTestUtilities.h"
#include <functional>
#include <string>
#include <vector>

using namespace Marmot;
using namespace Marmot::Testing;
using namespace Marmot::ContinuumMechanics::Algorithms;

namespace {

  void testMarkIIFailsBelowTheMinimumStepSize()
  {
    const Math::Matrix6d       Cel = ContinuumMechanics::Elasticity::Isotropic::stiffnessTensor( 30000.0, 0.2 );
    PerezFougetSubstepper< 7 > substepper( initialStepSize,
                                           minimumStepSize,
                                           scaleUpFactor,
                                           scaleDownFactor,
                                           nPassesToIncrease,
                                           Cel );
    checkThatReducingBelowTheMinimumStepSizeFails(
      substepper, [&] { return substepper.decreaseSubstepSize(); }, "PerezFougetSubstepper (Mark II)" );
  }

  void testTimeFailsBelowTheMinimumStepSize()
  {
    PerezFougetSubstepperTime< 7 > substepper( initialStepSize,
                                               minimumStepSize,
                                               scaleUpFactor,
                                               scaleDownFactor,
                                               nPassesToIncrease );
    checkThatReducingBelowTheMinimumStepSizeFails(
      substepper, [&] { return substepper.decreaseSubstepSize(); }, "PerezFougetSubstepperTime" );
  }

  /* The first subincrement (the whole increment) and the third one (the second half) are rejected, so that the
   * increment is split into subincrements of 0.5, 0.25, 0.25. Each is finished elastically or with an identity Jacobian
   * (a return mapping that did nothing), so they must give the elastic stiffness: a rejected subincrement leaves no
   * trace, neither in the progress nor in the tangent, and the accepted sizes add up to one.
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

    std::vector< double > acceptedSizes;
    for ( int attempt = 1; !substepper.isFinished(); attempt++ ) {
      const double size = substepper.getNextSubstep();
      if ( attempt == 1 || attempt == 3 ) {
        throwExceptionOnFailure( substepper.decreaseSubstepSize(),
                                 "a decrease to half of " + std::to_string( size ) + " must be admissible" );
        continue;
      }
      if ( acceptedSizes.size() % 2 == 0 )
        substepper.finishElasticSubstep();
      else
        substepper.finishSubstep( PerezFougetSubstepper< 7 >::TangentSizedMatrix::Identity() );
      acceptedSizes.push_back( size );
    }

    throwExceptionOnFailure( acceptedSizes == std::vector< double >{ 0.5, 0.25, 0.25 },
                             "the accepted subincrements are not 0.5, 0.25, 0.25" );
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
