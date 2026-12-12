#include "Marmot/MarmotElasticity.h"
#include "Marmot/MarmotLowerDimensionalStress.h"
#include "Marmot/MarmotTesting.h"

/*
 * ASSIGNEE: Johannes Thiel
 * * TODO: Test LowerDimensionalStress implementation for multiple cases and edge cases
 */

using namespace Eigen;
using namespace Marmot::ContinuumMechanics::Elasticity::Isotropic;
using namespace Marmot::ContinuumMechanics::PlaneStrain;
using namespace Marmot::Testing;

Marmot::Math::Matrix6d create_C_Matrix()
{
  // Definition of C (isotropic material)
  double                 E  = 1000;
  double                 nu = 0.25;
  Marmot::Math::Matrix6d C  = stiffnessTensor( E, nu );
  return C;
}

void test_getPlaneStrainTangent()
{
  Marmot::Math::Matrix6d C = create_C_Matrix();

  // Compute the result using the getPlaneStrainTangent function
  Marmot::Math::Matrix3d computedResult = getPlaneStrainTangent( C );

  // Expected results
  Marmot::Math::Matrix3d expectedResult;
  // clang-format off
  expectedResult <<
        1200, 400,  0,
        400,  1200, 0,
        0,    0,    400;
  // clang-format on

  throwExceptionOnFailure( checkIfEqual< double >( computedResult, expectedResult ),
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << " failed" );
}

int main()
{

  auto tests = std::vector< std::function< void() > >{ test_getPlaneStrainTangent };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
