#include "Marmot/FiniteStrainIsotropicBiotViscoelasticity.h"
#include "Marmot/MarmotTesting.h"
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

using namespace Marmot::Testing;
using namespace Marmot::Materials;

// Layout: [K, G, nMaxwell, (gamma1, tau1, ...), (rho)]

// The density is the optional property following the Maxwell pairs; without it, getDensity() throws rather than
// return a Maxwell parameter.
void testDensityFollowsMaxwellPairs()
{
  const std::vector< double >                    withDensity = { 3000., 1500., 1, 0.3, 10., 2400. };
  const FiniteStrainIsotropicBiotViscoelasticity mat( withDensity.data(), static_cast< int >( withDensity.size() ), 1 );
  throwExceptionOnFailure( checkIfEqual( mat.getDensity( nullptr ), 2400., 1e-14 ),
                           "density is not the property following the Maxwell pairs in " +
                             std::string( __PRETTY_FUNCTION__ ) );

  for ( const auto& withoutDensity :
        std::vector< std::vector< double > >{ { 3000., 1500., 1, 0.3, 10. }, { 3000., 1500., 0 } } ) {
    const FiniteStrainIsotropicBiotViscoelasticity matWithoutDensity( withoutDensity.data(),
                                                                      static_cast< int >( withoutDensity.size() ),
                                                                      1 );
    bool                                           threw = false;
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

int main()
{
  auto tests = std::vector< std::function< void() > >{
    testDensityFollowsMaxwellPairs, // I-1: optional density after the Maxwell pairs
  };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
