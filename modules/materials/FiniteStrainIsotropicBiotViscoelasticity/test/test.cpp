#include "Marmot/FiniteStrainIsotropicBiotViscoelasticity.h"
#include "Marmot/MarmotTesting.h"
#include <algorithm>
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

// The material keeps its own copy of the properties: changing the caller's array after the construction changes
// nothing.
void testMaterialOwnsItsProperties()
{
  std::vector< double >                          props = { 3000., 1500., 1, 0.3, 10., 2400. };
  const FiniteStrainIsotropicBiotViscoelasticity mat( props.data(), static_cast< int >( props.size() ), 1 );
  std::fill( props.begin(), props.end(), -1e30 );
  throwExceptionOnFailure( checkIfEqual( mat.getDensity( nullptr ), 2400., 1e-14 ),
                           "the material reads the caller's property array after its construction in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

int main()
{
  auto tests = std::vector< std::function< void() > >{
    testDensityFollowsMaxwellPairs, // I-1: optional density after the Maxwell pairs
    testMaterialOwnsItsProperties,  // I-2: the material owns a copy of its properties
  };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
