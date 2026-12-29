#include "Marmot/FiniteStrainIsotropicBiotViscoelasticity.h"
#include "Marmot/MarmotMaterialFiniteStrainFactory.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/MarmotTestingFiniteStrain.h"
#include <algorithm>
#include <functional>
#include <memory>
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
  const std::vector< Case > cases = {
    { "FINITESTRAINISOTROPICBIOTVISCOELASTICITY", { 3000., 1500., 1, 0.3, 10. }, 0.4, 20.0, 1e-12, 1e-12, 0 } };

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
    testDensityFollowsMaxwellPairs, // I-1: optional density after the Maxwell pairs
    testMaterialOwnsItsProperties,  // I-2: the material owns a copy of its properties
    testFrameIndifference,
  };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
