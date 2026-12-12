// An ILINE2 layer is a plane strain layer: its out-of-plane stress sigma_33 must survive from one increment to the
// next. A proportional normal opening of a von Mises layer, for which the radial return is exact, must give the same
// nodal forces in one increment and in ten.
#include "Marmot/MarmotElement.h"
#include "Marmot/MarmotElementFactory.h"
#include "Marmot/MarmotElementProperty.h"
#include "Marmot/MarmotTesting.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <memory>
#include <string>
#include <vector>

using namespace Marmot::Discretizations;
using namespace Marmot::Testing;

namespace {

  /**
   * @brief Open an ILINE2 von Mises layer normally to the strain 4e-3, in a number of equal increments.
   * @param[in] nIncrements number of increments
   * @return the normal force on the face +
   */
  double normalForceAfterOpening( int nIncrements )
  {
    std::unique_ptr< Elements::Element > element( Marmot::Registry::ElementFactory::createElement( "ILINE2", 1 ) );

    // E, nu, h, yield stress, linear hardening modulus, deltaYieldStress, delta (no exponential hardening), density
    const std::vector< double > properties  = { 210000., 0.3, 0.1, 120., 2100., 0., 0., 0. };
    const std::vector< double > coordinates = { 0., 0., 1., 0., 0., 0., 1., 0. }; // face -: nodes 0, 1; face +: 2, 3
    element->assignProperty(
      MaterialSection( "VONMISES", properties.data(), static_cast< int >( properties.size() ) ) );
    element->assignNodeCoordinates( coordinates.data() );
    std::vector< double > stateVars( element->getNumberOfRequiredStateVars(), 0.0 );
    element->assignStateVars( stateVars.data(), static_cast< int >( stateVars.size() ) );
    element->initializeYourself();
    element->setInitialConditions( Elements::Element::MarmotMaterialInitialization, nullptr );

    const double          opening = 4e-4; // the strain 4e-3 of the layer of thickness 0.1
    std::vector< double > U( 8, 0. ), P( 8 ), K( 64 );
    for ( int increment = 0; increment < nIncrements; ++increment ) {
      const std::vector< double > dU = { 0., 0., 0., 0., 0., opening / nIncrements, 0., opening / nIncrements };
      std::fill( P.begin(), P.end(), 0. );
      std::fill( K.begin(), K.end(), 0. );
      element->computeKernels( U.data(), dU.data(), P.data(), K.data(), increment, 1.0 );
      for ( int i = 0; i < 8; ++i )
        U[i] += dU[i];
    }
    return P[5] + P[7];
  }

  void testPlasticOpeningDoesNotDependOnTheNumberOfIncrements()
  {
    const double oneIncrement  = normalForceAfterOpening( 1 );
    const double tenIncrements = normalForceAfterOpening( 10 );
    throwExceptionOnFailure( std::abs( tenIncrements - oneIncrement ) < 1e-6 * std::abs( oneIncrement ),
                             "ILINE2 loses sigma_33 between increments: the normal force is " +
                               std::to_string( oneIncrement ) + " after one increment and " +
                               std::to_string( tenIncrements ) + " after ten." );
  }

} // namespace

int main()
{
  auto tests = std::vector< std::function< void() > >{ testPlasticOpeningDoesNotDependOnTheNumberOfIncrements };
  executeTestsAndCollectExceptions( tests );
  return 0;
}
