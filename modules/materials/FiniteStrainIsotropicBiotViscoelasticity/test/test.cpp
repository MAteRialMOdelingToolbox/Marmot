#include "Marmot/FiniteStrainIsotropicBiotViscoelasticity.h"
#include "Marmot/MarmotFastorTensorBasics.h"
#include "Marmot/MarmotNumericalDifferentiationForFastor.h"
#include "Marmot/MarmotTesting.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

using namespace Marmot::Testing;
using namespace Marmot::Materials;
using namespace Marmot::Math::Tensors::FastorTensors;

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

// The algorithmic tangent agrees with central differences of the stress for distinct principal stretches. Where they
// coincide (F = I, uniaxial stretch), the eigenvectors of C are not differentiable and the tangent is not yet exact.
static void checkTangentAgainstCentralDifferences( const MaterialFiniteStrain& material, const std::string& caller )
{
  const int nStateVars = material.getNumberOfRequiredStateVars();

  const auto respond = [&]( const Tensor33d& F, Tensor3333d& dTau_dF ) {
    std::vector< double >                           stateVars( nStateVars, 0.0 );
    MaterialFiniteStrain::ConstitutiveResponse< 3 > response{ Tensor33d( 0.0 ), 0.0, 0.0, stateVars.data() };
    MaterialFiniteStrain::AlgorithmicModuli< 3 >    tangents{ Tensor3333d( 0.0 ) };
    material.computeStress( response, tangents, { F }, { 0.0, 0.1 } );
    dTau_dF = tangents.dTau_dF;
    return response.tau;
  };
  const std::function< Tensor33d( const Tensor33d& ) > tau = [&]( const Tensor33d& F ) {
    Tensor3333d unused;
    return respond( F, unused );
  };

  const auto rotated = []( double a, double b, double c ) {
    Tensor33d R1, R2;
    R1.eye();
    R2.eye();
    R1( 0, 0 )        = std::cos( 0.4 );
    R1( 0, 1 )        = -std::sin( 0.4 );
    R1( 1, 0 )        = std::sin( 0.4 );
    R1( 1, 1 )        = std::cos( 0.4 );
    R2( 1, 1 )        = std::cos( 0.7 );
    R2( 1, 2 )        = -std::sin( 0.7 );
    R2( 2, 1 )        = std::sin( 0.7 );
    R2( 2, 2 )        = std::cos( 0.7 );
    const Tensor33d R = R1 % R2;
    Tensor33d       D( 0.0 );
    D( 0, 0 ) = a;
    D( 1, 1 ) = b;
    D( 2, 2 ) = c;
    return Tensor33d( R % D % Fastor::transpose( R ) );
  };
  Tensor33d shear, triaxial( 0.0 );
  shear.eye();
  shear( 0, 1 )    = 0.2;
  triaxial( 0, 0 ) = 1.1;
  triaxial( 1, 1 ) = 0.97;
  triaxial( 2, 2 ) = 0.92;

  for ( const Tensor33d& F : { shear, triaxial, rotated( 1.15, 1.05, 0.9 ) } ) {
    Tensor3333d dTau_dF;
    respond( F, dTau_dF );
    const Tensor3333d numerical = Marmot::Math::Differentiation::Numerical::TensorToTensor::centralDifference( tau, F );
    const Tensor3333d error     = dTau_dF - numerical;
    throwExceptionOnFailure( Fastor::norm( error ) < 1e-6 * Fastor::norm( numerical ),
                             Marmot::Utilities::MakeString()
                               << caller << ": the tangent differs from central differences by "
                               << Fastor::norm( error ) / Fastor::norm( numerical ) );
  }
}

void testAlgorithmicTangent()
{
  const std::vector< double >                    props = { 3000., 1500., 1, 0.3, 10., 2400. };
  const FiniteStrainIsotropicBiotViscoelasticity mat( props.data(), static_cast< int >( props.size() ), 1 );
  checkTangentAgainstCentralDifferences( mat, __PRETTY_FUNCTION__ );
}

int main()
{
  auto tests = std::vector< std::function< void() > >{
    testDensityFollowsMaxwellPairs, // I-1: optional density after the Maxwell pairs
    testMaterialOwnsItsProperties,  // I-2: the material owns a copy of its properties
    testAlgorithmicTangent,         // I-3: tangent = central differences, distinct stretches
  };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
