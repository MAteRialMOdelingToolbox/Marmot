#include "Marmot/MarmotFastorTensorBasics.h"
#include "Marmot/MarmotMaterialFiniteStrain.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/MarmotTestingFiniteStrain.h"
#include <cmath>
#include <functional>
#include <string>
#include <vector>

using namespace Marmot::Testing;
using namespace Marmot::Math::Tensors::FastorTensors;

namespace {

  // Test-only material: tau = mu (b - I) + lambda ln(J) I, frame-indifferent, or, with nonObjective, the
  // linearized tau = mu (F + F^T - 2 I) + lambda tr(F - I) I, which is not.
  class ToyMaterial : public Marmot::Materials::MaterialFiniteStrain {
  public:
    ToyMaterial( const double* matProperties_, int nMaterialProperties_, bool nonObjective_ )
      : Marmot::Materials::MaterialFiniteStrain( matProperties_, nMaterialProperties_, 1 ),
        nonObjective( nonObjective_ )
    {
      stateLayout.finalize();
    }

    void computeStress( ConstitutiveResponse< 3 >& response,
                        AlgorithmicModuli< 3 >&    tangents,
                        const Deformation< 3 >&    deformation,
                        const TimeIncrement& ) const override
    {
      const double     mu = materialProperties[0], lambda = materialProperties[1];
      const Tensor33d& F = deformation.F;
      const auto       d = []( int i, int j ) { return i == j ? 1.0 : 0.0; };

      if ( nonObjective ) {
        const double trH = F( 0, 0 ) + F( 1, 1 ) + F( 2, 2 ) - 3.0;
        for ( int i = 0; i < 3; ++i )
          for ( int j = 0; j < 3; ++j ) {
            response.tau( i, j ) = mu * ( F( i, j ) + F( j, i ) - 2.0 * d( i, j ) ) + lambda * trH * d( i, j );
            for ( int k = 0; k < 3; ++k )
              for ( int l = 0; l < 3; ++l )
                tangents.dTau_dF( i, j, k, l ) = mu * ( d( i, k ) * d( j, l ) + d( j, k ) * d( i, l ) ) +
                                                 lambda * d( i, j ) * d( k, l );
          }
        return;
      }

      const Tensor33d b     = F % Fastor::transpose( F );
      const Tensor33d FinvT = Fastor::transpose( Fastor::inverse( F ) );
      const double    lnJ   = std::log( Fastor::determinant( F ) );
      for ( int i = 0; i < 3; ++i )
        for ( int j = 0; j < 3; ++j ) {
          response.tau( i, j ) = mu * ( b( i, j ) - d( i, j ) ) + lambda * lnJ * d( i, j );
          for ( int k = 0; k < 3; ++k )
            for ( int l = 0; l < 3; ++l )
              tangents.dTau_dF( i, j, k, l ) = mu * ( d( i, k ) * F( j, l ) + F( i, l ) * d( j, k ) ) +
                                               lambda * d( i, j ) * FinvT( k, l );
        }
    }

    double getDensity( const double* ) const override { return 1.0; }

  private:
    const bool nonObjective;
  };

  const std::vector< double > properties = { 1500., 2500. };

} // namespace

void testObjectiveMaterialPasses()
{
  ToyMaterial material( properties.data(), 2, false );
  throwExceptionOnFailure( spinTurbokreisel( material, turbokreiselDeformationPath( 0.4 ), 0.1, 1e-12, 1e-12 ),
                           "a frame-indifferent material failed in " + std::string( __PRETTY_FUNCTION__ ) );
}

void testNonObjectiveMaterialFails()
{
  ToyMaterial material( properties.data(), 2, true );
  throwExceptionOnFailure( !spinTurbokreisel( material, turbokreiselDeformationPath( 0.01 ), 0.1, 1e-6, 1e-6 ),
                           "a material that is not frame-indifferent passed in " + std::string( __PRETTY_FUNCTION__ ) );
}

// the order of convergence of a material that is exactly frame-indifferent is not defined (rounding errors only);
// for the measured errors of the linearized material, which do not vanish, it is zero
void testErrorsOfNonObjectiveMaterial()
{
  ToyMaterial material( properties.data(), 2, true );
  const auto  errors = measureTurbokreisel( material, turbokreiselDeformationPath( 0.01 ), 0.1 );
  throwExceptionOnFailure( errors.stress > 1.0 && errors.tangent > 0.1,
                           "the errors of a material that is not frame-indifferent are too small in " +
                             std::string( __PRETTY_FUNCTION__ ) );
  throwExceptionOnFailure( std::abs( turbokreiselConvergenceOrder( material, 0.01, 10, 1.0 ) ) < 0.2,
                           "the errors of a material that is not frame-indifferent converge in " +
                             std::string( __PRETTY_FUNCTION__ ) );
}

void testEmptyPathFails()
{
  ToyMaterial material( properties.data(), 2, false );
  throwExceptionOnFailure( !spinTurbokreisel( material, {}, 0.1 ),
                           "an empty deformation path passed in " + std::string( __PRETTY_FUNCTION__ ) );
}

void testDeformationPath()
{
  const auto path = turbokreiselDeformationPath( 0.5, 13 );
  throwExceptionOnFailure( path.size() == 13, "wrong number of increments in " + std::string( __PRETTY_FUNCTION__ ) );
  for ( const auto& F : path )
    throwExceptionOnFailure( Fastor::determinant( F ) > 0.0,
                             "det F <= 0 along the path in " + std::string( __PRETTY_FUNCTION__ ) );
  // the end of the path is I + m A: the rotation part B is removed again
  throwExceptionOnFailure( checkIfEqual( path.back()( 0, 0 ), 1.5, 1e-14 ) &&
                             checkIfEqual( path.back()( 0, 2 ), 0.0, 1e-14 ),
                           "the path does not end at I + m A in " + std::string( __PRETTY_FUNCTION__ ) );
}

int main()
{
  auto tests = std::vector< std::function< void() > >{
    testObjectiveMaterialPasses,
    testNonObjectiveMaterialFails,
    testErrorsOfNonObjectiveMaterial,
    testEmptyPathFails,
    testDeformationPath,
  };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
