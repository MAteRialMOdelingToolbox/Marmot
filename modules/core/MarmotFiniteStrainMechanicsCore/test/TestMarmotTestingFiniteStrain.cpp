#include "Marmot/MarmotFastorTensorBasics.h"
#include "Marmot/MarmotMaterialFiniteStrain.h"
#include "Marmot/MarmotMaterialGradientEnhancedFiniteStrain.h"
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

  // Test-only gradient-enhanced material: tau = exp(-N) [mu (b - I) + lambda ln(J) I], with the local driving force
  // L = (tr b - 3) / 2, both frame-indifferent, or, with nonObjective, L = F_00 - 1, which is not.
  class GradientEnhancedToyMaterial : public Marmot::Materials::MaterialGradientEnhancedFiniteStrain< 1 > {
  public:
    GradientEnhancedToyMaterial( const double* matProperties_, int nMaterialProperties_, bool nonObjective_ )
      : Marmot::Materials::MaterialGradientEnhancedFiniteStrain< 1 >( matProperties_, nMaterialProperties_, 1 ),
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
      const Tensor33d& F           = deformation.F;
      const double     intact      = std::exp( -deformation.N( 0 ) );
      const auto       d           = []( int i, int j ) { return i == j ? 1.0 : 0.0; };
      const Tensor33d  b           = F % Fastor::transpose( F );
      const Tensor33d  FinvT       = Fastor::transpose( Fastor::inverse( F ) );
      const double     lnJ         = std::log( Fastor::determinant( F ) );
      response.L( 0 )              = nonObjective ? F( 0, 0 ) - 1.0 : 0.5 * ( b( 0, 0 ) + b( 1, 1 ) + b( 2, 2 ) - 3.0 );
      response.nonLocalRadius( 0 ) = 1.0;
      for ( int i = 0; i < 3; ++i )
        for ( int j = 0; j < 3; ++j ) {
          const double tauNeoHooke    = mu * ( b( i, j ) - d( i, j ) ) + lambda * lnJ * d( i, j );
          response.tau( i, j )        = intact * tauNeoHooke;
          tangents.dTau_dN[0]( i, j ) = -intact * tauNeoHooke;
          tangents.dL_dF[0]( i, j )   = nonObjective ? d( i, 0 ) * d( j, 0 ) : F( i, j );
          for ( int k = 0; k < 3; ++k )
            for ( int l = 0; l < 3; ++l )
              tangents.dTau_dF( i, j, k, l ) = intact * ( mu * ( d( i, k ) * F( j, l ) + F( i, l ) * d( j, k ) ) +
                                                          lambda * d( i, j ) * FinvT( k, l ) );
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

void testGradientEnhancedObjectiveMaterialPasses()
{
  GradientEnhancedToyMaterial material( properties.data(), 2, false );
  throwExceptionOnFailure( spinTurbokreisel< 1 >( material,
                                                  turbokreiselDeformationPath( 0.4 ),
                                                  turbokreiselNonlocalPath< 1 >( 0.5 ),
                                                  0.1,
                                                  1e-12,
                                                  1e-12 ),
                           "a frame-indifferent material failed in " + std::string( __PRETTY_FUNCTION__ ) );
}

// the stress of the material is frame-indifferent, its local driving force is not: the test must catch it in the
// driving force and in its tangent dL/dF
void testGradientEnhancedNonObjectiveDrivingForceFails()
{
  GradientEnhancedToyMaterial material( properties.data(), 2, true );
  const auto                  errors = measureTurbokreisel< 1 >( material,
                                                turbokreiselDeformationPath( 0.1 ),
                                                turbokreiselNonlocalPath< 1 >( 0.5 ),
                                                0.1 );
  throwExceptionOnFailure( errors.stress < 1e-12 && errors.tangent < 1e-12,
                           "the stress of the material should be frame-indifferent in " +
                             std::string( __PRETTY_FUNCTION__ ) );
  throwExceptionOnFailure( errors.drivingForce > 0.1 && errors.coupling > 0.1,
                           "a driving force that is not frame-indifferent was not detected in " +
                             std::string( __PRETTY_FUNCTION__ ) );
  throwExceptionOnFailure( !spinTurbokreisel< 1 >( material,
                                                   turbokreiselDeformationPath( 0.1 ),
                                                   turbokreiselNonlocalPath< 1 >( 0.5 ),
                                                   0.1 ),
                           "a material that is not frame-indifferent passed in " + std::string( __PRETTY_FUNCTION__ ) );
}

void testGradientEnhancedPathsOfDifferentLengthFail()
{
  GradientEnhancedToyMaterial material( properties.data(), 2, false );
  throwExceptionOnFailure( !spinTurbokreisel< 1 >( material,
                                                   turbokreiselDeformationPath( 0.1, 10 ),
                                                   turbokreiselNonlocalPath< 1 >( 0.5, 11 ),
                                                   0.1 ),
                           "paths of different lengths passed in " + std::string( __PRETTY_FUNCTION__ ) );
  throwExceptionOnFailure( !spinTurbokreisel< 1 >( material, {}, {}, 0.1 ),
                           "empty paths passed in " + std::string( __PRETTY_FUNCTION__ ) );
}

void testNonlocalPath()
{
  const auto path = turbokreiselNonlocalPath< 6 >( 2.0, 13 );
  throwExceptionOnFailure( path.size() == 13, "wrong number of increments in " + std::string( __PRETTY_FUNCTION__ ) );
  // N_K(1) = m (1 + K/10) (1 + 0)
  throwExceptionOnFailure( checkIfEqual( path.back()( 0 ), 2.0, 1e-14 ) && checkIfEqual( path.back()( 5 ), 3.0, 1e-14 ),
                           "the path does not end at m (1 + K/10) in " + std::string( __PRETTY_FUNCTION__ ) );
  // it rises beyond its end value and is unloaded at the end
  throwExceptionOnFailure( path[6]( 0 ) > path.back()( 0 ) && path[11]( 0 ) > path.back()( 0 ),
                           "the path is not unloaded at its end in " + std::string( __PRETTY_FUNCTION__ ) );
}

int main()
{
  auto tests = std::vector< std::function< void() > >{
    testObjectiveMaterialPasses,
    testNonObjectiveMaterialFails,
    testErrorsOfNonObjectiveMaterial,
    testEmptyPathFails,
    testDeformationPath,
    testGradientEnhancedObjectiveMaterialPasses,
    testGradientEnhancedNonObjectiveDrivingForceFails,
    testGradientEnhancedPathsOfDifferentLengthFail,
    testNonlocalPath,
  };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
