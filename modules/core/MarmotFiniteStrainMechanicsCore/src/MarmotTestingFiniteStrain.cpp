#include "Marmot/MarmotTestingFiniteStrain.h"
#include "Marmot/MarmotTesting.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>

namespace Marmot::Testing {

  using Marmot::Materials::MaterialFiniteStrain;
  using Marmot::Math::Tensors::FastorTensors::Tensor3333d;
  using Marmot::Math::Tensors::FastorTensors::Tensor33d;

  namespace {

    struct TurbokreiselRun {
      std::vector< Tensor33d >   tau;
      std::vector< Tensor3333d > dTau_dF;
    };

    TurbokreiselRun drive( MaterialFiniteStrain&                            material,
                           const std::vector< Tensor33d >&                  deformationPath,
                           const double                                     dT,
                           const std::function< Tensor33d( std::size_t ) >& rotation )
    {
      const int             nStateVars = material.getNumberOfRequiredStateVars();
      std::vector< double > stateVars( nStateVars, 0.0 );
      material.initializeYourself( stateVars.data(), nStateVars );

      TurbokreiselRun run;
      Tensor33d       tau( 0.0 );
      for ( std::size_t i = 0; i < deformationPath.size(); ++i ) {
        MaterialFiniteStrain::ConstitutiveResponse< 3 > response{ tau, 0.0, 0.0, stateVars.data() };
        MaterialFiniteStrain::AlgorithmicModuli< 3 >    tangents{ Tensor3333d( 0.0 ) };
        const Tensor33d                                 F = rotation( i ) % deformationPath[i];
        material.computeStress( response, tangents, { F }, { static_cast< double >( i ) * dT, dT } );
        tau = response.tau;
        run.tau.push_back( response.tau );
        run.dTau_dF.push_back( tangents.dTau_dF );
      }
      return run;
    }

    /// rotation about the unit vector a by the angle alpha (Rodrigues' formula)
    Tensor33d rotationAbout( const double a[3], const double alpha )
    {
      Tensor33d R;
      for ( int i = 0; i < 3; ++i )
        for ( int j = 0; j < 3; ++j )
          R( i, j ) = std::cos( alpha ) * ( i == j ? 1.0 : 0.0 ) + ( 1.0 - std::cos( alpha ) ) * a[i] * a[j];
      R( 0, 1 ) -= std::sin( alpha ) * a[2];
      R( 1, 0 ) += std::sin( alpha ) * a[2];
      R( 0, 2 ) += std::sin( alpha ) * a[1];
      R( 2, 0 ) -= std::sin( alpha ) * a[1];
      R( 1, 2 ) -= std::sin( alpha ) * a[0];
      R( 2, 1 ) += std::sin( alpha ) * a[0];
      return R;
    }

    double norm( const double* x, const int n )
    {
      double s = 0.0;
      for ( int i = 0; i < n; ++i )
        s += x[i] * x[i];
      return std::sqrt( s );
    }

  } // namespace

  std::vector< Tensor33d > turbokreiselDeformationPath( const double magnitude, const int nIncrements )
  {
    Tensor33d A( 0.0 ), B( 0.0 );
    A( 0, 0 ) = 1.0;
    A( 1, 1 ) = -0.4;
    A( 2, 2 ) = -0.3;
    A( 0, 1 ) = 0.3;
    A( 1, 0 ) = 0.1;
    A( 1, 2 ) = 0.2;
    B( 0, 1 ) = 0.5;
    B( 0, 2 ) = -0.2;
    B( 2, 0 ) = 0.4;
    B( 1, 1 ) = 0.2;
    B( 2, 2 ) = 0.3;

    std::vector< Tensor33d > path;
    for ( int i = 1; i <= nIncrements; ++i ) {
      const double s = static_cast< double >( i ) / nIncrements;
      Tensor33d    F = magnitude * ( s * A + std::sin( Marmot::Math::Constants::Pi * s ) * B );
      for ( int k = 0; k < 3; ++k )
        F( k, k ) += 1.0;
      path.push_back( F );
    }
    return path;
  }

  TurbokreiselErrors measureTurbokreisel( MaterialFiniteStrain&           material,
                                          const std::vector< Tensor33d >& deformationPath,
                                          const double                    dT )
  {
    const TurbokreiselRun reference = drive( material, deformationPath, dT, []( std::size_t ) {
      return Tensor33d( Marmot::Math::Tensors::FastorTensors::Spatial3D::I );
    } );

    double tauScale = 0.0, tangentScale = 0.0;
    for ( std::size_t i = 0; i < deformationPath.size(); ++i ) {
      tauScale     = std::max( tauScale, norm( reference.tau[i].data(), 9 ) );
      tangentScale = std::max( tangentScale, norm( reference.dTau_dF[i].data(), 81 ) );
    }

    constexpr int                           nAxes       = 20;
    const Eigen::Matrix< double, nAxes, 2 > angles      = fibonacciLatticeHemisphere< nAxes >();
    const double                            nIncrements = static_cast< double >( deformationPath.size() );

    TurbokreiselErrors errors{ 0.0, 0.0 };
    for ( int axis = 0; axis < nAxes; ++axis ) {
      const double phi = angles( axis, 0 ), theta = angles( axis, 1 );
      const double a[3] = { std::sin( theta ) * std::cos( phi ),
                            std::sin( theta ) * std::sin( phi ),
                            std::cos( theta ) };
      const auto   Q    = [&]( std::size_t i ) {
        return rotationAbout( a, 2.0 * static_cast< double >( i + 1 ) / nIncrements );
      };

      const TurbokreiselRun rotated = drive( material, deformationPath, dT, Q );

      for ( std::size_t i = 0; i < deformationPath.size(); ++i ) {
        const Tensor33d Qi = Q( i );

        Tensor33d   expectedTau( 0.0 );
        Tensor3333d expectedTangent( 0.0 );
        for ( int p = 0; p < 3; ++p )
          for ( int q = 0; q < 3; ++q )
            for ( int r = 0; r < 3; ++r )
              for ( int t = 0; t < 3; ++t ) {
                expectedTau( p, q ) += Qi( p, r ) * Qi( q, t ) * reference.tau[i]( r, t );
                for ( int k = 0; k < 3; ++k )
                  for ( int c = 0; c < 3; ++c )
                    for ( int l = 0; l < 3; ++l )
                      expectedTangent( p, q, k, l ) += Qi( p, r ) * Qi( q, t ) * Qi( k, c ) *
                                                       reference.dTau_dF[i]( r, t, c, l );
              }

        const Tensor33d   tauError     = rotated.tau[i] - expectedTau;
        const Tensor3333d tangentError = rotated.dTau_dF[i] - expectedTangent;
        errors.stress  = std::max( errors.stress, norm( tauError.data(), 9 ) / std::max( tauScale, 1e-300 ) );
        errors.tangent = std::max( errors.tangent, norm( tangentError.data(), 81 ) / std::max( tangentScale, 1e-300 ) );
      }
    }
    return errors;
  }

  bool spinTurbokreisel( MaterialFiniteStrain&           material,
                         const std::vector< Tensor33d >& deformationPath,
                         const double                    dT,
                         const double                    stressTol,
                         const double                    stiffnessTol )
  {
    if ( deformationPath.empty() ) {
      std::cout << "TURBOKREISEL TEST REQUIRES A NON-EMPTY DEFORMATION PATH." << std::endl;
      return false;
    }

    const TurbokreiselErrors errors = measureTurbokreisel( material, deformationPath, dT );
    if ( errors.stress > stressTol || errors.tangent > stiffnessTol ) {
      std::cout << "\nTURBOKREISEL CHECK FAILED: relative error of the stress " << errors.stress << " (tolerance "
                << stressTol << "), of the tangent " << errors.tangent << " (tolerance " << stiffnessTol << ")\n"
                << std::endl;
      return false;
    }
    return true;
  }

  double turbokreiselConvergenceOrder( MaterialFiniteStrain& material,
                                       const double          magnitude,
                                       const int             nIncrements,
                                       const double          totalTime )
  {
    const TurbokreiselErrors coarse = measureTurbokreisel( material,
                                                           turbokreiselDeformationPath( magnitude, nIncrements ),
                                                           totalTime / nIncrements );
    const TurbokreiselErrors fine   = measureTurbokreisel( material,
                                                         turbokreiselDeformationPath( magnitude, 4 * nIncrements ),
                                                         totalTime / ( 4 * nIncrements ) );
    return std::min( std::log( coarse.stress / fine.stress ), std::log( coarse.tangent / fine.tangent ) ) /
           std::log( 4.0 );
  }

} // namespace Marmot::Testing
