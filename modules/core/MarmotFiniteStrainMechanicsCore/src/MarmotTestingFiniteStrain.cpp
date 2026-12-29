#include "Marmot/MarmotTestingFiniteStrain.h"
#include "Marmot/MarmotTesting.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <utility>

namespace Marmot::Testing {

  using Marmot::Materials::MaterialFiniteStrain;
  using Marmot::Materials::MaterialGradientEnhancedFiniteStrain;
  using Marmot::Math::Tensors::FastorTensors::Tensor3333d;
  using Marmot::Math::Tensors::FastorTensors::Tensor33d;

  namespace {

    constexpr int nAxes = 20; ///< number of rotation axes of the turbokreisel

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

    /// the rotations Q_i of the turbokreisel about one axis: from the identity to 2 rad over the path
    std::function< Tensor33d( std::size_t ) > turbokreiselRotation( const int axis, const std::size_t nIncrements )
    {
      static const Eigen::Matrix< double, nAxes, 2 > angles = fibonacciLatticeHemisphere< nAxes >();
      const double                                   phi = angles( axis, 0 ), theta = angles( axis, 1 );
      const std::array< double, 3 >                  a = { std::sin( theta ) * std::cos( phi ),
                                                           std::sin( theta ) * std::sin( phi ),
                                                           std::cos( theta ) };
      return [a, nIncrements]( std::size_t i ) {
        return rotationAbout( a.data(), 2.0 * static_cast< double >( i + 1 ) / static_cast< double >( nIncrements ) );
      };
    }

    Tensor33d identity()
    {
      return Tensor33d( Marmot::Math::Tensors::FastorTensors::Spatial3D::I );
    }

    /// Q T Q^T
    Tensor33d rotateBothIndices( const Tensor33d& Q, const Tensor33d& T )
    {
      Tensor33d R( 0.0 );
      for ( int p = 0; p < 3; ++p )
        for ( int q = 0; q < 3; ++q )
          for ( int r = 0; r < 3; ++r )
            for ( int t = 0; t < 3; ++t )
              R( p, q ) += Q( p, r ) * Q( q, t ) * T( r, t );
      return R;
    }

    /// Q T: the derivative of an invariant scalar with respect to the rotated deformation gradient
    Tensor33d rotateFirstIndex( const Tensor33d& Q, const Tensor33d& T )
    {
      Tensor33d R( 0.0 );
      for ( int p = 0; p < 3; ++p )
        for ( int J = 0; J < 3; ++J )
          for ( int r = 0; r < 3; ++r )
            R( p, J ) += Q( p, r ) * T( r, J );
      return R;
    }

    /// Q_pr Q_qt Q_kc C_rtcl: the tangent dTau/dF of the rotated deformation
    Tensor3333d rotateTangent( const Tensor33d& Q, const Tensor3333d& C )
    {
      Tensor3333d R( 0.0 );
      for ( int p = 0; p < 3; ++p )
        for ( int q = 0; q < 3; ++q )
          for ( int r = 0; r < 3; ++r )
            for ( int t = 0; t < 3; ++t )
              for ( int k = 0; k < 3; ++k )
                for ( int c = 0; c < 3; ++c )
                  for ( int l = 0; l < 3; ++l )
                    R( p, q, k, l ) += Q( p, r ) * Q( q, t ) * Q( k, c ) * C( r, t, c, l );
      return R;
    }

    double norm( const double* x, const int n )
    {
      double s = 0.0;
      for ( int i = 0; i < n; ++i )
        s += x[i] * x[i];
      return std::sqrt( s );
    }

    /// norm of a - b, relative to scale, or absolute if scale is zero
    double relativeError( const double* a, const double* b, const int n, const double scale )
    {
      double s = 0.0;
      for ( int i = 0; i < n; ++i )
        s += ( a[i] - b[i] ) * ( a[i] - b[i] );
      return std::sqrt( s ) / ( scale > 0.0 ? scale : 1.0 );
    }

    // ---------------------------------------------------------------------------------------------------------------
    // MaterialFiniteStrain
    // ---------------------------------------------------------------------------------------------------------------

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

    // ---------------------------------------------------------------------------------------------------------------
    // MaterialGradientEnhancedFiniteStrain
    // ---------------------------------------------------------------------------------------------------------------

    template < int nNonlocal >
    struct GradientEnhancedTurbokreiselRun {
      using Material = MaterialGradientEnhancedFiniteStrain< nNonlocal >;
      std::vector< typename Material::template ConstitutiveResponse< 3 > > responses;
      std::vector< typename Material::template AlgorithmicModuli< 3 > >    tangents;
    };

    template < int nNonlocal >
    GradientEnhancedTurbokreiselRun< nNonlocal > drive(
      MaterialGradientEnhancedFiniteStrain< nNonlocal >&       material,
      const std::vector< Tensor33d >&                          deformationPath,
      const std::vector< Eigen::Vector< double, nNonlocal > >& nonlocalPath,
      const double                                             dT,
      const std::function< Tensor33d( std::size_t ) >&         rotation )
    {
      using Material                   = MaterialGradientEnhancedFiniteStrain< nNonlocal >;
      const int             nStateVars = material.getNumberOfRequiredStateVars();
      std::vector< double > stateVars( nStateVars, 0.0 );
      material.initializeYourself( stateVars.data(), nStateVars );

      GradientEnhancedTurbokreiselRun< nNonlocal > run;
      Tensor33d                                    tau( 0.0 );
      for ( std::size_t i = 0; i < deformationPath.size(); ++i ) {
        typename Material::template ConstitutiveResponse< 3 > response( tau,
                                                                        Material::NonlocalVector::Zero(),
                                                                        Material::NonlocalVector::Zero(),
                                                                        0.0,
                                                                        0.0,
                                                                        stateVars.data() );
        typename Material::template AlgorithmicModuli< 3 >    tangents;
        const typename Material::template Deformation< 3 >    deformation{ rotation( i ) % deformationPath[i],
                                                                        nonlocalPath[i] };
        material.computeStress( response, tangents, deformation, { static_cast< double >( i ) * dT, dT } );
        tau                = response.tau;
        response.stateVars = nullptr; // the state variables do not outlive this run
        run.responses.push_back( response );
        run.tangents.push_back( tangents );
      }
      return run;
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
    const TurbokreiselRun reference = drive( material, deformationPath, dT, []( std::size_t ) { return identity(); } );

    double tauScale = 0.0, tangentScale = 0.0;
    for ( std::size_t i = 0; i < deformationPath.size(); ++i ) {
      tauScale     = std::max( tauScale, norm( reference.tau[i].data(), 9 ) );
      tangentScale = std::max( tangentScale, norm( reference.dTau_dF[i].data(), 81 ) );
    }

    TurbokreiselErrors errors{ 0.0, 0.0 };
    for ( int axis = 0; axis < nAxes; ++axis ) {
      const auto            Q       = turbokreiselRotation( axis, deformationPath.size() );
      const TurbokreiselRun rotated = drive( material, deformationPath, dT, Q );

      for ( std::size_t i = 0; i < deformationPath.size(); ++i ) {
        const Tensor33d   Qi              = Q( i );
        const Tensor33d   expectedTau     = rotateBothIndices( Qi, reference.tau[i] );
        const Tensor3333d expectedTangent = rotateTangent( Qi, reference.dTau_dF[i] );
        errors.stress                     = std::max( errors.stress,
                                  relativeError( rotated.tau[i].data(), expectedTau.data(), 9, tauScale ) );
        errors
          .tangent = std::max( errors.tangent,
                               relativeError( rotated.dTau_dF[i].data(), expectedTangent.data(), 81, tangentScale ) );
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

  // -----------------------------------------------------------------------------------------------------------------
  // gradient-enhanced finite-strain materials
  // -----------------------------------------------------------------------------------------------------------------

  template < int nNonlocal >
  std::vector< Eigen::Vector< double, nNonlocal > > turbokreiselNonlocalPath( const double magnitude,
                                                                              const int    nIncrements )
  {
    std::vector< Eigen::Vector< double, nNonlocal > > path;
    for ( int i = 1; i <= nIncrements; ++i ) {
      const double                       s = static_cast< double >( i ) / nIncrements;
      Eigen::Vector< double, nNonlocal > N;
      for ( int K = 0; K < nNonlocal; ++K )
        N( K ) = magnitude * ( 1.0 + 0.1 * K ) * ( s + 0.5 * std::sin( Marmot::Math::Constants::Pi * s ) );
      path.push_back( N );
    }
    return path;
  }

  template < int nNonlocal >
  GradientEnhancedTurbokreiselErrors measureTurbokreisel(
    MaterialGradientEnhancedFiniteStrain< nNonlocal >&       material,
    const std::vector< Tensor33d >&                          deformationPath,
    const std::vector< Eigen::Vector< double, nNonlocal > >& nonlocalPath,
    const double                                             dT )
  {
    const auto reference = drive( material, deformationPath, nonlocalPath, dT, []( std::size_t ) {
      return identity();
    } );

    // the largest norm of each quantity along the unrotated path
    double tauScale = 0.0, dTau_dFScale = 0.0, LScale = 0.0, radiusScale = 0.0, dTau_dNScale = 0.0, dL_dFScale = 0.0,
           dL_dNScale = 0.0;
    for ( std::size_t i = 0; i < deformationPath.size(); ++i ) {
      const auto& r = reference.responses[i];
      const auto& t = reference.tangents[i];
      tauScale      = std::max( tauScale, norm( r.tau.data(), 9 ) );
      LScale        = std::max( LScale, r.L.norm() );
      radiusScale   = std::max( radiusScale, r.nonLocalRadius.norm() );
      dTau_dFScale  = std::max( dTau_dFScale, norm( t.dTau_dF.data(), 81 ) );
      dL_dNScale    = std::max( dL_dNScale, t.dL_dN.norm() );
      for ( int K = 0; K < nNonlocal; ++K ) {
        dTau_dNScale = std::max( dTau_dNScale, norm( t.dTau_dN[K].data(), 9 ) );
        dL_dFScale   = std::max( dL_dFScale, norm( t.dL_dF[K].data(), 9 ) );
      }
    }

    GradientEnhancedTurbokreiselErrors errors{ 0.0, 0.0, 0.0, 0.0 };
    for ( int axis = 0; axis < nAxes; ++axis ) {
      const auto Q       = turbokreiselRotation( axis, deformationPath.size() );
      const auto rotated = drive( material, deformationPath, nonlocalPath, dT, Q );

      for ( std::size_t i = 0; i < deformationPath.size(); ++i ) {
        const Tensor33d Qi = Q( i );
        const auto&     r  = reference.responses[i];
        const auto&     t  = reference.tangents[i];
        const auto&     rr = rotated.responses[i];
        const auto&     rt = rotated.tangents[i];

        const Tensor33d   expectedTau     = rotateBothIndices( Qi, r.tau );
        const Tensor3333d expectedDTau_dF = rotateTangent( Qi, t.dTau_dF );
        errors.stress  = std::max( errors.stress, relativeError( rr.tau.data(), expectedTau.data(), 9, tauScale ) );
        errors.tangent = std::max( errors.tangent,
                                   relativeError( rt.dTau_dF.data(), expectedDTau_dF.data(), 81, dTau_dFScale ) );

        errors.drivingForce = std::max(
          { errors.drivingForce,
            relativeError( rr.L.data(), r.L.data(), nNonlocal, LScale ),
            relativeError( rr.nonLocalRadius.data(), r.nonLocalRadius.data(), nNonlocal, radiusScale ) } );

        errors
          .coupling = std::max( errors.coupling,
                                relativeError( rt.dL_dN.data(), t.dL_dN.data(), nNonlocal * nNonlocal, dL_dNScale ) );
        for ( int K = 0; K < nNonlocal; ++K ) {
          const Tensor33d expectedDTau_dN = rotateBothIndices( Qi, t.dTau_dN[K] );
          const Tensor33d expectedDL_dF   = rotateFirstIndex( Qi, t.dL_dF[K] );
          errors.coupling                 = std::max( { errors.coupling,
                                                        relativeError( rt.dTau_dN[K].data(), expectedDTau_dN.data(), 9, dTau_dNScale ),
                                                        relativeError( rt.dL_dF[K].data(), expectedDL_dF.data(), 9, dL_dFScale ) } );
        }
      }
    }
    return errors;
  }

  template < int nNonlocal >
  bool spinTurbokreisel( MaterialGradientEnhancedFiniteStrain< nNonlocal >&       material,
                         const std::vector< Tensor33d >&                          deformationPath,
                         const std::vector< Eigen::Vector< double, nNonlocal > >& nonlocalPath,
                         const double                                             dT,
                         const double                                             stressTol,
                         const double                                             stiffnessTol )
  {
    if ( deformationPath.empty() || nonlocalPath.size() != deformationPath.size() ) {
      std::cout << "TURBOKREISEL TEST REQUIRES NON-EMPTY DEFORMATION AND NONLOCAL PATHS OF EQUAL LENGTH." << std::endl;
      return false;
    }

    const GradientEnhancedTurbokreiselErrors errors = measureTurbokreisel( material,
                                                                           deformationPath,
                                                                           nonlocalPath,
                                                                           dT );
    if ( errors.stress > stressTol || errors.drivingForce > stressTol || errors.tangent > stiffnessTol ||
         errors.coupling > stiffnessTol ) {
      std::cout << "\nTURBOKREISEL CHECK FAILED: relative error of the stress " << errors.stress
                << ", of the driving forces " << errors.drivingForce << " (tolerance " << stressTol
                << "), of the tangent dTau/dF " << errors.tangent << ", of the coupling tangents " << errors.coupling
                << " (tolerance " << stiffnessTol << ")\n"
                << std::endl;
      return false;
    }
    return true;
  }

  template < int nNonlocal >
  double turbokreiselConvergenceOrder( MaterialGradientEnhancedFiniteStrain< nNonlocal >& material,
                                       const double                                       magnitude,
                                       const double                                       nonlocalMagnitude,
                                       const int                                          nIncrements,
                                       const double                                       totalTime )
  {
    const auto errorsAt = [&]( const int n ) {
      return measureTurbokreisel( material,
                                  turbokreiselDeformationPath( magnitude, n ),
                                  turbokreiselNonlocalPath< nNonlocal >( nonlocalMagnitude, n ),
                                  totalTime / n );
    };
    const GradientEnhancedTurbokreiselErrors coarse = errorsAt( nIncrements );
    const GradientEnhancedTurbokreiselErrors fine   = errorsAt( 4 * nIncrements );

    double order = std::numeric_limits< double >::infinity();
    for ( const auto& [c, f] : { std::pair{ coarse.stress, fine.stress },
                                 std::pair{ coarse.tangent, fine.tangent },
                                 std::pair{ coarse.drivingForce, fine.drivingForce },
                                 std::pair{ coarse.coupling, fine.coupling } } )
      if ( c > 1e-12 )
        order = std::min( order, std::log( c / f ) / std::log( 4.0 ) );
    return order;
  }

  template std::vector< Eigen::Vector< double, 1 > > turbokreiselNonlocalPath< 1 >( double, int );
  template std::vector< Eigen::Vector< double, 6 > > turbokreiselNonlocalPath< 6 >( double, int );

  template GradientEnhancedTurbokreiselErrors measureTurbokreisel< 1 >(
    MaterialGradientEnhancedFiniteStrain< 1 >&,
    const std::vector< Tensor33d >&,
    const std::vector< Eigen::Vector< double, 1 > >&,
    double );
  template GradientEnhancedTurbokreiselErrors measureTurbokreisel< 6 >(
    MaterialGradientEnhancedFiniteStrain< 6 >&,
    const std::vector< Tensor33d >&,
    const std::vector< Eigen::Vector< double, 6 > >&,
    double );

  template bool spinTurbokreisel< 1 >( MaterialGradientEnhancedFiniteStrain< 1 >&,
                                       const std::vector< Tensor33d >&,
                                       const std::vector< Eigen::Vector< double, 1 > >&,
                                       double,
                                       double,
                                       double );
  template bool spinTurbokreisel< 6 >( MaterialGradientEnhancedFiniteStrain< 6 >&,
                                       const std::vector< Tensor33d >&,
                                       const std::vector< Eigen::Vector< double, 6 > >&,
                                       double,
                                       double,
                                       double );

  template double turbokreiselConvergenceOrder< 1 >( MaterialGradientEnhancedFiniteStrain< 1 >&,
                                                     double,
                                                     double,
                                                     int,
                                                     double );
  template double turbokreiselConvergenceOrder< 6 >( MaterialGradientEnhancedFiniteStrain< 6 >&,
                                                     double,
                                                     double,
                                                     int,
                                                     double );

} // namespace Marmot::Testing
