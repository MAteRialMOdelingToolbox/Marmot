#include "Marmot/MarmotTestingGradientEnhanced.h"
#include "Marmot/MarmotConstants.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/MarmotVoigt.h"
#include <Eigen/Geometry>
#include <Eigen/LU>
#include <algorithm>
#include <cmath>
#include <iostream>

namespace Marmot::Testing {

  using Marmot::Materials::MaterialGradientEnhancedHypoElastic;
  using Marmot::Math::Matrix3d;
  using Marmot::Math::Matrix6d;
  using Marmot::Math::Vector6d;

  namespace {

    /// norm of a - b, relative to scale, or absolute if scale is zero
    template < typename A, typename B >
    double relativeError( const A& a, const B& b, const double scale )
    {
      return ( a - b ).norm() / ( scale > 0.0 ? scale : 1.0 );
    }

    /// T with T sigma = Q sigma Q^T for stresses in Voigt notation
    Matrix6d stressRotation( const Matrix3d& Q )
    {
      using namespace Marmot::ContinuumMechanics::Voigt;
      Matrix6d T;
      for ( int j = 0; j < 6; ++j )
        T.col( j ) = stressToVoigt< double >( Q * voigtToStress< double >( Vector6d::Unit( j ) ) * Q.transpose() );
      return T;
    }

    /// T with T epsilon = Q epsilon Q^T for strains in Voigt notation with engineering shear strains
    Matrix6d strainRotation( const Matrix3d& Q )
    {
      using namespace Marmot::ContinuumMechanics::Voigt;
      Matrix6d T;
      for ( int j = 0; j < 6; ++j )
        T.col( j ) = strainToVoigt( Q * voigtToStrain< double >( Vector6d::Unit( j ) ) * Q.transpose() );
      return T;
    }

    template < int nNonlocal >
    struct Run {
      using Material = MaterialGradientEnhancedHypoElastic< nNonlocal >;
      std::vector< typename Material::response > responses;
      std::vector< typename Material::tangents > tangents;
    };

    template < int nNonlocal >
    Run< nNonlocal > drive( MaterialGradientEnhancedHypoElastic< nNonlocal >&        material,
                            const std::vector< Vector6d >&                           strainPath,
                            const std::vector< Eigen::Vector< double, nNonlocal > >& nonlocalPath,
                            const double                                             dT,
                            const Matrix6d&                                          strainRotation,
                            const Eigen::Matrix< double, nNonlocal, nNonlocal >&     nonlocalRotation )
    {
      using Material                   = MaterialGradientEnhancedHypoElastic< nNonlocal >;
      using NonlocalVector             = Eigen::Vector< double, nNonlocal >;
      const int             nStateVars = material.getNumberOfRequiredStateVars();
      std::vector< double > stateVars( nStateVars, 0.0 );
      material.initializeYourself( stateVars.data(), nStateVars );

      Run< nNonlocal >            run;
      typename Material::response response{ Vector6d::Zero(),
                                            NonlocalVector::Zero(),
                                            NonlocalVector::Zero(),
                                            stateVars.data(),
                                            0.0,
                                            0.0 };
      Vector6d                    strain = Vector6d::Zero();
      NonlocalVector              K      = NonlocalVector::Zero();
      for ( std::size_t i = 0; i < strainPath.size(); ++i ) {
        const NonlocalVector         KNew = nonlocalRotation * nonlocalPath[i];
        typename Material::increment increment{ strainRotation * ( strainPath[i] - strain ),
                                                KNew,
                                                KNew - K,
                                                static_cast< double >( i ) * dT,
                                                dT };
        typename Material::tangents  tangents;
        response.stateVars = stateVars.data();
        material.computeStress( response, tangents, increment );
        strain = strainPath[i];
        K      = KNew;

        auto stored      = response;
        stored.stateVars = nullptr; // the state variables do not outlive this run
        run.responses.push_back( stored );
        run.tangents.push_back( tangents );
      }
      return run;
    }

  } // namespace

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

  std::vector< Vector6d > turbokreiselStrainPath( const double magnitude, const int nIncrements )
  {
    // Voigt notation: 11, 22, 33, 12, 13, 23, with engineering shear strains
    Vector6d A, B;
    A << 1.0, -0.4, -0.3, 0.4, 0.1, 0.2;
    B << 0.0, 0.2, 0.3, 0.5, -0.2, 0.4;

    std::vector< Vector6d > path;
    for ( int i = 1; i <= nIncrements; ++i ) {
      const double s = static_cast< double >( i ) / nIncrements;
      path.push_back( magnitude * ( s * A + std::sin( Marmot::Math::Constants::Pi * s ) * B ) );
    }
    return path;
  }

  std::vector< Matrix3d > turbokreiselRotations()
  {
    constexpr int                         N   = 100;
    const Eigen::Matrix< double, N, 2 >   pts = fibonacciLatticeHemisphere< N >();
    std::vector< Marmot::Math::Matrix3d > rotations;
    for ( int i = 0; i < N; ++i )
      rotations.push_back( ( Eigen::AngleAxisd( pts( i, 1 ), Marmot::Math::Vector3d::UnitX() ) *
                             Eigen::AngleAxisd( pts( i, 0 ), Marmot::Math::Vector3d::UnitY() ) )
                             .matrix()
                             .transpose() );
    return rotations;
  }

  template < int nNonlocal >
  GradientEnhancedTurbokreiselErrors measureTurbokreisel(
    MaterialGradientEnhancedHypoElastic< nNonlocal >&        material,
    const std::vector< Vector6d >&                           strainPath,
    const std::vector< Eigen::Vector< double, nNonlocal > >& nonlocalPath,
    const double                                             dT,
    const NonlocalVariables                                  nonlocalVariables,
    const std::vector< Matrix3d >&                           rotations )
  {
    using NonlocalMatrix = Eigen::Matrix< double, nNonlocal, nNonlocal >;
    if constexpr ( nNonlocal != 6 )
      if ( nonlocalVariables == NonlocalVariables::Strain )
        throw std::invalid_argument( "nonlocal variables that rotate like the strain need six of them" );

    const auto reference = drive< nNonlocal >( material,
                                               strainPath,
                                               nonlocalPath,
                                               dT,
                                               Matrix6d( Matrix6d::Identity() ),
                                               NonlocalMatrix( NonlocalMatrix::Identity() ) );

    // the largest norm of each quantity along the unrotated path
    double stressScale = 0, dStressddStrainScale = 0, KLocalScale = 0, cScale = 0, dStressddKScale = 0,
           dKLocalddStrainScale = 0, dKLocalddKScale = 0, dcddKScale = 0, d2cddK2Scale = 0, dcddStrainScale = 0;
    for ( std::size_t i = 0; i < strainPath.size(); ++i ) {
      const auto& r        = reference.responses[i];
      const auto& t        = reference.tangents[i];
      stressScale          = std::max( stressScale, r.stress.norm() );
      KLocalScale          = std::max( KLocalScale, r.KLocal.norm() );
      cScale               = std::max( cScale, r.c.norm() );
      dStressddStrainScale = std::max( dStressddStrainScale, t.dStressddStrain.norm() );
      dStressddKScale      = std::max( dStressddKScale, t.dStressddK.norm() );
      dKLocalddStrainScale = std::max( dKLocalddStrainScale, t.dKLocalddStrain.norm() );
      dKLocalddKScale      = std::max( dKLocalddKScale, t.dKLocalddK.norm() );
      dcddKScale           = std::max( dcddKScale, t.dcddK.norm() );
      d2cddK2Scale         = std::max( d2cddK2Scale, t.d2cddK2.norm() );
      dcddStrainScale      = std::max( dcddStrainScale, t.dcddStrain.norm() );
    }

    GradientEnhancedTurbokreiselErrors errors{ 0.0, 0.0, 0.0, 0.0 };
    for ( const Matrix3d& Q : rotations ) {
      const Matrix6d Ts = stressRotation( Q );
      const Matrix6d Te = strainRotation( Q );
      // the inverse of the strain rotation maps a derivative with respect to the strain into the rotated system
      const Matrix6d TeInv = Te.inverse();
      NonlocalMatrix TK    = NonlocalMatrix::Identity();
      if constexpr ( nNonlocal == 6 )
        if ( nonlocalVariables == NonlocalVariables::Strain )
          TK = Te;
      const NonlocalMatrix TKInv = TK.inverse();

      const auto rotated = drive< nNonlocal >( material, strainPath, nonlocalPath, dT, Te, TK );

      for ( std::size_t i = 0; i < strainPath.size(); ++i ) {
        const auto& r  = reference.responses[i];
        const auto& t  = reference.tangents[i];
        const auto& rr = rotated.responses[i];
        const auto& rt = rotated.tangents[i];

        errors.stress       = std::max( errors.stress, relativeError( rr.stress, Ts * r.stress, stressScale ) );
        errors.tangent      = std::max( errors.tangent,
                                   relativeError( rt.dStressddStrain,
                                                  Ts * t.dStressddStrain * TeInv,
                                                  dStressddStrainScale ) );
        errors.drivingForce = std::max( { errors.drivingForce,
                                          relativeError( rr.KLocal, TK * r.KLocal, KLocalScale ),
                                          relativeError( rr.c, r.c, cScale ) } );
        errors.coupling     = std::max(
          { errors.coupling,
                relativeError( rt.dStressddK, Ts * t.dStressddK * TKInv, dStressddKScale ),
                relativeError( rt.dKLocalddStrain, TK * t.dKLocalddStrain * TeInv, dKLocalddStrainScale ),
                relativeError( rt.dKLocalddK, TK * t.dKLocalddK * TKInv, dKLocalddKScale ),
                relativeError( rt.dcddK, t.dcddK * TKInv, dcddKScale ),
                relativeError( rt.dcddStrain, t.dcddStrain * TeInv, dcddStrainScale ) } );
        if ( nonlocalVariables == NonlocalVariables::Scalars )
          errors.coupling = std::max( errors.coupling, relativeError( rt.d2cddK2, t.d2cddK2, d2cddK2Scale ) );
      }
    }
    return errors;
  }

  template < int nNonlocal >
  bool spinTurbokreisel( MaterialGradientEnhancedHypoElastic< nNonlocal >&        material,
                         const std::vector< Vector6d >&                           strainPath,
                         const std::vector< Eigen::Vector< double, nNonlocal > >& nonlocalPath,
                         const double                                             dT,
                         const double                                             stressTol,
                         const double                                             stiffnessTol,
                         const NonlocalVariables                                  nonlocalVariables,
                         const std::vector< Matrix3d >&                           rotations )
  {
    if ( strainPath.empty() || nonlocalPath.size() != strainPath.size() ) {
      std::cout << "TURBOKREISEL TEST REQUIRES NON-EMPTY STRAIN AND NONLOCAL PATHS OF EQUAL LENGTH." << std::endl;
      return false;
    }

    const GradientEnhancedTurbokreiselErrors errors = measureTurbokreisel( material,
                                                                           strainPath,
                                                                           nonlocalPath,
                                                                           dT,
                                                                           nonlocalVariables,
                                                                           rotations );
    if ( errors.stress > stressTol || errors.drivingForce > stressTol || errors.tangent > stiffnessTol ||
         errors.coupling > stiffnessTol ) {
      std::cout << "\nTURBOKREISEL CHECK FAILED: relative error of the stress " << errors.stress
                << ", of the driving forces " << errors.drivingForce << " (tolerance " << stressTol
                << "), of the tangent dStress/dStrain " << errors.tangent << ", of the coupling tangents "
                << errors.coupling << " (tolerance " << stiffnessTol << ")\n"
                << std::endl;
      return false;
    }
    return true;
  }

  template std::vector< Eigen::Vector< double, 1 > > turbokreiselNonlocalPath< 1 >( double, int );
  template std::vector< Eigen::Vector< double, 6 > > turbokreiselNonlocalPath< 6 >( double, int );

  template GradientEnhancedTurbokreiselErrors measureTurbokreisel< 1 >(
    MaterialGradientEnhancedHypoElastic< 1 >&,
    const std::vector< Vector6d >&,
    const std::vector< Eigen::Vector< double, 1 > >&,
    double,
    NonlocalVariables,
    const std::vector< Matrix3d >& );
  template GradientEnhancedTurbokreiselErrors measureTurbokreisel< 6 >(
    MaterialGradientEnhancedHypoElastic< 6 >&,
    const std::vector< Vector6d >&,
    const std::vector< Eigen::Vector< double, 6 > >&,
    double,
    NonlocalVariables,
    const std::vector< Matrix3d >& );

  template bool spinTurbokreisel< 1 >( MaterialGradientEnhancedHypoElastic< 1 >&,
                                       const std::vector< Vector6d >&,
                                       const std::vector< Eigen::Vector< double, 1 > >&,
                                       double,
                                       double,
                                       double,
                                       NonlocalVariables,
                                       const std::vector< Matrix3d >& );
  template bool spinTurbokreisel< 6 >( MaterialGradientEnhancedHypoElastic< 6 >&,
                                       const std::vector< Vector6d >&,
                                       const std::vector< Eigen::Vector< double, 6 > >&,
                                       double,
                                       double,
                                       double,
                                       NonlocalVariables,
                                       const std::vector< Matrix3d >& );

} // namespace Marmot::Testing
