#include "Marmot/LinearElastic.h"
#include "Marmot/MarmotEquilibratedInterfaceMaterialHypoElastic.h"
#include "Marmot/MarmotMaterialHypoElasticFactory.h"
#include "Marmot/MarmotNumericalDifferentiation.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/MarmotTypedefs.h"
#include "Marmot/MarmotVoigt.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using namespace Marmot::Testing;

namespace {

  using EqMaterial = Marmot::Materials::EquilibratedInterfaceMaterialHypoElastic;

  using Vector9d          = Eigen::Matrix< double, 9, 1 >;
  using Vector21d         = Eigen::Matrix< double, 21, 1 >;
  using Matrix3dRowMajor  = Eigen::Matrix< double, 3, 3, Eigen::RowMajor >;
  using Matrix9dRowMajor  = Eigen::Matrix< double, 9, 9, Eigen::RowMajor >;
  using Matrix9x3RowMajor = Eigen::Matrix< double, 9, 3, Eigen::RowMajor >;
  using Matrix3x9RowMajor = Eigen::Matrix< double, 3, 9, Eigen::RowMajor >;
  using Matrix21dRowMajor = Eigen::Matrix< double, 21, 21, Eigen::RowMajor >;

  template < typename DerivedA, typename DerivedB >
  void assertMatrixNear( const Eigen::MatrixBase< DerivedA >& actual,
                         const Eigen::MatrixBase< DerivedB >& expected,
                         double                               tol,
                         const std::string&                   message )
  {
    throwExceptionOnFailure( actual.rows() == expected.rows() && actual.cols() == expected.cols(),
                             message + ": matrix shape mismatch." );

    const double err = ( actual - expected ).template lpNorm< Eigen::Infinity >();
    throwExceptionOnFailure( err < tol, message + ": max error = " + std::to_string( err ) );
  }

  /// All generalized outputs of one equilibrated interface stress update.
  struct EqResponse {
    Eigen::Vector3d   generalizedForce   = Eigen::Vector3d::Zero();
    Matrix3dRowMajor  surfaceStressPlus  = Matrix3dRowMajor::Zero();
    Matrix3dRowMajor  surfaceStressMinus = Matrix3dRowMajor::Zero();
    Matrix3dRowMajor  Q_ww               = Matrix3dRowMajor::Zero();
    Matrix3x9RowMajor Q_wAp              = Matrix3x9RowMajor::Zero();
    Matrix3x9RowMajor Q_wAm              = Matrix3x9RowMajor::Zero();
    Matrix9x3RowMajor Q_Apw              = Matrix9x3RowMajor::Zero();
    Matrix9dRowMajor  Q_ApAp             = Matrix9dRowMajor::Zero();
    Matrix9dRowMajor  Q_ApAm             = Matrix9dRowMajor::Zero();
    Matrix9x3RowMajor Q_Amw              = Matrix9x3RowMajor::Zero();
    Matrix9dRowMajor  Q_AmAp             = Matrix9dRowMajor::Zero();
    Matrix9dRowMajor  Q_AmAm             = Matrix9dRowMajor::Zero();
  };

  /// Zero connector: the faces coincide.
  const double noSeparation[3] = { 0., 0., 0. };

  void computeEqStress( EqMaterial&   material,
                        EqResponse&   response,
                        double*       stateVars,
                        const double* dU,
                        const double* dSurfaceStrain,
                        const double* normal,
                        const double* separation,
                        double        timeOld,
                        double        dT )
  {
    EqMaterial::State         state{ EqMaterial::Tensor3d( 0.0 ),
                             EqMaterial::Tensor33d( 0.0 ),
                             EqMaterial::Tensor33d( 0.0 ),
                             stateVars };
    EqMaterial::Tangents      tangents{ EqMaterial::Tensor33d( 0.0 ),
                                   EqMaterial::Tensor333d( 0.0 ),
                                   EqMaterial::Tensor333d( 0.0 ),
                                   EqMaterial::Tensor333d( 0.0 ),
                                   EqMaterial::Tensor3333d( 0.0 ),
                                   EqMaterial::Tensor3333d( 0.0 ),
                                   EqMaterial::Tensor333d( 0.0 ),
                                   EqMaterial::Tensor3333d( 0.0 ),
                                   EqMaterial::Tensor3333d( 0.0 ) };
    EqMaterial::Deformation   deformation{ EqMaterial::Tensor6d( dU ),
                                         EqMaterial::Tensor18d( dSurfaceStrain ),
                                         EqMaterial::Tensor3d( normal ),
                                         EqMaterial::Tensor3d( separation ) };
    EqMaterial::TimeIncrement timeIncrement{ timeOld, dT };

    material.computeStress( state, tangents, deformation, timeIncrement );

    response.generalizedForce   = Marmot::Math::Tensors::mapEigenToFastor( state.generalizedForce );
    response.surfaceStressPlus  = Marmot::Math::Tensors::mapEigenToFastor( state.surfaceStressPlus );
    response.surfaceStressMinus = Marmot::Math::Tensors::mapEigenToFastor( state.surfaceStressMinus );
    response.Q_ww               = Marmot::Math::Tensors::mapEigenToFastor( tangents.Q_ww );
    response.Q_wAp              = Marmot::Math::Tensors::mapEigenToFastor( tangents.Q_wAp );
    response.Q_wAm              = Marmot::Math::Tensors::mapEigenToFastor( tangents.Q_wAm );
    response.Q_Apw              = Eigen::Map< const Matrix9x3RowMajor >( tangents.Q_Apw.data() );
    response.Q_ApAp             = Marmot::Math::Tensors::mapEigenToFastor( tangents.Q_ApAp );
    response.Q_ApAm             = Marmot::Math::Tensors::mapEigenToFastor( tangents.Q_ApAm );
    response.Q_Amw              = Eigen::Map< const Matrix9x3RowMajor >( tangents.Q_Amw.data() );
    response.Q_AmAp             = Marmot::Math::Tensors::mapEigenToFastor( tangents.Q_AmAp );
    response.Q_AmAm             = Marmot::Math::Tensors::mapEigenToFastor( tangents.Q_AmAm );
  }

  Eigen::VectorXd makeInitializedStateVars( EqMaterial& material )
  {
    Eigen::VectorXd stateVars = Eigen::VectorXd::Zero( material.getNumberOfRequiredStateVars() );
    material.initializeYourself( stateVars.data(), static_cast< int >( stateVars.size() ) );
    return stateVars;
  }

  EqResponse evaluateVirginResponse( EqMaterial&   material,
                                     const double* dU,
                                     const double* dSurfaceStrain,
                                     const double* normal,
                                     const double* separation )
  {
    EqResponse      response;
    Eigen::VectorXd stateVars = makeInitializedStateVars( material );
    computeEqStress( material, response, stateVars.data(), dU, dSurfaceStrain, normal, separation, 0.0, 1.0 );
    return response;
  }

  Vector9d flattenRowMajor( const Matrix3dRowMajor& tensor )
  {
    return Eigen::Map< const Vector9d >( tensor.data() );
  }

  /// The generalized stress p = ( f, S+, S- ) of a response.
  Vector21d generalizedStress( const EqResponse& response )
  {
    Vector21d p;
    p.segment< 3 >( 0 )  = response.generalizedForce;
    p.segment< 9 >( 3 )  = flattenRowMajor( response.surfaceStressPlus );
    p.segment< 9 >( 12 ) = flattenRowMajor( response.surfaceStressMinus );
    return p;
  }

  /// The condensed tangent of a response, assembled over x = ( w, A+, A- ).
  Matrix21dRowMajor condensedTangent( const EqResponse& response )
  {
    Matrix21dRowMajor K;
    K.block< 3, 3 >( 0, 0 )   = response.Q_ww;
    K.block< 3, 9 >( 0, 3 )   = response.Q_wAp;
    K.block< 3, 9 >( 0, 12 )  = response.Q_wAm;
    K.block< 9, 3 >( 3, 0 )   = response.Q_Apw;
    K.block< 9, 9 >( 3, 3 )   = response.Q_ApAp;
    K.block< 9, 9 >( 3, 12 )  = response.Q_ApAm;
    K.block< 9, 3 >( 12, 0 )  = response.Q_Amw;
    K.block< 9, 9 >( 12, 3 )  = response.Q_AmAp;
    K.block< 9, 9 >( 12, 12 ) = response.Q_AmAm;
    return K;
  }

  /**
   * For a fixed increment, reconstruct t+ and t- from the COMMITTED generalized state (f, S+, S-) and assert
   * that the traction equilibrium holds to tight tolerance: sigma^s = (S^s + f (x) d_tau) / sideThickness,
   * t^s = sigma^s n.
   */
  void assertTractionEquilibrium( const EqResponse&      response,
                                  const Eigen::Vector3d& normal,
                                  const Eigen::Vector3d& dTangential,
                                  double                 sideThickness,
                                  const std::string&     context )
  {
    const Matrix3dRowMajor sigmaPlus = ( response.surfaceStressPlus +
                                         response.generalizedForce * dTangential.transpose() ) /
                                       sideThickness;
    const Matrix3dRowMajor sigmaMinus = ( response.surfaceStressMinus +
                                          response.generalizedForce * dTangential.transpose() ) /
                                        sideThickness;

    const Eigen::Vector3d tPlus  = sigmaPlus * normal;
    const Eigen::Vector3d tMinus = sigmaMinus * normal;
    const double          scale  = std::max( 1.0, 0.5 * ( tPlus.norm() + tMinus.norm() ) );

    throwExceptionOnFailure( ( tPlus - tMinus ).norm() < 1e-8 * scale,
                             context + ": traction equilibrium t+ == t- violated, |t+-t-| = " +
                               std::to_string( ( tPlus - tMinus ).norm() ) );
  }

  template < typename Callable >
  bool throwsInvalidArgument( Callable&& call )
  {
    try {
      call();
    }
    catch ( const std::invalid_argument& ) {
      return true;
    }
    return false;
  }

  void testConstructionAndGeometryThrow()
  {
    const double tooFewProperties[2] = { 1e5, 0.3 };
    throwExceptionOnFailure( throwsInvalidArgument(
                               [&] { EqMaterial material( "LINEARELASTIC", tooFewProperties, 2, 1 ); } ),
                             "Construction with fewer than three properties must throw." );

    const double zeroThickness[3] = { 1e5, 0.3, 0.0 };
    throwExceptionOnFailure( throwsInvalidArgument(
                               [&] { EqMaterial material( "LINEARELASTIC", zeroThickness, 3, 1 ); } ),
                             "Construction with h = 0 must throw." );

    const double properties[3] = { 1e5, 0.3, 0.01 };
    throwExceptionOnFailure( throwsInvalidArgument(
                               [&] { EqMaterial material( "NOT_A_REGISTERED_MATERIAL", properties, 3, 1 ); } ),
                             "Construction with an unregistered base material must throw." );

    EqMaterial material( "LINEARELASTIC", properties, 3, 1 );

    const double dU[6]              = { 1e-4, 0., 0., 0., 0., 0. };
    const double dSurfaceStrain[18] = { 0. };

    const double zeroNormal[3] = { 0., 0., 0. };
    throwExceptionOnFailure( throwsInvalidArgument( [&] {
                               evaluateVirginResponse( material, dU, dSurfaceStrain, zeroNormal, noSeparation );
                             } ),
                             "A zero interface normal must throw." );

    // the connector points against the normal
    const double normal[3]    = { 0., 0., 1. };
    const double backwards[3] = { 0., 0., -0.02 };
    throwExceptionOnFailure( throwsInvalidArgument(
                               [&] { evaluateVirginResponse( material, dU, dSurfaceStrain, normal, backwards ); } ),
                             "A connector without a positive normal component must throw." );
  }

  void testDensityDelegation()
  {
    const double interfaceProperties[9] = { 1e8, 0.3, 0.01, 2e7, 0.25, 6., 1e-4, 1., 2400. };
    EqMaterial   material( "LINEARVISCOELASTICWIECHERT", interfaceProperties, 9, 1 );

    throwExceptionOnFailure( checkIfEqual( material.getDensity(), interfaceProperties[8] ),
                             "Equilibrated interface density delegation failed." );
  }

  void testCoincidentFacesAreAZeroConnector()
  {
    // A zero connector means coincident faces: the normal separation is the thickness h and the tangential
    // separation vanishes, the same as a connector of length h along the normal.
    const double h                      = 0.01;
    const double interfaceProperties[3] = { 1e5, 0.3, h };
    const double n[3]                   = { 0.6, 0.0, 0.8 };
    const double alongNormal[3]         = { h * 0.6, 0.0, h * 0.8 };

    EqMaterial material( "LINEARELASTIC", interfaceProperties, 3, 1 );

    const double dU[6]              = { 1.2e-4, -0.4e-4, 2.0e-4, 0.3e-4, 0.5e-4, -0.6e-4 };
    const double dSurfaceStrain[18] = { 1.0e-4,
                                        -2.0e-4,
                                        0.5e-4,
                                        0.8e-4,
                                        1.5e-4,
                                        -0.7e-4,
                                        0.3e-4,
                                        -1.1e-4,
                                        0.9e-4,
                                        -0.4e-4,
                                        0.9e-4,
                                        -0.2e-4,
                                        0.6e-4,
                                        -1.0e-4,
                                        0.3e-4,
                                        -0.8e-4,
                                        0.2e-4,
                                        0.5e-4 };

    const EqResponse coincident = evaluateVirginResponse( material, dU, dSurfaceStrain, n, noSeparation );
    const EqResponse connected  = evaluateVirginResponse( material, dU, dSurfaceStrain, n, alongNormal );

    assertMatrixNear( generalizedStress( coincident ),
                      generalizedStress( connected ),
                      1e-9 * generalizedStress( coincident ).lpNorm< Eigen::Infinity >(),
                      "Coincident faces must give the response of a connector of length h along the normal" );
    assertMatrixNear( condensedTangent( coincident ),
                      condensedTangent( connected ),
                      1e-9 * condensedTangent( coincident ).lpNorm< Eigen::Infinity >(),
                      "Coincident faces must give the tangent of a connector of length h along the normal" );
  }

  /// A+ == A- and identical (virgin) material state on both sides must give a converged internal jump z == 0.
  void testUniformSidesGiveZeroInternalJump()
  {
    const double interfaceProperties[3] = { 1e5, 0.3, 0.01 };
    const double normal[3]              = { 0., 0., 1. };

    EqMaterial material( "LINEARELASTIC", interfaceProperties, 3, 1 );

    const double surfaceGradient[9] = { 1.0e-4, -2.0e-4, 0.5e-4, 0.8e-4, 1.5e-4, -0.7e-4, 0.3e-4, -1.1e-4, 0.9e-4 };
    double       dSurfaceStrain[18];
    std::copy( surfaceGradient, surfaceGradient + 9, dSurfaceStrain );
    std::copy( surfaceGradient, surfaceGradient + 9, dSurfaceStrain + 9 );
    const double dU[6] = { 1.2e-4, -0.4e-4, 2.0e-4, 0.3e-4, 0.5e-4, -0.6e-4 };

    Eigen::VectorXd stateVars = makeInitializedStateVars( material );
    EqResponse      response;
    computeEqStress( material, response, stateVars.data(), dU, dSurfaceStrain, normal, noSeparation, 0.0, 1.0 );

    const double* z = material.getStateView( "normalGradientJumpIncrement", stateVars.data() ).stateLocation;
    throwExceptionOnFailure( std::abs( z[0] ) < 1e-10 && std::abs( z[1] ) < 1e-10 && std::abs( z[2] ) < 1e-10,
                             "Uniform-side loading should converge to a zero internal normal-gradient jump." );

    assertMatrixNear( response.surfaceStressPlus,
                      response.surfaceStressMinus,
                      1e-8 * response.surfaceStressPlus.lpNorm< Eigen::Infinity >(),
                      "Uniform-side loading should give identical surfaceStressPlus/Minus" );
  }

  /// Geometry of the skewed interface used by several tests.
  struct SkewedInterface {
    double          h           = 0.01;
    double          ell         = 0.025;
    Eigen::Vector3d n           = Eigen::Vector3d( 0.6, 0.0, 0.8 );
    Eigen::Vector3d dTangential = 0.004 * Eigen::Vector3d( 0.8, 0.0, -0.6 ) + 0.003 * Eigen::Vector3d( 0.0, 1.0, 0.0 );
    Eigen::Vector3d separation  = ell * n + dTangential;
  };

  void testTractionEquilibriumElasticSkewed()
  {
    const SkewedInterface geometry;
    const double          interfaceProperties[3] = { 1e5, 0.3, geometry.h };

    EqMaterial material( "LINEARELASTIC", interfaceProperties, 3, 1 );

    const double dU[6]     = { 1.2e-4, -0.4e-4, 2.0e-4, 0.3e-4, 0.5e-4, -0.6e-4 };
    const double aPlus[9]  = { 1.0e-4, -2.0e-4, 0.5e-4, 0.8e-4, 1.5e-4, -0.7e-4, 0.3e-4, -1.1e-4, 0.9e-4 };
    const double aMinus[9] = { -0.4e-4, 0.9e-4, -0.2e-4, 0.6e-4, -1.0e-4, 0.3e-4, -0.8e-4, 0.2e-4, 0.5e-4 };
    double       dSurfaceStrain[18];
    std::copy( aPlus, aPlus + 9, dSurfaceStrain );
    std::copy( aMinus, aMinus + 9, dSurfaceStrain + 9 );

    const EqResponse response = evaluateVirginResponse( material,
                                                        dU,
                                                        dSurfaceStrain,
                                                        geometry.n.data(),
                                                        geometry.separation.data() );
    assertTractionEquilibrium( response,
                               geometry.n,
                               geometry.dTangential,
                               0.5 * geometry.h,
                               "Elastic skewed equilibrium" );
  }

  /**
   * The generalized stress determines the stress of each face, sigma+- = ( S+- + f (x) d_tau / 2 ) / ( h / 2 ), as
   * the documentation states. The committed stress of a face, which the material keeps in its state, is that stress.
   */
  void testFaceStressesFollowFromTheGeneralizedStress()
  {
    const SkewedInterface geometry;
    const double          interfaceProperties[3] = { 1e5, 0.3, geometry.h };

    EqMaterial material( "LINEARELASTIC", interfaceProperties, 3, 1 );

    const double dU[6]     = { 1.2e-4, -0.4e-4, 2.0e-4, 0.3e-4, 0.5e-4, -0.6e-4 };
    const double aPlus[9]  = { 1.0e-4, -2.0e-4, 0.5e-4, 0.8e-4, 1.5e-4, -0.7e-4, 0.3e-4, -1.1e-4, 0.9e-4 };
    const double aMinus[9] = { -0.4e-4, 0.9e-4, -0.2e-4, 0.6e-4, -1.0e-4, 0.3e-4, -0.8e-4, 0.2e-4, 0.5e-4 };
    double       dSurfaceStrain[18];
    std::copy( aPlus, aPlus + 9, dSurfaceStrain );
    std::copy( aMinus, aMinus + 9, dSurfaceStrain + 9 );

    Eigen::VectorXd stateVars = makeInitializedStateVars( material );
    EqResponse      response;
    computeEqStress( material,
                     response,
                     stateVars.data(),
                     dU,
                     dSurfaceStrain,
                     geometry.n.data(),
                     geometry.separation.data(),
                     0.0,
                     1.0 );

    for ( const auto& [name, S] : { std::pair{ "stressPlus", response.surfaceStressPlus },
                                    std::pair{ "stressMinus", response.surfaceStressMinus } } ) {
      const Matrix3dRowMajor recovered = ( S + 0.5 * response.generalizedForce * geometry.dTangential.transpose() ) /
                                         ( 0.5 * geometry.h );
      const Marmot::Math::Vector6d committedVoigt = Eigen::Map< const Marmot::Math::Vector6d >(
        material.getStateView( name, stateVars.data() ).stateLocation );
      const Eigen::Matrix3d committed = Marmot::ContinuumMechanics::Voigt::voigtToStress( committedVoigt );

      assertMatrixNear( recovered,
                        committed,
                        1e-10 * std::max( 1.0, committed.lpNorm< Eigen::Infinity >() ),
                        std::string( name ) + " recovered from the generalized stress" );
    }
  }

  /**
   * Drive the two sides to divergent von Mises plastic histories (different prior loading on A+ and A-), so that
   * C+ != C- at the state under test, then verify that the traction equilibrium still holds after the second
   * increment and that the cross blocks of the condensed tangent are clearly nonzero.
   */
  void testTractionEquilibriumAndNonzeroCrossBlocksPlastic()
  {
    const SkewedInterface geometry;
    const double          interfaceProperties[8] = { 210000., 0.3, geometry.h, 20., 200., 5., 10., 2400. };

    EqMaterial material( "VONMISES", interfaceProperties, 8, 1 );

    // strongly asymmetric first increment: A+ large, A- small. It is plastic on both faces, and small enough
    // for the return mapping of the von Mises model to converge.
    const double historyScale     = 0.3;
    const double historyDU[6]     = { 2.0e-3, -0.5e-3, 3.0e-3, 0.2e-3, 0.3e-3, -0.4e-3 };
    const double historyAPlus[9]  = { 8.0e-3, -6.0e-3, 4.0e-3, 5.0e-3, 7.0e-3, -3.0e-3, 2.0e-3, -5.0e-3, 6.0e-3 };
    const double historyAMinus[9] = { 0.2e-3, -0.1e-3, 0.05e-3, 0.1e-3, 0.15e-3, -0.05e-3, 0.05e-3, -0.1e-3, 0.1e-3 };
    double       historyScaledDU[6];
    double       historyDSurfaceStrain[18];
    for ( int i = 0; i < 6; ++i )
      historyScaledDU[i] = historyScale * historyDU[i];
    for ( int i = 0; i < 9; ++i ) {
      historyDSurfaceStrain[i]     = historyScale * historyAPlus[i];
      historyDSurfaceStrain[9 + i] = historyScale * historyAMinus[i];
    }

    Eigen::VectorXd stateVars = makeInitializedStateVars( material );
    EqResponse      response;
    computeEqStress( material,
                     response,
                     stateVars.data(),
                     historyScaledDU,
                     historyDSurfaceStrain,
                     geometry.n.data(),
                     geometry.separation.data(),
                     0.0,
                     1.0 );

    const double dU[6]     = { 0.3e-3, -0.1e-3, 0.4e-3, 0.05e-3, 0.05e-3, -0.05e-3 };
    const double aPlus[9]  = { 0.5e-3, -0.3e-3, 0.2e-3, 0.3e-3, 0.4e-3, -0.2e-3, 0.1e-3, -0.3e-3, 0.3e-3 };
    const double aMinus[9] = { 0.05e-3, -0.02e-3, 0.01e-3, 0.02e-3, 0.03e-3, -0.01e-3, 0.01e-3, -0.02e-3, 0.02e-3 };
    double       dSurfaceStrain[18];
    std::copy( aPlus, aPlus + 9, dSurfaceStrain );
    std::copy( aMinus, aMinus + 9, dSurfaceStrain + 9 );

    computeEqStress( material,
                     response,
                     stateVars.data(),
                     dU,
                     dSurfaceStrain,
                     geometry.n.data(),
                     geometry.separation.data(),
                     1.0,
                     1.0 );

    assertTractionEquilibrium( response,
                               geometry.n,
                               geometry.dTangential,
                               0.5 * geometry.h,
                               "Plastic divergent-history equilibrium" );

    const double crossNorm = std::max( response.Q_ApAm.lpNorm< Eigen::Infinity >(),
                                       response.Q_AmAp.lpNorm< Eigen::Infinity >() );
    const double diagNorm  = std::max( response.Q_ApAp.lpNorm< Eigen::Infinity >(),
                                      response.Q_AmAm.lpNorm< Eigen::Infinity >() );
    throwExceptionOnFailure( crossNorm > 1e-3 * diagNorm,
                             "With divergent plastic histories (C+ != C-), the condensed cross blocks "
                             "d(S+)/d(A-) and d(S-)/d(A+) should be clearly nonzero." );
  }

  /**
   * Perturb all 21 external variables (w, A+, A-) and compare every analytic condensed tangent block against a
   * central finite difference, re-solving the local traction-equilibrium problem at each perturbation.
   */
  void testFullCondensedTangentMatchesFiniteDifference()
  {
    const SkewedInterface geometry;
    const double          interfaceProperties[3] = { 1e5, 0.3, geometry.h };

    EqMaterial material( "LINEARELASTIC", interfaceProperties, 3, 1 );

    double dU[6]              = { 1.2e-4, -0.4e-4, 2.0e-4, 0.3e-4, 0.5e-4, -0.6e-4 };
    double dSurfaceStrain[18] = { 1.0e-4,
                                  -2.0e-4,
                                  0.5e-4,
                                  0.8e-4,
                                  1.5e-4,
                                  -0.7e-4,
                                  0.3e-4,
                                  -1.1e-4,
                                  0.9e-4,
                                  -0.4e-4,
                                  0.9e-4,
                                  -0.2e-4,
                                  0.6e-4,
                                  -1.0e-4,
                                  0.3e-4,
                                  -0.8e-4,
                                  0.2e-4,
                                  0.5e-4 };

    const EqResponse analytic = evaluateVirginResponse( material,
                                                        dU,
                                                        dSurfaceStrain,
                                                        geometry.n.data(),
                                                        geometry.separation.data() );

    // the generalized stress as a function of a perturbation of x = (w, A+, A-)
    auto perturbedStress = [&]( const Eigen::VectorXd& dx ) -> Eigen::VectorXd {
      double dUp[6];
      double dSp[18];
      std::copy( dU, dU + 6, dUp );
      std::copy( dSurfaceStrain, dSurfaceStrain + 18, dSp );
      // w = du+ - du-: perturbing du+ alone changes w by exactly dx
      for ( int i = 0; i < 3; ++i )
        dUp[i] += dx( i );
      for ( int i = 0; i < 18; ++i )
        dSp[i] += dx( 3 + i );
      return generalizedStress(
        evaluateVirginResponse( material, dUp, dSp, geometry.n.data(), geometry.separation.data() ) );
    };

    // The relative step of the default, the cubic root of eps (6e-6), crosses the yield surface in the plastic
    // cases and leaves errors of 1e-4.
    constexpr double finiteDifferenceStep = 1e-7;
    const Matrix21dRowMajor
      KFiniteDifference = Marmot::Math::Differentiation::Numerical::centralDifference( perturbedStress,
                                                                                       Eigen::VectorXd::Zero( 21 ),
                                                                                       finiteDifferenceStep );

    const double relTol = 1e-6 * std::max( 1.0, KFiniteDifference.lpNorm< Eigen::Infinity >() );
    assertMatrixNear( condensedTangent( analytic ),
                      KFiniteDifference,
                      relTol,
                      "Full 21x21 condensed tangent does not match the finite difference" );
  }

  /// Linear elastic material that records the characteristic element length it is evaluated with.
  class LengthRecordingElastic : public Marmot::Materials::LinearElastic {
  public:
    using Marmot::Materials::LinearElastic::LinearElastic;

    /// the lengths of all evaluations
    static std::vector< double >& evaluatedLengths()
    {
      static std::vector< double > lengths;
      return lengths;
    }

    void computeStress( state3D&                      state,
                        Marmot::Math::Matrix6d&       dStressDDStrain,
                        const Marmot::Math::Vector6d& dStrain,
                        const timeInfo&               timeInfo ) const override
    {
      evaluatedLengths().push_back( characteristicElementLength );
      Marmot::Materials::LinearElastic::computeStress( state, dStressDDStrain, dStrain, timeInfo );
    }
  };

  /// The base materials of both faces have to receive the characteristic length of the quadrature point, as the
  /// regularization of softening base materials depends on it.
  void testCharacteristicLengthReachesBothFaces()
  {
    static const bool
      registered = Marmot::Registry::MaterialHypoElasticFactory::registerMaterial< LengthRecordingElastic >(
        "LENGTHRECORDINGELASTIC" );
    throwExceptionOnFailure( registered, "The recording material could not be registered." );

    const double interfaceProperties[3] = { 1e5, 0.3, 0.01 };
    EqMaterial   material( "LENGTHRECORDINGELASTIC", interfaceProperties, 3, 1 );

    material.setCharacteristicElementLength( 0.37 );
    throwExceptionOnFailure( checkIfEqual( material.characteristicElementLength, 0.37 ),
                             "The material must keep the characteristic length." );

    const double normal[3]          = { 0., 0., 1. };
    const double dU[6]              = { 1e-4, 0., 0., 0., 0., 0. };
    const double dSurfaceStrain[18] = { 0. };

    LengthRecordingElastic::evaluatedLengths().clear();
    evaluateVirginResponse( material, dU, dSurfaceStrain, normal, noSeparation );

    // the local solve evaluates both faces, at least once each
    const auto& lengths = LengthRecordingElastic::evaluatedLengths();
    throwExceptionOnFailure( lengths.size() >= 2 && lengths.size() % 2 == 0,
                             "Both faces must be evaluated, and equally often." );
    throwExceptionOnFailure( std::all_of( lengths.begin(),
                                          lengths.end(),
                                          []( double length ) { return length == 0.37; } ),
                             "Every evaluation of the base materials must see the characteristic length." );
  }

  /// A state name with the suffix Plus or Minus is the state variable of the base material of that face, unless the
  /// interface has a state variable of that name.
  void testStateViewsOfTheFaces()
  {
    const double          properties[8] = { 210000., 0.3, 0.2, 120., 2100., 20., 20., 2400. };
    EqMaterial            material( "VONMISES", properties, 8, 1 );
    std::vector< double > stateVars( material.getNumberOfRequiredStateVars(), 0.0 );
    material.initializeYourself( stateVars.data(), static_cast< int >( stateVars.size() ) );

    const auto plus   = material.getStateView( "kappaPlus", stateVars.data() );
    const auto minus  = material.getStateView( "kappaMinus", stateVars.data() );
    const auto jump   = material.getStateView( "normalGradientJumpIncrement", stateVars.data() );
    const auto stress = material.getStateView( "stressPlus", stateVars.data() );
    throwExceptionOnFailure( plus.stateSize == 1 && minus.stateSize == 1 && jump.stateSize == 3 &&
                               stress.stateSize == 6,
                             "The state views have the sizes of the state variables." );
    throwExceptionOnFailure( plus.stateLocation ==
                                 material.stateLayout.getPtr( stateVars.data(), "materialStateVarsPlus" ) &&
                               minus.stateLocation ==
                                 material.stateLayout.getPtr( stateVars.data(), "materialStateVarsMinus" ),
                             "kappaPlus and kappaMinus are the hardening variables of the faces + and -." );
    throwExceptionOnFailure( stress.stateLocation == material.stateLayout.getPtr( stateVars.data(), "stressPlus" ),
                             "stressPlus is the committed stress of the face +, a state variable of the interface." );
  }

} // namespace

int main()
{
  std::vector< std::function< void() > > tests = { testConstructionAndGeometryThrow,
                                                   testDensityDelegation,
                                                   testCoincidentFacesAreAZeroConnector,
                                                   testUniformSidesGiveZeroInternalJump,
                                                   testTractionEquilibriumElasticSkewed,
                                                   testFaceStressesFollowFromTheGeneralizedStress,
                                                   testTractionEquilibriumAndNonzeroCrossBlocksPlastic,
                                                   testFullCondensedTangentMatchesFiniteDifference,
                                                   testCharacteristicLengthReachesBothFaces,
                                                   testStateViewsOfTheFaces };
  executeTestsAndCollectExceptions( tests );
  return 0;
}
