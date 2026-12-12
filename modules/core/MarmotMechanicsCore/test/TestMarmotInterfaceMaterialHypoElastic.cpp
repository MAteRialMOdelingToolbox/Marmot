#include "Marmot/MarmotElasticity.h"
#include "Marmot/MarmotInterfaceMaterialHelperFunctions.h"
#include "Marmot/MarmotInterfaceMaterialHypoElastic.h"
#include "Marmot/MarmotMaterialHypoElasticFactory.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/MarmotVoigt.h"

#include <Eigen/Dense>

#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

using namespace Marmot::Math::Tensors::FastorTensors;
using namespace Fastor;

using namespace Marmot::Testing;

namespace {

  struct InterfaceResponse {
    Eigen::Vector3d force = Eigen::Vector3d::Zero();
    Eigen::Matrix< double, 3, 3, Eigen::RowMajor >
                    surfaceStress = Eigen::Matrix< double, 3, 3, Eigen::RowMajor >::Zero();
    Eigen::VectorXd Q             = Eigen::VectorXd::Zero( 9 );
    Eigen::VectorXd Z             = Eigen::VectorXd::Zero( 81 );
    Eigen::VectorXd H             = Eigen::VectorXd::Zero( 27 );
    Eigen::VectorXd Y             = Eigen::VectorXd::Zero( 81 );
  };

  std::unique_ptr< Marmot::Materials::MaterialHypoElastic > createBulkMaterial( const std::string& materialName,
                                                                                const double*      properties,
                                                                                int                nProperties )
  {
    return std::unique_ptr< Marmot::Materials::MaterialHypoElastic >(
      Marmot::Registry::MaterialHypoElasticFactory::createMaterial( materialName, properties, nProperties, 1 ) );
  }

  void computeInterfaceStress( Marmot::Materials::InterfaceMaterialHypoElastic& interfaceMaterial,
                               InterfaceResponse&                               response,
                               double*                                          stateVars,
                               const double*                                    dU,
                               const double*                                    dSurfaceStrain,
                               const double*                                    normal,
                               double                                           timeOld,
                               double                                           dT )
  {
    using Material = Marmot::Materials::InterfaceMaterialHypoElastic;

    Material::State         state{ Material::Tensor3d( response.force.data() ),
                           Material::Tensor33d( response.surfaceStress.data() ),
                           stateVars };
    Material::Tangents      tangents{ Material::Tensor33d( 0.0 ),
                                 Material::Tensor3333d( 0.0 ),
                                 Material::Tensor333d( 0.0 ),
                                 Material::Tensor3333d( 0.0 ) };
    Material::Deformation   deformation{ Material::Tensor6d( dU ),
                                       Material::Tensor18d( dSurfaceStrain ),
                                       Material::Tensor3d( normal ) };
    Material::TimeIncrement timeIncrement{ timeOld, dT };

    interfaceMaterial.computeStress( state, tangents, deformation, timeIncrement );

    response.force         = Marmot::Math::Tensors::mapEigenToFastor( state.force );
    response.surfaceStress = Marmot::Math::Tensors::mapEigenToFastor( state.surfaceStress );
    response.Q             = Eigen::Map< const Eigen::VectorXd >( tangents.Q_ij.data(), 9 );
    response.Z             = Eigen::Map< const Eigen::VectorXd >( tangents.Z_ijkl.data(), 81 );
    response.H             = Eigen::Map< const Eigen::VectorXd >( tangents.H_ijk.data(), 27 );
    response.Y             = Eigen::Map< const Eigen::VectorXd >( tangents.Y_ijkl.data(), 81 );
  }

  void testGenericInterfaceAgainstBulkMaterial( const std::string& materialName,
                                                const double*      interfaceProperties,
                                                int                nInterfaceProperties,
                                                const double*      bulkProperties,
                                                int                nBulkProperties )
  {
    constexpr double h         = 0.01;
    const double     normal[3] = { 0., 0., 1. };

    auto interfaceMaterial = std::make_unique< Marmot::Materials::InterfaceMaterialHypoElastic >( materialName,
                                                                                                  interfaceProperties,
                                                                                                  nInterfaceProperties,
                                                                                                  1 );
    auto bulkMaterial      = createBulkMaterial( materialName, bulkProperties, nBulkProperties );

    Eigen::VectorXd interfaceStateVars( interfaceMaterial->getNumberOfRequiredStateVars() );
    Eigen::VectorXd bulkStateVars( bulkMaterial->getNumberOfRequiredStateVars() );
    interfaceMaterial->initializeYourself( interfaceStateVars.data(), static_cast< int >( interfaceStateVars.size() ) );
    bulkMaterial->initializeYourself( bulkStateVars.data(), static_cast< int >( bulkStateVars.size() ) );

    InterfaceResponse      interfaceResponse;
    Marmot::Math::Vector6d bulkStress = Marmot::Math::Vector6d::Zero();

    struct Increment {
      double dT;
      double jumpY;
      double surfaceShear;
    };
    const std::vector< Increment > increments = {
      { 0.01, 1e-4, 2e-4 },
      { 10.0, 0.0, 0.0 },
    };

    double timeOld = 0.0;
    for ( const auto& increment : increments ) {
      const double dU[6]              = { 0., increment.jumpY, 0., 0., 0., 0. };
      const double dSurfaceStrain[18] = { 0.,
                                          increment.surfaceShear,
                                          0.,
                                          increment.surfaceShear,
                                          0.,
                                          0.,
                                          0.,
                                          0.,
                                          0.,
                                          0.,
                                          increment.surfaceShear,
                                          0.,
                                          increment.surfaceShear,
                                          0.,
                                          0.,
                                          0.,
                                          0.,
                                          0. };

      computeInterfaceStress( *interfaceMaterial,
                              interfaceResponse,
                              interfaceStateVars.data(),
                              dU,
                              dSurfaceStrain,
                              normal,
                              timeOld,
                              increment.dT );

      Marmot::Math::Vector6d bulkStrainIncrement = Marmot::Math::Vector6d::Zero();
      bulkStrainIncrement[3]                     = 2. * increment.surfaceShear;
      bulkStrainIncrement[5]                     = increment.jumpY / h;

      Marmot::Math::Matrix6d                          bulkTangent = Marmot::Math::Matrix6d::Zero();
      Marmot::Materials::MaterialHypoElastic::state3D bulkState{ bulkStress, 0.0, 0.0, bulkStateVars.data() };
      bulkMaterial->computeStress( bulkState,
                                   bulkTangent,
                                   bulkStrainIncrement,
                                   { timeOld + increment.dT, increment.dT } );
      bulkStress = bulkState.stress;

      const Eigen::Matrix3d expectedStress = Marmot::ContinuumMechanics::Voigt::voigtToStress( bulkStress );
      const Eigen::Vector3d expectedForce  = expectedStress * Eigen::Vector3d::UnitZ();

      throwExceptionOnFailure( checkIfEqual< double >( interfaceResponse.force, expectedForce, 1e-10 ),
                               materialName + ": interface force does not match bulk stress." );
      throwExceptionOnFailure( checkIfEqual< double >( interfaceResponse.surfaceStress, h * expectedStress, 1e-10 ),
                               materialName + ": interface surface stress does not match bulk stress." );
      const auto baseStateView = interfaceMaterial->getStateView( "baseMaterialStateVars", interfaceStateVars.data() );
      const Eigen::VectorXd baseStateVars = Eigen::Map< const Eigen::VectorXd >( baseStateView.stateLocation,
                                                                                 baseStateView.stateSize );
      throwExceptionOnFailure( checkIfEqual< double >( baseStateVars, bulkStateVars, 1e-10 ),
                               materialName + ": interface state variables do not match bulk state variables." );

      const Marmot::Math::Tensors::FastorTensors::Tensor3d normalTensor( normal );
      auto [expectedZ, expectedQ, expectedH, expectedY] = Marmot::Materials::InterfaceMaterialHelperFunctions::
        calculateInterfaceMaterialParameters( normalTensor, bulkTangent );

      throwExceptionOnFailure( checkIfEqual< double >( interfaceResponse.Q,
                                                       ( 1. / h ) *
                                                         Eigen::Map< const Eigen::VectorXd >( expectedQ.data(), 9 ),
                                                       1e-10 ),
                               materialName + ": Q tangent mismatch." );
      throwExceptionOnFailure( checkIfEqual< double >( interfaceResponse.Z,
                                                       h * Eigen::Map< const Eigen::VectorXd >( expectedZ.data(), 81 ),
                                                       1e-10 ),
                               materialName + ": Z tangent mismatch." );
      throwExceptionOnFailure( checkIfEqual< double >( interfaceResponse.H,
                                                       Eigen::Map< const Eigen::VectorXd >( expectedH.data(), 27 ),
                                                       1e-10 ),
                               materialName + ": H tangent mismatch." );
      throwExceptionOnFailure( checkIfEqual< double >( interfaceResponse.Y,
                                                       h * Eigen::Map< const Eigen::VectorXd >( expectedY.data(), 81 ),
                                                       1e-10 ),
                               materialName + ": Y tangent mismatch." );

      timeOld += increment.dT;
    }
  }

  void testGenericVonMisesInterface()
  {
    const double interfaceProperties[8] = { 1e5, 0.3, 0.01, 100., 10., 0., 1., 2400. };
    const double bulkProperties[7]      = { 1e5, 0.3, 100., 10., 0., 1., 2400. };
    testGenericInterfaceAgainstBulkMaterial( "VONMISES", interfaceProperties, 8, bulkProperties, 7 );
  }

  void testGenericLinearElasticInterface()
  {
    const double interfaceProperties[3] = { 1e5, 0.3, 0.01 };
    const double bulkProperties[2]      = { 1e5, 0.3 };
    testGenericInterfaceAgainstBulkMaterial( "LINEARELASTIC", interfaceProperties, 3, bulkProperties, 2 );
  }

  void testGenericKelvinChainInterface()
  {
    const double interfaceProperties[8] = { 2e5, 0.2, 0.01, 0.5, 0.1, 10., 0.0001, 1. };
    const double bulkProperties[7]      = { 2e5, 0.2, 0.5, 0.1, 10., 0.0001, 1. };
    testGenericInterfaceAgainstBulkMaterial( "LINEARVISCOELASTICPOWERLAW", interfaceProperties, 8, bulkProperties, 7 );
  }

  void testGenericWiechertInterface()
  {
    const double interfaceProperties[9] = { 1e8, 0.3, 0.01, 2e7, 0.25, 6., 1e-4, 1., 2400. };
    const double bulkProperties[8]      = { 1e8, 0.3, 2e7, 0.25, 6., 1e-4, 1., 2400. };
    testGenericInterfaceAgainstBulkMaterial( "LINEARVISCOELASTICWIECHERT", interfaceProperties, 9, bulkProperties, 8 );

    auto interfaceMaterial = std::make_unique<
      Marmot::Materials::InterfaceMaterialHypoElastic >( "LINEARVISCOELASTICWIECHERT", interfaceProperties, 9, 1 );
    throwExceptionOnFailure( checkIfEqual( interfaceMaterial->getDensity(), interfaceProperties[8] ),
                             "Generic Wiechert interface density delegation failed." );
  }

  void testInterfaceMaterialRejectsInvalidInput()
  {
    // E and nu alone are not enough: the interface thickness h is the third required property
    const double tooFewProperties[2] = { 1e5, 0.3 };
    bool         rejectedProperties  = false;
    try {
      Marmot::Materials::InterfaceMaterialHypoElastic material( "LINEARELASTIC", tooFewProperties, 2, 1 );
    }
    catch ( const std::invalid_argument& ) {
      rejectedProperties = true;
    }
    throwExceptionOnFailure( rejectedProperties, "Interface material accepted fewer than three properties." );

    const double properties[3]   = { 1e5, 0.3, 0.01 };
    bool         rejectedUnknown = false;
    try {
      Marmot::Materials::InterfaceMaterialHypoElastic material( "NOT_A_REGISTERED_MATERIAL", properties, 3, 1 );
    }
    catch ( const std::invalid_argument& ) {
      rejectedUnknown = true;
    }
    throwExceptionOnFailure( rejectedUnknown, "Interface material accepted an unregistered base material." );
  }

  void testStateViewExposesBaseMaterialStateVariables()
  {
    const double                                    properties[8] = { 2e5, 0.2, 0.01, 0.5, 0.1, 10., 0.0001, 1. };
    Marmot::Materials::InterfaceMaterialHypoElastic material( "LINEARVISCOELASTICPOWERLAW", properties, 8, 1 );

    Eigen::VectorXd                    stateVars = Eigen::VectorXd::Zero( material.getNumberOfRequiredStateVars() );
    const Marmot::Utilities::StateView view      = material.getStateView( "baseMaterialStateVars", stateVars.data() );

    throwExceptionOnFailure( view.stateLocation == stateVars.data() && view.stateSize == stateVars.size() - 6 &&
                               view.stateSize > 0,
                             "The base-material state variables must be exposed as one block of the state array." );

    const Marmot::Utilities::StateView stressView = material.getStateView( "stress", stateVars.data() );
    throwExceptionOnFailure( stressView.stateLocation == stateVars.data() + view.stateSize && stressView.stateSize == 6,
                             "The stress of the layer must follow the base-material state variables." );
  }

  void testUnitModulusOverloadMatchesStiffnessOverload()
  {
    // The (normal, nu) overload is the (normal, C) overload for the unit-modulus isotropic stiffness
    using Marmot::Materials::InterfaceMaterialHelperFunctions::calculateInterfaceMaterialParameters;
    using Marmot::Math::Tensors::FastorTensors::Tensor3d;

    const double normals[3][3] = { { 0., 0., 1. },
                                   { 1., 0., 0. },
                                   { 1. / std::sqrt( 3. ), 1. / std::sqrt( 3. ), 1. / std::sqrt( 3. ) } };
    const double poisson[3]    = { 0.0, 0.25, 0.4 };

    const auto asVector = []( const auto& tensor ) {
      return Eigen::VectorXd( Eigen::Map< const Eigen::VectorXd >( tensor.data(), tensor.size() ) );
    };

    for ( const auto& normalArray : normals ) {
      for ( const double nu : poisson ) {
        const Tensor3d normal( normalArray );
        const Marmot::Math::Matrix6d
          stiffness = Marmot::ContinuumMechanics::Elasticity::Isotropic::stiffnessTensor( 1.0, nu );

        const auto [Z1, Q1, H1, Y1] = calculateInterfaceMaterialParameters( normal, nu );
        const auto [Z2, Q2, H2, Y2] = calculateInterfaceMaterialParameters( normal, stiffness );

        throwExceptionOnFailure( checkIfEqual< double >( asVector( Z1 ), asVector( Z2 ), 1e-9 ), "Z mismatch." );
        throwExceptionOnFailure( checkIfEqual< double >( asVector( Q1 ), asVector( Q2 ), 1e-9 ), "Q mismatch." );
        throwExceptionOnFailure( checkIfEqual< double >( asVector( H1 ), asVector( H2 ), 1e-9 ), "H mismatch." );
        throwExceptionOnFailure( checkIfEqual< double >( asVector( Y1 ), asVector( Y2 ), 1e-9 ), "Y mismatch." );
      }
    }
  }

} // namespace

int main()
{
  std::vector< std::function< void() > > tests = { testGenericLinearElasticInterface,
                                                   testGenericVonMisesInterface,
                                                   testGenericKelvinChainInterface,
                                                   testGenericWiechertInterface,
                                                   testInterfaceMaterialRejectsInvalidInput,
                                                   testStateViewExposesBaseMaterialStateVariables,
                                                   testUnitModulusOverloadMatchesStiffnessOverload };
  executeTestsAndCollectExceptions( tests );
  return 0;
}
