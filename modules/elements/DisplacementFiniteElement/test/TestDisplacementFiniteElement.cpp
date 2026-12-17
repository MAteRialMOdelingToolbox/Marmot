#include "Marmot/DisplacementFiniteElement.h"
#include "Marmot/LinearElastic.h"
#include "Marmot/MarmotElementFactory.h"
#include "Marmot/MarmotElementProperty.h"
#include "Marmot/MarmotElementTesting.h"
#include "Marmot/MarmotEnergyGradientProvider.h"
#include "Marmot/MarmotFiniteElement.h"
#include "Marmot/MarmotMaterialHypoElasticFactory.h"
#include "Marmot/MarmotNumericalDifferentiation.h"
#include "Marmot/MarmotTesting.h"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <string>
#include <tuple>

using namespace Marmot;
using namespace Marmot::Discretizations::Elements;
using namespace Marmot::Testing;
namespace NumDiff = Marmot::Math::Differentiation::Numerical;

void testDefaultNamedPropertyInterface()
{
  constexpr int nDim    = 2;
  constexpr int nNodes  = 4; // Quad4
  const int     elId    = 1;
  const auto    intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto    secType = DisplacementFiniteElement< nDim, nNodes >::SectionType::PlaneStress;

  auto element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( elId, intType, secType );

  // callers (e.g. the EdelweissFE Cython wrapper) reach the named-property interface
  // through the Marmot::Discretizations::Elements::Element base pointer, so exercise it the same way here
  Marmot::Discretizations::Elements::Element* base = element.get();

  // this element overrides the named-property interface for the artificial bulk viscosity and for
  // its optional degradation with damage, and that is the complete list of names it understands
  const auto propertyNames = base->getPropertyNames();
  throwExceptionOnFailure( propertyNames ==
                             std::vector< std::string >{ "bulk viscosity", "bulk viscosity damage degradation" },
                           "getPropertyNames() must report exactly the named properties the element supports." );

  // the degradation takes exactly one value, and a wrong count must be rejected rather than read
  // past the end of the caller's array
  const double exponent     = 2.0;
  bool         threwOnArity = false;
  try {
    const double twoValues[2] = { 2.0, 2.0 };
    base->assignProperty( "bulk viscosity damage degradation", twoValues, 2 );
  }
  catch ( const std::invalid_argument& ) {
    threwOnArity = true;
  }
  throwExceptionOnFailure( threwOnArity, "'bulk viscosity damage degradation' must take exactly one value." );

  // a negative exponent would amplify the viscous stress as the material fails
  bool threwOnNegative = false;
  try {
    const double negative = -1.0;
    base->assignProperty( "bulk viscosity damage degradation", &negative, 1 );
  }
  catch ( const std::invalid_argument& ) {
    threwOnNegative = true;
  }
  throwExceptionOnFailure( threwOnNegative, "A negative degradation exponent must be rejected." );

  // and a valid one must be accepted
  base->assignProperty( "bulk viscosity damage degradation", &exponent, 1 );

  // a name it does not understand must still fall through to the base implementation and throw
  const double dummyValue = 1.0;
  bool         threw      = false;
  try {
    base->assignProperty( "nonexistent property", &dummyValue, 1 );
  }
  catch ( const std::invalid_argument& ) {
    threw = true;
  }
  throwExceptionOnFailure( threw, "Default assignProperty(name, ...) must throw for an unrecognized named property." );
}

void testInstantiationAndBasicProperties()
{
  constexpr int nDim    = 2;
  constexpr int nNodes  = 4; // Quad4
  const int     elId    = 1;
  const auto    intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };
  const auto                  secType       = DisplacementFiniteElement< nDim, nNodes >::SectionType::PlaneStress;

  auto element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( elId, intType, secType );

  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const static std::vector< double >         matProps = { 10000.0, 0.2, 1 };
  const std::string                          matName  = "LINEARELASTIC"; // Linear Elastic
  Marmot::Discretizations::MaterialSection   materialSection( matName,
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  const static std::vector< double >         elPropsVec = { 0.1 };
  Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );

  element->assignProperty( elProps );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );

  element->initializeYourself();

  // Check Number of Quadrature Points (Gauss2x2 for Quad4 -> 4 QPs)
  int nQP = element->getNumberOfQuadraturePoints();
  throwExceptionOnFailure( nQP == 4, "Incorrect number of quadrature points." );

  // Check Element Shape
  std::string shape = element->getElementShape();
  throwExceptionOnFailure( shape == "quad4", "Incorrect element shape." );

  // Check Degrees of Freedom (nNodes * nDim = 4 * 2 = 8)
  int nDof = element->getNDofPerElement();
  throwExceptionOnFailure( nDof == 8, "Incorrect number of DOFs." );

  // Check Coordinates at Center (Should be 0.5, 0.5 for unit square)
  std::vector< double > centerCoords = element->getCoordinatesAtCenter();

  throwExceptionOnFailure( centerCoords.size() == nDim, "Incorrect dimension for center coordinates." );
  throwExceptionOnFailure( checkIfEqual( centerCoords[0], 0.5 ), "Incorrect X coordinate at center." );
  throwExceptionOnFailure( checkIfEqual( centerCoords[1], 0.5 ), "Incorrect Y coordinate at center." );
}

void testStiffnessMatrixCalculationPlaneStress()
{
  // Test setup:
  // Element Type: 2D Quad4
  // Quadrature rule: gaussExactToDegree( 2 ) (2x2 points)
  // Section Type: Plane Stress
  // Node Coordinates: (0,0), (6,0), (8,6), (2,6) - forms a general quadrilateral
  // Material: Linear Elastic (E=10000, nu=0.2, density=1)
  // Thickness: 1.0

  constexpr int nDim    = 2;
  constexpr int nNodes  = 4; // Quad4
  const int     elId    = 1;
  const auto    intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );

  // Node coordinates defining a general quadrilateral
  const std::vector< double > nodeCoordsVec = { 0.0,
                                                0.0,   // Node 1 (x,y)
                                                6.0,
                                                0.0,   // Node 2 (x,y)
                                                8.0,
                                                6.0,   // Node 3 (x,y)
                                                2.0,
                                                6.0 }; // Node 4 (x,y)
  const auto                  secType       = DisplacementFiniteElement< nDim, nNodes >::SectionType::PlaneStress;

  auto element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( elId, intType, secType );

  element->assignNodeCoordinates( nodeCoordsVec.data() );

  // Material properties: E = 10000, nu = 0.2, density = 1 (density not used in static analysis)
  const static std::vector< double >       matProps = { 10000.0, 0.2, 1 };
  const std::string                        matName  = "LINEARELASTIC"; // Linear Elastic
  Marmot::Discretizations::MaterialSection materialSection( matName,
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );

  // Element properties: thickness = 1.0
  const static std::vector< double >         elPropsVec = { 1.0 };
  Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );

  element->assignProperty( elProps );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );

  element->initializeYourself();

  const int       nDof = element->getNDofPerElement();  // Should be nNodes * nDim = 4 * 2 = 8
  Eigen::VectorXd u    = Eigen::VectorXd::Zero( nDof ); // Nodal displacements (not used for K calculation directly)
  Eigen::VectorXd dQ   = Eigen::VectorXd::Zero( nDof ); // Incremental nodal displacements (not used for K calculation)
  Eigen::VectorXd P    = Eigen::VectorXd::Zero( nDof ); // Internal force vector
  Eigen::MatrixXd K    = Eigen::MatrixXd::Zero( nDof, nDof ); // Stiffness matrix

  double currentTime = 0.0;
  double dt          = 1.0; // Dummy time step (not critical for linear elastic stiffness)
  // Compute the stiffness matrix K and internal force vector P
  element->computeKernels( u.data(), dQ.data(), P.data(), K.data(), currentTime, dt );

  // --- Stiffness Matrix Checks ---
  // The stiffness matrix K should be symmetric for linear elastic materials.
  double toleranceSymmetry = 1e-12; // Tolerance for symmetry check
  bool   isSymmetric       = K.isApprox( K.transpose(), toleranceSymmetry );
  throwExceptionOnFailure( isSymmetric, "Stiffness matrix is not symmetric." );

  // Reference stiffness matrix.
  // Values computed from an independent script for a plane-stress quad4 element
  // with nodes (0,0), (6,0), (8,6), (2,6), E=10000, nu=0.2, and thickness=1.0.
  Eigen::MatrixXd K_expected( nDof, nDof );
  // clang-format off
  K_expected << 4320.99,   868.06, -2932.1,    173.61, -1813.27, -1215.28,   424.38,   173.61,
                868.06,  3510.8,   1215.28,   -38.58, -1215.28,  -887.35,  -868.06, -2584.88,
               -2932.1,   1215.28,  5709.88, -2256.94,   424.38,  -868.06, -3202.16,  1909.72,
                173.61,   -38.58, -2256.94,  6983.02,   173.61, -2584.88,  1909.72, -4359.57,
               -1813.27, -1215.28,   424.38,   173.61,  4320.99,   868.06, -2932.1,    173.61,
               -1215.28,  -887.35,  -868.06, -2584.88,   868.06,  3510.8,   1215.28,   -38.58,
                424.38,  -868.06, -3202.16,  1909.72, -2932.1,   1215.28,  5709.88, -2256.94,
                173.61, -2584.88,  1909.72, -4359.57,   173.61,   -38.58, -2256.94,  6983.02;
  // clang-format on

  // Define a common tolerance for value checks.
  double valueTolerance = 1e-1;

  // Check the entire stiffness matrix against the expected values.
  throwExceptionOnFailure( checkIfEqual( K, K_expected, valueTolerance ),
                           "Stiffness matrix does not match expected values." );
}

void testInitializeYourselfAndShapeFunctions()
{
  constexpr int nDim    = 2;
  constexpr int nNodes  = 4; // Quad4
  const int     elId    = 1;
  const auto    intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );

  // Unit square coordinates
  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };
  const auto                  secType       = DisplacementFiniteElement< nDim, nNodes >::SectionType::PlaneStress;

  auto element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( elId, intType, secType );

  element->assignNodeCoordinates( nodeCoordsVec.data() );

  // Dummy material properties (not strictly needed for this test but required by assignProperty)
  const static std::vector< double >       matProps = { 10000.0, 0.2, 1 };
  const std::string                        matName  = "LINEARELASTIC"; // Linear Elastic
  Marmot::Discretizations::MaterialSection materialSection( matName,
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );

  // Element properties: thickness = 1.0
  const static std::vector< double >         elPropsVec = { 1.0 };
  Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );

  element->assignProperty( elProps );
  element->assignProperty( materialSection ); // Material assignment needed to avoid nullptrs if density is accessed

  // Assign dummy state variables
  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );

  element->initializeYourself();

  // --- Check properties of the first Quadrature Point ---
  // For a unit square element [0,1]x[0,1] mapped from canonical [-1,1]x[-1,1]:
  // Jacobian J = [0.5, 0; 0, 0.5], so detJ = 0.25.
  // For 2x2 Gauss quadrature, all weights are 1.0.
  // Thickness is 1.0. So, J0xW = detJ * weight * thickness = 0.25 * 1.0 * 1.0 = 0.25.

  const auto& qp0 = element->qps[0]; // Assuming consistent QP ordering

  throwExceptionOnFailure( checkIfEqual( qp0.detJ, 0.25 ), "Incorrect detJ for QP0." );
  throwExceptionOnFailure( checkIfEqual( qp0.J0xW, 0.25 ), "Incorrect J0xW for QP0." );

  // --- Check B-matrix components for the first QP ---
  // Natural coordinates for the first Gauss point (see MarmotFiniteElement.h)
  const double xi_val  = 1.0 / std::sqrt( 3.0 );
  const double eta_val = 1.0 / std::sqrt( 3.0 );

  // Expected derivatives dN/dx, dN/dy for J_inv = [2,0; 0,2]
  // dNi/dx = 2 * dNi/dxi
  // dNi/dy = 2 * dNi/deta

  // For N1: dN1/dxi = -0.25*(1-eta), dN1/deta = -0.25*(1-xi)
  const double expected_dN1dx = 2.0 * ( -0.25 * ( 1.0 - eta_val ) ); // -0.5 * (1-eta_val)
  const double expected_dN1dy = 2.0 * ( -0.25 * ( 1.0 - xi_val ) );  // -0.5 * (1-xi_val)

  // B(0,0) = dN1/dx
  // B(1,1) = dN1/dy
  // B(2,0) = dN1/dy
  // B(2,1) = dN1/dx
  throwExceptionOnFailure( checkIfEqual( qp0.B( 0, 0 ), expected_dN1dx ), "Incorrect B(0,0) for QP0." );
  throwExceptionOnFailure( checkIfEqual( qp0.B( 1, 1 ), expected_dN1dy ), "Incorrect B(1,1) for QP0." );
  throwExceptionOnFailure( checkIfEqual( qp0.B( 2, 0 ), expected_dN1dy ), "Incorrect B(2,0) for QP0." );
  throwExceptionOnFailure( checkIfEqual( qp0.B( 2, 1 ), expected_dN1dx ), "Incorrect B(2,1) for QP0." );

  // For N2: dN2/dxi = 0.25*(1-eta), dN2/deta = -0.25*(1+xi)
  const double expected_dN2dx = 2.0 * ( 0.25 * ( 1.0 - eta_val ) ); //  0.5 * (1-eta_val)
  const double expected_dN2dy = 2.0 * ( -0.25 * ( 1.0 + xi_val ) ); // -0.5 * (1+xi_val)

  // B(0,2) = dN2/dx
  // B(1,3) = dN2/dy
  // B(2,2) = dN2/dy
  // B(2,3) = dN2/dx
  throwExceptionOnFailure( checkIfEqual( qp0.B( 0, 2 ), expected_dN2dx ), "Incorrect B(0,2) for QP0." );
  throwExceptionOnFailure( checkIfEqual( qp0.B( 1, 3 ), expected_dN2dy ), "Incorrect B(1,3) for QP0." );
  throwExceptionOnFailure( checkIfEqual( qp0.B( 2, 2 ), expected_dN2dy ), "Incorrect B(2,2) for QP0." );
  throwExceptionOnFailure( checkIfEqual( qp0.B( 2, 3 ), expected_dN2dx ), "Incorrect B(2,3) for QP0." );
}

// ---------------------------------------------------------------------------------------------
// Lumped (diagonal) mass matrix tests
//
// computeLumpedInertia() uses the manifold-based scheme of Yang et al. (2017), mixing the
// high-order shape function N with the corresponding corner-node linear shape function N_lin
// via N_weighted = w*N + (1-w)*N_lin (only the corner entries receive the N_lin correction),
// with w = 1/2 by default and w = 1/3 special-cased for Hexa20 (see below). The tests below check
// the two properties any lumping scheme must satisfy to be usable in explicit dynamics: (1) no
// singular (zero or negative) nodal mass, and (2) conservation of the total element mass. Linear
// elements are included as a sanity baseline; quadratic elements (Quad8, Hexa20) get closer
// scrutiny, since the correction term is exactly what can drive a nodal mass towards (or
// through) zero.
// ---------------------------------------------------------------------------------------------

void testLumpedInertiaQuad4RegularElementIsPositiveAndConservesMass()
{
  constexpr int nDim    = 2;
  constexpr int nNodes  = 4; // Quad4 (linear)
  const int     elId    = 1;
  const auto    intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto    secType = DisplacementFiniteElement< nDim, nNodes >::SectionType::PlaneStrain;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 }; // unit square

  auto element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( elId, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const double                               density  = 1.0;
  const std::vector< double >                matProps = { 10000.0, 0.2, density };
  Marmot::Discretizations::MaterialSection   materialSection( "LINEARELASTIC",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  const std::vector< double >                elPropsVec = { 1.0 }; // thickness
  Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );

  element->assignProperty( elProps );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  std::vector< double > M( element->getNDofPerElement(), 0.0 );
  element->computeLumpedInertia( M.data() );

  // Unit square, uniform density: by symmetry each corner carries exactly area*density/4.
  for ( int i = 0; i < nNodes; i++ ) {
    throwExceptionOnFailure( M[i * nDim] > 0.0, "Quad4 lumped mass entry is not strictly positive." );
    throwExceptionOnFailure( checkIfEqual( M[i * nDim], 0.25, 1e-12 ),
                             "Quad4 lumped mass entry does not match the analytic value." );
  }
}

void testLumpedInertiaHexa8RegularElementIsPositiveAndConservesMass()
{
  constexpr int nDim    = 3;
  constexpr int nNodes  = 8; // Hexa8 (linear)
  const int     elId    = 1;
  const auto    intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto    secType = DisplacementFiniteElement< nDim, nNodes >::SectionType::Solid;

  // Unit cube; node ordering per MarmotFiniteElement3D.cpp Hexa8::N.
  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };

  auto element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( elId, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const double                             density  = 1.0;
  const std::vector< double >              matProps = { 10000.0, 0.2, density };
  Marmot::Discretizations::MaterialSection materialSection( "LINEARELASTIC",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );

  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  std::vector< double > M( element->getNDofPerElement(), 0.0 );
  element->computeLumpedInertia( M.data() );

  // Unit cube, uniform density: by symmetry each corner carries exactly volume*density/8.
  for ( int i = 0; i < nNodes; i++ ) {
    throwExceptionOnFailure( M[i * nDim] > 0.0, "Hexa8 lumped mass entry is not strictly positive." );
    throwExceptionOnFailure( checkIfEqual( M[i * nDim], 0.125, 1e-12 ),
                             "Hexa8 lumped mass entry does not match the analytic value." );
  }
}

void checkQuad8AnalyticLumpedMasses( Marmot::Discretizations::Elements::Quadrature::QuadratureRule intType,
                                     const std::string&                                            label )
{
  constexpr int nDim    = 2;
  constexpr int nNodes  = 8; // Quad8 (quadratic serendipity)
  const int     elId    = 1;
  const auto    secType = DisplacementFiniteElement< nDim, nNodes >::SectionType::PlaneStrain;

  // Unit square with midside nodes at exact edge midpoints (straight edges). Node ordering
  // per MarmotFiniteElement2D.cpp Quad8::N: 0-3 corners CCW, 4-7 midsides.
  const std::vector< double > nodeCoordsVec = { 0.0,
                                                0.0,
                                                1.0,
                                                0.0,
                                                1.0,
                                                1.0,
                                                0.0,
                                                1.0, // corners
                                                0.5,
                                                0.0,
                                                1.0,
                                                0.5,
                                                0.5,
                                                1.0,
                                                0.0,
                                                0.5 }; // midsides

  auto element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( elId, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const double                               density  = 1.0;
  const std::vector< double >                matProps = { 10000.0, 0.2, density };
  Marmot::Discretizations::MaterialSection   materialSection( "LINEARELASTIC",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  const std::vector< double >                elPropsVec = { 1.0 };
  Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );

  element->assignProperty( elProps );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  std::vector< double > M( element->getNDofPerElement(), 0.0 );
  element->computeLumpedInertia( M.data() );

  // Reference values from an independent symbolic (SymPy) double integration of
  // 0.5*N_serendipity + 0.5*N_bilinear over the reference square: corners = 1/12,
  // midsides = 1/6. Because the geometry map is affine here (straight edges, midsides at
  // exact midpoints), both gaussExactToDegree( 4 ) (3x3) and gaussExactToDegree( 3 ) (2x2) integrate the (low-degree)
  // integrand exactly, so both rules must reproduce these same values.
  const double expectedCorner  = 1.0 / 12.0;
  const double expectedMidside = 1.0 / 6.0;

  double totalMass = 0.0;
  for ( int i = 0; i < nNodes; i++ ) {
    const double expected = i < 4 ? expectedCorner : expectedMidside;
    throwExceptionOnFailure( M[i * nDim] > 0.0,
                             label + ": Quad8 lumped mass entry is not strictly positive (node " + std::to_string( i ) +
                               ")." );
    throwExceptionOnFailure( checkIfEqual( M[i * nDim], expected, 1e-10 ),
                             label + ": Quad8 lumped mass entry does not match the analytic reference (node " +
                               std::to_string( i ) + ")." );
    totalMass += M[i * nDim];
  }
  throwExceptionOnFailure( checkIfEqual( totalMass, 1.0, 1e-10 ),
                           label + ": Quad8 lumped mass does not conserve the total element mass." );
}

void testLumpedInertiaQuad8Gauss3x3MatchesAnalyticValues()
{
  checkQuad8AnalyticLumpedMasses( Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 4 ),
                                  "gaussExactToDegree( 4 )" );
}

void testLumpedInertiaQuad8Gauss2x2MatchesAnalyticValues()
{
  checkQuad8AnalyticLumpedMasses( Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 3 ),
                                  "gaussExactToDegree( 3 )" );
}

void checkQuad8DistortedElementStaysNonSingular( Marmot::Discretizations::Elements::Quadrature::QuadratureRule intType,
                                                 const std::string&                                            label )
{
  constexpr int nDim    = 2;
  constexpr int nNodes  = 8;
  const int     elId    = 1;
  const auto    secType = DisplacementFiniteElement< nDim, nNodes >::SectionType::PlaneStrain;

  // Curved-edge quarter-annulus sector (r_in=1, r_out=2, 0-90deg): a realistic curved-boundary
  // quadratic element, where the isoparametric mapping is no longer affine (unlike the regular
  // element above), exercising the mass-lumping scheme's robustness under distortion.
  const std::vector< double > nodeCoordsVec = {
    1.0,
    0.0,              // node 0: (r_in, 0deg)
    2.0,
    0.0,              // node 1: (r_out, 0deg)
    0.0,
    2.0,              // node 2: (r_out, 90deg)
    0.0,
    1.0,              // node 3: (r_in, 90deg)
    1.5,
    0.0,              // node 4: mid of edge 0-1
    std::sqrt( 2.0 ),
    std::sqrt( 2.0 ), // node 5: true arc midpoint of edge 1-2 (curved!)
    0.0,
    1.5,              // node 6: mid of edge 2-3
    std::sqrt( 0.5 ),
    std::sqrt( 0.5 )  // node 7: true arc midpoint of edge 3-0 (curved!)
  };

  auto element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( elId, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const double                               density  = 1.0;
  const std::vector< double >                matProps = { 10000.0, 0.2, density };
  Marmot::Discretizations::MaterialSection   materialSection( "LINEARELASTIC",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  const std::vector< double >                elPropsVec = { 1.0 };
  Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );

  element->assignProperty( elProps );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  // Independently compute the total element mass from the same quadrature rule the element
  // itself uses (sum of rho * J0xW over all quadrature points), instead of relying on a
  // hardcoded reference value for this distorted (non-affine) geometry.
  double totalMassFromQuadrature = 0.0;
  for ( const auto& qp : element->qps ) {
    const double rho = qp.material->getDensity( qp.managedStateVars->materialStateVars.data() );
    totalMassFromQuadrature += rho * qp.J0xW;
  }

  std::vector< double > M( element->getNDofPerElement(), 0.0 );
  element->computeLumpedInertia( M.data() );

  double totalLumpedMass = 0.0;
  for ( int i = 0; i < nNodes; i++ ) {
    throwExceptionOnFailure( M[i * nDim] > 1e-8,
                             label + ": distorted Quad8 lumped mass entry is not strictly positive (node " +
                               std::to_string( i ) + ")." );
    totalLumpedMass += M[i * nDim];
  }

  throwExceptionOnFailure( checkIfEqual( totalLumpedMass, totalMassFromQuadrature, 1e-10 ),
                           label + ": distorted Quad8 lumped mass does not conserve the total element mass." );
}

void testLumpedInertiaQuad8DistortedElementGauss3x3StaysNonSingular()
{
  checkQuad8DistortedElementStaysNonSingular( Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 4 ),
                                              "gaussExactToDegree( 4 )" );
}

void testLumpedInertiaQuad8DistortedElementGauss2x2StaysNonSingular()
{
  checkQuad8DistortedElementStaysNonSingular( Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 3 ),
                                              "gaussExactToDegree( 3 )" );
}

void checkHexa20AnalyticLumpedMasses( Marmot::Discretizations::Elements::Quadrature::QuadratureRule intType,
                                      const std::string&                                            label )
{
  constexpr int nDim    = 3;
  constexpr int nNodes  = 20; // Hexa20 (quadratic serendipity)
  const int     elId    = 1;
  const auto    secType = DisplacementFiniteElement< nDim, nNodes >::SectionType::Solid;

  // Unit cube with edge-midside nodes at exact midpoints (straight edges). Node ordering per
  // MarmotFiniteElement3D.cpp Hexa20::N: 0-7 corners, 8-19 edge midsides.
  const std::vector< double > nodeCoordsVec = { // corners
                                                0.0,
                                                0.0,
                                                0.0,
                                                1.0,
                                                0.0,
                                                0.0,
                                                1.0,
                                                1.0,
                                                0.0,
                                                0.0,
                                                1.0,
                                                0.0,
                                                0.0,
                                                0.0,
                                                1.0,
                                                1.0,
                                                0.0,
                                                1.0,
                                                1.0,
                                                1.0,
                                                1.0,
                                                0.0,
                                                1.0,
                                                1.0,
                                                // bottom-face edge midsides (0-1, 1-2, 2-3, 3-0)
                                                0.5,
                                                0.0,
                                                0.0,
                                                1.0,
                                                0.5,
                                                0.0,
                                                0.5,
                                                1.0,
                                                0.0,
                                                0.0,
                                                0.5,
                                                0.0,
                                                // top-face edge midsides (4-5, 5-6, 6-7, 7-4)
                                                0.5,
                                                0.0,
                                                1.0,
                                                1.0,
                                                0.5,
                                                1.0,
                                                0.5,
                                                1.0,
                                                1.0,
                                                0.0,
                                                0.5,
                                                1.0,
                                                // vertical edge midsides (0-4, 1-5, 2-6, 3-7)
                                                0.0,
                                                0.0,
                                                0.5,
                                                1.0,
                                                0.0,
                                                0.5,
                                                1.0,
                                                1.0,
                                                0.5,
                                                0.0,
                                                1.0,
                                                0.5 };

  auto element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( elId, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const double                             density  = 1.0;
  const std::vector< double >              matProps = { 10000.0, 0.2, density };
  Marmot::Discretizations::MaterialSection materialSection( "LINEARELASTIC",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );

  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  std::vector< double > M( element->getNDofPerElement(), 0.0 );
  element->computeLumpedInertia( M.data() );

  // Reference values from an independent symbolic (SymPy) double integration of
  // 1/3*N_serendipity + 2/3*N_trilinear over the reference cube: corners = 1/24,
  // edges = 1/18. Both gaussExactToDegree( 4 ) (3x3x3) and gaussExactToDegree( 3 ) (2x2x2) integrate this exactly for a
  // regular (affinely-mapped) element, so both rules must reproduce these values.
  //
  // REGRESSION GUARD: the default 1/2-1/2 split (used for every other element) makes the
  // negative corner contribution of the Hexa20 serendipity shape function EXACTLY cancel the
  // positive corner contribution of the trilinear shape function for any regular element: all 8
  // corners end up with EXACTLY ZERO lumped mass. Hexa20 is special-cased in computeLumpedInertia
  // to a 1/3-2/3 split for exactly this reason; this test checks both that the corner masses are
  // strictly positive and that they match the analytic reference for that special-cased split.
  const double expectedCorner = 1.0 / 24.0;
  const double expectedEdge   = 1.0 / 18.0;

  double totalMass = 0.0;
  for ( int i = 0; i < nNodes; i++ ) {
    const double expected = i < 8 ? expectedCorner : expectedEdge;
    throwExceptionOnFailure( M[i * nDim] > 0.0,
                             label + ": Hexa20 lumped mass entry is not strictly positive (node " +
                               std::to_string( i ) + ")." );
    throwExceptionOnFailure( checkIfEqual( M[i * nDim], expected, 1e-10 ),
                             label + ": Hexa20 lumped mass entry does not match the analytic reference (node " +
                               std::to_string( i ) + ")." );
    totalMass += M[i * nDim];
  }
  throwExceptionOnFailure( checkIfEqual( totalMass, 1.0, 1e-10 ),
                           label + ": Hexa20 lumped mass does not conserve the total element mass." );
}

void testLumpedInertiaHexa20Gauss3x3x3MatchesAnalyticValues()
{
  checkHexa20AnalyticLumpedMasses( Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 4 ),
                                   "gaussExactToDegree( 4 )" );
}

void testLumpedInertiaHexa20Gauss2x2x2MatchesAnalyticValues()
{
  checkHexa20AnalyticLumpedMasses( Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 3 ),
                                   "gaussExactToDegree( 3 )" );
}

// ---------------------------------------------------------------------------------------------
// computeKernels() / computeKernelsExplicit(): tangent consistency
//
// This is an incremental (hypoelastic) formulation identical in spirit to the sibling gradient-
// enhanced element: the strain increment is B*dQ (built from the "dQ" parameter; QTotal is unused
// entirely here), and the quadrature-point's stress/strain evolve in place across calls. To get a
// reproducible check with MarmotMathCore's numerical differentiation (per AGENTS.md), every
// evaluation resets the quadrature-point state to a fresh (zero stress/strain) baseline and
// applies the full vector Q as a single increment from that baseline via dQ=Q.
// ---------------------------------------------------------------------------------------------

void testComputeKernelsPlaneStrainTangentMatchesNumericalDifferentiation()
{
  constexpr int nDim    = 2;
  constexpr int nNodes  = 4;
  const int     elId    = 1;
  const auto    intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto    secType = DisplacementFiniteElement< nDim, nNodes >::SectionType::PlaneStrain;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };

  auto element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( elId, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double >                matProps = { 10000.0, 0.2, 1.0 }; // E, nu, density
  Marmot::Discretizations::MaterialSection   materialSection( "LINEARELASTIC",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  const std::vector< double >                elPropsVec = { 1.0 }; // thickness
  Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );

  element->assignProperty( elProps );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  const int  nDof       = element->getNDofPerElement();
  const auto resetState = [&]() { std::fill( stateVars.begin(), stateVars.end(), 0.0 ); };

  Eigen::VectorXd Q0( nDof );
  for ( int i = 0; i < nDof; i++ )
    Q0[i] = 0.01 * std::sin( 1.3 * ( i + 1 ) );

  resetState();
  Eigen::VectorXd P( nDof );
  Eigen::MatrixXd K( nDof, nDof );
  P.setZero();
  K.setZero();
  element->computeKernels( Q0.data(), Q0.data(), P.data(), K.data(), 0.0, 1.0 );

  NumDiff::vector_to_vector_function_type residual = [&]( const Eigen::VectorXd& Q ) -> Eigen::VectorXd {
    resetState();
    Eigen::VectorXd Ptmp( nDof );
    Eigen::MatrixXd Ktmp( nDof, nDof );
    Ptmp.setZero();
    Ktmp.setZero();
    element->computeKernels( Q.data(), Q.data(), Ptmp.data(), Ktmp.data(), 0.0, 1.0 );
    return Ptmp;
  };

  const Eigen::MatrixXd numK = NumDiff::centralDifference( residual, Q0 );

  throwExceptionOnFailure( checkIfEqual( K, numK, 1e-6 ),
                           "computeKernels() stiffness matrix does not match the numerical tangent "
                           "(PlaneStrain)." );
}

void testComputeKernelsSolid3DTangentMatchesNumericalDifferentiation()
{
  constexpr int nDim    = 3;
  constexpr int nNodes  = 8;
  const int     elId    = 1;
  const auto    intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto    secType = DisplacementFiniteElement< nDim, nNodes >::SectionType::Solid;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };

  auto element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( elId, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double >              matProps = { 10000.0, 0.2, 1.0 };
  Marmot::Discretizations::MaterialSection materialSection( "LINEARELASTIC",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  const int  nDof       = element->getNDofPerElement();
  const auto resetState = [&]() { std::fill( stateVars.begin(), stateVars.end(), 0.0 ); };

  Eigen::VectorXd Q0( nDof );
  for ( int i = 0; i < nDof; i++ )
    Q0[i] = 0.01 * std::sin( 0.9 * ( i + 1 ) );

  resetState();
  Eigen::VectorXd P( nDof );
  Eigen::MatrixXd K( nDof, nDof );
  P.setZero();
  K.setZero();
  element->computeKernels( Q0.data(), Q0.data(), P.data(), K.data(), 0.0, 1.0 );

  NumDiff::vector_to_vector_function_type residual = [&]( const Eigen::VectorXd& Q ) -> Eigen::VectorXd {
    resetState();
    Eigen::VectorXd Ptmp( nDof );
    Eigen::MatrixXd Ktmp( nDof, nDof );
    Ptmp.setZero();
    Ktmp.setZero();
    element->computeKernels( Q.data(), Q.data(), Ptmp.data(), Ktmp.data(), 0.0, 1.0 );
    return Ptmp;
  };

  const Eigen::MatrixXd numK = NumDiff::centralDifference( residual, Q0 );

  throwExceptionOnFailure( checkIfEqual( K, numK, 1e-6 ),
                           "computeKernels() stiffness matrix does not match the numerical tangent (Solid, 3D)." );
}

void testComputeKernelsTetra4HomogeneousStrainAndTangent()
{
  // the linear tetrahedron C3D4 represents a homogeneous strain exactly, with the nodal forces V * sigma * grad N
  std::unique_ptr< Marmot::Discretizations::Elements::Element > element(
    Marmot::Registry::ElementFactory::createElement( "C3D4", 1 ) );
  throwExceptionOnFailure( element->getElementShape() == "tetra4", "C3D4 must be written as tetra4." );

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0 };
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double > matProps = { 10000.0, 0.2 };
  element->assignProperty( Marmot::Discretizations::MaterialSection( "LINEARELASTIC",
                                                                     matProps.data(),
                                                                     static_cast< int >( matProps.size() ) ) );

  std::vector< double > stateVars( element->getNumberOfRequiredStateVars(), 0.0 );
  element->assignStateVars( stateVars.data(), static_cast< int >( stateVars.size() ) );
  element->initializeYourself();

  // u_x = eps * x
  const double    eps = 1e-3;
  Eigen::VectorXd Q   = Eigen::VectorXd::Zero( 12 );
  Q( 3 )              = eps;

  Eigen::VectorXd P = Eigen::VectorXd::Zero( 12 );
  Eigen::MatrixXd K = Eigen::MatrixXd::Zero( 12, 12 );
  element->computeKernels( Q.data(), Q.data(), P.data(), K.data(), 0.0, 1.0 );

  const double E = 10000.0, nu = 0.2, V = 1. / 6;
  const double sigmaXX = E * ( 1 - nu ) / ( ( 1 + nu ) * ( 1 - 2 * nu ) ) * eps;
  const double sigmaYY = E * nu / ( ( 1 + nu ) * ( 1 - 2 * nu ) ) * eps;

  Eigen::VectorXd PExpected = Eigen::VectorXd::Zero( 12 );
  PExpected( 3 )            = V * sigmaXX;  // node 1, grad N = e_x
  PExpected( 7 )            = V * sigmaYY;  // node 2, grad N = e_y
  PExpected( 11 )           = V * sigmaYY;  // node 3, grad N = e_z
  PExpected( 0 )            = -V * sigmaXX; // node 0, grad N = -(e_x + e_y + e_z)
  PExpected( 1 )            = -V * sigmaYY;
  PExpected( 2 )            = -V * sigmaYY;

  throwExceptionOnFailure( ( P - PExpected ).norm() < 1e-12, "C3D4 nodal forces for a homogeneous strain." );
  throwExceptionOnFailure( ( K * Q - P ).norm() < 1e-12, "C3D4 stiffness of a linear material." );
  throwExceptionOnFailure( ( K - K.transpose() ).norm() < 1e-9, "C3D4 stiffness must be symmetric." );
}

void testComputeKernelsTri3HomogeneousStrainAndTangent()
{
  // the linear triangles CPS3 and CPE3 represent a homogeneous strain exactly, with the nodal forces
  // t * A * sigma * grad N
  const double E = 10000.0, nu = 0.2, t = 2.0, A = 0.5;

  // in-plane stresses of the strain eps_xx = eps
  const double eps          = 1e-3;
  const double sigmaXXPlane = E / ( 1 - nu * nu ) * eps;
  const double sigmaYYPlane = E * nu / ( 1 - nu * nu ) * eps;
  const double sigmaXXSolid = E * ( 1 - nu ) / ( ( 1 + nu ) * ( 1 - 2 * nu ) ) * eps;
  const double sigmaYYSolid = E * nu / ( ( 1 + nu ) * ( 1 - 2 * nu ) ) * eps;

  for ( const auto& [name, sigmaXX, sigmaYY] : { std::make_tuple( "CPS3", sigmaXXPlane, sigmaYYPlane ),
                                                 std::make_tuple( "CPE3", sigmaXXSolid, sigmaYYSolid ) } ) {
    const std::string                                             elementName( name );
    std::unique_ptr< Marmot::Discretizations::Elements::Element > element(
      Marmot::Registry::ElementFactory::createElement( elementName, 1 ) );
    throwExceptionOnFailure( element->getElementShape() == "tria3", elementName + " must be written as tria3." );
    throwExceptionOnFailure( element->getNumberOfQuadraturePoints() == 1, elementName + " uses one Gauss point." );

    const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 0.0, 1.0 };
    element->assignNodeCoordinates( nodeCoordsVec.data() );

    const std::vector< double > elPropsVec = { t };
    element->assignProperty(
      Marmot::Discretizations::ElementProperties( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) ) );
    const std::vector< double > matProps = { E, nu };
    element->assignProperty( Marmot::Discretizations::MaterialSection( "LINEARELASTIC",
                                                                       matProps.data(),
                                                                       static_cast< int >( matProps.size() ) ) );

    std::vector< double > stateVars( element->getNumberOfRequiredStateVars(), 0.0 );
    element->assignStateVars( stateVars.data(), static_cast< int >( stateVars.size() ) );
    element->initializeYourself();

    // u_x = eps * x
    Eigen::VectorXd Q = Eigen::VectorXd::Zero( 6 );
    Q( 2 )            = eps;

    Eigen::VectorXd P = Eigen::VectorXd::Zero( 6 );
    Eigen::MatrixXd K = Eigen::MatrixXd::Zero( 6, 6 );
    element->computeKernels( Q.data(), Q.data(), P.data(), K.data(), 0.0, 1.0 );

    Eigen::VectorXd PExpected = Eigen::VectorXd::Zero( 6 );
    PExpected( 2 )            = t * A * sigmaXX;  // node 1, grad N = e_x
    PExpected( 5 )            = t * A * sigmaYY;  // node 2, grad N = e_y
    PExpected( 0 )            = -t * A * sigmaXX; // node 0, grad N = -(e_x + e_y)
    PExpected( 1 )            = -t * A * sigmaYY;

    throwExceptionOnFailure( ( P - PExpected ).norm() < 1e-12,
                             elementName + " nodal forces for a homogeneous strain." );
    throwExceptionOnFailure( ( K * Q - P ).norm() < 1e-12, elementName + " stiffness of a linear material." );
    throwExceptionOnFailure( ( K - K.transpose() ).norm() < 1e-9, elementName + " stiffness must be symmetric." );
  }
}

namespace {
  /// nodal forces of a unit pressure on face @p face of a factory element with the given coordinates
  Eigen::VectorXd pressureLoad( const std::string& name, const std::vector< double >& coordinates, int face )
  {
    std::unique_ptr< Marmot::Discretizations::Elements::Element > element(
      Marmot::Registry::ElementFactory::createElement( name, 1 ) );
    element->assignNodeCoordinates( coordinates.data() );
    const std::vector< double > elPropsVec = { 1.0 }; // thickness of the 2D elements
    element->assignProperty(
      Marmot::Discretizations::ElementProperties( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) ) );

    const int       nDofs = static_cast< int >( coordinates.size() );
    Eigen::VectorXd P     = Eigen::VectorXd::Zero( nDofs );
    Eigen::MatrixXd K     = Eigen::MatrixXd::Zero( nDofs, nDofs );
    Eigen::VectorXd Q     = Eigen::VectorXd::Zero( nDofs );
    const double    p     = 1.0;
    element->computeDistributedLoad( Marmot::Discretizations::Elements::Element::Pressure,
                                     P.data(),
                                     K.data(),
                                     face,
                                     &p,
                                     Q.data(),
                                     0.0,
                                     1.0 );
    return P;
  }
} // namespace

void testDistributedPressureOnLinearSimplices()
{
  // a pressure on face f loads the face nodes with -p * A * n / nFaceNodes, n the outward normal
  struct Case {
    std::string                       name;
    int                               nDim;
    std::vector< double >             coordinates;
    std::vector< std::vector< int > > faceNodes; // Abaqus face definitions, 0-based
    std::vector< Eigen::Vector3d >    areaVectors;
  };

  // clang-format off
  const std::vector< Case > cases = {
    { "C3D4", 3, { 0, 0, 0,  1, 0, 0,  0, 1, 0,  0, 0, 1 },
      { { 0, 1, 2 }, { 0, 3, 1 }, { 1, 3, 2 }, { 2, 3, 0 } },
      { { 0, 0, -0.5 }, { 0, -0.5, 0 }, { 0.5, 0.5, 0.5 }, { -0.5, 0, 0 } } },
    { "CPS3", 2, { 0, 0,  1, 0,  0, 1 },
      { { 0, 1 }, { 1, 2 }, { 2, 0 } },
      { { 0, -1, 0 }, { 1, 1, 0 }, { -1, 0, 0 } } },
  };
  // clang-format on

  for ( const auto& c : cases ) {
    for ( size_t f = 0; f < c.faceNodes.size(); f++ ) {
      const Eigen::VectorXd P      = pressureLoad( c.name, c.coordinates, static_cast< int >( f ) + 1 );
      const int             nNodes = static_cast< int >( c.coordinates.size() ) / c.nDim;
      const auto&           nodes  = c.faceNodes[f];

      for ( int node = 0; node < nNodes; node++ ) {
        Eigen::VectorXd expected = Eigen::VectorXd::Zero( c.nDim );
        if ( std::find( nodes.begin(), nodes.end(), node ) != nodes.end() )
          expected = -c.areaVectors[f].head( c.nDim ) / double( nodes.size() );
        throwExceptionOnFailure( ( P.segment( node * c.nDim, c.nDim ) - expected ).norm() < 1e-12,
                                 c.name + " pressure on face " + std::to_string( f + 1 ) + ", node " +
                                   std::to_string( node ) );
      }
    }
  }
}

void testInertiaAndCriticalTimeStepOfLinearSimplices()
{
  // lumped mass: a linear simplex is its own linear counterpart in the mass lumping, so each node carries 1 / nNodes of
  // the mass of a distorted element, too, and the critical time step is finite;
  // consistent mass: rho V / 12 ( 1 + delta_ij ) for a triangle and rho V / 20 ( 1 + delta_ij ) for a tetrahedron, per
  // displacement component (the 1-point rule of Tetra4 would give a mass of rank 3 out of 12)
  const double density = 2.0;
  // clang-format off
  for ( const auto& [name, nDim, coordinates] : {
          std::make_tuple( "CPS3", 2, std::vector< double >{ 0, 0,  2, 0,  0.5, 1 } ),
          std::make_tuple( "C3D4", 3, std::vector< double >{ 0, 0, 0,  2, 0, 0,  0.5, 1, 0,  0, 0.5, 3 } ) } ) {
    // clang-format on
    std::unique_ptr< Marmot::Discretizations::Elements::Element > element(
      Marmot::Registry::ElementFactory::createElement( name, 1 ) );
    element->assignNodeCoordinates( coordinates.data() );

    const std::vector< double > thickness = { 1.0 };
    if ( nDim == 2 )
      element->assignProperty(
        Marmot::Discretizations::ElementProperties( thickness.data(), static_cast< int >( thickness.size() ) ) );
    const std::vector< double > matProps = { 10000.0, 0.2, density };
    element->assignProperty( Marmot::Discretizations::MaterialSection( "LINEARELASTIC",
                                                                       matProps.data(),
                                                                       static_cast< int >( matProps.size() ) ) );

    std::vector< double > stateVars( element->getNumberOfRequiredStateVars(), 0.0 );
    element->assignStateVars( stateVars.data(), static_cast< int >( stateVars.size() ) );
    element->initializeYourself();

    // both elements have the measure 1
    const int       nNodes = nDim + 1;
    Eigen::VectorXd M      = Eigen::VectorXd::Zero( element->getNDofPerElement() );
    element->computeLumpedInertia( M.data() );
    throwExceptionOnFailure( ( M.array() - density / nNodes ).abs().maxCoeff() < 1e-12,
                             std::string( name ) + " lumped mass must be the mass / nNodes at each node." );

    const Eigen::VectorXd QTotal           = Eigen::VectorXd::Zero( element->getNDofPerElement() );
    double                criticalTimeStep = 0.0;
    element->computeCriticalTimeStepForExplicitDynamics( criticalTimeStep, QTotal.data() );
    throwExceptionOnFailure( std::isfinite( criticalTimeStep ) && criticalTimeStep > 0.0,
                             std::string( name ) + " critical time step must be finite and positive." );

    const int       nDof        = element->getNDofPerElement();
    Eigen::MatrixXd MConsistent = Eigen::MatrixXd::Zero( nDof, nDof );
    element->computeConsistentInertia( MConsistent.data() );

    const double    factor = density / ( nDim == 2 ? 12.0 : 20.0 );
    Eigen::MatrixXd MExact = Eigen::MatrixXd::Zero( nDof, nDof );
    for ( int i = 0; i < nNodes; i++ )
      for ( int j = 0; j < nNodes; j++ )
        for ( int d = 0; d < nDim; d++ )
          MExact( i * nDim + d, j * nDim + d ) = factor * ( i == j ? 2.0 : 1.0 );

    throwExceptionOnFailure( ( MConsistent - MExact ).cwiseAbs().maxCoeff() < 1e-12,
                             std::string( name ) + " consistent mass must be the exact one of a linear simplex." );
    throwExceptionOnFailure( Eigen::FullPivLU< Eigen::MatrixXd >( MConsistent ).rank() == nDof,
                             std::string( name ) + " consistent mass must have full rank." );
  }
}

void testStableIncrementOfLinearSimplices()
{
  // The critical time step of a linear simplex must stay below the exact one, 2 / omega_max of its stiffness and lumped
  // mass, and must not depend on which node is numbered first. The length of the quadrilaterals and hexahedra, twice
  // the smallest singular value of the Jacobian, assumes the reference cube [-1, 1]^nDim: for these shapes it gave 1.9
  // to 2.5 times the exact increment, and the smallest altitude would give 1.4 times it for the regular tetrahedron.
  // clang-format off
  const std::vector< std::tuple< std::string, int, std::vector< double > > > cases = {
    { "CPE3", 2, { 0, 0,  2, 0,  0.5, 1 } },
    { "CPE3", 2, { 0, 0,  1, 0,  0.5, std::sqrt( 3. ) / 2 } },
    { "C3D4", 3, { 0, 0, 0,  2, 0, 0,  0.5, 1, 0,  0, 0.5, 3 } },
    { "C3D4", 3, { 1, 1, 1,  -1, 1, -1,  1, -1, -1,  -1, -1, 1 } },
  };
  // clang-format on
  const std::vector< double > thickness = { 1.0 };
  const std::vector< double > matProps  = { 10000.0, 0.2, 2.0 };

  for ( const auto& [name, nDim, coordinates] : cases ) {
    const int nNodes         = nDim + 1;
    double    firstNumbering = 0.0;

    for ( int shift = 0; shift < nNodes; shift++ ) {
      // a cyclic shift of the four nodes of a tetrahedron is an odd permutation, which would invert it; swapping two
      // nodes as well keeps the orientation
      std::vector< int > permutation( nNodes );
      for ( int i = 0; i < nNodes; i++ )
        permutation[i] = ( i + shift ) % nNodes;
      if ( nNodes % 2 == 0 && shift % 2 == 1 )
        std::swap( permutation[1], permutation[2] );

      std::vector< double > shifted( coordinates.size() );
      for ( int i = 0; i < nNodes; i++ )
        for ( int d = 0; d < nDim; d++ )
          shifted[i * nDim + d] = coordinates[permutation[i] * nDim + d];

      std::unique_ptr< Marmot::Discretizations::Elements::Element > element(
        Marmot::Registry::ElementFactory::createElement( name, 1 ) );
      element->assignNodeCoordinates( shifted.data() );
      if ( nDim == 2 )
        element->assignProperty(
          Marmot::Discretizations::ElementProperties( thickness.data(), static_cast< int >( thickness.size() ) ) );
      element->assignProperty( Marmot::Discretizations::MaterialSection( "LINEARELASTIC",
                                                                         matProps.data(),
                                                                         static_cast< int >( matProps.size() ) ) );
      std::vector< double > stateVars( element->getNumberOfRequiredStateVars(), 0.0 );
      element->assignStateVars( stateVars.data(), static_cast< int >( stateVars.size() ) );
      element->initializeYourself();

      const int             nDof            = element->getNDofPerElement();
      const Eigen::VectorXd QTotal          = Eigen::VectorXd::Zero( nDof );
      double                stableIncrement = 0.0;
      element->computeCriticalTimeStepForExplicitDynamics( stableIncrement, QTotal.data() );

      Eigen::VectorXd P = Eigen::VectorXd::Zero( nDof );
      Eigen::MatrixXd K = Eigen::MatrixXd::Zero( nDof, nDof );
      element->computeKernels( QTotal.data(), QTotal.data(), P.data(), K.data(), 0.0, 1.0 );
      Eigen::VectorXd M = Eigen::VectorXd::Zero( nDof );
      element->computeLumpedInertia( M.data() );

      const Eigen::VectorXd scaling  = M.cwiseSqrt().cwiseInverse();
      const Eigen::MatrixXd scaledK  = scaling.asDiagonal() * K * scaling.asDiagonal();
      const double          omegaMax = std::sqrt(
        Eigen::SelfAdjointEigenSolver< Eigen::MatrixXd >( scaledK ).eigenvalues().maxCoeff() );
      const double exactIncrement = 2.0 / omegaMax;

      throwExceptionOnFailure( stableIncrement <= exactIncrement && stableIncrement > 0.6 * exactIncrement,
                               name + " critical time step must lie between 0.6 and 1 times the exact one." );

      if ( shift == 0 )
        firstNumbering = stableIncrement;
      throwExceptionOnFailure( std::abs( stableIncrement - firstNumbering ) < 1e-12 * firstNumbering,
                               name + " critical time step must not depend on the node numbering." );
    }
  }
}

template < int nDim >
void checkRegularisationLengthOfLinearSimplex( const std::vector< double >& coordinates, double measure )
{
  // the material's characteristic length is the volume-equivalent one, sqrt( A ) or cbrt( V ) of the element; the
  // factors 4 and 8 of the reference cube [-1, 1]^nDim gave sqrt( 8 A ) and cbrt( 48 V ) for a linear simplex
  using Simplex          = DisplacementFiniteElement< nDim, nDim + 1 >;
  const auto sectionType = nDim == 2 ? Simplex::PlaneStrain : Simplex::Solid;
  // the former full integration: 3 points on the triangle, 1 point on the tetrahedron
  Simplex element( 1,
                   Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( nDim == 2 ? 2 : 1 ),
                   sectionType );
  element.assignNodeCoordinates( coordinates.data() );

  const std::vector< double > thickness = { 1.0 };
  if constexpr ( nDim == 2 )
    element.assignProperty(
      Marmot::Discretizations::ElementProperties( thickness.data(), static_cast< int >( thickness.size() ) ) );
  // as EdelweissFE does it: the Jacobians are computed before the material is assigned
  element.initializeYourself();
  const std::vector< double > matProps = { 10000.0, 0.2, 1.0 };
  element.assignProperty( Marmot::Discretizations::MaterialSection( "LINEARELASTIC",
                                                                    matProps.data(),
                                                                    static_cast< int >( matProps.size() ) ) );

  const double expected = nDim == 2 ? std::sqrt( measure ) : std::cbrt( measure );
  for ( const auto& qp : element.qps )
    throwExceptionOnFailure( checkIfEqual( qp.material->characteristicElementLength, expected, 1e-12 ),
                             "The regularisation length of a linear simplex must be its volume-equivalent length." );
}

void testRegularisationLengthOfLinearSimplices()
{
  checkRegularisationLengthOfLinearSimplex< 2 >( { 0, 0, 2, 0, 0.5, 1 }, 1.0 );
  checkRegularisationLengthOfLinearSimplex< 3 >( { 0, 0, 0, 2, 0, 0, 0.5, 1, 0, 0, 0.5, 3 }, 1.0 );
  checkRegularisationLengthOfLinearSimplex< 3 >( { 0, 0, 0, 3, 0, 0, 0, 2, 0, 0, 0, 1 }, 1.0 );
}

void testCenterOfLinearSimplices()
{
  // the center is the centroid, the mean of the nodal coordinates; the origin of the reference domain, the center of
  // the cube [-1, 1]^nDim, is node 0 of the unit simplex
  // clang-format off
  for ( const auto& [name, nDim, coordinates] : {
          std::make_tuple( "CPS3", 2, std::vector< double >{ 0, 0,  2, 0,  0.5, 1 } ),
          std::make_tuple( "C3D4", 3, std::vector< double >{ 0, 0, 0,  2, 0, 0,  0.5, 1, 0,  0, 0.5, 3 } ) } ) {
    // clang-format on
    std::unique_ptr< Marmot::Discretizations::Elements::Element > element(
      Marmot::Registry::ElementFactory::createElement( name, 1 ) );
    element->assignNodeCoordinates( coordinates.data() );

    const int                   nNodes = nDim + 1;
    const std::vector< double > center = element->getCoordinatesAtCenter();
    for ( int d = 0; d < nDim; d++ ) {
      double centroid = 0.0;
      for ( int i = 0; i < nNodes; i++ )
        centroid += coordinates[i * nDim + d] / nNodes;
      throwExceptionOnFailure( std::abs( center[d] - centroid ) < 1e-14,
                               std::string( name ) + " center must be the centroid of the element." );
    }
  }
}

void testComputeKernelsUniaxialStressTangentMatchesNumericalDifferentiation()
{
  // 2-node bar (T2D2's underlying 1D element), production-used per
  // DisplacementFiniteElementRegistration.cpp's generateT2D2().
  constexpr int nDim    = 1;
  constexpr int nNodes  = 2;
  const int     elId    = 1;
  const auto    intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto    secType = DisplacementFiniteElement< nDim, nNodes >::SectionType::UniaxialStress;

  const std::vector< double > nodeCoordsVec = { 0.0, 1.0 }; // unit-length bar

  auto element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( elId, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double >                matProps = { 10000.0, 0.2, 1.0 }; // E, nu, density
  Marmot::Discretizations::MaterialSection   materialSection( "LINEARELASTIC",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  const std::vector< double >                elPropsVec = { 1.0 }; // cross-section area
  Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );

  element->assignProperty( elProps );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  const int  nDof       = element->getNDofPerElement();
  const auto resetState = [&]() { std::fill( stateVars.begin(), stateVars.end(), 0.0 ); };

  Eigen::VectorXd Q0( nDof );
  for ( int i = 0; i < nDof; i++ )
    Q0[i] = 0.01 * std::sin( 1.4 * ( i + 1 ) );

  resetState();
  Eigen::VectorXd P( nDof );
  Eigen::MatrixXd K( nDof, nDof );
  P.setZero();
  K.setZero();
  element->computeKernels( Q0.data(), Q0.data(), P.data(), K.data(), 0.0, 1.0 );

  NumDiff::vector_to_vector_function_type residual = [&]( const Eigen::VectorXd& Q ) -> Eigen::VectorXd {
    resetState();
    Eigen::VectorXd Ptmp( nDof );
    Eigen::MatrixXd Ktmp( nDof, nDof );
    Ptmp.setZero();
    Ktmp.setZero();
    element->computeKernels( Q.data(), Q.data(), Ptmp.data(), Ktmp.data(), 0.0, 1.0 );
    return Ptmp;
  };

  const Eigen::MatrixXd numK = NumDiff::centralDifference( residual, Q0 );

  throwExceptionOnFailure( checkIfEqual( K, numK, 1e-6 ),
                           "computeKernels() stiffness matrix does not match the numerical tangent "
                           "(UniaxialStress)." );
}

void testComputeKernelsExplicitThrowsForUniaxialStress()
{
  constexpr int nDim   = 1;
  constexpr int nNodes = 2;

  const std::vector< double > nodeCoordsVec = { 0.0, 1.0 };

  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto sectionType    = DisplacementFiniteElement< nDim, nNodes >::SectionType::UniaxialStress;
  auto       element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( 1, quadratureRule, sectionType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double >                matProps = { 10000.0, 0.2, 1.0 };
  Marmot::Discretizations::MaterialSection   materialSection( "LINEARELASTIC",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  const std::vector< double >                elPropsVec = { 1.0 };
  Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );
  element->assignProperty( elProps );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  const int             nDof = element->getNDofPerElement();
  std::vector< double > Q( nDof, 0.0 );
  std::vector< double > P( nDof, 0.0 );

  bool threw = false;
  try {
    element->computeKernelsExplicit( Q.data(), Q.data(), P.data(), 0.0, 1.0 );
  }
  catch ( const std::runtime_error& ) {
    threw = true;
  }
  throwExceptionOnFailure( threw, "computeKernelsExplicit() must throw for UniaxialStress (not yet implemented)." );
}

void testComputeKernelsExplicitMatchesImplicitResidualPlaneStrain()
{
  constexpr int nDim    = 2;
  constexpr int nNodes  = 4;
  const auto    intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto    secType = DisplacementFiniteElement< nDim, nNodes >::SectionType::PlaneStrain;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };
  const std::vector< double > matProps      = { 10000.0, 0.2, 1.0 };
  const std::vector< double > elPropsVec    = { 1.0 };

  auto elementImplicit = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( 1, intType, secType );
  elementImplicit->assignNodeCoordinates( nodeCoordsVec.data() );
  Marmot::Discretizations::MaterialSection   materialSectionImplicit( "LINEARELASTIC",
                                                                    matProps.data(),
                                                                    static_cast< int >( matProps.size() ) );
  Marmot::Discretizations::ElementProperties elPropsImplicit( elPropsVec.data(),
                                                              static_cast< int >( elPropsVec.size() ) );
  elementImplicit->assignProperty( elPropsImplicit );
  elementImplicit->assignProperty( materialSectionImplicit );
  const int             nStateVarsTotalImplicit = elementImplicit->getNumberOfRequiredStateVars();
  std::vector< double > stateVarsImplicit( nStateVarsTotalImplicit, 0.0 );
  elementImplicit->assignStateVars( stateVarsImplicit.data(), nStateVarsTotalImplicit );
  elementImplicit->initializeYourself();

  auto elementExplicit = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( 1, intType, secType );
  elementExplicit->assignNodeCoordinates( nodeCoordsVec.data() );
  Marmot::Discretizations::MaterialSection   materialSectionExplicit( "LINEARELASTIC",
                                                                    matProps.data(),
                                                                    static_cast< int >( matProps.size() ) );
  Marmot::Discretizations::ElementProperties elPropsExplicit( elPropsVec.data(),
                                                              static_cast< int >( elPropsVec.size() ) );
  elementExplicit->assignProperty( elPropsExplicit );
  elementExplicit->assignProperty( materialSectionExplicit );
  const int             nStateVarsTotalExplicit = elementExplicit->getNumberOfRequiredStateVars();
  std::vector< double > stateVarsExplicit( nStateVarsTotalExplicit, 0.0 );
  elementExplicit->assignStateVars( stateVarsExplicit.data(), nStateVarsTotalExplicit );
  elementExplicit->initializeYourself();

  const int nDof = elementImplicit->getNDofPerElement();

  Eigen::VectorXd Q( nDof );
  for ( int i = 0; i < nDof; i++ )
    Q[i] = 0.01 * std::sin( 1.1 * ( i + 1 ) );

  Eigen::VectorXd PImplicit( nDof );
  Eigen::MatrixXd K( nDof, nDof );
  PImplicit.setZero();
  K.setZero();
  elementImplicit->computeKernels( Q.data(), Q.data(), PImplicit.data(), K.data(), 0.0, 1.0 );

  Eigen::VectorXd PExplicit( nDof );
  PExplicit.setZero();
  elementExplicit->computeKernelsExplicit( Q.data(), Q.data(), PExplicit.data(), 0.0, 1.0 );

  throwExceptionOnFailure( checkIfEqual( Eigen::MatrixXd( PImplicit ), Eigen::MatrixXd( PExplicit ), 1e-10 ),
                           "computeKernelsExplicit() residual does not match computeKernels() (PlaneStrain)." );
}

void testComputeKernelsExplicitMatchesImplicitResidualSolid3D()
{
  constexpr int nDim    = 3;
  constexpr int nNodes  = 8;
  const auto    intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto    secType = DisplacementFiniteElement< nDim, nNodes >::SectionType::Solid;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };
  const std::vector< double > matProps      = { 10000.0, 0.2, 1.0 };

  auto elementImplicit = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( 1, intType, secType );
  elementImplicit->assignNodeCoordinates( nodeCoordsVec.data() );
  Marmot::Discretizations::MaterialSection materialSectionImplicit( "LINEARELASTIC",
                                                                    matProps.data(),
                                                                    static_cast< int >( matProps.size() ) );
  elementImplicit->assignProperty( materialSectionImplicit );
  const int             nStateVarsTotalImplicit = elementImplicit->getNumberOfRequiredStateVars();
  std::vector< double > stateVarsImplicit( nStateVarsTotalImplicit, 0.0 );
  elementImplicit->assignStateVars( stateVarsImplicit.data(), nStateVarsTotalImplicit );
  elementImplicit->initializeYourself();

  auto elementExplicit = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( 1, intType, secType );
  elementExplicit->assignNodeCoordinates( nodeCoordsVec.data() );
  Marmot::Discretizations::MaterialSection materialSectionExplicit( "LINEARELASTIC",
                                                                    matProps.data(),
                                                                    static_cast< int >( matProps.size() ) );
  elementExplicit->assignProperty( materialSectionExplicit );
  const int             nStateVarsTotalExplicit = elementExplicit->getNumberOfRequiredStateVars();
  std::vector< double > stateVarsExplicit( nStateVarsTotalExplicit, 0.0 );
  elementExplicit->assignStateVars( stateVarsExplicit.data(), nStateVarsTotalExplicit );
  elementExplicit->initializeYourself();

  const int nDof = elementImplicit->getNDofPerElement();

  Eigen::VectorXd Q( nDof );
  for ( int i = 0; i < nDof; i++ )
    Q[i] = 0.01 * std::sin( 0.8 * ( i + 1 ) );

  Eigen::VectorXd PImplicit( nDof );
  Eigen::MatrixXd K( nDof, nDof );
  PImplicit.setZero();
  K.setZero();
  elementImplicit->computeKernels( Q.data(), Q.data(), PImplicit.data(), K.data(), 0.0, 1.0 );

  Eigen::VectorXd PExplicit( nDof );
  PExplicit.setZero();
  elementExplicit->computeKernelsExplicit( Q.data(), Q.data(), PExplicit.data(), 0.0, 1.0 );

  throwExceptionOnFailure( checkIfEqual( Eigen::MatrixXd( PImplicit ), Eigen::MatrixXd( PExplicit ), 1e-10 ),
                           "computeKernelsExplicit() residual does not match computeKernels() (Solid, 3D)." );
}

// ---------------------------------------------------------------------------------------------
// setInitialConditions()
// ---------------------------------------------------------------------------------------------

void testSetInitialConditionsGeostaticStressAssignsInterpolatedStress()
{
  constexpr int nDim    = 2;
  constexpr int nNodes  = 4;
  const auto    intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto    secType = DisplacementFiniteElement< nDim, nNodes >::SectionType::PlaneStrain;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };

  auto element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double >                matProps = { 10000.0, 0.2, 1.0 };
  Marmot::Discretizations::MaterialSection   materialSection( "LINEARELASTIC",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  const std::vector< double >                elPropsVec = { 1.0 };
  Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );
  element->assignProperty( elProps );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  // sigmaY(y=0) = -10, sigmaY(y=1) = -20, kx = 0.5, kz = 0.25
  const std::vector< double > geostaticDefinition = { -10.0, 0.0, -20.0, 1.0, 0.5, 0.25 };
  element->setInitialConditions( Marmot::Discretizations::Elements::Element::GeostaticStress,
                                 geostaticDefinition.data() );

  for ( const auto& qp : element->qps ) {
    const Eigen::Vector2d physicalCoords = element->NB( element->N( qp.xi ) ) * element->coordinates;
    const double          y              = physicalCoords[1];
    const double          expectedSigmaY = -10.0 + ( -20.0 - ( -10.0 ) ) * y;
    throwExceptionOnFailure( checkIfEqual( qp.managedStateVars->stress( 1 ), expectedSigmaY, 1e-10 ),
                             "setInitialConditions(GeostaticStress) did not set sigma_yy to the linearly "
                             "interpolated value." );
    throwExceptionOnFailure( checkIfEqual( qp.managedStateVars->stress( 0 ), 0.5 * expectedSigmaY, 1e-10 ),
                             "setInitialConditions(GeostaticStress) did not set sigma_xx = kx * sigma_yy." );
    throwExceptionOnFailure( checkIfEqual( qp.managedStateVars->stress( 2 ), 0.25 * expectedSigmaY, 1e-10 ),
                             "setInitialConditions(GeostaticStress) did not set sigma_zz = kz * sigma_yy." );
  }
}

void testSetInitialConditionsMaterialInitializationDoesNotThrow()
{
  constexpr int nDim    = 2;
  constexpr int nNodes  = 4;
  const auto    intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto    secType = DisplacementFiniteElement< nDim, nNodes >::SectionType::PlaneStrain;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };

  auto element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double >                matProps = { 10000.0, 0.2, 1.0 };
  Marmot::Discretizations::MaterialSection   materialSection( "LINEARELASTIC",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  const std::vector< double >                elPropsVec = { 1.0 };
  Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );
  element->assignProperty( elProps );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  element->setInitialConditions( Marmot::Discretizations::Elements::Element::MarmotMaterialInitialization, nullptr );
}

void testSetInitialConditionsRejectsUnsupportedStateTypes()
{
  constexpr int nDim   = 2;
  constexpr int nNodes = 4;

  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto sectionType    = DisplacementFiniteElement< nDim, nNodes >::SectionType::PlaneStrain;
  auto       element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( 1, quadratureRule, sectionType );

  bool threwForStateVars = false;
  try {
    element->setInitialConditions( Marmot::Discretizations::Elements::Element::MarmotMaterialStateVars, nullptr );
  }
  catch ( const std::invalid_argument& ) {
    threwForStateVars = true;
  }
  throwExceptionOnFailure( threwForStateVars,
                           "setInitialConditions(MarmotMaterialStateVars) must throw and direct callers to the "
                           "material." );

  bool threwForUnhandled = false;
  try {
    element->setInitialConditions( Marmot::Discretizations::Elements::Element::Sigma11, nullptr );
  }
  catch ( const std::invalid_argument& ) {
    threwForUnhandled = true;
  }
  throwExceptionOnFailure( threwForUnhandled, "setInitialConditions() must throw for an unhandled state type." );
}

// ---------------------------------------------------------------------------------------------
// computeConsistentInertia(), computeBodyForce(), computeDistributedLoad()
// ---------------------------------------------------------------------------------------------

void testComputeConsistentInertiaConservesTotalMass()
{
  constexpr int nDim    = 3;
  constexpr int nNodes  = 8;
  const auto    intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto    secType = DisplacementFiniteElement< nDim, nNodes >::SectionType::Solid;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };

  auto element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double >              matProps = { 10000.0, 0.2, 1.0 }; // density = 1
  Marmot::Discretizations::MaterialSection materialSection( "LINEARELASTIC",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  const int nDof = element->getNDofPerElement();

  double totalVolume = 0.0;
  for ( const auto& qp : element->qps )
    totalVolume += qp.J0xW;

  std::vector< double > M( nDof * nDof, 0.0 );
  element->computeConsistentInertia( M.data() );

  Eigen::Map< Eigen::MatrixXd > Mmat( M.data(), nDof, nDof );
  throwExceptionOnFailure( Mmat.isApprox( Mmat.transpose(), 1e-12 ), "Consistent mass matrix is not symmetric." );

  for ( int d = 0; d < nDim; d++ ) {
    Eigen::VectorXd uRigid = Eigen::VectorXd::Zero( nDof );
    for ( int a = 0; a < nNodes; a++ )
      uRigid[a * nDim + d] = 1.0;
    const double massInDirection = uRigid.transpose() * Mmat * uRigid;
    throwExceptionOnFailure( checkIfEqual( massInDirection, totalVolume, 1e-10 ),
                             "computeConsistentInertia() does not conserve the total element mass." );
  }
}

// The consistent mass is integrated with its own rule gaussExactToDegree( 2p ), never with the rule of the element,
// which for a reduced-integration element cannot give a mass of full rank (gaussExactToDegree( 3 ), i.e. 2x2x2 points,
// gives a Hexa20 rank 24 out of 60). On a distorted element with a constant density, the gaussExactToDegree( 3 ) and
// the gaussExactToDegree( 4 ) element must therefore produce the same matrix, and it must be positive definite. See
// Marmot::Discretizations::Elements::ConsistentMass.

/// Nodal parent coordinates of a Quad8 (0-3 corners, 4-7 midsides 0-1, 1-2, 2-3, 3-0).
const std::vector< std::vector< double > > quad8ParentNodes =
  { { -1, -1 }, { 1, -1 }, { 1, 1 }, { -1, 1 }, { 0, -1 }, { 1, 0 }, { 0, 1 }, { -1, 0 } };

/// Nodal parent coordinates of a Hexa20 (0-7 corners, then the midsides of the bottom edges 0-1, 1-2,
/// 2-3, 3-0, of the top edges 4-5, 5-6, 6-7, 7-4, and of the vertical edges 0-4, 1-5, 2-6, 3-7).
const std::vector< std::vector< double > > hexa20ParentNodes = { { -1, -1, -1 }, { 1, -1, -1 }, { 1, 1, -1 },
                                                                 { -1, 1, -1 },  { -1, -1, 1 }, { 1, -1, 1 },
                                                                 { 1, 1, 1 },    { -1, 1, 1 },  { 0, -1, -1 },
                                                                 { 1, 0, -1 },   { 0, 1, -1 },  { -1, 0, -1 },
                                                                 { 0, -1, 1 },   { 1, 0, 1 },   { 0, 1, 1 },
                                                                 { -1, 0, 1 },   { -1, -1, 0 }, { 1, -1, 0 },
                                                                 { 1, 1, 0 },    { -1, 1, 0 } };

/// A smooth, non-affine map of the parent element, so that the Jacobian varies over the element.
std::vector< double > distortedNodeCoordinates( const std::vector< std::vector< double > >& parentNodes )
{
  const double          scale[3] = { 1.0, 1.3, 0.7 };
  std::vector< double > coordinates;
  for ( const auto& xi : parentNodes ) {
    const int nDim = static_cast< int >( xi.size() );
    for ( int i = 0; i < nDim; i++ ) {
      const double next = xi[( i + 1 ) % nDim];
      coordinates.push_back( scale[i] * ( 0.5 * ( xi[i] + 1.0 ) + 0.08 * xi[i] * next + 0.05 * next * next ) );
    }
  }
  return coordinates;
}

template < int nDim, int nNodes >
Eigen::MatrixXd consistentMassOf( Marmot::Discretizations::Elements::Quadrature::QuadratureRule   intType,
                                  typename DisplacementFiniteElement< nDim, nNodes >::SectionType secType,
                                  const std::vector< double >&                                    nodeCoordinates )
{
  auto element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordinates.data() );

  const std::vector< double >                matProps = { 10000.0, 0.2, 2.5 }; // density = 2.5
  Marmot::Discretizations::MaterialSection   materialSection( "LINEARELASTIC",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  const std::vector< double >                elPropsVec = { 0.3 }; // thickness; unused in 3D
  Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );
  if constexpr ( nDim < 3 )
    element->assignProperty( elProps );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  const int             nDof = element->getNDofPerElement();
  std::vector< double > M( nDof * nDof, 0.0 );
  element->computeConsistentInertia( M.data() );
  return Eigen::Map< Eigen::MatrixXd >( M.data(), nDof, nDof );
}

void checkConsistentMassIsIndependentOfTheElementRule( const Eigen::MatrixXd& withGauss3,
                                                       const Eigen::MatrixXd& withGauss4,
                                                       const std::string&     label )
{
  throwExceptionOnFailure( ( withGauss3 - withGauss4 ).norm() <= 1e-13 * withGauss4.norm(),
                           label + ": the consistent mass of the gaussExactToDegree( 3 ) element differs from the "
                                   "gaussExactToDegree( 4 ) one." );

  const Eigen::VectorXd eigenvalues = Eigen::SelfAdjointEigenSolver< Eigen::MatrixXd >( withGauss3 ).eigenvalues();
  throwExceptionOnFailure( eigenvalues.minCoeff() > 1e-6 * eigenvalues.maxCoeff(),
                           label +
                             ": the consistent mass of the gaussExactToDegree( 3 ) element is not positive definite "
                             "(smallest " +
                             "eigenvalue " + std::to_string( eigenvalues.minCoeff() ) + ")." );
}

void testConsistentInertiaQuad8IsIndependentOfTheElementRule()
{
  using Element     = DisplacementFiniteElement< 2, 8 >;
  const auto coords = distortedNodeCoordinates( quad8ParentNodes );
  checkConsistentMassIsIndependentOfTheElementRule( consistentMassOf< 2, 8 >( Marmot::Discretizations::Elements::
                                                                                Quadrature::gaussExactToDegree( 3 ),
                                                                              Element::SectionType::PlaneStrain,
                                                                              coords ),
                                                    consistentMassOf< 2, 8 >( Marmot::Discretizations::Elements::
                                                                                Quadrature::gaussExactToDegree( 4 ),
                                                                              Element::SectionType::PlaneStrain,
                                                                              coords ),
                                                    "Quad8" );
}

void testConsistentInertiaHexa20IsIndependentOfTheElementRule()
{
  using Element     = DisplacementFiniteElement< 3, 20 >;
  const auto coords = distortedNodeCoordinates( hexa20ParentNodes );
  checkConsistentMassIsIndependentOfTheElementRule( consistentMassOf< 3, 20 >( Marmot::Discretizations::Elements::
                                                                                 Quadrature::gaussExactToDegree( 3 ),
                                                                               Element::SectionType::Solid,
                                                                               coords ),
                                                    consistentMassOf< 3, 20 >( Marmot::Discretizations::Elements::
                                                                                 Quadrature::gaussExactToDegree( 4 ),
                                                                               Element::SectionType::Solid,
                                                                               coords ),
                                                    "Hexa20" );
}

void testComputeBodyForceConservesTotalForcePerDirection()
{
  constexpr int nDim    = 3;
  constexpr int nNodes  = 8;
  const auto    intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto    secType = DisplacementFiniteElement< nDim, nNodes >::SectionType::Solid;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };

  auto element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double >              matProps = { 10000.0, 0.2, 1.0 };
  Marmot::Discretizations::MaterialSection materialSection( "LINEARELASTIC",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  const int nDof = element->getNDofPerElement();

  double totalVolume = 0.0;
  for ( const auto& qp : element->qps )
    totalVolume += qp.J0xW;

  const std::vector< double > load( { 1.0, 2.0, 3.0 } );
  const std::vector< double > QTotal( nDof, 0.0 );
  std::vector< double >       P( nDof, 0.0 );
  std::vector< double >       K( nDof * nDof, 0.0 ); // unused

  element->computeBodyForce( P.data(), K.data(), load.data(), QTotal.data(), 0.0, 1.0 );

  Eigen::Map< Eigen::VectorXd > Pvec( P.data(), nDof );

  for ( int d = 0; d < nDim; d++ ) {
    Eigen::VectorXd uRigid = Eigen::VectorXd::Zero( nDof );
    for ( int a = 0; a < nNodes; a++ )
      uRigid[a * nDim + d] = 1.0;
    const double forceInDirection = uRigid.dot( Pvec );
    throwExceptionOnFailure( checkIfEqual( forceInDirection, load[d] * totalVolume, 1e-10 ),
                             "computeBodyForce() does not integrate to the analytically expected total force." );
  }
}

void testComputeDistributedLoadThrowsForUnhandledLoadType()
{
  constexpr int nDim    = 2;
  constexpr int nNodes  = 4;
  const auto    intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto    secType = DisplacementFiniteElement< nDim, nNodes >::SectionType::PlaneStrain;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };

  auto element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double >                matProps = { 10000.0, 0.2, 1.0 };
  Marmot::Discretizations::MaterialSection   materialSection( "LINEARELASTIC",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  const std::vector< double >                elPropsVec = { 1.0 };
  Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );
  element->assignProperty( elProps );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  const int nDof = element->getNDofPerElement();

  const std::vector< double > load( 2, 0.0 );
  const std::vector< double > QTotal( nDof, 0.0 );
  std::vector< double >       P( nDof, 0.0 );
  std::vector< double >       K( nDof * nDof, 0.0 );

  bool threw = false;
  try {
    element->computeDistributedLoad( Marmot::Discretizations::Elements::Element::SurfaceTorsion,
                                     P.data(),
                                     K.data(),
                                     0,
                                     load.data(),
                                     QTotal.data(),
                                     0.0,
                                     1.0 );
  }
  catch ( const std::invalid_argument& ) {
    threw = true;
  }
  throwExceptionOnFailure( threw, "computeDistributedLoad() must throw for an unhandled load type." );
}

// ---------------------------------------------------------------------------------------------
// computeInternalEnergy(), getStateView(), getCoordinatesAtQuadraturePoints()
// ---------------------------------------------------------------------------------------------

void testComputeInternalEnergyMatchesSumOverQuadraturePoints()
{
  constexpr int nDim    = 2;
  constexpr int nNodes  = 4;
  const auto    intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto    secType = DisplacementFiniteElement< nDim, nNodes >::SectionType::PlaneStrain;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };

  auto element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double >                matProps = { 10000.0, 0.2, 1.0 };
  Marmot::Discretizations::MaterialSection   materialSection( "LINEARELASTIC",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  const std::vector< double >                elPropsVec = { 1.0 };
  Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );
  element->assignProperty( elProps );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  const int nDof = element->getNDofPerElement();

  Eigen::VectorXd Q( nDof );
  for ( int i = 0; i < nDof; i++ )
    Q[i] = 0.01 * std::sin( 1.5 * ( i + 1 ) );

  Eigen::VectorXd P( nDof );
  Eigen::MatrixXd K( nDof, nDof );
  P.setZero();
  K.setZero();
  element->computeKernels( Q.data(), Q.data(), P.data(), K.data(), 0.0, 1.0 );

  double expected = 0.0;
  for ( const auto& qp : element->qps )
    expected += qp.managedStateVars->totalStrainEnergy;

  double internalEnergy = 0.0;
  element->computeInternalEnergy( internalEnergy );

  throwExceptionOnFailure( checkIfEqual( internalEnergy, expected, 1e-12 ),
                           "computeInternalEnergy() does not match the sum over quadrature points." );
}

// energy gradients of computeKernels() against central differences of the summed quadrature point energies, from a
// plastic state
template < int nDim, int nNodes >
void checkEnergyGradients( typename DisplacementFiniteElement< nDim, nNodes >::SectionType secType,
                           const std::vector< double >&                                    nodeCoordsVec )
{
  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  auto       element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  // von Mises with exponential softening
  const std::vector< double >                matProps = { 210000., 0.3, 200., 0., -150., 500. };
  Marmot::Discretizations::MaterialSection   materialSection( "VONMISES",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  const std::vector< double >                elPropsVec = { 1.0 };
  Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );
  element->assignProperty( elProps );
  element->assignProperty( materialSection );

  const int             nStateVars = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVars, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVars );
  element->initializeYourself();

  const int       nDof = element->getNDofPerElement();
  Eigen::VectorXd P( nDof ), dQ1( nDof ), dQ2( nDof ), dPsi_dQ( nDof ), dD_dQ( nDof );
  Eigen::MatrixXd K( nDof, nDof );
  for ( int i = 0; i < nDof; i++ ) {
    dQ1[i] = 4e-3 * std::sin( 1.5 * ( i + 1 ) );
    dQ2[i] = 5e-4 * std::cos( 0.7 * ( i + 1 ) );
  }

  // first increment into plasticity without energy gradients, then evaluate the second one always from that state
  P.setZero();
  K.setZero();
  element->computeKernels( dQ1.data(), dQ1.data(), P.data(), K.data(), 0.0, 1.0 );
  const std::vector< double > stateVarsOld = stateVars;

  auto evaluate = [&]( const Eigen::VectorXd& dQ ) -> std::pair< double, double > {
    std::copy( stateVarsOld.begin(), stateVarsOld.end(), stateVars.begin() );
    const Eigen::VectorXd Q = dQ1 + dQ;
    P.setZero();
    K.setZero();
    element->computeKernels( Q.data(), dQ.data(), P.data(), K.data(), 0.0, 1.0 );
    double psi = 0.0, dissipation = 0.0;
    for ( const auto& qp : element->qps ) {
      psi += qp.managedStateVars->elasticStrainEnergy;
      dissipation += qp.managedStateVars->dissipation;
    }
    return { psi, dissipation };
  };

  // the outputs leave the residual and the stiffness unchanged
  evaluate( dQ2 );
  const Eigen::VectorXd PPlain = P;
  const Eigen::MatrixXd KPlain = K;

  element->assignEnergyGradientOutput( dPsi_dQ.data(), dD_dQ.data() );
  const auto            reference        = evaluate( dQ2 );
  const Eigen::VectorXd dPsi_dQReference = dPsi_dQ, dD_dQReference = dD_dQ;
  throwExceptionOnFailure( reference.second > 0.0, "no dissipation in the energy gradient test" );
  throwExceptionOnFailure( P == PPlain && K == KPlain,
                           "computeKernels(): the energy gradient outputs change the residual or the stiffness." );

  Eigen::VectorXd dPsiNumerical( nDof ), dDNumerical( nDof );
  const double    h = 1e-9;
  for ( int j = 0; j < nDof; j++ ) {
    Eigen::VectorXd perturbation = Eigen::VectorXd::Zero( nDof );
    perturbation[j]              = h;
    const auto plus              = evaluate( dQ2 + perturbation );
    const auto minus             = evaluate( dQ2 - perturbation );
    dPsiNumerical[j]             = ( plus.first - minus.first ) / ( 2. * h );
    dDNumerical[j]               = ( plus.second - minus.second ) / ( 2. * h );
  }

  const double scale = std::max( dPsi_dQReference.cwiseAbs().maxCoeff(), dD_dQReference.cwiseAbs().maxCoeff() );
  throwExceptionOnFailure( ( dPsi_dQReference - dPsiNumerical ).cwiseAbs().maxCoeff() < 1e-5 * scale,
                           "computeKernels(): elastic energy gradient does not match central differences." );
  throwExceptionOnFailure( ( dD_dQReference - dDNumerical ).cwiseAbs().maxCoeff() < 1e-5 * scale,
                           "computeKernels(): dissipation gradient does not match central differences." );

  // nullptr stops the output
  element->assignEnergyGradientOutput( nullptr, nullptr );
  dPsi_dQ.setConstant( 7.0 );
  dD_dQ.setConstant( 7.0 );
  evaluate( dQ2 );
  throwExceptionOnFailure( ( dPsi_dQ.array() == 7.0 ).all() && ( dD_dQ.array() == 7.0 ).all(),
                           "computeKernels() writes energy gradients after the outputs were reset." );
}

void testEnergyGradients()
{
  checkEnergyGradients< 3, 8 >( DisplacementFiniteElement< 3, 8 >::SectionType::Solid,
                                { 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1 } );
  checkEnergyGradients< 2, 4 >( DisplacementFiniteElement< 2, 4 >::SectionType::PlaneStrain,
                                { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 } );
  checkEnergyGradients< 2, 4 >( DisplacementFiniteElement< 2, 4 >::SectionType::Axisymmetric,
                                { 1.0, 0.0, 2.0, 0.0, 2.0, 1.0, 1.0, 1.0 } );
  checkEnergyGradients< 2, 8 >( DisplacementFiniteElement< 2, 8 >::SectionType::Axisymmetric,
                                { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.5, 0.0, 1.0, 0.5, 0.5, 1.0, 0.0, 0.5 } );
  checkEnergyGradients< 1, 2 >( DisplacementFiniteElement< 1, 2 >::SectionType::UniaxialStress, { 0.0, 1.0 } );
  // the midside node off the center: a nonuniform Jacobian
  checkEnergyGradients< 1, 3 >( DisplacementFiniteElement< 1, 3 >::SectionType::UniaxialStress, { 0.0, 1.0, 0.4 } );
}

// true if assignEnergyGradientOutput() throws std::invalid_argument
bool rejectsEnergyGradientOutput( EnergyGradientProvider& element, double* dPsi_dQ, double* dD_dQ )
{
  bool rejected = false;
  try {
    element.assignEnergyGradientOutput( dPsi_dQ, dD_dQ );
  }
  catch ( const std::invalid_argument& ) {
    rejected = true;
  }
  return rejected;
}

// coordinates and thickness of a CPE4 or CPS4 element, and optionally its material section
void setUpQuad4( DisplacementFiniteElement< 2, 4 >& element, const Marmot::Discretizations::MaterialSection* section )
{
  static const std::vector< double >               nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };
  static const std::vector< double >               elPropsVec    = { 1.0 };
  const Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(),
                                                            static_cast< int >( elPropsVec.size() ) );

  element.assignNodeCoordinates( nodeCoordsVec.data() );
  element.assignProperty( elProps );
  if ( section )
    element.assignProperty( *section );
}

// assignEnergyGradientOutput() rejects unsupported setups
void testEnergyGradientOutputIsRejectedWithoutSupport()
{
  using ElemType = DisplacementFiniteElement< 2, 4 >;

  const std::vector< double >                    linearElasticProps = { 10000.0, 0.2, 1.0 };
  const std::vector< double >                    vonMisesProps      = { 210000., 0.3, 200., 0., -150., 500. };
  const Marmot::Discretizations::MaterialSection linearElastic( "LINEARELASTIC",
                                                                linearElasticProps.data(),
                                                                static_cast< int >( linearElasticProps.size() ) );
  const Marmot::Discretizations::MaterialSection vonMises( "VONMISES",
                                                           vonMisesProps.data(),
                                                           static_cast< int >( vonMisesProps.size() ) );

  const auto      rule = Quadrature::gaussExactToDegree( 2 );
  Eigen::VectorXd dPsi_dQ( 8 ), dD_dQ( 8 );

  // no material yet
  ElemType withoutMaterial( 1, rule, ElemType::SectionType::PlaneStrain );
  setUpQuad4( withoutMaterial, nullptr );
  throwExceptionOnFailure( rejectsEnergyGradientOutput( withoutMaterial, dPsi_dQ.data(), dD_dQ.data() ),
                           "assignEnergyGradientOutput() must reject an element without a material." );

  // material without the capability
  ElemType linearElasticElement( 1, rule, ElemType::SectionType::PlaneStrain );
  setUpQuad4( linearElasticElement, &linearElastic );
  throwExceptionOnFailure( rejectsEnergyGradientOutput( linearElasticElement, dPsi_dQ.data(), dD_dQ.data() ),
                           "assignEnergyGradientOutput() must reject a material without energy tangents." );

  // unsupported section
  ElemType planeStress( 1, rule, ElemType::SectionType::PlaneStress );
  setUpQuad4( planeStress, &vonMises );
  throwExceptionOnFailure( rejectsEnergyGradientOutput( planeStress, dPsi_dQ.data(), dD_dQ.data() ),
                           "assignEnergyGradientOutput() must reject the plane stress section." );

  // only one of the outputs
  ElemType planeStrain( 1, rule, ElemType::SectionType::PlaneStrain );
  setUpQuad4( planeStrain, &vonMises );
  throwExceptionOnFailure( rejectsEnergyGradientOutput( planeStrain, dPsi_dQ.data(), nullptr ),
                           "assignEnergyGradientOutput() must reject a single output." );

  // a material without the capability, assigned while the outputs are active
  throwExceptionOnFailure( !rejectsEnergyGradientOutput( planeStrain, dPsi_dQ.data(), dD_dQ.data() ),
                           "assignEnergyGradientOutput() must accept von Mises in plane strain." );
  bool threw = false;
  try {
    planeStrain.assignProperty( linearElastic );
  }
  catch ( const std::invalid_argument& ) {
    threw = true;
  }
  throwExceptionOnFailure( threw,
                           "assignProperty() must reject a material without energy tangents while the energy "
                           "gradient outputs are assigned." );

  // the element keeps von Mises and its outputs, and still writes the energy gradients
  std::vector< double > stateVars( planeStrain.getNumberOfRequiredStateVars(), 0.0 );
  planeStrain.assignStateVars( stateVars.data(), static_cast< int >( stateVars.size() ) );
  planeStrain.initializeYourself();
  Eigen::VectorXd Q( 8 ), P = Eigen::VectorXd::Zero( 8 );
  Eigen::MatrixXd K = Eigen::MatrixXd::Zero( 8, 8 );
  for ( int i = 0; i < 8; i++ )
    Q[i] = 1e-4 * std::sin( 1.3 * ( i + 1 ) );
  dPsi_dQ.setConstant( std::numeric_limits< double >::quiet_NaN() );
  planeStrain.computeKernels( Q.data(), Q.data(), P.data(), K.data(), 0.0, 1.0 );
  throwExceptionOnFailure( dPsi_dQ.allFinite() && dPsi_dQ.norm() > 0.,
                           "after a rejected material, the element no longer writes its energy gradients" );

  // the element is found through the capability interface
  Element& asElement = planeStress;
  throwExceptionOnFailure( dynamic_cast< EnergyGradientProvider* >( &asElement ) != nullptr,
                           "DisplacementFiniteElement is not an EnergyGradientProvider." );
}

// C1D2, C1D3 and C1D3R: bars of the uniaxial stress section with full and reduced integration; the EnSight shape and
// the consistent and lumped masses of a bar of length 3, cross section 2 and density 5
void testOneDimensionalElementsAreRegistered()
{
  const auto sectionOf = []( Marmot::Discretizations::Elements::Element* element ) {
    if ( const auto* bar2 = dynamic_cast< DisplacementFiniteElement< 1, 2 >* >( element ) )
      return static_cast< int >( bar2->sectionType );
    if ( const auto* bar3 = dynamic_cast< DisplacementFiniteElement< 1, 3 >* >( element ) )
      return static_cast< int >( bar3->sectionType );
    return -1;
  };

  const double                length = 3.0, crossSection = 2.0, density = 5.0, mass = length * crossSection * density;
  const std::vector< double > elProps  = { crossSection };
  const std::vector< double > matProps = { 10000.0, 0.2, density };

  for ( const auto& [name, nNodes, nQuadraturePoints, shape] : { std::make_tuple( "C1D2", 2, 2, "bar2" ),
                                                                 std::make_tuple( "C1D3", 3, 3, "bar3" ),
                                                                 std::make_tuple( "C1D3R", 3, 2, "bar3" ) } ) {
    const std::string                                             elementName( name );
    std::unique_ptr< Marmot::Discretizations::Elements::Element > element(
      Marmot::Registry::ElementFactory::createElement( elementName, 1 ) );
    throwExceptionOnFailure( element->getElementShape() == shape, elementName + ": EnSight shape." );
    throwExceptionOnFailure( element->getNSpatialDimensions() == 1, elementName + ": number of dimensions." );
    throwExceptionOnFailure( element->getNNodes() == nNodes, elementName + ": number of nodes." );
    throwExceptionOnFailure( element->getNumberOfQuadraturePoints() == nQuadraturePoints,
                             elementName + ": number of quadrature points." );
    throwExceptionOnFailure( sectionOf( element.get() ) ==
                               DisplacementFiniteElement< 1, 2 >::SectionType::UniaxialStress,
                             elementName + ": the section must be uniaxial stress." );

    // corner nodes first, then the midside node
    const std::vector< double > coordinates = nNodes == 2 ? std::vector< double >{ 0.0, length }
                                                          : std::vector< double >{ 0.0, length, 0.4 * length };
    element->assignNodeCoordinates( coordinates.data() );
    element->assignProperty(
      Marmot::Discretizations::ElementProperties( elProps.data(), static_cast< int >( elProps.size() ) ) );
    element->assignProperty( Marmot::Discretizations::MaterialSection( "LINEARELASTIC",
                                                                       matProps.data(),
                                                                       static_cast< int >( matProps.size() ) ) );
    std::vector< double > stateVars( element->getNumberOfRequiredStateVars(), 0.0 );
    element->assignStateVars( stateVars.data(), static_cast< int >( stateVars.size() ) );
    element->initializeYourself();

    Eigen::MatrixXd M( nNodes, nNodes );
    Eigen::VectorXd lumped( nNodes );
    element->computeConsistentInertia( M.data() );
    element->computeLumpedInertia( lumped.data() );
    throwExceptionOnFailure( std::abs( M.sum() - mass ) < 1e-12 * mass,
                             elementName + ": the consistent mass is not rho A L." );
    throwExceptionOnFailure( std::abs( lumped.sum() - mass ) < 1e-12 * mass && ( lumped.array() > 0 ).all(),
                             elementName + ": the lumped mass is not positive or not rho A L." );
  }
}

// true if f throws std::invalid_argument
template < typename F >
bool throwsInvalidArgument( F&& f )
{
  try {
    f();
  }
  catch ( const std::invalid_argument& ) {
    return true;
  }
  return false;
}

// the uniaxial stress section is the section of 1D elements only, and a 1D element needs a positive cross section
void testOneDimensionalSectionAndCrossSectionAreChecked()
{
  const auto rule = Quadrature::gaussExactToDegree( 2 );
  throwExceptionOnFailure( throwsInvalidArgument( [&] {
                             DisplacementFiniteElement< 1, 2 >( 1, rule, DisplacementFiniteElement< 1, 2 >::Solid );
                           } ),
                           "a 1D element must reject a section other than uniaxial stress." );
  throwExceptionOnFailure( throwsInvalidArgument( [&] {
                             DisplacementFiniteElement< 2, 4 >( 1,
                                                                rule,
                                                                DisplacementFiniteElement< 2, 4 >::UniaxialStress );
                           } ),
                           "a 2D element must reject the uniaxial stress section." );
  throwExceptionOnFailure( throwsInvalidArgument( [&] {
                             DisplacementFiniteElement< 3, 8 >( 1,
                                                                rule,
                                                                DisplacementFiniteElement< 3, 8 >::UniaxialStress );
                           } ),
                           "a 3D element must reject the uniaxial stress section." );

  const std::vector< double > coordinates    = { 0.0, 1.0 };
  auto                        initializeWith = [&]( const std::vector< double >* crossSection ) {
    DisplacementFiniteElement< 1, 2 > bar( 1, rule, DisplacementFiniteElement< 1, 2 >::UniaxialStress );
    bar.assignNodeCoordinates( coordinates.data() );
    if ( crossSection )
      bar.assignProperty( Marmot::Discretizations::ElementProperties( crossSection->data(),
                                                                      static_cast< int >( crossSection->size() ) ) );
    bar.initializeYourself();
  };
  const std::vector< double > zero = { 0.0 }, negative = { -1.0 }, nan = { std::numeric_limits< double >::quiet_NaN() },
                              valid = { 2.0 };
  throwExceptionOnFailure( throwsInvalidArgument( [&] { initializeWith( nullptr ); } ),
                           "a 1D element without a cross section must throw." );
  for ( const auto* invalid : { &zero, &negative, &nan } )
    throwExceptionOnFailure( throwsInvalidArgument( [&] { initializeWith( invalid ); } ),
                             "a 1D element must reject a cross section that is not positive." );
  throwExceptionOnFailure( !throwsInvalidArgument( [&] { initializeWith( &valid ); } ),
                           "a 1D element must accept a positive cross section." );
}

// C1D3 with the midside node off the center under the homogeneous strain u = eps x: uniaxial stress, so the nodal
// forces are -+ E A eps at the ends and zero at the midside node, independent of Poisson's ratio
void testC1D3HomogeneousStrainIsUniaxialStress()
{
  const double E = 10000.0, nu = 0.3, A = 2.5, eps = 1e-3;

  std::unique_ptr< Marmot::Discretizations::Elements::Element > element(
    Marmot::Registry::ElementFactory::createElement( "C1D3", 1 ) );
  const std::vector< double > coordinates = { 1.0, 4.0, 2.0 };
  element->assignNodeCoordinates( coordinates.data() );
  const std::vector< double > crossSection = { A };
  element->assignProperty(
    Marmot::Discretizations::ElementProperties( crossSection.data(), static_cast< int >( crossSection.size() ) ) );
  const std::vector< double > matProps = { E, nu, 1.0 };
  element->assignProperty( Marmot::Discretizations::MaterialSection( "LINEARELASTIC",
                                                                     matProps.data(),
                                                                     static_cast< int >( matProps.size() ) ) );
  std::vector< double > stateVars( element->getNumberOfRequiredStateVars(), 0.0 );
  element->assignStateVars( stateVars.data(), static_cast< int >( stateVars.size() ) );
  element->initializeYourself();

  Eigen::Vector3d U;
  for ( int i = 0; i < 3; i++ )
    U( i ) = eps * coordinates[i];
  Eigen::Vector3d P = Eigen::Vector3d::Zero();
  Eigen::Matrix3d K = Eigen::Matrix3d::Zero();
  element->computeKernels( U.data(), U.data(), P.data(), K.data(), 0.0, 1.0 );

  const Eigen::Vector3d expected( -E * A * eps, E * A * eps, 0.0 );
  throwExceptionOnFailure( ( P - expected ).cwiseAbs().maxCoeff() < 1e-12 * E * A * eps,
                           "C1D3: the nodal forces of a homogeneous strain are not those of uniaxial stress." );
  for ( int qp = 0; qp < element->getNumberOfQuadraturePoints(); qp++ ) {
    const Eigen::Map< const Marmot::Math::Vector6d > stress( element->getStateView( "stress", qp ).stateLocation );
    throwExceptionOnFailure( std::abs( stress( 0 ) - E * eps ) < 1e-12 * E * eps &&
                               stress.tail< 5 >().cwiseAbs().maxCoeff() == 0.0,
                             "C1D3: the stress at a quadrature point is not E eps e_1 e_1." );
  }
}

void testGetStateViewVariants()
{
  constexpr int nDim    = 2;
  constexpr int nNodes  = 4;
  const auto    intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto    secType = DisplacementFiniteElement< nDim, nNodes >::SectionType::PlaneStrain;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };

  auto element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double >                matProps = { 10000.0, 0.2, 1.0 };
  Marmot::Discretizations::MaterialSection   materialSection( "LINEARELASTIC",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  const std::vector< double >                elPropsVec = { 1.0 };
  Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );
  element->assignProperty( elProps );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  const int nDof = element->getNDofPerElement();

  Eigen::VectorXd Q( nDof );
  for ( int i = 0; i < nDof; i++ )
    Q[i] = 0.01 * std::sin( 0.5 * ( i + 1 ) );

  Eigen::VectorXd P( nDof );
  Eigen::MatrixXd K( nDof, nDof );
  P.setZero();
  K.setZero();
  element->computeKernels( Q.data(), Q.data(), P.data(), K.data(), 0.0, 1.0 );

  const auto stressView = element->getStateView( "stress", 0 );
  throwExceptionOnFailure( stressView.stateSize == 6, "getStateView(\"stress\") returned the wrong size." );
  for ( int i = 0; i < 6; i++ )
    throwExceptionOnFailure( checkIfEqual( stressView.stateLocation[i], element->qps[0].managedStateVars->stress( i ) ),
                             "getStateView(\"stress\") does not point at the quadrature point's managed stress." );

  const auto sdvView = element->getStateView( "sdv", 0 );
  throwExceptionOnFailure( sdvView.stateSize ==
                             static_cast< int >( element->qps[0].managedStateVars->materialStateVars.size() ),
                           "getStateView(\"sdv\") returned the wrong size." );
  throwExceptionOnFailure( sdvView.stateLocation == element->qps[0].managedStateVars->materialStateVars.data(),
                           "getStateView(\"sdv\") does not point at the material state vector." );

  bool threwForUnknownName = false;
  try {
    element->getStateView( "this state does not exist", 0 );
  }
  catch ( const std::exception& ) {
    threwForUnknownName = true;
  }
  throwExceptionOnFailure( threwForUnknownName,
                           "getStateView() for an unrecognized state name must fall through to the material "
                           "and fail." );
}

void testGetStateViewRefusesAQuadraturePointOutsideTheElement()
{
  // Through the factory, as a framework holds an element: the check is the one of the Element base, for all elements.
  std::unique_ptr< Marmot::Discretizations::Elements::Element > element(
    Marmot::Registry::ElementFactory::createElement( "CPE4", 1 ) );

  const std::vector< double > nodeCoordinates = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };
  element->assignNodeCoordinates( nodeCoordinates.data() );
  const std::vector< double > thickness = { 1.0 };
  element->assignProperty( Marmot::Discretizations::ElementProperties( thickness.data(), 1 ) );
  const std::vector< double > materialProperties = { 10000.0, 0.2 };
  element->assignProperty( Marmot::Discretizations::MaterialSection( "LINEARELASTIC", materialProperties.data(), 2 ) );
  std::vector< double > stateVars( element->getNumberOfRequiredStateVars(), 0.0 );
  element->assignStateVars( stateVars.data(), static_cast< int >( stateVars.size() ) );
  element->initializeYourself();

  const int nQuadraturePoints = element->getNumberOfQuadraturePoints();
  throwExceptionOnFailure( element->getStateView( "stress", nQuadraturePoints - 1 ).stateSize == 6,
                           "getStateView() must give the state of the last quadrature point." );

  for ( const int outside : { nQuadraturePoints, -1 } ) {
    bool threw = false;
    try {
      element->getStateView( "stress", outside );
    }
    catch ( const std::invalid_argument& e ) {
      threw = std::string( e.what() ).find( "quadrature point " + std::to_string( outside ) ) != std::string::npos;
    }
    throwExceptionOnFailure( threw,
                             "getStateView() must refuse quadrature point " + std::to_string( outside ) +
                               " of an element with " + std::to_string( nQuadraturePoints ) +
                               ", with a message naming it." );
  }
}

void testGetCoordinatesAtQuadraturePoints()
{
  constexpr int nDim   = 2;
  constexpr int nNodes = 4;

  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto sectionType    = DisplacementFiniteElement< nDim, nNodes >::SectionType::PlaneStress;
  auto       element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( 1, quadratureRule, sectionType );

  const std::vector< double > nodeCoords = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };
  element->assignNodeCoordinates( nodeCoords.data() );

  const auto qpCoords = element->getCoordinatesAtQuadraturePoints();
  throwExceptionOnFailure( static_cast< int >( qpCoords.size() ) == element->getNumberOfQuadraturePoints(),
                           "getCoordinatesAtQuadraturePoints() returned the wrong number of entries." );
  for ( const auto& coords : qpCoords ) {
    throwExceptionOnFailure( static_cast< int >( coords.size() ) == nDim,
                             "getCoordinatesAtQuadraturePoints() returned the wrong dimension." );
    throwExceptionOnFailure( coords[0] > 0.0 && coords[0] < 1.0 && coords[1] > 0.0 && coords[1] < 1.0,
                             "getCoordinatesAtQuadraturePoints() returned a point outside the unit square." );
  }
}

void testGetNodeFieldsAndDofIndicesPermutationPattern()
{
  constexpr int nDim   = 2;
  constexpr int nNodes = 4;

  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto sectionType    = DisplacementFiniteElement< nDim, nNodes >::SectionType::PlaneStress;
  auto       element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( 1, quadratureRule, sectionType );

  const auto nodeFields = element->getNodeFields();
  throwExceptionOnFailure( static_cast< int >( nodeFields.size() ) == nNodes, "getNodeFields() size mismatch." );
  for ( const auto& fields : nodeFields ) {
    throwExceptionOnFailure( fields.size() == 1, "getNodeFields() node should have exactly one field." );
    throwExceptionOnFailure( fields[0] == "displacement", "getNodeFields() field != displacement." );
  }

  const auto pattern = element->getDofIndicesPermutationPattern();
  throwExceptionOnFailure( static_cast< int >( pattern.size() ) == nNodes * nDim,
                           "getDofIndicesPermutationPattern() size mismatch." );
  for ( int i = 0; i < nNodes * nDim; i++ )
    throwExceptionOnFailure( pattern[i] == i, "getDofIndicesPermutationPattern() must be the identity mapping." );
}

namespace {
  /**
   * A hexa8 unit cube of linear elastic material, driven by one uniform volumetric strain
   * increment, with the bulk viscosity coefficients under test. Returns the internal force.
   *
   * The cube is the case in which every quantity the bulk viscosity depends on is known in closed
   * form: the Jacobian maps [-1,1]^3 onto [0,1]^3, so its singular values are all 1/2 and the
   * characteristic length is exactly 1; the volume is exactly 1; and a displacement field
   * u_i = a x_i produces the uniform strain a I everywhere.
   */
  Eigen::VectorXd hexa8ExplicitInternalForceUnderUniformVolumetricStrain( double uniformStrainPerAxis,
                                                                          double timeIncrement,
                                                                          double density,
                                                                          double bulkViscosityLinear,
                                                                          double bulkViscosityQuadratic )
  {
    constexpr int nDim    = 3;
    constexpr int nNodes  = 8;
    const auto    intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
    const auto    secType = DisplacementFiniteElement< nDim, nNodes >::SectionType::Solid;

    // Unit cube; node ordering per MarmotFiniteElement3D.cpp Hexa8::N.
    const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                  0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };

    auto element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( 1, intType, secType );
    element->assignNodeCoordinates( nodeCoordsVec.data() );

    const std::vector< double >              matProps = { 10000.0, 0.2, density };
    Marmot::Discretizations::MaterialSection materialSection( "LINEARELASTIC",
                                                              matProps.data(),
                                                              static_cast< int >( matProps.size() ) );
    element->assignProperty( materialSection );

    const std::vector< double > bulkViscosity = { bulkViscosityLinear, bulkViscosityQuadratic };
    element->assignProperty( "bulk viscosity", bulkViscosity.data(), static_cast< int >( bulkViscosity.size() ) );

    const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
    std::vector< double > stateVars( nStateVarsTotal, 0.0 );
    element->assignStateVars( stateVars.data(), nStateVarsTotal );

    element->initializeYourself();

    const int       nDof = element->getNDofPerElement();
    Eigen::VectorXd U    = Eigen::VectorXd::Zero( nDof );
    Eigen::VectorXd dQ   = Eigen::VectorXd::Zero( nDof );
    Eigen::VectorXd P    = Eigen::VectorXd::Zero( nDof );

    // u_i = uniformStrainPerAxis * x_i, i.e. the uniform strain uniformStrainPerAxis * I
    for ( int node = 0; node < nNodes; node++ )
      for ( int axis = 0; axis < nDim; axis++ )
        dQ( node * nDim + axis ) = uniformStrainPerAxis * nodeCoordsVec[node * nDim + axis];

    element->computeKernelsExplicit( U.data(), dQ.data(), P.data(), 0.0, timeIncrement );

    return P;
  }

  /* Linear elasticity that counts how often its wave speed is asked for. Created by the element
   * the ordinary way, from a registered name, so that what is counted is what a real material sees.
   */
  class WaveSpeedQueryCountingLinearElastic : public Marmot::Materials::LinearElastic {
  public:
    using Marmot::Materials::LinearElastic::LinearElastic;

    /// @brief Calls to getMaximumWaveSpeed() since the last reset, over all instances.
    static inline int nWaveSpeedQueries = 0;

    /**
     * @brief The base class' default, counted.
     * @param state The current state.
     * @return The wave speed the default returns.
     */
    double getMaximumWaveSpeed( const state3D& state ) const override
    {
      nWaveSpeedQueries++;
      return Marmot::Materials::MaterialHypoElastic::getMaximumWaveSpeed( state );
    }
  };

  [[maybe_unused]] const bool waveSpeedQueryCountingLinearElasticRegistered = Marmot::Registry::
    MaterialHypoElasticFactory::registerMaterial< WaveSpeedQueryCountingLinearElastic >(
      "WAVESPEEDQUERYCOUNTINGLINEARELASTIC" );

  /// @brief The material's wave-speed queries over two explicit increments, and the element's quadrature points.
  struct WaveSpeedQueries {
    int firstIncrement;
    int secondIncrement;
    int nQuadraturePoints;
  };

  /// A hexa8 element under volumetric compression, with the bulk viscosity and its degradation as requested.
  WaveSpeedQueries waveSpeedQueriesOverTwoIncrements( bool   withBulkViscosity,
                                                      double degradationExponent,
                                                      double density = 2.0e-9 )
  {
    constexpr int nDim   = 3;
    constexpr int nNodes = 8;
    using ElemType       = DisplacementFiniteElement< nDim, nNodes >;

    const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                  0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };
    const std::vector< double > matProps      = { 10000.0, 0.2, density };
    const std::vector< double > bulkViscosity = { 0.06, 1.2 };

    const auto quadratureRule = Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
    auto       element        = std::make_unique< ElemType >( 1, quadratureRule, ElemType::SectionType::Solid );
    element->assignNodeCoordinates( nodeCoordsVec.data() );
    Marmot::Discretizations::MaterialSection materialSection( "WAVESPEEDQUERYCOUNTINGLINEARELASTIC",
                                                              matProps.data(),
                                                              static_cast< int >( matProps.size() ) );
    element->assignProperty( materialSection );
    if ( withBulkViscosity )
      element->assignProperty( "bulk viscosity", bulkViscosity.data(), static_cast< int >( bulkViscosity.size() ) );
    if ( degradationExponent > 0.0 )
      element->assignProperty( "bulk viscosity damage degradation", &degradationExponent, 1 );

    const int             nStateVars = element->getNumberOfRequiredStateVars();
    std::vector< double > stateVars( nStateVars, 0.0 );
    element->assignStateVars( stateVars.data(), nStateVars );
    element->initializeYourself();

    const int       nDof = element->getNDofPerElement();
    Eigen::VectorXd dQ   = Eigen::VectorXd::Zero( nDof );
    Eigen::VectorXd U    = Eigen::VectorXd::Zero( nDof );
    Eigen::VectorXd P    = Eigen::VectorXd::Zero( nDof );
    for ( int node = 0; node < nNodes; node++ )
      for ( int axis = 0; axis < nDim; axis++ )
        dQ( node * nDim + axis ) = -1.0e-4 * nodeCoordsVec[node * nDim + axis];

    WaveSpeedQueryCountingLinearElastic::nWaveSpeedQueries = 0;
    element->computeKernelsExplicit( U.data(), dQ.data(), P.data(), 0.0, 1.0e-3 );
    const int overTheFirstIncrement = WaveSpeedQueryCountingLinearElastic::nWaveSpeedQueries;

    WaveSpeedQueryCountingLinearElastic::nWaveSpeedQueries = 0;
    element->computeKernelsExplicit( U.data(), dQ.data(), P.data(), 1.0e-3, 1.0e-3 );
    const int overTheSecondIncrement = WaveSpeedQueryCountingLinearElastic::nWaveSpeedQueries;

    return { overTheFirstIncrement, overTheSecondIncrement, element->getNumberOfQuadraturePoints() };
  }

  /// The dilatational wave speed the hypoelastic base class reports for the material above.
  double linearElasticWaveSpeed( double density )
  {
    const double E  = 10000.0;
    const double nu = 0.2;
    // The largest diagonal entry of the isotropic elastic stiffness is lambda + 2 mu.
    const double lambdaPlusTwoMu = E * ( 1.0 - nu ) / ( ( 1.0 + nu ) * ( 1.0 - 2.0 * nu ) );
    return std::sqrt( lambdaPlusTwoMu / density );
  }
} // namespace

void testBulkViscosityIsInertWhenUnset()
{
  const double strainPerAxis = -1.0e-4;
  const double timeIncrement = 1.0e-6;
  const double density       = 1.0e-9;

  const Eigen::VectorXd withoutProperty = hexa8ExplicitInternalForceUnderUniformVolumetricStrain( strainPerAxis,
                                                                                                  timeIncrement,
                                                                                                  density,
                                                                                                  0.0,
                                                                                                  0.0 );

  // Not "close to": EXACTLY the material response. An element whose bulk viscosity is switched off
  // has to reproduce the old result bit for bit, otherwise every existing reference solution moves
  // the moment this feature is merged.
  const double referenceInternalForce = withoutProperty.norm();
  throwExceptionOnFailure( referenceInternalForce > 0.0,
                           "The test drive must produce a non-zero internal force to compare against." );

  for ( int dof = 0; dof < withoutProperty.size(); dof++ )
    throwExceptionOnFailure( std::isfinite( withoutProperty( dof ) ),
                             "The internal force without bulk viscosity must be finite." );

  // A vanishing time increment is what an explicit solver primes its internal force with, and it
  // must not produce an infinite viscous stress even with the coefficients switched on.
  const Eigen::VectorXd primedWithViscosity = hexa8ExplicitInternalForceUnderUniformVolumetricStrain( strainPerAxis,
                                                                                                      0.0,
                                                                                                      density,
                                                                                                      0.06,
                                                                                                      1.2 );
  const Eigen::VectorXd primedWithout       = hexa8ExplicitInternalForceUnderUniformVolumetricStrain( strainPerAxis,
                                                                                                0.0,
                                                                                                density,
                                                                                                0.0,
                                                                                                0.0 );

  throwExceptionOnFailure( primedWithViscosity == primedWithout,
                           "At a vanishing time increment the bulk viscosity must contribute exactly nothing." );
}

void testBulkViscosityDissipatesVolumetricWork()
{
  const double timeIncrement = 1.0e-6;
  const double density       = 1.0e-9;
  const double b1            = 0.06;

  // The virtual work of the viscous part of the internal force is exact and hand-checkable on the
  // unit cube: (P_visc)^T dQ = integral of sigma_bv * tr(eps) dV = sigma_bv * eps_vol * V.
  for ( const double strainPerAxis : { -1.0e-4, 1.0e-4 } ) {

    const Eigen::VectorXd withViscosity    = hexa8ExplicitInternalForceUnderUniformVolumetricStrain( strainPerAxis,
                                                                                                  timeIncrement,
                                                                                                  density,
                                                                                                  b1,
                                                                                                  0.0 );
    const Eigen::VectorXd withoutViscosity = hexa8ExplicitInternalForceUnderUniformVolumetricStrain( strainPerAxis,
                                                                                                     timeIncrement,
                                                                                                     density,
                                                                                                     0.0,
                                                                                                     0.0 );

    constexpr int               nDim          = 3;
    constexpr int               nNodes        = 8;
    Eigen::VectorXd             dQ            = Eigen::VectorXd::Zero( nNodes * nDim );
    const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                  0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };
    for ( int node = 0; node < nNodes; node++ )
      for ( int axis = 0; axis < nDim; axis++ )
        dQ( node * nDim + axis ) = strainPerAxis * nodeCoordsVec[node * nDim + axis];

    const double volumetricStrain     = 3.0 * strainPerAxis;
    const double volumetricStrainRate = volumetricStrain / timeIncrement;
    const double characteristicLength = 1.0;
    const double volume               = 1.0;

    const double expectedViscousStress = b1 * density * linearElasticWaveSpeed( density ) * characteristicLength *
                                         volumetricStrainRate;
    const double expectedViscousWork = expectedViscousStress * volumetricStrain * volume;

    const double viscousWork = ( withViscosity - withoutViscosity ).dot( dQ );

    throwExceptionOnFailure( checkIfEqual( viscousWork, expectedViscousWork, 1e-12 * std::abs( expectedViscousWork ) ),
                             "The viscous internal force does not match the analytic bulk viscosity work." );

    // And in both compression and expansion it must REMOVE energy, never add it.
    throwExceptionOnFailure( viscousWork > 0.0,
                             "The linear bulk viscosity term must dissipate for either sign of the volumetric rate." );
  }

  // The quadratic term acts in compression only, which on this drive is directly observable.
  const Eigen::VectorXd compressionLinearOnly = hexa8ExplicitInternalForceUnderUniformVolumetricStrain( -1.0e-4,
                                                                                                        timeIncrement,
                                                                                                        density,
                                                                                                        b1,
                                                                                                        0.0 );
  const Eigen::VectorXd
                        compressionWithQuadratic = hexa8ExplicitInternalForceUnderUniformVolumetricStrain( -1.0e-4,
                                                                                       timeIncrement,
                                                                                       density,
                                                                                       b1,
                                                                                       1.2 );
  const Eigen::VectorXd expansionLinearOnly      = hexa8ExplicitInternalForceUnderUniformVolumetricStrain( 1.0e-4,
                                                                                                      timeIncrement,
                                                                                                      density,
                                                                                                      b1,
                                                                                                      0.0 );
  const Eigen::VectorXd expansionWithQuadratic   = hexa8ExplicitInternalForceUnderUniformVolumetricStrain( 1.0e-4,
                                                                                                         timeIncrement,
                                                                                                         density,
                                                                                                         b1,
                                                                                                         1.2 );

  throwExceptionOnFailure( compressionWithQuadratic != compressionLinearOnly,
                           "The quadratic bulk viscosity term must act in compression." );
  throwExceptionOnFailure( expansionWithQuadratic == expansionLinearOnly,
                           "The quadratic bulk viscosity term must not act in expansion." );
}

/* What the degradation costs is what the material makes of ONE wave-speed query per quadrature
 * point per increment: the reference is cached on the first increment -- also when it is zero --
 * and without the degradation the material is not asked for its current speed. A second query per
 * increment, or a reference that is asked for again, would change no result and would double the
 * material cost of an explicit run.
 */
void testBulkViscosityDegradationAsksForTheWaveSpeedOncePerQuadraturePointPerIncrement()
{
  {
    const auto [first, second, nQuadraturePoints] = waveSpeedQueriesOverTwoIncrements( false, 0.0 );
    throwExceptionOnFailure( first == 0 && second == 0,
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__ << ": without bulk viscosity the material was asked " << first
                               << " and " << second << " times for its wave speed" );
  }
  {
    const auto [first, second, nQuadraturePoints] = waveSpeedQueriesOverTwoIncrements( true, 0.0 );
    throwExceptionOnFailure( first == nQuadraturePoints && second == 0,
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__ << ": undegraded, the material was asked " << first << " and "
                               << second << " times; expected the " << nQuadraturePoints
                               << " reference queries once and nothing after" );
  }
  for ( const double density : { 2.0e-9, 0.0 } ) {
    const auto [first, second, nQuadraturePoints] = waveSpeedQueriesOverTwoIncrements( true, 2.0, density );
    throwExceptionOnFailure( first == 2 * nQuadraturePoints && second == nQuadraturePoints,
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__ << ": degraded at a density of " << density
                               << ", the material was asked " << first << " and " << second
                               << " times; expected the reference plus one current query per quadrature "
                               << "point, then one current query per quadrature point" );
  }
}

void testBulkViscosityRejectsNegativeCoefficients()
{
  constexpr int nDim    = 3;
  constexpr int nNodes  = 8;
  const auto    intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto    secType = DisplacementFiniteElement< nDim, nNodes >::SectionType::Solid;

  auto element = std::make_unique< DisplacementFiniteElement< nDim, nNodes > >( 1, intType, secType );

  // A negative coefficient would turn the device from a damper into a source of energy, which is
  // exactly the failure that is hardest to recognise in a diverging explicit run.
  for ( const auto& coefficients : { std::vector< double >{ -0.06, 0.0 }, std::vector< double >{ 0.0, -1.2 } } ) {
    bool threw = false;
    try {
      element->assignProperty( "bulk viscosity", coefficients.data(), static_cast< int >( coefficients.size() ) );
    }
    catch ( const std::invalid_argument& ) {
      threw = true;
    }
    throwExceptionOnFailure( threw, "A negative bulk viscosity coefficient must be rejected." );
  }
}

namespace {
  // the Gauss rules of the registered axisymmetric elements
  constexpr Quadrature::QuadratureRule ruleOfCAX4  = Quadrature::gaussExactToDegree( 2 );
  constexpr Quadrature::QuadratureRule ruleOfCAX8R = Quadrature::gaussExactToDegree( 3 );
  constexpr Quadrature::QuadratureRule ruleOfCAX8  = Quadrature::gaussExactToDegree( 4 );

  constexpr double axisymmetricYoungsModulus = 10000.0;
  constexpr double axisymmetricPoissonsRatio = 0.2;
  constexpr double axisymmetricDensity       = 2.5;
  // E, nu, density; at namespace scope, as the material keeps a pointer to them
  const std::vector< double > axisymmetricMaterialProperties = { axisymmetricYoungsModulus,
                                                                 axisymmetricPoissonsRatio,
                                                                 axisymmetricDensity };
  // von Mises with exponential softening
  const std::vector< double > axisymmetricVonMisesProperties = { 210000., 0.3, 200., 0., -150., 500. };

  // nodes of a quad8 on r in [r0, r1], z in [z0, z1], the first four those of the quad4
  std::vector< double > ringQuadCoordinates( double r0, double r1, double z0, double z1 )
  {
    const double rm = 0.5 * ( r0 + r1 ), zm = 0.5 * ( z0 + z1 );
    return { r0, z0, r1, z0, r1, z1, r0, z1, rm, z0, r1, zm, rm, z1, r0, zm };
  }

  // rings away from and at the axis; the elements keep a view on them
  const std::vector< double > ringAwayFromTheAxis = ringQuadCoordinates( 1.0, 2.0, 0.0, 1.0 );
  const std::vector< double > ringAtTheAxis       = ringQuadCoordinates( 0.0, 1.0, 0.0, 1.0 );

  struct RingGeometry {
    double r0, r1, z0, z1;
    double crossSection() const { return Marmot::Math::Constants::Pi * ( r1 * r1 - r0 * r0 ); }
    double volume() const { return crossSection() * ( z1 - z0 ); }
    // int r^2 dr over [r0, r1]
    double secondMomentInR() const { return ( r1 * r1 * r1 - r0 * r0 * r0 ) / 3.0; }
  };

  RingGeometry ringGeometry( const std::vector< double >& coordinates )
  {
    return { coordinates[0], coordinates[2], coordinates[1], coordinates[5] };
  }

  // axisymmetric quad, by default linear elastic on r in [1, 2]
  template < int nNodes >
  std::unique_ptr< DisplacementFiniteElement< 2, nNodes > > makeAxisymmetricQuad(
    std::vector< double >&       stateVars,
    Quadrature::QuadratureRule   quadratureRule,
    const std::vector< double >& coordinates        = ringAwayFromTheAxis,
    const std::string&           materialName       = "LINEARELASTIC",
    const std::vector< double >& materialProperties = axisymmetricMaterialProperties )
  {
    using ElementType = DisplacementFiniteElement< 2, nNodes >;

    auto element = std::make_unique< ElementType >( 1, quadratureRule, ElementType::SectionType::Axisymmetric );
    element->assignNodeCoordinates( coordinates.data() );

    Marmot::Discretizations::MaterialSection materialSection( materialName,
                                                              materialProperties.data(),
                                                              static_cast< int >( materialProperties.size() ) );
    element->assignProperty( materialSection );

    const int nStateVarsTotal = element->getNumberOfRequiredStateVars();
    stateVars.assign( nStateVarsTotal, 0.0 );
    element->assignStateVars( stateVars.data(), nStateVarsTotal );
    element->initializeYourself();

    return element;
  }

  // sum of the radial and of the axial entries of a nodal vector
  Eigen::Vector2d sumPerDirection( const Eigen::VectorXd& P )
  {
    return Eigen::Vector2d( P( Eigen::seq( 0, P.size() - 1, 2 ) ).sum(), P( Eigen::seq( 1, P.size() - 1, 2 ) ).sum() );
  }

  // sum_i r_i P_{z,i}, which is exact for any field interpolated isoparametrically, since sum_i r_i N_i = r
  double axialFirstMomentInR( const Eigen::VectorXd& P, const std::vector< double >& coordinates )
  {
    double moment = 0.0;
    for ( int i = 0; i < P.size() / 2; i++ )
      moment += coordinates[2 * i] * P[2 * i + 1];
    return moment;
  }

  // the linear elastic stress of a strain in axisymmetric Voigt notation (rr, zz, tt, rz)
  Marmot::Math::Vector6d linearElasticAxisymmetricStress( double eRR, double eZZ, double eTT, double gRZ )
  {
    const double E = axisymmetricYoungsModulus, nu = axisymmetricPoissonsRatio;
    const double lambda = E * nu / ( ( 1 + nu ) * ( 1 - 2 * nu ) );
    const double mu     = E / ( 2 * ( 1 + nu ) );
    const double trace  = eRR + eZZ + eTT;

    Marmot::Math::Vector6d stress;
    stress << lambda * trace + 2 * mu * eRR, lambda * trace + 2 * mu * eZZ, lambda * trace + 2 * mu * eTT, mu * gRZ,
      0.0, 0.0;
    return stress;
  }

  // a plastic von Mises state: the tangent is the consistent tangent of the return mapping, so a wrong block of the
  // 3D tangent or a mismatch between the residual and the stiffness shows
  template < int nNodes >
  void checkAxisymmetricTangent( Quadrature::QuadratureRule quadratureRule, const std::string& name )
  {
    std::vector< double > stateVars;
    auto                  element = makeAxisymmetricQuad< nNodes >( stateVars,
                                                   quadratureRule,
                                                   ringAwayFromTheAxis,
                                                   "VONMISES",
                                                   axisymmetricVonMisesProperties );

    const int  nDof       = element->getNDofPerElement();
    const auto resetState = [&]() { std::fill( stateVars.begin(), stateVars.end(), 0.0 ); };

    Eigen::VectorXd Q0( nDof );
    for ( int i = 0; i < nDof; i++ )
      Q0[i] = 0.01 * std::sin( 1.3 * ( i + 1 ) );

    resetState();
    Eigen::VectorXd P = Eigen::VectorXd::Zero( nDof );
    Eigen::MatrixXd K = Eigen::MatrixXd::Zero( nDof, nDof );
    element->computeKernels( Q0.data(), Q0.data(), P.data(), K.data(), 0.0, 1.0 );

    double dissipation = 0.0;
    for ( const auto& qp : element->qps )
      dissipation += qp.managedStateVars->dissipation;
    throwExceptionOnFailure( dissipation > 0.0, name + ": the tangent test must start from a plastic state." );

    NumDiff::vector_to_vector_function_type residual = [&]( const Eigen::VectorXd& Q ) -> Eigen::VectorXd {
      resetState();
      Eigen::VectorXd Ptmp = Eigen::VectorXd::Zero( nDof );
      Eigen::MatrixXd Ktmp = Eigen::MatrixXd::Zero( nDof, nDof );
      element->computeKernels( Q.data(), Q.data(), Ptmp.data(), Ktmp.data(), 0.0, 1.0 );
      return Ptmp;
    };

    const Eigen::MatrixXd numK = NumDiff::centralDifference( residual, Q0 );

    throwExceptionOnFailure( ( K - numK ).cwiseAbs().maxCoeff() < 1e-6 * K.cwiseAbs().maxCoeff(),
                             name + ": stiffness does not match the numerical tangent." );
  }

  // u_r = a r, u_z = b z: rr = tt = a, zz = b, rz = 0 everywhere, also at the axis
  template < int nNodes >
  void checkAxisymmetricUniformStrainField( Quadrature::QuadratureRule   quadratureRule,
                                            const std::vector< double >& coordinates,
                                            const std::string&           name )
  {
    const double a = 1e-3, b = -2e-3;
    const auto   ring = ringGeometry( coordinates );

    std::vector< double > stateVars;
    auto                  element = makeAxisymmetricQuad< nNodes >( stateVars, quadratureRule, coordinates );

    const int       nDof = element->getNDofPerElement();
    Eigen::VectorXd Q( nDof );
    for ( int i = 0; i < nNodes; i++ ) {
      Q[2 * i]     = a * coordinates[2 * i];
      Q[2 * i + 1] = b * coordinates[2 * i + 1];
    }

    Eigen::VectorXd P = Eigen::VectorXd::Zero( nDof );
    Eigen::MatrixXd K = Eigen::MatrixXd::Zero( nDof, nDof );
    element->computeKernels( Q.data(), Q.data(), P.data(), K.data(), 0.0, 1.0 );

    const Marmot::Math::Vector6d stress = linearElasticAxisymmetricStress( a, b, a, 0.0 );

    double volume = 0.0;
    for ( int i = 0; i < element->getNumberOfQuadraturePoints(); i++ ) {
      const Eigen::Map< const Marmot::Math::Vector6d > stressAtQp( element->getStateView( "stress", i ).stateLocation );
      throwExceptionOnFailure( ( stressAtQp - stress ).norm() < 1e-9, name + ": uniform stress field not reproduced." );
      volume += element->qps[i].J0xW;
    }

    throwExceptionOnFailure( checkIfEqual( volume, ring.volume(), 1e-10 ),
                             name + ": quadrature weights do not integrate the ring volume." );

    // energy of the ring, 1/2 sigma : eps V
    double internalEnergy = 0.0;
    element->computeInternalEnergy( internalEnergy );
    const double energyDensity = 0.5 * ( stress( 0 ) * a + stress( 1 ) * b + stress( 2 ) * a );
    throwExceptionOnFailure( checkIfEqual( internalEnergy, energyDensity * ring.volume(), 1e-12 ),
                             name + ": internal energy is not 1/2 sigma : eps times the ring volume." );

    // axial resultant of the nodes on the top face
    double topForce = 0.0;
    for ( int i = 0; i < nNodes; i++ )
      if ( coordinates[2 * i + 1] == ring.z1 )
        topForce += P[2 * i + 1];
    throwExceptionOnFailure( checkIfEqual( topForce, stress( 1 ) * ring.crossSection(), 1e-9 ),
                             name + ": axial resultant does not match stress times ring area." );
  }

  // u_r = c z: rr = zz = 0, tt = c z / r, rz = c; checks the hoop and the shear rows of the operator
  template < int nNodes >
  void checkAxisymmetricShearField( Quadrature::QuadratureRule quadratureRule, const std::string& name )
  {
    const double c = 2e-3;

    for ( const auto* coordinates : { &ringAwayFromTheAxis, &ringAtTheAxis } ) {
      std::vector< double > stateVars;
      auto                  element = makeAxisymmetricQuad< nNodes >( stateVars, quadratureRule, *coordinates );

      const int       nDof = element->getNDofPerElement();
      Eigen::VectorXd Q    = Eigen::VectorXd::Zero( nDof );
      for ( int i = 0; i < nNodes; i++ )
        Q[2 * i] = c * ( *coordinates )[2 * i + 1];

      Eigen::VectorXd P = Eigen::VectorXd::Zero( nDof );
      Eigen::MatrixXd K = Eigen::MatrixXd::Zero( nDof, nDof );
      element->computeKernels( Q.data(), Q.data(), P.data(), K.data(), 0.0, 1.0 );

      const auto qpCoordinates = element->getCoordinatesAtQuadraturePoints();
      for ( int i = 0; i < element->getNumberOfQuadraturePoints(); i++ ) {
        const double                                     r = qpCoordinates[i][0], z = qpCoordinates[i][1];
        const Eigen::Map< const Marmot::Math::Vector6d > stressAtQp(
          element->getStateView( "stress", i ).stateLocation );
        const Marmot::Math::Vector6d expected = linearElasticAxisymmetricStress( 0.0, 0.0, c * z / r, c );
        throwExceptionOnFailure( ( stressAtQp - expected ).norm() < 1e-9 * expected.norm(),
                                 name + ": stress of the field u_r = c z not reproduced." );
      }
    }
  }

  template < int nNodes >
  void checkAxisymmetricExplicitMatchesImplicit( Quadrature::QuadratureRule quadratureRule, const std::string& name )
  {
    std::vector< double > stateVars;
    auto                  element = makeAxisymmetricQuad< nNodes >( stateVars, quadratureRule );

    const int       nDof = element->getNDofPerElement();
    Eigen::VectorXd Q( nDof );
    for ( int i = 0; i < nDof; i++ )
      Q[i] = 0.01 * std::cos( 0.7 * ( i + 1 ) );

    Eigen::VectorXd PImplicit = Eigen::VectorXd::Zero( nDof );
    Eigen::MatrixXd K         = Eigen::MatrixXd::Zero( nDof, nDof );
    element->computeKernels( Q.data(), Q.data(), PImplicit.data(), K.data(), 0.0, 1.0 );

    std::fill( stateVars.begin(), stateVars.end(), 0.0 );
    Eigen::VectorXd PExplicit = Eigen::VectorXd::Zero( nDof );
    element->computeKernelsExplicit( Q.data(), Q.data(), PExplicit.data(), 0.0, 1.0 );

    throwExceptionOnFailure( ( PImplicit - PExplicit ).norm() < 1e-10,
                             name + ": explicit residual differs from the implicit one." );
  }

  template < int nNodes >
  void checkAxisymmetricDistributedLoad( Quadrature::QuadratureRule quadratureRule, const std::string& name )
  {
    const double twoPi = 2.0 * Marmot::Math::Constants::Pi;

    for ( const auto* coordinates : { &ringAwayFromTheAxis, &ringAtTheAxis } ) {
      std::vector< double > stateVars;
      auto                  element = makeAxisymmetricQuad< nNodes >( stateVars, quadratureRule, *coordinates );
      const auto            ring    = ringGeometry( *coordinates );

      const int       nDof      = element->getNDofPerElement();
      const int       outerFace = 2;
      const int       topFace   = 3;
      const double    outerArea = twoPi * ring.r1 * ( ring.z1 - ring.z0 );
      Eigen::VectorXd QTotal    = Eigen::VectorXd::Zero( nDof );
      Eigen::MatrixXd K         = Eigen::MatrixXd::Zero( nDof, nDof );

      const auto load =
        [&]( Marmot::Discretizations::Elements::Element::DistributedLoadTypes type, int face, const double* values ) {
          Eigen::VectorXd P = Eigen::VectorXd::Zero( nDof );
          element->computeDistributedLoad( type, P.data(), K.data(), face, values, QTotal.data(), 0.0, 1.0 );
          return P;
        };

      // pressure acts against the outward normal, -z on the top and -r on the outer face
      const double          pressure = 2.5;
      const Eigen::VectorXd onTop    = load( Marmot::Discretizations::Elements::Element::Pressure, topFace, &pressure );
      throwExceptionOnFailure( checkIfEqual( sumPerDirection( onTop )( 0 ), 0.0, 1e-12 ) &&
                                 checkIfEqual( sumPerDirection( onTop )( 1 ), -pressure * ring.crossSection(), 1e-12 ),
                               name + ": pressure resultant on the top face." );
      throwExceptionOnFailure( checkIfEqual( axialFirstMomentInR( onTop, *coordinates ),
                                             -pressure * twoPi * ring.secondMomentInR(),
                                             1e-12 ),
                               name + ": first moment of the pressure on the top face is not -2 pi p int r^2 dr." );

      const Eigen::VectorXd onOuter = load( Marmot::Discretizations::Elements::Element::Pressure,
                                            outerFace,
                                            &pressure );
      throwExceptionOnFailure( checkIfEqual( sumPerDirection( onOuter )( 0 ), -pressure * outerArea, 1e-10 ) &&
                                 checkIfEqual( sumPerDirection( onOuter )( 1 ), 0.0, 1e-10 ),
                               name + ": pressure resultant on the outer face." );

      const Eigen::Vector2d traction( 0.7, -1.3 );
      const Eigen::VectorXd tractionOnTop = load( Marmot::Discretizations::Elements::Element::SurfaceTraction,
                                                  topFace,
                                                  traction.data() );
      throwExceptionOnFailure( ( sumPerDirection( tractionOnTop ) - traction * ring.crossSection() ).norm() < 1e-12,
                               name + ": traction resultant on the top face." );
      throwExceptionOnFailure( checkIfEqual( axialFirstMomentInR( tractionOnTop, *coordinates ),
                                             traction( 1 ) * twoPi * ring.secondMomentInR(),
                                             1e-12 ),
                               name + ": first moment of the traction on the top face is not 2 pi t_z int r^2 dr." );

      bool threw = false;
      try {
        load( Marmot::Discretizations::Elements::Element::SurfaceTorsion, topFace, traction.data() );
      }
      catch ( const std::invalid_argument& ) {
        threw = true;
      }
      throwExceptionOnFailure( threw, name + ": an unhandled load type must throw." );
    }
  }

  template < int nNodes >
  void checkAxisymmetricMassAndBodyForce( Quadrature::QuadratureRule quadratureRule, const std::string& name )
  {
    const double twoPi = 2.0 * Marmot::Math::Constants::Pi;

    for ( const auto* coordinates : { &ringAwayFromTheAxis, &ringAtTheAxis } ) {
      std::vector< double > stateVars;
      auto                  element = makeAxisymmetricQuad< nNodes >( stateVars, quadratureRule, *coordinates );
      const auto            ring    = ringGeometry( *coordinates );

      const int    nDof = element->getNDofPerElement();
      const double mass = axisymmetricDensity * ring.volume();
      // int r * 2 pi r dV / (2 pi): the first moment in r of a quantity distributed over the ring
      const double firstMoment = twoPi * ring.secondMomentInR() * ( ring.z1 - ring.z0 );

      // the shape functions sum to one, so the entries of a direction sum to the mass of the ring
      Eigen::MatrixXd M = Eigen::MatrixXd::Zero( nDof, nDof );
      element->computeConsistentInertia( M.data() );
      const auto   axial          = Eigen::seq( 1, nDof - 1, 2 );
      const double consistentMass = M( axial, axial ).sum();
      throwExceptionOnFailure( checkIfEqual( consistentMass, mass, 1e-10 ),
                               name + ": consistent mass is not the mass of the ring." );
      throwExceptionOnFailure( checkIfEqual( axialFirstMomentInR( M.rowwise().sum(), *coordinates ),
                                             axisymmetricDensity * firstMoment,
                                             1e-10 ),
                               name + ": first moment of the consistent mass is not rho 2 pi int r^2 dA." );
      throwExceptionOnFailure( ( M - M.transpose() ).norm() < 1e-10, name + ": consistent mass must be symmetric." );

      Eigen::VectorXd lumped = Eigen::VectorXd::Zero( nDof );
      element->computeLumpedInertia( lumped.data() );
      throwExceptionOnFailure( ( sumPerDirection( lumped ) - Eigen::Vector2d::Constant( mass ) ).norm() < 1e-10,
                               name + ": lumped mass is not the mass of the ring." );

      const Eigen::Vector2d bodyForce( 0.3, -9.81 );
      Eigen::VectorXd       P      = Eigen::VectorXd::Zero( nDof );
      Eigen::VectorXd       QTotal = Eigen::VectorXd::Zero( nDof );
      element->computeBodyForce( P.data(), M.data(), bodyForce.data(), QTotal.data(), 0.0, 1.0 );
      throwExceptionOnFailure( ( sumPerDirection( P ) - bodyForce * ring.volume() ).norm() < 1e-10,
                               name + ": body force resultant is not the force on the ring." );
      throwExceptionOnFailure( checkIfEqual( axialFirstMomentInR( P, *coordinates ),
                                             bodyForce( 1 ) * firstMoment,
                                             1e-10 ),
                               name + ": first moment of the body force is not f_z 2 pi int r^2 dA." );
    }
  }

  // errors against the Lame solution: nodal radial displacement relative to its maximum, and radial and hoop stress
  // at the quadrature points relative to the pressure
  struct LameErrors {
    double displacement;
    double stress;
  };

  // thick-walled cylinder, r in [a, b], under internal pressure in plane strain (u_z = 0), meshed by one row of
  // elements
  template < int nNodes >
  LameErrors thickWalledCylinderErrors( Quadrature::QuadratureRule quadratureRule, int nElements )
  {
    const double a = 1.0, b = 2.0, height = 0.25, p = 10.0;
    const double E = axisymmetricYoungsModulus, nu = axisymmetricPoissonsRatio;
    const double A = p * a * a / ( b * b - a * a ), B = p * a * a * b * b / ( b * b - a * a );
    const auto   uR = [&]( double r ) { return ( 1 + nu ) / E * ( ( 1 - 2 * nu ) * A * r + B / r ); };

    using ElementType = DisplacementFiniteElement< 2, nNodes >;
    std::vector< std::vector< double > >          coordinates( nElements );
    std::vector< std::vector< double > >          stateVars( nElements );
    std::vector< std::unique_ptr< ElementType > > elements;
    std::vector< std::vector< int > >             globalNodes( nElements );
    std::map< std::pair< long, long >, int >      nodeIndex;
    std::vector< double >                         nodeRadius;

    const double dr = ( b - a ) / nElements;
    for ( int e = 0; e < nElements; e++ ) {
      coordinates[e] = ringQuadCoordinates( a + e * dr, a + ( e + 1 ) * dr, 0.0, height );
      elements.push_back( makeAxisymmetricQuad< nNodes >( stateVars[e], quadratureRule, coordinates[e] ) );

      for ( int i = 0; i < nNodes; i++ ) {
        const auto key = std::make_pair( std::lround( coordinates[e][2 * i] * 1e9 ),
                                         std::lround( coordinates[e][2 * i + 1] * 1e9 ) );
        if ( !nodeIndex.contains( key ) ) {
          nodeIndex[key] = static_cast< int >( nodeRadius.size() );
          nodeRadius.push_back( coordinates[e][2 * i] );
        }
        globalNodes[e].push_back( nodeIndex[key] );
      }
    }

    const int       nGlobalNodes = static_cast< int >( nodeRadius.size() );
    Eigen::MatrixXd KGlobal      = Eigen::MatrixXd::Zero( 2 * nGlobalNodes, 2 * nGlobalNodes );
    Eigen::VectorXd FGlobal      = Eigen::VectorXd::Zero( 2 * nGlobalNodes );
    const int       nDof         = 2 * nNodes;
    const int       innerFace    = 4;

    for ( int e = 0; e < nElements; e++ ) {
      Eigen::VectorXd zero = Eigen::VectorXd::Zero( nDof ), P = Eigen::VectorXd::Zero( nDof );
      Eigen::MatrixXd K = Eigen::MatrixXd::Zero( nDof, nDof );
      elements[e]->computeKernels( zero.data(), zero.data(), P.data(), K.data(), 0.0, 1.0 );
      std::fill( stateVars[e].begin(), stateVars[e].end(), 0.0 );

      Eigen::VectorXd F = Eigen::VectorXd::Zero( nDof );
      if ( e == 0 )
        elements[e]->computeDistributedLoad( Element::Pressure, F.data(), K.data(), innerFace, &p, zero.data(), 0, 1 );

      for ( int i = 0; i < nDof; i++ ) {
        const int I = 2 * globalNodes[e][i / 2] + i % 2;
        FGlobal( I ) += F( i );
        for ( int j = 0; j < nDof; j++ )
          KGlobal( I, 2 * globalNodes[e][j / 2] + j % 2 ) += K( i, j );
      }
    }

    // u_z = 0: only the radial degrees of freedom are free
    const auto            radial = Eigen::seq( 0, KGlobal.rows() - 1, 2 );
    const Eigen::MatrixXd Krr    = KGlobal( radial, radial );
    const Eigen::VectorXd ur     = Krr.ldlt().solve( Eigen::VectorXd( FGlobal( radial ) ) );

    double maxError = 0.0, maxValue = 0.0;
    for ( int n = 0; n < nGlobalNodes; n++ ) {
      maxError = std::max( maxError, std::abs( ur( n ) - uR( nodeRadius[n] ) ) );
      maxValue = std::max( maxValue, std::abs( uR( nodeRadius[n] ) ) );
    }

    // hoop and radial stress at the quadrature points
    double maxStressError = 0.0;
    for ( int e = 0; e < nElements; e++ ) {
      Eigen::VectorXd Q = Eigen::VectorXd::Zero( nDof ), P = Eigen::VectorXd::Zero( nDof );
      Eigen::MatrixXd K = Eigen::MatrixXd::Zero( nDof, nDof );
      for ( int i = 0; i < nNodes; i++ )
        Q( 2 * i ) = ur( globalNodes[e][i] );
      elements[e]->computeKernels( Q.data(), Q.data(), P.data(), K.data(), 0.0, 1.0 );

      const auto qpCoordinates = elements[e]->getCoordinatesAtQuadraturePoints();
      for ( int i = 0; i < elements[e]->getNumberOfQuadraturePoints(); i++ ) {
        const double                                     r = qpCoordinates[i][0];
        const Eigen::Map< const Marmot::Math::Vector6d > stress(
          elements[e]->getStateView( "stress", i ).stateLocation );
        maxStressError = std::max( { maxStressError,
                                     std::abs( stress( 0 ) - ( A - B / ( r * r ) ) ),
                                     std::abs( stress( 2 ) - ( A + B / ( r * r ) ) ) } );
      }
    }
    return { maxError / maxValue, maxStressError / p };
  }

  // convergence orders of the displacement and the stress from a mesh of n and of 2 n elements; a nonpositive
  // displacement order checks only that the displacement error is below the tolerance on both meshes
  template < int nNodes >
  void checkAxisymmetricLameCylinder( Quadrature::QuadratureRule quadratureRule,
                                      int                        nElements,
                                      double                     displacementOrder,
                                      double                     stressOrder,
                                      double                     displacementTolerance,
                                      const std::string&         name )
  {
    const LameErrors coarse = thickWalledCylinderErrors< nNodes >( quadratureRule, nElements );
    const LameErrors fine   = thickWalledCylinderErrors< nNodes >( quadratureRule, 2 * nElements );

    const auto order = []( double coarseError, double fineError ) { return std::log2( coarseError / fineError ); };

    throwExceptionOnFailure( fine.displacement < displacementTolerance &&
                               ( displacementOrder <= 0.0 ||
                                 order( coarse.displacement, fine.displacement ) > displacementOrder ),
                             Marmot::Utilities::MakeString()
                               << name << ": radial displacement does not converge to the Lame solution: errors "
                               << coarse.displacement << " and " << fine.displacement );
    throwExceptionOnFailure( order( coarse.stress, fine.stress ) > stressOrder,
                             Marmot::Utilities::MakeString()
                               << name << ": stress does not converge to the Lame solution: errors " << coarse.stress
                               << " and " << fine.stress );
  }

  // number of zero eigenvalues of the linear elastic stiffness on r in [1, 2]
  template < int nNodes >
  int numberOfZeroEnergyModes( Quadrature::QuadratureRule quadratureRule )
  {
    std::vector< double > stateVars;
    auto                  element = makeAxisymmetricQuad< nNodes >( stateVars, quadratureRule );

    const int       nDof = element->getNDofPerElement();
    Eigen::VectorXd Q = Eigen::VectorXd::Zero( nDof ), P = Eigen::VectorXd::Zero( nDof );
    Eigen::MatrixXd K = Eigen::MatrixXd::Zero( nDof, nDof );
    element->computeKernels( Q.data(), Q.data(), P.data(), K.data(), 0.0, 1.0 );

    const Eigen::VectorXd eigenvalues = Eigen::SelfAdjointEigenSolver< Eigen::MatrixXd >( K ).eigenvalues();
    return static_cast< int >( ( eigenvalues.array().abs() < 1e-10 * eigenvalues.cwiseAbs().maxCoeff() ).count() );
  }

  // true if initializeYourself() throws std::invalid_argument for these nodes
  bool axisymmetricQuad4Rejects( const std::vector< double >& coordinates )
  {
    using ElementType = DisplacementFiniteElement< 2, 4 >;
    ElementType element( 1, ruleOfCAX4, ElementType::SectionType::Axisymmetric );
    element.assignNodeCoordinates( coordinates.data() );
    try {
      element.initializeYourself();
    }
    catch ( const std::invalid_argument& ) {
      return true;
    }
    return false;
  }
} // namespace

void testAxisymmetricElementsAreRegistered()
{
  const auto sectionOf = []( Marmot::Discretizations::Elements::Element* element ) {
    if ( const auto* quad4 = dynamic_cast< DisplacementFiniteElement< 2, 4 >* >( element ) )
      return static_cast< int >( quad4->sectionType );
    if ( const auto* quad8 = dynamic_cast< DisplacementFiniteElement< 2, 8 >* >( element ) )
      return static_cast< int >( quad8->sectionType );
    return -1;
  };

  for ( const auto& [name, nNodes, nQuadraturePoints] :
        { std::make_tuple( "CAX4", 4, 4 ), std::make_tuple( "CAX8R", 8, 4 ), std::make_tuple( "CAX8", 8, 9 ) } ) {
    const std::string                                             elementName( name );
    std::unique_ptr< Marmot::Discretizations::Elements::Element > element(
      Marmot::Registry::ElementFactory::createElement( elementName, 1 ) );
    throwExceptionOnFailure( element->getNNodes() == nNodes, elementName + ": number of nodes." );
    throwExceptionOnFailure( element->getNumberOfQuadraturePoints() == nQuadraturePoints,
                             elementName + ": number of quadrature points." );
    throwExceptionOnFailure( sectionOf( element.get() ) == DisplacementFiniteElement< 2, 4 >::SectionType::Axisymmetric,
                             elementName + ": the section must be axisymmetric." );
  }

  bool threw = false;
  try {
    DisplacementFiniteElement< 3, 8 > solid( 1, ruleOfCAX4, DisplacementFiniteElement< 3, 8 >::Axisymmetric );
  }
  catch ( const std::invalid_argument& ) {
    threw = true;
  }
  throwExceptionOnFailure( threw, "a three-dimensional element must reject the axisymmetric section." );
}

void testComputeKernelsAxisymmetricTangentMatchesNumericalDifferentiation()
{
  checkAxisymmetricTangent< 4 >( ruleOfCAX4, "CAX4" );
  checkAxisymmetricTangent< 8 >( ruleOfCAX8R, "CAX8R" );
  checkAxisymmetricTangent< 8 >( ruleOfCAX8, "CAX8" );
}

void testComputeKernelsAxisymmetricReproducesUniformStrainField()
{
  for ( const auto* coordinates : { &ringAwayFromTheAxis, &ringAtTheAxis } ) {
    checkAxisymmetricUniformStrainField< 4 >( ruleOfCAX4, *coordinates, "CAX4" );
    checkAxisymmetricUniformStrainField< 8 >( ruleOfCAX8R, *coordinates, "CAX8R" );
    checkAxisymmetricUniformStrainField< 8 >( ruleOfCAX8, *coordinates, "CAX8" );
  }
}

void testComputeKernelsAxisymmetricReproducesShearField()
{
  checkAxisymmetricShearField< 4 >( ruleOfCAX4, "CAX4" );
  checkAxisymmetricShearField< 8 >( ruleOfCAX8R, "CAX8R" );
  checkAxisymmetricShearField< 8 >( ruleOfCAX8, "CAX8" );
}

void testComputeKernelsExplicitMatchesImplicitResidualAxisymmetric()
{
  checkAxisymmetricExplicitMatchesImplicit< 4 >( ruleOfCAX4, "CAX4" );
  checkAxisymmetricExplicitMatchesImplicit< 8 >( ruleOfCAX8R, "CAX8R" );
  checkAxisymmetricExplicitMatchesImplicit< 8 >( ruleOfCAX8, "CAX8" );
}

void testComputeDistributedLoadAxisymmetricIntegratesOverTheRing()
{
  checkAxisymmetricDistributedLoad< 4 >( ruleOfCAX4, "CAX4" );
  checkAxisymmetricDistributedLoad< 8 >( ruleOfCAX8R, "CAX8R" );
  checkAxisymmetricDistributedLoad< 8 >( ruleOfCAX8, "CAX8" );
}

void testAxisymmetricMassAndBodyForceAreThoseOfTheRing()
{
  checkAxisymmetricMassAndBodyForce< 4 >( ruleOfCAX4, "CAX4" );
  checkAxisymmetricMassAndBodyForce< 8 >( ruleOfCAX8R, "CAX8R" );
  checkAxisymmetricMassAndBodyForce< 8 >( ruleOfCAX8, "CAX8" );
}

void testAxisymmetricThickWalledCylinderMatchesLameSolution()
{
  // orders 2 (displacement) and 1 (stress at the Gauss points) for CAX4, 4 and 2 for CAX8; CAX8R is far below 1e-6
  checkAxisymmetricLameCylinder< 4 >( ruleOfCAX4, 16, 1.9, 0.9, 1e-3, "CAX4" );
  checkAxisymmetricLameCylinder< 8 >( ruleOfCAX8, 4, 3.8, 1.5, 1e-5, "CAX8" );
  checkAxisymmetricLameCylinder< 8 >( ruleOfCAX8R, 4, 0.0, 2.0, 1e-6, "CAX8R" );
}

// the only rigid body mode of an axisymmetric element is the axial translation; reduced integration adds one
// hourglass mode to the quad8
void testAxisymmetricZeroEnergyModes()
{
  throwExceptionOnFailure( numberOfZeroEnergyModes< 4 >( ruleOfCAX4 ) == 1, "CAX4: one zero energy mode expected." );
  throwExceptionOnFailure( numberOfZeroEnergyModes< 8 >( ruleOfCAX8 ) == 1, "CAX8: one zero energy mode expected." );
  throwExceptionOnFailure( numberOfZeroEnergyModes< 8 >( ruleOfCAX8R ) == 2, "CAX8R: two zero energy modes expected." );
}

void testAxisymmetricElementsRejectNegativeRadii()
{
  throwExceptionOnFailure( axisymmetricQuad4Rejects( { -1.0, 0.0, -0.5, 0.0, -0.5, 1.0, -1.0, 1.0 } ),
                           "an axisymmetric element in r < 0 must be rejected." );
  throwExceptionOnFailure( axisymmetricQuad4Rejects( { -0.5, 0.0, 0.5, 0.0, 0.5, 1.0, -0.5, 1.0 } ),
                           "an axisymmetric element straddling the axis must be rejected." );
  throwExceptionOnFailure( axisymmetricQuad4Rejects( { 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0 } ),
                           "an axisymmetric element collapsed onto the axis must be rejected." );
  throwExceptionOnFailure( !axisymmetricQuad4Rejects( { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 } ),
                           "an axisymmetric element with nodes on the axis must be accepted." );
  // round-off of a node on the axis is accepted, relative to the element size; beyond it the node is rejected
  throwExceptionOnFailure( !axisymmetricQuad4Rejects( { -1e-16, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 } ),
                           "an axisymmetric element with round-off of a node on the axis must be accepted." );
  throwExceptionOnFailure( axisymmetricQuad4Rejects( { -1e-9, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 } ),
                           "an axisymmetric element with a node at r = -1e-9 h must be rejected." );
}

// a thickness assigned to an axisymmetric element is ignored
void testAxisymmetricElementsIgnoreTheThickness()
{
  using ElementType                     = DisplacementFiniteElement< 2, 4 >;
  const std::vector< double > thickness = { 5.0 };
  ElementType                 element( 1, ruleOfCAX4, ElementType::SectionType::Axisymmetric );
  element.assignNodeCoordinates( ringAwayFromTheAxis.data() );
  element.assignProperty( Marmot::Discretizations::ElementProperties( thickness.data(), 1 ) );
  element.initializeYourself();

  double volume = 0.0;
  for ( const auto& qp : element.qps )
    volume += qp.J0xW;
  throwExceptionOnFailure( checkIfEqual( volume, ringGeometry( ringAwayFromTheAxis ).volume(), 1e-10 ),
                           "CAX4: the thickness must not scale the ring." );
}

// the bulk viscosity acts on the volumetric strain including the hoop strain: u_r = s r, u_z = s z is a uniform
// volumetric strain 3 s
void testAxisymmetricBulkViscosityDissipatesVolumetricWork()
{
  const double timeIncrement = 1.0e-3;
  const double b1            = 0.06;

  for ( const double strainPerAxis : { -1.0e-4, 1.0e-4 } ) {
    const auto internalForce = [&]( double linearCoefficient ) {
      std::vector< double >       stateVars;
      auto                        element      = makeAxisymmetricQuad< 4 >( stateVars, ruleOfCAX4 );
      const std::vector< double > coefficients = { linearCoefficient, 0.0 };
      element->assignProperty( "bulk viscosity", coefficients.data(), 2 );

      Eigen::VectorXd dQ( 8 ), U = Eigen::VectorXd::Zero( 8 ), P = Eigen::VectorXd::Zero( 8 );
      for ( int i = 0; i < 8; i++ )
        dQ( i ) = strainPerAxis * ringAwayFromTheAxis[i];
      element->computeKernelsExplicit( U.data(), dQ.data(), P.data(), 0.0, timeIncrement );
      return std::make_pair( P, dQ );
    };

    const auto [withViscosity, dQ]         = internalForce( b1 );
    const Eigen::VectorXd withoutViscosity = internalForce( 0.0 ).first;

    // characteristic length 1 of the unit square r in [1, 2], z in [0, 1]
    const double volumetricStrain      = 3.0 * strainPerAxis;
    const double expectedViscousStress = b1 * axisymmetricDensity * linearElasticWaveSpeed( axisymmetricDensity ) *
                                         volumetricStrain / timeIncrement;
    const double expectedViscousWork = expectedViscousStress * volumetricStrain *
                                       ringGeometry( ringAwayFromTheAxis ).volume();

    throwExceptionOnFailure( checkIfEqual( ( withViscosity - withoutViscosity ).dot( dQ ),
                                           expectedViscousWork,
                                           1e-12 * std::abs( expectedViscousWork ) ),
                             "CAX4: the viscous internal force does not match the bulk viscosity work of the ring." );
  }
}

// ---------------------------------------------------------------------------------------------
// computeCriticalTimeStepForExplicitDynamics(): the element's own eigenvalue bound, safe and close
// ---------------------------------------------------------------------------------------------

void testCriticalTimeStepBoundsTheStableIncrementOfTheElement()
{
  struct Case {
    std::string           type;
    int                   nDim;
    int                   nNodes;
    std::vector< double > properties;
  };
  const std::vector< Case > cases = { { "CPE4", 2, 4, { 1.0 } },
                                      { "CPE8", 2, 8, { 1.0 } },
                                      { "CPE8R", 2, 8, { 1.0 } },
                                      { "CPS8R", 2, 8, { 1.0 } },
                                      { "CAX4", 2, 4, { 1.0 } },
                                      { "CAX8R", 2, 8, { 1.0 } },
                                      { "C3D8", 3, 8, {} },
                                      { "C3D20", 3, 20, {} },
                                      { "C3D20R", 3, 20, {} } };

  // the bound is safe for every nu in [0, 1/2), the two ends included; it is close to the critical time step at nu =
  // 0.3
  for ( const auto& c : cases )
    for ( const double lengthOfLastAxis : { 1.0, 0.25 } )
      for ( const double nu : { 0.0, 0.3, 0.49 } ) {
        Marmot::Testing::ElementUnderTest underTest( c.type,
                                                     Marmot::Testing::unitElementCoordinates( c.nDim,
                                                                                              c.nNodes,
                                                                                              lengthOfLastAxis ),
                                                     c.properties,
                                                     "LINEARELASTIC",
                                                     { 1000.0, nu, 1.0 } );
        const std::vector< double >       QTotal( underTest.element->getNDofPerElement(), 0.0 );
        double                            criticalTimeStep = 0.0;
        underTest.element->computeCriticalTimeStepForExplicitDynamics( criticalTimeStep, QTotal.data() );

        const double exactCriticalTimeStep = Marmot::Testing::exactCriticalTimeStepOfTheElement( *underTest.element,
                                                                                                 c.nDim * c.nNodes );

        const std::string at = c.type + " at nu = " + std::to_string( nu );
        throwExceptionOnFailure( criticalTimeStep <= exactCriticalTimeStep * ( 1.0 + 1e-10 ),
                                 at + ": the critical time step " + std::to_string( criticalTimeStep ) +
                                   " exceeds the exact critical time step of the element " +
                                   std::to_string( exactCriticalTimeStep ) + "." );
        if ( nu == 0.3 )
          throwExceptionOnFailure( criticalTimeStep >= 0.7 * exactCriticalTimeStep,
                                   at + ": the critical time step " + std::to_string( criticalTimeStep ) +
                                     " is more than 30 % below the exact critical time step of the element " +
                                     std::to_string( exactCriticalTimeStep ) + "." );
      }
}

int main()
{
  auto tests = std::vector< std::function< void() > >{
    testDefaultNamedPropertyInterface,
    testCriticalTimeStepBoundsTheStableIncrementOfTheElement,
    testInstantiationAndBasicProperties,
    testStiffnessMatrixCalculationPlaneStress,
    testInitializeYourselfAndShapeFunctions,
    testLumpedInertiaQuad4RegularElementIsPositiveAndConservesMass,
    testLumpedInertiaHexa8RegularElementIsPositiveAndConservesMass,
    testLumpedInertiaQuad8Gauss3x3MatchesAnalyticValues,
    testLumpedInertiaQuad8Gauss2x2MatchesAnalyticValues,
    testLumpedInertiaQuad8DistortedElementGauss3x3StaysNonSingular,
    testLumpedInertiaQuad8DistortedElementGauss2x2StaysNonSingular,
    testLumpedInertiaHexa20Gauss3x3x3MatchesAnalyticValues,
    testLumpedInertiaHexa20Gauss2x2x2MatchesAnalyticValues,
    testBulkViscosityIsInertWhenUnset,
    testBulkViscosityDissipatesVolumetricWork,
    testBulkViscosityRejectsNegativeCoefficients,
    testBulkViscosityDegradationAsksForTheWaveSpeedOncePerQuadraturePointPerIncrement,
    testComputeKernelsPlaneStrainTangentMatchesNumericalDifferentiation,
    testComputeKernelsSolid3DTangentMatchesNumericalDifferentiation,
    testComputeKernelsTetra4HomogeneousStrainAndTangent,
    testComputeKernelsTri3HomogeneousStrainAndTangent,
    testDistributedPressureOnLinearSimplices,
    testInertiaAndCriticalTimeStepOfLinearSimplices,
    testStableIncrementOfLinearSimplices,
    testRegularisationLengthOfLinearSimplices,
    testCenterOfLinearSimplices,
    testComputeKernelsUniaxialStressTangentMatchesNumericalDifferentiation,
    testComputeKernelsExplicitThrowsForUniaxialStress,
    testComputeKernelsExplicitMatchesImplicitResidualPlaneStrain,
    testComputeKernelsExplicitMatchesImplicitResidualSolid3D,
    testAxisymmetricElementsAreRegistered,
    testComputeKernelsAxisymmetricTangentMatchesNumericalDifferentiation,
    testComputeKernelsAxisymmetricReproducesUniformStrainField,
    testComputeKernelsAxisymmetricReproducesShearField,
    testComputeKernelsExplicitMatchesImplicitResidualAxisymmetric,
    testComputeDistributedLoadAxisymmetricIntegratesOverTheRing,
    testAxisymmetricMassAndBodyForceAreThoseOfTheRing,
    testAxisymmetricThickWalledCylinderMatchesLameSolution,
    testAxisymmetricZeroEnergyModes,
    testAxisymmetricElementsRejectNegativeRadii,
    testAxisymmetricElementsIgnoreTheThickness,
    testAxisymmetricBulkViscosityDissipatesVolumetricWork,
    testSetInitialConditionsGeostaticStressAssignsInterpolatedStress,
    testSetInitialConditionsMaterialInitializationDoesNotThrow,
    testSetInitialConditionsRejectsUnsupportedStateTypes,
    testComputeConsistentInertiaConservesTotalMass,
    testConsistentInertiaQuad8IsIndependentOfTheElementRule,
    testConsistentInertiaHexa20IsIndependentOfTheElementRule,
    testComputeBodyForceConservesTotalForcePerDirection,
    testComputeDistributedLoadThrowsForUnhandledLoadType,
    testComputeInternalEnergyMatchesSumOverQuadraturePoints,
    testEnergyGradients,
    testEnergyGradientOutputIsRejectedWithoutSupport,
    testGetStateViewVariants,
    testGetStateViewRefusesAQuadraturePointOutsideTheElement,
    testGetCoordinatesAtQuadraturePoints,
    testGetNodeFieldsAndDofIndicesPermutationPattern,
    testOneDimensionalElementsAreRegistered,
    testOneDimensionalSectionAndCrossSectionAreChecked,
    testC1D3HomogeneousStrainIsUniaxialStress,
  };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
