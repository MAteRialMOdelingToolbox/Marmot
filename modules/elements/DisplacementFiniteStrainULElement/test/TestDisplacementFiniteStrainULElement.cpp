#include "Marmot/CompressibleHyperelasticity.h"
#include "Marmot/DisplacementFiniteStrainULElement.h"
#include "Marmot/MarmotElementFactory.h"
#include "Marmot/MarmotElementProperty.h"
#include "Marmot/MarmotElementTesting.h"
#include "Marmot/MarmotFiniteElement.h"
#include "Marmot/MarmotMaterialFiniteStrain.h"
#include "Marmot/MarmotNumericalDifferentiation.h"
#include "Marmot/MarmotTesting.h"
#include <Eigen/Dense>
#include <cmath>
#include <limits>
#include <string>

using namespace Marmot;
using namespace Marmot::Discretizations::Elements;
using namespace Marmot::Testing;
namespace NumDiff = Marmot::Math::Differentiation::Numerical;

// ---------------------------------------------------------------------------------------------
// Lumped (diagonal) mass matrix tests
//
// computeLumpedInertia() uses the manifold-based scheme of Yang et al. (2017), mixing the
// high-order shape function N with the corresponding corner-node linear shape function N_lin
// via N_weighted = w*N + (1-w)*N_lin (only the corner entries receive the N_lin correction),
// with w = 1/2 by default and w = 1/3 special-cased for Hexa20: with the default split, the
// negative corner contribution of the Hexa20 serendipity shape function exactly cancels the
// positive corner contribution of the trilinear shape function for any regular element,
// producing exactly zero corner mass (see TestDisplacementFiniteElement.cpp for the derivation).
// The reference values below come from an independent SymPy computation; they are identical to
// the DisplacementFiniteElement case because both classes share the same Quad8/Hexa20 shape
// functions via Marmot::Discretizations::Elements::GeometryElement<nDim,nNodes>.
// ---------------------------------------------------------------------------------------------

void testLumpedInertiaHexa8RegularElementIsPositiveAndConservesMass()
{
  constexpr int nDim    = 3;
  constexpr int nNodes  = 8; // Hexa8 (linear)
  const int     elId    = 1;
  const auto    intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto    secType = DisplacementFiniteStrainULElement< nDim, nNodes >::SectionType::Solid;

  // Unit cube; node ordering per MarmotFiniteElement3D.cpp Hexa8::N.
  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };

  auto element = std::make_unique< DisplacementFiniteStrainULElement< nDim, nNodes > >( elId, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const double                density = 1.0;
  const std::vector< double > matProps =
    { 0.0, 6.0, 1.0, 1.0, 1.0, 3.0, density }; // NeoHooke, DollSchweizerhof: G, K, alpha, beta, density
  Marmot::Discretizations::MaterialSection materialSection( "COMPRESSIBLEHYPERELASTICITY",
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
  const auto    secType = DisplacementFiniteStrainULElement< nDim, nNodes >::SectionType::PlaneStrain;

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

  auto element = std::make_unique< DisplacementFiniteStrainULElement< nDim, nNodes > >( elId, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const double                density = 1.0;
  const std::vector< double > matProps =
    { 0.0, 6.0, 1.0, 1.0, 1.0, 3.0, density }; // NeoHooke, DollSchweizerhof: G, K, alpha, beta, density
  Marmot::Discretizations::MaterialSection   materialSection( "COMPRESSIBLEHYPERELASTICITY",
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

  // Reference values (see TestDisplacementFiniteElement.cpp for the SymPy derivation): corners
  // = 1/12, midsides = 1/6. Because the geometry map is affine here, both gaussExactToDegree( 4 ) (3x3) and
  // gaussExactToDegree( 3 ) (2x2) integrate this exactly, so both rules reproduce the same values.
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

void checkHexa20AnalyticLumpedMasses( Marmot::Discretizations::Elements::Quadrature::QuadratureRule intType,
                                      const std::string&                                            label )
{
  constexpr int nDim    = 3;
  constexpr int nNodes  = 20; // Hexa20 (quadratic serendipity)
  const int     elId    = 1;
  const auto    secType = DisplacementFiniteStrainULElement< nDim, nNodes >::SectionType::Solid;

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

  auto element = std::make_unique< DisplacementFiniteStrainULElement< nDim, nNodes > >( elId, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const double                density = 1.0;
  const std::vector< double > matProps =
    { 0.0, 6.0, 1.0, 1.0, 1.0, 3.0, density }; // NeoHooke, DollSchweizerhof: G, K, alpha, beta, density
  Marmot::Discretizations::MaterialSection materialSection( "COMPRESSIBLEHYPERELASTICITY",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );

  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  std::vector< double > M( element->getNDofPerElement(), 0.0 );
  element->computeLumpedInertia( M.data() );

  // Reference values (see TestDisplacementFiniteElement.cpp for the SymPy derivation of the
  // Hexa20 1/3-2/3 special case): corners = 1/24, edges = 1/18.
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
// The setup below (nodal coordinates, material properties, state vars) is always kept alive in
// the SAME function scope as the element that uses it: assignNodeCoordinates()/assignProperty()
// store zero-copy Eigen::Map views (and Marmot::Materials::MaterialFiniteStrain stores a raw pointer to its
// property array) directly into the caller-owned buffers rather than copying them, so factoring
// this setup into a helper that returns only the element -- while its backing vectors go out of
// scope -- leaves the element holding dangling pointers (confirmed via AddressSanitizer:
// heap-use-after-free when reading the node coordinates during computeKernels()).
// ---------------------------------------------------------------------------------------------

// ---------------------------------------------------------------------------------------------
// Basic accessors
// ---------------------------------------------------------------------------------------------

void testBasicAccessorsHexa8()
{
  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto secType = DisplacementFiniteStrainULElement< 3, 8 >::SectionType::Solid;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };

  auto element = std::make_unique< DisplacementFiniteStrainULElement< 3, 8 > >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double > matProps =
    { 0.0, 6.0, 1.0, 1.0, 1.0, 3.0, 1.0 }; // NeoHooke, DollSchweizerhof: G, K, alpha, beta, density
  Marmot::Discretizations::MaterialSection materialSection( "COMPRESSIBLEHYPERELASTICITY",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  throwExceptionOnFailure( element->getNNodes() == 8, "Incorrect number of nodes." );
  throwExceptionOnFailure( element->getNSpatialDimensions() == 3, "Incorrect number of spatial dimensions." );
  throwExceptionOnFailure( element->getNDofPerElement() == 24, "Incorrect number of DOFs." );
  throwExceptionOnFailure( element->getElementShape() == "hexa8", "Incorrect element shape." );
  throwExceptionOnFailure( element->getNumberOfQuadraturePoints() == static_cast< int >( element->qps.size() ),
                           "getNumberOfQuadraturePoints() does not match the number of quadrature points." );

  const auto centerCoords = element->getCoordinatesAtCenter();
  throwExceptionOnFailure( centerCoords.size() == 3, "Incorrect dimension for center coordinates." );
  for ( int d = 0; d < 3; d++ )
    throwExceptionOnFailure( checkIfEqual( centerCoords[d], 0.5 ), "Incorrect center coordinate for unit cube." );

  const auto qpCoords = element->getCoordinatesAtQuadraturePoints();
  throwExceptionOnFailure( static_cast< int >( qpCoords.size() ) == element->getNumberOfQuadraturePoints(),
                           "getCoordinatesAtQuadraturePoints() returned the wrong number of entries." );
  for ( const auto& c : qpCoords )
    throwExceptionOnFailure( c.size() == 3, "Incorrect dimension for a quadrature point coordinate." );
}

// ---------------------------------------------------------------------------------------------
// computeKernels() / computeKernelsExplicit(): tangent consistency and implicit/explicit
// agreement.
//
// DisplacementFiniteStrainULElement has no independently derivable reference stiffness matrix
// (unlike the linear-elastic DisplacementFiniteElement), so its consistent tangent is instead
// verified the way AGENTS.md prescribes: against MarmotMathCore's numerical differentiation of
// the negative residual vector computeKernels() returns, at a moderately deformed configuration.
// ---------------------------------------------------------------------------------------------

void testComputeKernelsSolid3DTangentMatchesNumericalDifferentiation()
{
  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto secType = DisplacementFiniteStrainULElement< 3, 8 >::SectionType::Solid;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };

  auto element = std::make_unique< DisplacementFiniteStrainULElement< 3, 8 > >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double > matProps =
    { 0.0, 6.0, 1.0, 1.0, 1.0, 3.0, 1.0 }; // NeoHooke, DollSchweizerhof: G, K, alpha, beta, density
  Marmot::Discretizations::MaterialSection materialSection( "COMPRESSIBLEHYPERELASTICITY",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  const int nDof = element->getNDofPerElement();

  Eigen::VectorXd Q0( nDof );
  for ( int i = 0; i < nDof; i++ )
    Q0[i] = 0.02 * std::sin( 1.3 * ( i + 1 ) );
  const Eigen::VectorXd dQ = Eigen::VectorXd::Zero( nDof );

  Eigen::VectorXd K_P( nDof );
  Eigen::MatrixXd K( nDof, nDof );
  K_P.setZero();
  K.setZero();
  element->computeKernels( Q0.data(), dQ.data(), K_P.data(), K.data(), 0.0, 1.0 );

  throwExceptionOnFailure( K.isApprox( K.transpose(), 1e-8 ),
                           "Hyperelastic stiffness matrix is not symmetric at a deformed configuration." );

  NumDiff::vector_to_vector_function_type residual = [&]( const Eigen::VectorXd& Q ) -> Eigen::VectorXd {
    Eigen::VectorXd Ptmp( nDof );
    Eigen::MatrixXd Ktmp( nDof, nDof );
    Ptmp.setZero();
    Ktmp.setZero();
    element->computeKernels( Q.data(), dQ.data(), Ptmp.data(), Ktmp.data(), 0.0, 1.0 );
    return Ptmp;
  };

  const Eigen::MatrixXd numK = NumDiff::centralDifference( residual, Q0 );

  throwExceptionOnFailure( checkIfEqual( K, numK, 1e-6 ),
                           "computeKernels() stiffness matrix does not match the numerical tangent (Solid, 3D)." );
}

void testComputeKernelsPlaneStrainTangentMatchesNumericalDifferentiation()
{
  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto secType = DisplacementFiniteStrainULElement< 2, 4 >::SectionType::PlaneStrain;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };

  auto element = std::make_unique< DisplacementFiniteStrainULElement< 2, 4 > >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double > matProps =
    { 0.0, 6.0, 1.0, 1.0, 1.0, 3.0, 1.0 }; // NeoHooke, DollSchweizerhof: G, K, alpha, beta, density
  Marmot::Discretizations::MaterialSection   materialSection( "COMPRESSIBLEHYPERELASTICITY",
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

  const int nDof = element->getNDofPerElement();

  Eigen::VectorXd Q0( nDof );
  for ( int i = 0; i < nDof; i++ )
    Q0[i] = 0.02 * std::sin( 1.7 * ( i + 1 ) );
  const Eigen::VectorXd dQ = Eigen::VectorXd::Zero( nDof );

  Eigen::VectorXd P( nDof );
  Eigen::MatrixXd K( nDof, nDof );
  P.setZero();
  K.setZero();
  element->computeKernels( Q0.data(), dQ.data(), P.data(), K.data(), 0.0, 1.0 );

  NumDiff::vector_to_vector_function_type residual = [&]( const Eigen::VectorXd& Q ) -> Eigen::VectorXd {
    Eigen::VectorXd Ptmp( nDof );
    Eigen::MatrixXd Ktmp( nDof, nDof );
    Ptmp.setZero();
    Ktmp.setZero();
    element->computeKernels( Q.data(), dQ.data(), Ptmp.data(), Ktmp.data(), 0.0, 1.0 );
    return Ptmp;
  };

  const Eigen::MatrixXd numK = NumDiff::centralDifference( residual, Q0 );

  throwExceptionOnFailure( checkIfEqual( K, numK, 1e-6 ),
                           "computeKernels() stiffness matrix does not match the numerical tangent "
                           "(PlaneStrain)." );
}

void testComputeKernelsPlaneStressThrowsNotImplemented()
{
  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto secType = DisplacementFiniteStrainULElement< 2, 4 >::SectionType::PlaneStress;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };

  auto element = std::make_unique< DisplacementFiniteStrainULElement< 2, 4 > >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double > matProps =
    { 0.0, 6.0, 1.0, 1.0, 1.0, 3.0, 1.0 }; // NeoHooke, DollSchweizerhof: G, K, alpha, beta, density
  Marmot::Discretizations::MaterialSection   materialSection( "COMPRESSIBLEHYPERELASTICITY",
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

  const int                   nDof = element->getNDofPerElement();
  const std::vector< double > Q( nDof, 0.0 );
  const std::vector< double > dQ( nDof, 0.0 );
  std::vector< double >       P( nDof, 0.0 );
  std::vector< double >       K( nDof * nDof, 0.0 );

  bool threw = false;
  try {
    element->computeKernels( Q.data(), dQ.data(), P.data(), K.data(), 0.0, 1.0 );
  }
  catch ( const std::runtime_error& ) {
    threw = true;
  }
  throwExceptionOnFailure( threw, "computeKernels() must throw for plane stress (not yet implemented)." );
}

void testComputeKernelsExplicitMatchesImplicitResidualSolid3D()
{
  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto secType = DisplacementFiniteStrainULElement< 3, 8 >::SectionType::Solid;

  const std::vector< double > nodeCoordsVecImplicit = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                        0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };
  const std::vector< double > nodeCoordsVecExplicit = nodeCoordsVecImplicit;
  const std::vector< double > matProps =
    { 0.0, 6.0, 1.0, 1.0, 1.0, 3.0, 1.0 }; // NeoHooke, DollSchweizerhof: G, K, alpha, beta, density

  auto elementImplicit = std::make_unique< DisplacementFiniteStrainULElement< 3, 8 > >( 1, intType, secType );
  elementImplicit->assignNodeCoordinates( nodeCoordsVecImplicit.data() );
  Marmot::Discretizations::MaterialSection materialSectionImplicit( "COMPRESSIBLEHYPERELASTICITY",
                                                                    matProps.data(),
                                                                    static_cast< int >( matProps.size() ) );
  elementImplicit->assignProperty( materialSectionImplicit );
  const int             nStateVarsTotalImplicit = elementImplicit->getNumberOfRequiredStateVars();
  std::vector< double > stateVarsImplicit( nStateVarsTotalImplicit, 0.0 );
  elementImplicit->assignStateVars( stateVarsImplicit.data(), nStateVarsTotalImplicit );
  elementImplicit->initializeYourself();

  auto elementExplicit = std::make_unique< DisplacementFiniteStrainULElement< 3, 8 > >( 1, intType, secType );
  elementExplicit->assignNodeCoordinates( nodeCoordsVecExplicit.data() );
  Marmot::Discretizations::MaterialSection materialSectionExplicit( "COMPRESSIBLEHYPERELASTICITY",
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
    Q[i] = 0.02 * std::sin( 0.9 * ( i + 1 ) );
  const Eigen::VectorXd dQ = Eigen::VectorXd::Zero( nDof );

  Eigen::VectorXd PImplicit( nDof );
  Eigen::MatrixXd K( nDof, nDof );
  PImplicit.setZero();
  K.setZero();
  elementImplicit->computeKernels( Q.data(), dQ.data(), PImplicit.data(), K.data(), 0.0, 1.0 );

  Eigen::VectorXd PExplicit( nDof );
  PExplicit.setZero();
  elementExplicit->computeKernelsExplicit( Q.data(), dQ.data(), PExplicit.data(), 0.0, 1.0 );

  throwExceptionOnFailure( checkIfEqual( Eigen::MatrixXd( PImplicit ), Eigen::MatrixXd( PExplicit ), 1e-10 ),
                           "computeKernelsExplicit() residual does not match computeKernels() (Solid, 3D)." );
}

void testComputeKernelsExplicitMatchesImplicitResidualPlaneStrain()
{
  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto secType = DisplacementFiniteStrainULElement< 2, 4 >::SectionType::PlaneStrain;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };
  const std::vector< double > matProps =
    { 0.0, 6.0, 1.0, 1.0, 1.0, 3.0, 1.0 };          // NeoHooke, DollSchweizerhof: G, K, alpha, beta, density
  const std::vector< double > elPropsVec = { 1.0 }; // thickness

  auto elementImplicit = std::make_unique< DisplacementFiniteStrainULElement< 2, 4 > >( 1, intType, secType );
  elementImplicit->assignNodeCoordinates( nodeCoordsVec.data() );
  Marmot::Discretizations::MaterialSection   materialSectionImplicit( "COMPRESSIBLEHYPERELASTICITY",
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

  auto elementExplicit = std::make_unique< DisplacementFiniteStrainULElement< 2, 4 > >( 1, intType, secType );
  elementExplicit->assignNodeCoordinates( nodeCoordsVec.data() );
  Marmot::Discretizations::MaterialSection   materialSectionExplicit( "COMPRESSIBLEHYPERELASTICITY",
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
    Q[i] = 0.02 * std::sin( 1.1 * ( i + 1 ) );
  const Eigen::VectorXd dQ = Eigen::VectorXd::Zero( nDof );

  Eigen::VectorXd PImplicit( nDof );
  Eigen::MatrixXd K( nDof, nDof );
  PImplicit.setZero();
  K.setZero();
  elementImplicit->computeKernels( Q.data(), dQ.data(), PImplicit.data(), K.data(), 0.0, 1.0 );

  Eigen::VectorXd PExplicit( nDof );
  PExplicit.setZero();
  elementExplicit->computeKernelsExplicit( Q.data(), dQ.data(), PExplicit.data(), 0.0, 1.0 );

  throwExceptionOnFailure( checkIfEqual( Eigen::MatrixXd( PImplicit ), Eigen::MatrixXd( PExplicit ), 1e-10 ),
                           "computeKernelsExplicit() residual does not match computeKernels() (PlaneStrain)." );
}

// ---------------------------------------------------------------------------------------------
// setInitialConditions()
// ---------------------------------------------------------------------------------------------

void testSetInitialConditionsMaterialInitializationSetsUnitEigenDeformation()
{
  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto secType = DisplacementFiniteStrainULElement< 3, 8 >::SectionType::Solid;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };

  auto element = std::make_unique< DisplacementFiniteStrainULElement< 3, 8 > >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double > matProps =
    { 0.0, 6.0, 1.0, 1.0, 1.0, 3.0, 1.0 }; // NeoHooke, DollSchweizerhof: G, K, alpha, beta, density
  Marmot::Discretizations::MaterialSection materialSection( "COMPRESSIBLEHYPERELASTICITY",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  for ( const auto& qp : element->qps )
    throwExceptionOnFailure( checkIfEqual( qp.managedStateVars->F0_XX, 0.0 ), "F0_XX must start at zero." );

  element->setInitialConditions( Marmot::Discretizations::Elements::Element::MarmotMaterialInitialization, nullptr );

  for ( const auto& qp : element->qps ) {
    throwExceptionOnFailure( checkIfEqual( qp.managedStateVars->F0_XX, 1.0 ),
                             "setInitialConditions(MarmotMaterialInitialization) must set F0_XX to 1." );
    throwExceptionOnFailure( checkIfEqual( qp.managedStateVars->F0_YY, 1.0 ),
                             "setInitialConditions(MarmotMaterialInitialization) must set F0_YY to 1." );
    throwExceptionOnFailure( checkIfEqual( qp.managedStateVars->F0_ZZ, 1.0 ),
                             "setInitialConditions(MarmotMaterialInitialization) must set F0_ZZ to 1." );
  }
}

void testSetInitialConditionsGeostaticStressMatchesPrescribedStress()
{
  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto secType = DisplacementFiniteStrainULElement< 2, 4 >::SectionType::PlaneStrain;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };

  auto element = std::make_unique< DisplacementFiniteStrainULElement< 2, 4 > >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double > matProps =
    { 0.0, 6.0, 1.0, 1.0, 1.0, 3.0, 1.0 }; // NeoHooke, DollSchweizerhof: G, K, alpha, beta, density
  Marmot::Discretizations::MaterialSection   materialSection( "COMPRESSIBLEHYPERELASTICITY",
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

  // The Newton iteration inside findEigenDeformationForEigenStress() starts from the qp's
  // *current* F0 (see setInitialConditions(GeostaticStress) below) and needs a non-degenerate
  // starting point; MarmotMaterialInitialization sets F0 to the identity for exactly this reason
  // and must run first, mirroring how a real analysis initializes an element.
  element->setInitialConditions( Marmot::Discretizations::Elements::Element::MarmotMaterialInitialization, nullptr );

  // Depth-independent (no vertical gradient) geostatic stress sigma_22 = -1 at y=0 and y=1, with
  // K0 = 1.0 in both horizontal directions: an isotropic (hydrostatic-like) target state sigma_11
  // = sigma_22 = sigma_33 = -1. Kept modest relative to K = G = 1: findEigenDeformationForEigenStress()
  // only budgets 5 Newton iterations, so a much larger target risks not converging in time.
  const std::vector< double > geostaticDefinition = { -1.0, 0.0, -1.0, 1.0, 1.0, 1.0 };

  element->setInitialConditions( Marmot::Discretizations::Elements::Element::GeostaticStress,
                                 geostaticDefinition.data() );

  throwExceptionOnFailure( element->hasEigenDeformation,
                           "setInitialConditions(GeostaticStress) must set hasEigenDeformation to true." );

  const auto& qp0 = element->qps[0];

  Fastor::Tensor< double, 3, 3 > F0( 0.0 );
  F0( 0, 0 ) = qp0.managedStateVars->F0_XX;
  F0( 1, 1 ) = qp0.managedStateVars->F0_YY;
  F0( 2, 2 ) = qp0.managedStateVars->F0_ZZ;

  Marmot::Materials::MaterialFiniteStrain::Deformation< 3 >          deformation{ F0 };
  Marmot::Materials::MaterialFiniteStrain::TimeIncrement             timeIncrement{ 0.0, 1.0 };
  Marmot::Materials::MaterialFiniteStrain::ConstitutiveResponse< 3 > response;
  response.stateVars = qp0.managedStateVars->materialStateVars.data();
  Marmot::Materials::MaterialFiniteStrain::AlgorithmicModuli< 3 > tangents;

  qp0.material->computeStress( response, tangents, deformation, timeIncrement );

  Fastor::Tensor< double, 3, 3 > expected( 0.0 );
  expected( 0, 0 ) = -1.0;
  expected( 1, 1 ) = -1.0;
  expected( 2, 2 ) = -1.0;

  throwExceptionOnFailure( checkIfEqual( response.tau, expected, 1e-3 ),
                           "The eigen deformation found by setInitialConditions(GeostaticStress) does not "
                           "reproduce the prescribed geostatic stress state." );
}

void testComputeKernelsPlaneStrainWithEigenDeformationTangentMatchesNumericalDifferentiation()
{
  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto secType = DisplacementFiniteStrainULElement< 2, 4 >::SectionType::PlaneStrain;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };

  auto element = std::make_unique< DisplacementFiniteStrainULElement< 2, 4 > >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double > matProps =
    { 0.0, 6.0, 1.0, 1.0, 1.0, 3.0, 1.0 }; // NeoHooke, DollSchweizerhof: G, K, alpha, beta, density
  Marmot::Discretizations::MaterialSection   materialSection( "COMPRESSIBLEHYPERELASTICITY",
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

  // See the comment in testSetInitialConditionsGeostaticStressMatchesPrescribedStress(): the
  // eigen-deformation Newton iteration needs a non-degenerate starting F0.
  element->setInitialConditions( Marmot::Discretizations::Elements::Element::MarmotMaterialInitialization, nullptr );

  const std::vector< double > geostaticDefinition = { -1.0, 0.0, -1.0, 1.0, 0.5, 0.5 };
  element->setInitialConditions( Marmot::Discretizations::Elements::Element::GeostaticStress,
                                 geostaticDefinition.data() );
  throwExceptionOnFailure( element->hasEigenDeformation, "hasEigenDeformation must be set before this test proceeds." );

  const int nDof = element->getNDofPerElement();

  Eigen::VectorXd Q0( nDof );
  for ( int i = 0; i < nDof; i++ )
    Q0[i] = 0.01 * std::sin( 2.1 * ( i + 1 ) );
  const Eigen::VectorXd dQ = Eigen::VectorXd::Zero( nDof );

  Eigen::VectorXd P( nDof );
  Eigen::MatrixXd K( nDof, nDof );
  P.setZero();
  K.setZero();
  element->computeKernels( Q0.data(), dQ.data(), P.data(), K.data(), 0.0, 1.0 );

  NumDiff::vector_to_vector_function_type residual = [&]( const Eigen::VectorXd& Q ) -> Eigen::VectorXd {
    Eigen::VectorXd Ptmp( nDof );
    Eigen::MatrixXd Ktmp( nDof, nDof );
    Ptmp.setZero();
    Ktmp.setZero();
    element->computeKernels( Q.data(), dQ.data(), Ptmp.data(), Ktmp.data(), 0.0, 1.0 );
    return Ptmp;
  };

  const Eigen::MatrixXd numK = NumDiff::centralDifference( residual, Q0 );

  throwExceptionOnFailure( checkIfEqual( K, numK, 1e-6 ),
                           "computeKernels() stiffness matrix does not match the numerical tangent "
                           "(PlaneStrain with eigen deformation)." );
}

// Every kernel, implicit and explicit, of every section must start from the geostatic stress and store F. The
// undeformed element (with an eigen deformation) keeps the prescribed isotropic stress -1 at every quadrature point; a
// homogeneous deformation x = (1 + a) X is stored as the deformation gradient, with F33 = 1 in plane strain and the
// hoop stretch 1 + a in an axisymmetric element.
template < typename TheElement >
void checkKernelsKeepTheGeostaticStressAndStoreF( const std::vector< double >&     nodeCoordsVec,
                                                  typename TheElement::SectionType secType,
                                                  double                           a,
                                                  double                           expectedF33AtStretch,
                                                  const std::string&               what )
{
  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );

  const std::vector< double > matProps =
    { 0.0, 6.0, 1.0, 1.0, 1.0, 3.0, 1.0 };                   // NeoHooke, DollSchweizerhof: G, K, alpha, beta, density
  const std::vector< double > elPropsVec          = { 1.0 }; // thickness of a plane element, not used otherwise
  const std::vector< double > geostaticDefinition = { -1.0, 0.0, -1.0, 1.0, 1.0, 1.0 };

  for ( const bool explicitKernel : { false, true } ) {
    const std::string where = what + ( explicitKernel ? ", computeKernelsExplicit()" : ", computeKernels()" );

    std::unique_ptr< Marmot::Discretizations::Elements::Element > element = std::make_unique< TheElement >( 1,
                                                                                                            intType,
                                                                                                            secType );
    element->assignNodeCoordinates( nodeCoordsVec.data() );
    Marmot::Discretizations::MaterialSection   materialSection( "COMPRESSIBLEHYPERELASTICITY",
                                                              matProps.data(),
                                                              static_cast< int >( matProps.size() ) );
    Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );
    element->assignProperty( elProps );
    element->assignProperty( materialSection );
    const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
    std::vector< double > stateVars( nStateVarsTotal, 0.0 );
    element->assignStateVars( stateVars.data(), nStateVarsTotal );
    element->initializeYourself();

    element->setInitialConditions( Marmot::Discretizations::Elements::Element::MarmotMaterialInitialization, nullptr );
    element->setInitialConditions( Marmot::Discretizations::Elements::Element::GeostaticStress,
                                   geostaticDefinition.data() );

    const int             nDof           = element->getNDofPerElement();
    const Eigen::VectorXd dQ             = Eigen::VectorXd::Zero( nDof );
    auto                  computeKernels = [&]( const Eigen::VectorXd& Q ) {
      Eigen::VectorXd P = Eigen::VectorXd::Zero( nDof );
      if ( explicitKernel )
        element->computeKernelsExplicit( Q.data(), dQ.data(), P.data(), 0.0, 1.0 );
      else {
        Eigen::MatrixXd K = Eigen::MatrixXd::Zero( nDof, nDof );
        element->computeKernels( Q.data(), dQ.data(), P.data(), K.data(), 0.0, 1.0 );
      }
    };

    computeKernels( Eigen::VectorXd::Zero( nDof ) );

    for ( int i = 0; i < element->getNumberOfQuadraturePoints(); i++ ) {
      const auto stress = element->getStateView( "stress", i );
      for ( int j = 0; j < 9; j++ )
        throwExceptionOnFailure( checkIfEqual( stress.stateLocation[j], j % 4 == 0 ? -1.0 : 0.0, 1e-3 ),
                                 "The undeformed element does not keep the geostatic stress (" + where + ")." );
    }

    Eigen::VectorXd Q( nDof );
    for ( int k = 0; k < nDof; k++ )
      Q[k] = a * nodeCoordsVec[k];
    computeKernels( Q );

    for ( int i = 0; i < element->getNumberOfQuadraturePoints(); i++ ) {
      const auto F = element->getStateView( "F", i );
      throwExceptionOnFailure( F.stateSize == 9, "getStateView(\"F\") returned the wrong size." );
      for ( int j = 0; j < 9; j++ ) {
        const double expected = j == 8 ? expectedF33AtStretch : ( j % 4 == 0 ? 1.0 + a : 0.0 );
        throwExceptionOnFailure( checkIfEqual( F.stateLocation[j], expected, 1e-12 ),
                                 "The kernel does not store the deformation gradient F (" + where + ")." );
      }
    }
  }
}

void testKernelsOfEverySectionKeepTheGeostaticStressAndStoreF()
{
  const double a = 0.01;
  checkKernelsKeepTheGeostaticStressAndStoreF<
    DisplacementFiniteStrainULElement< 3, 8 > >( { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                   0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 },
                                                 DisplacementFiniteStrainULElement< 3, 8 >::SectionType::Solid,
                                                 a,
                                                 1.0 + a,
                                                 "3D" );
  checkKernelsKeepTheGeostaticStressAndStoreF<
    DisplacementFiniteStrainULElement< 2, 4 > >( { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 },
                                                 DisplacementFiniteStrainULElement< 2, 4 >::SectionType::PlaneStrain,
                                                 a,
                                                 1.0,
                                                 "plane strain" );
  checkKernelsKeepTheGeostaticStressAndStoreF< AxiSymmetricDisplacementFiniteStrainULElement<
    4 > >( { 1.0, 0.0, 2.0, 0.0, 2.0, 1.0, 1.0, 1.0 },
           DisplacementFiniteStrainULElement< 2, 4 >::SectionType::PlaneStrain,
           a,
           1.0 + a,
           "axisymmetric" );
}

// ---------------------------------------------------------------------------------------------
// computeConsistentInertia(), computeBodyForce(): both integrate a shape-function-weighted field
// over the element, so a uniform ("rigid-body") field in one direction must integrate to exactly
// that field times the corresponding total (mass or force), independent of element distortion,
// since the shape functions form a partition of unity.
// ---------------------------------------------------------------------------------------------

void testComputeConsistentInertiaConservesTotalMassPerDirection()
{
  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto secType = DisplacementFiniteStrainULElement< 3, 8 >::SectionType::Solid;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };

  auto element = std::make_unique< DisplacementFiniteStrainULElement< 3, 8 > >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double > matProps =
    { 0.0, 6.0, 1.0, 1.0, 1.0, 3.0, 1.0 }; // NeoHooke, DollSchweizerhof: G, K, alpha, beta, density
  Marmot::Discretizations::MaterialSection materialSection( "COMPRESSIBLEHYPERELASTICITY",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  const int nDim   = 3;
  const int nNodes = 8;
  const int nDof   = element->getNDofPerElement();

  double totalMassFromQuadrature = 0.0;
  for ( const auto& qp : element->qps )
    totalMassFromQuadrature += qp.material->getDensity( qp.managedStateVars->materialStateVars.data() ) * qp.J0xW;

  std::vector< double > M( nDof * nDof, 0.0 );
  element->computeConsistentInertia( M.data() );

  Eigen::Map< Eigen::MatrixXd > Mmat( M.data(), nDof, nDof );
  throwExceptionOnFailure( Mmat.isApprox( Mmat.transpose(), 1e-12 ), "Consistent mass matrix is not symmetric." );

  for ( int d = 0; d < nDim; d++ ) {
    Eigen::VectorXd uRigid = Eigen::VectorXd::Zero( nDof );
    for ( int a = 0; a < nNodes; a++ )
      uRigid[a * nDim + d] = 1.0;

    const double massInDirection = uRigid.transpose() * Mmat * uRigid;
    throwExceptionOnFailure( checkIfEqual( massInDirection, totalMassFromQuadrature, 1e-10 ),
                             "computeConsistentInertia() does not conserve the total element mass." );
  }
}

// The consistent mass is integrated with its own rule gaussExactToDegree( 2p ), whatever the rule of the element (see
// Marmot::Discretizations::Elements::ConsistentMass): on a distorted Hexa20, the gaussExactToDegree( 3 ) and the
// gaussExactToDegree( 4 ) element must produce the same, positive definite matrix. With the 8 points of
// gaussExactToDegree( 3 ) it would have rank 24 out of 60.
Eigen::MatrixXd consistentMassOfHexa20UL( Marmot::Discretizations::Elements::Quadrature::QuadratureRule intType )
{
  const std::vector< std::vector< double > > parentNodes = { { -1, -1, -1 }, { 1, -1, -1 }, { 1, 1, -1 },
                                                             { -1, 1, -1 },  { -1, -1, 1 }, { 1, -1, 1 },
                                                             { 1, 1, 1 },    { -1, 1, 1 },  { 0, -1, -1 },
                                                             { 1, 0, -1 },   { 0, 1, -1 },  { -1, 0, -1 },
                                                             { 0, -1, 1 },   { 1, 0, 1 },   { 0, 1, 1 },
                                                             { -1, 0, 1 },   { -1, -1, 0 }, { 1, -1, 0 },
                                                             { 1, 1, 0 },    { -1, 1, 0 } };
  const double                               scale[3]    = { 1.0, 1.3, 0.7 };
  std::vector< double >                      nodeCoordsVec;
  for ( const auto& xi : parentNodes )
    for ( int i = 0; i < 3; i++ ) {
      const double next = xi[( i + 1 ) % 3];
      nodeCoordsVec.push_back( scale[i] * ( 0.5 * ( xi[i] + 1.0 ) + 0.08 * xi[i] * next + 0.05 * next * next ) );
    }

  const auto secType = DisplacementFiniteStrainULElement< 3, 20 >::SectionType::Solid;
  auto       element = std::make_unique< DisplacementFiniteStrainULElement< 3, 20 > >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double > matProps =
    { 0.0, 6.0, 1.0, 1.0, 1.0, 3.0, 2.5 }; // NeoHooke, DollSchweizerhof: G, K, alpha, beta, density
  Marmot::Discretizations::MaterialSection materialSection( "COMPRESSIBLEHYPERELASTICITY",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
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

void testConsistentInertiaHexa20IsIndependentOfTheElementRule()
{
  const Eigen::MatrixXd withGauss3 = consistentMassOfHexa20UL(
    Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 3 ) );
  const Eigen::MatrixXd withGauss4 = consistentMassOfHexa20UL(
    Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 4 ) );

  throwExceptionOnFailure( ( withGauss3 - withGauss4 ).norm() <= 1e-13 * withGauss4.norm(),
                           "the consistent mass of the gaussExactToDegree( 3 ) element differs from the "
                           "gaussExactToDegree( 4 ) one." );

  const Eigen::VectorXd eigenvalues = Eigen::SelfAdjointEigenSolver< Eigen::MatrixXd >( withGauss3 ).eigenvalues();
  throwExceptionOnFailure( eigenvalues.minCoeff() > 1e-6 * eigenvalues.maxCoeff(),
                           "the consistent mass of the gaussExactToDegree( 3 ) element is not positive definite." );
}

void testComputeBodyForceConservesTotalForcePerDirection()
{
  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto secType = DisplacementFiniteStrainULElement< 3, 8 >::SectionType::Solid;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };

  auto element = std::make_unique< DisplacementFiniteStrainULElement< 3, 8 > >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double > matProps =
    { 0.0, 6.0, 1.0, 1.0, 1.0, 3.0, 1.0 }; // NeoHooke, DollSchweizerhof: G, K, alpha, beta, density
  Marmot::Discretizations::MaterialSection materialSection( "COMPRESSIBLEHYPERELASTICITY",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  const int nDim   = 3;
  const int nNodes = 8;
  const int nDof   = element->getNDofPerElement();

  double totalVolume = 0.0;
  for ( const auto& qp : element->qps )
    totalVolume += qp.J0xW;

  const std::vector< double > load( { 1.0, 2.0, 3.0 } );
  const std::vector< double > QTotal( nDof, 0.0 );

  std::vector< double > P( nDof, 0.0 );
  std::vector< double > K( nDof * nDof, 0.0 ); // body force has zero stiffness contribution; unused here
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
  const std::vector< Case > cases = { { "CPE8UL", 2, 8, { 1.0 } },
                                      { "CPE8RUL", 2, 8, { 1.0 } },
                                      { "CX8UL", 2, 8, { 1.0 } },
                                      { "C3D8UL", 3, 8, {} },
                                      { "C3D20UL", 3, 20, {} },
                                      { "C3D20RUL", 3, 20, {} } };

  for ( const auto& c : cases )
    for ( const double lengthOfLastAxis : { 1.0, 0.25 } ) {
      Marmot::Testing::ElementUnderTest
                                  underTest( c.type,
                   Marmot::Testing::unitElementCoordinates( c.nDim, c.nNodes, lengthOfLastAxis ),
                   c.properties,
                   "COMPRESSIBLEHYPERELASTICITY",
                   // NeoHooke, DollSchweizerhof: G, K, alpha, beta, density
                                             { 0.0, 6.0, 1000.0 / ( 2 * ( 1 + 0.3 ) ), 1000.0 / ( 3 * ( 1 - 2 * 0.3 ) ), 1.0, 3.0, 1.0 } );
      const std::vector< double > QTotal( underTest.element->getNDofPerElement(), 0.0 );
      double                      criticalTimeStep = 0.0;
      underTest.element->computeCriticalTimeStepForExplicitDynamics( criticalTimeStep, QTotal.data() );

      const double exactCriticalTimeStep = Marmot::Testing::exactCriticalTimeStepOfTheElement( *underTest.element,
                                                                                               c.nDim * c.nNodes );

      throwExceptionOnFailure( criticalTimeStep <= exactCriticalTimeStep * ( 1.0 + 1e-10 ),
                               c.type + ": the critical time step " + std::to_string( criticalTimeStep ) +
                                 " exceeds the exact critical time step of the element " +
                                 std::to_string( exactCriticalTimeStep ) + "." );
      throwExceptionOnFailure( criticalTimeStep >= 0.7 * exactCriticalTimeStep,
                               c.type + ": the critical time step " + std::to_string( criticalTimeStep ) +
                                 " is more than 30 % below the exact critical time step of the element " +
                                 std::to_string( exactCriticalTimeStep ) + "." );
    }
}

// ---------------------------------------------------------------------------------------------
// computeInternalEnergy(), getStateView(), computeDistributedLoad()
// ---------------------------------------------------------------------------------------------

void testComputeInternalEnergyMatchesSumOverQuadraturePoints()
{
  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto secType = DisplacementFiniteStrainULElement< 3, 8 >::SectionType::Solid;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };

  auto element = std::make_unique< DisplacementFiniteStrainULElement< 3, 8 > >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double > matProps =
    { 0.0, 6.0, 1.0, 1.0, 1.0, 3.0, 1.0 }; // NeoHooke, DollSchweizerhof: G, K, alpha, beta, density
  Marmot::Discretizations::MaterialSection materialSection( "COMPRESSIBLEHYPERELASTICITY",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  const int nDof = element->getNDofPerElement();

  Eigen::VectorXd Q( nDof );
  for ( int i = 0; i < nDof; i++ )
    Q[i] = 0.02 * std::sin( 1.5 * ( i + 1 ) );
  const Eigen::VectorXd dQ = Eigen::VectorXd::Zero( nDof );

  Eigen::VectorXd P( nDof );
  Eigen::MatrixXd K( nDof, nDof );
  P.setZero();
  K.setZero();
  element->computeKernels( Q.data(), dQ.data(), P.data(), K.data(), 0.0, 1.0 );

  double expected = 0.0;
  for ( const auto& qp : element->qps )
    expected += qp.managedStateVars->totalStrainEnergy;

  double internalEnergy = 0.0;
  element->computeInternalEnergy( internalEnergy );

  throwExceptionOnFailure( checkIfEqual( internalEnergy, expected, 1e-12 ),
                           "computeInternalEnergy() does not match the sum over quadrature points." );
  throwExceptionOnFailure( internalEnergy > 0.0,
                           "computeInternalEnergy() should be strictly positive for a deformed hyperelastic "
                           "element." );
}

void testGetStateViewReturnsQuadraturePointManagedState()
{
  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto secType = DisplacementFiniteStrainULElement< 3, 8 >::SectionType::Solid;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };

  auto element = std::make_unique< DisplacementFiniteStrainULElement< 3, 8 > >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double > matProps =
    { 0.0, 6.0, 1.0, 1.0, 1.0, 3.0, 1.0 }; // NeoHooke, DollSchweizerhof: G, K, alpha, beta, density
  Marmot::Discretizations::MaterialSection materialSection( "COMPRESSIBLEHYPERELASTICITY",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  element->assignProperty( materialSection );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  const int nDof = element->getNDofPerElement();

  Eigen::VectorXd Q( nDof );
  for ( int i = 0; i < nDof; i++ )
    Q[i] = 0.02 * std::sin( 0.5 * ( i + 1 ) );
  const Eigen::VectorXd dQ = Eigen::VectorXd::Zero( nDof );

  Eigen::VectorXd P( nDof );
  Eigen::MatrixXd K( nDof, nDof );
  P.setZero();
  K.setZero();
  element->computeKernels( Q.data(), dQ.data(), P.data(), K.data(), 0.0, 1.0 );

  const auto stressView = element->getStateView( "stress", 0 );
  throwExceptionOnFailure( stressView.stateSize == 9, "getStateView(\"stress\") returned the wrong size." );
  for ( int i = 0; i < 9; i++ )
    throwExceptionOnFailure( checkIfEqual( stressView.stateLocation[i], element->qps[0].managedStateVars->stress( i ) ),
                             "getStateView(\"stress\") does not point at the quadrature point's managed stress." );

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

void testComputeDistributedLoadThrowsForUnhandledLoadType()
{
  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto secType = DisplacementFiniteStrainULElement< 2, 4 >::SectionType::PlaneStrain;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };

  auto element = std::make_unique< DisplacementFiniteStrainULElement< 2, 4 > >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double > matProps =
    { 0.0, 6.0, 1.0, 1.0, 1.0, 3.0, 1.0 }; // NeoHooke, DollSchweizerhof: G, K, alpha, beta, density
  Marmot::Discretizations::MaterialSection   materialSection( "COMPRESSIBLEHYPERELASTICITY",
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
// AxiSymmetricDisplacementFiniteStrainULElement: computeKernels()/computeKernelsExplicit() are
// overridden as *private* members there (matching Marmot::Discretizations::Elements::Element's public virtual
// interface), so they are exercised through a Marmot::Discretizations::Elements::Element* -- exactly how the element
// factory hands elements to callers, and the only way calling them compiles from outside the class.
// ---------------------------------------------------------------------------------------------

void testAxiSymmetricComputeKernelsTangentMatchesNumericalDifferentiation()
{
  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto secType = DisplacementFiniteStrainULElement< 2, 4 >::SectionType::PlaneStrain;

  // r in [1, 2], z in [0, 1]: kept away from the symmetry axis r = 0, since the axisymmetric
  // kernels divide by r.
  const std::vector< double > nodeCoordsVec = { 1.0, 0.0, 2.0, 0.0, 2.0, 1.0, 1.0, 1.0 };

  std::unique_ptr< Marmot::Discretizations::Elements::Element >
    element = std::make_unique< AxiSymmetricDisplacementFiniteStrainULElement< 4 > >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double > matProps =
    { 0.0, 6.0, 1.0, 1.0, 1.0, 3.0, 1.0 }; // NeoHooke, DollSchweizerhof: G, K, alpha, beta, density
  Marmot::Discretizations::MaterialSection materialSection( "COMPRESSIBLEHYPERELASTICITY",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  element->assignProperty( materialSection );
  // no thickness: the axisymmetric element integrates over the ring

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  const int nDof = element->getNDofPerElement();

  Eigen::VectorXd Q0( nDof );
  for ( int i = 0; i < nDof; i++ )
    Q0[i] = 0.01 * std::sin( 1.9 * ( i + 1 ) );
  const Eigen::VectorXd dQ = Eigen::VectorXd::Zero( nDof );

  Eigen::VectorXd P( nDof );
  Eigen::MatrixXd K( nDof, nDof );
  P.setZero();
  K.setZero();
  element->computeKernels( Q0.data(), dQ.data(), P.data(), K.data(), 0.0, 1.0 );

  NumDiff::vector_to_vector_function_type residual = [&]( const Eigen::VectorXd& Q ) -> Eigen::VectorXd {
    Eigen::VectorXd Ptmp( nDof );
    Eigen::MatrixXd Ktmp( nDof, nDof );
    Ptmp.setZero();
    Ktmp.setZero();
    element->computeKernels( Q.data(), dQ.data(), Ptmp.data(), Ktmp.data(), 0.0, 1.0 );
    return Ptmp;
  };

  const Eigen::MatrixXd numK = NumDiff::centralDifference( residual, Q0 );

  throwExceptionOnFailure( checkIfEqual( K, numK, 1e-5 ),
                           "AxiSymmetricDisplacementFiniteStrainULElement::computeKernels() stiffness matrix "
                           "does not match the numerical tangent." );
}

void testAxiSymmetricComputeKernelsExplicitMatchesImplicitResidual()
{
  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto secType = DisplacementFiniteStrainULElement< 2, 4 >::SectionType::PlaneStrain;

  const std::vector< double > nodeCoordsVec = { 1.0, 0.0, 2.0, 0.0, 2.0, 1.0, 1.0, 1.0 };
  const std::vector< double > matProps =
    { 0.0, 6.0, 1.0, 1.0, 1.0, 3.0, 1.0 }; // NeoHooke, DollSchweizerhof: G, K, alpha, beta, density

  std::unique_ptr< Marmot::Discretizations::Elements::Element >
    elementImplicit = std::make_unique< AxiSymmetricDisplacementFiniteStrainULElement< 4 > >( 1, intType, secType );
  elementImplicit->assignNodeCoordinates( nodeCoordsVec.data() );
  Marmot::Discretizations::MaterialSection materialSectionImplicit( "COMPRESSIBLEHYPERELASTICITY",
                                                                    matProps.data(),
                                                                    static_cast< int >( matProps.size() ) );
  elementImplicit->assignProperty( materialSectionImplicit );
  const int             nStateVarsTotalImplicit = elementImplicit->getNumberOfRequiredStateVars();
  std::vector< double > stateVarsImplicit( nStateVarsTotalImplicit, 0.0 );
  elementImplicit->assignStateVars( stateVarsImplicit.data(), nStateVarsTotalImplicit );
  elementImplicit->initializeYourself();

  std::unique_ptr< Marmot::Discretizations::Elements::Element >
    elementExplicit = std::make_unique< AxiSymmetricDisplacementFiniteStrainULElement< 4 > >( 1, intType, secType );
  elementExplicit->assignNodeCoordinates( nodeCoordsVec.data() );
  Marmot::Discretizations::MaterialSection materialSectionExplicit( "COMPRESSIBLEHYPERELASTICITY",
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
  const Eigen::VectorXd dQ = Eigen::VectorXd::Zero( nDof );

  Eigen::VectorXd PImplicit( nDof );
  Eigen::MatrixXd K( nDof, nDof );
  PImplicit.setZero();
  K.setZero();
  elementImplicit->computeKernels( Q.data(), dQ.data(), PImplicit.data(), K.data(), 0.0, 1.0 );

  Eigen::VectorXd PExplicit( nDof );
  PExplicit.setZero();
  elementExplicit->computeKernelsExplicit( Q.data(), dQ.data(), PExplicit.data(), 0.0, 1.0 );

  throwExceptionOnFailure( checkIfEqual( Eigen::MatrixXd( PImplicit ), Eigen::MatrixXd( PExplicit ), 1e-10 ),
                           "AxiSymmetricDisplacementFiniteStrainULElement::computeKernelsExplicit() residual "
                           "does not match computeKernels()." );
}

// Homogeneous radial expansion u_r = a r gives a uniform stress with tau_rr = tau_thetatheta, which
// satisfies d(sigma_rr)/dr + (sigma_rr - sigma_thetatheta)/r = 0. Hence the assembled radial residual
// at the nodes shared by two radially adjacent elements must vanish. This checks the sign of the
// hoop term, which the tangent and explicit-vs-implicit consistency tests cannot detect.
void testAxiSymmetricHomogeneousRadialExpansionIsInEquilibrium()
{
  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto secType = DisplacementFiniteStrainULElement< 2, 4 >::SectionType::PlaneStrain;

  const std::vector< double > matProps =
    { 0.0, 6.0, 1.0, 1.0, 1.0, 3.0, 1.0 }; // NeoHooke, DollSchweizerhof: G, K, alpha, beta, density
  const double a = 0.01;

  // element 0: r in [1, 1.5], element 1: r in [1.5, 2]; z in [0, 1]
  const std::vector< std::vector< double > > nodeCoords = { { 1.0, 0.0, 1.5, 0.0, 1.5, 1.0, 1.0, 1.0 },
                                                            { 1.5, 0.0, 2.0, 0.0, 2.0, 1.0, 1.5, 1.0 } };

  std::vector< Eigen::VectorXd >       P;
  std::vector< std::vector< double > > stateVars( 2 );

  for ( int e = 0; e < 2; e++ ) {
    std::unique_ptr< Marmot::Discretizations::Elements::Element >
      element = std::make_unique< AxiSymmetricDisplacementFiniteStrainULElement< 4 > >( e + 1, intType, secType );
    element->assignNodeCoordinates( nodeCoords[e].data() );
    Marmot::Discretizations::MaterialSection materialSection( "COMPRESSIBLEHYPERELASTICITY",
                                                              matProps.data(),
                                                              static_cast< int >( matProps.size() ) );
    element->assignProperty( materialSection );
    const int nStateVarsTotal = element->getNumberOfRequiredStateVars();
    stateVars[e].assign( nStateVarsTotal, 0.0 );
    element->assignStateVars( stateVars[e].data(), nStateVarsTotal );
    element->initializeYourself();

    const int       nDof = element->getNDofPerElement();
    Eigen::VectorXd Q    = Eigen::VectorXd::Zero( nDof );
    for ( int A = 0; A < 4; A++ )
      Q[2 * A] = a * nodeCoords[e][2 * A];
    const Eigen::VectorXd dQ = Q;

    Eigen::VectorXd Pe = Eigen::VectorXd::Zero( nDof );
    Eigen::MatrixXd K  = Eigen::MatrixXd::Zero( nDof, nDof );
    element->computeKernels( Q.data(), dQ.data(), Pe.data(), K.data(), 0.0, 1.0 );
    P.push_back( Pe );
  }

  // shared nodes: (1.5, 0) is local node 1 of element 0 and node 0 of element 1,
  //               (1.5, 1) is local node 2 of element 0 and node 3 of element 1
  const double rBottom = P[0][2 * 1] + P[1][2 * 0];
  const double rTop    = P[0][2 * 2] + P[1][2 * 3];
  const double scale   = P[0].cwiseAbs().maxCoeff();

  throwExceptionOnFailure( std::abs( rBottom ) < 1e-10 * scale && std::abs( rTop ) < 1e-10 * scale,
                           "AxiSymmetricDisplacementFiniteStrainULElement: homogeneous radial expansion is not in "
                           "equilibrium at the shared nodes (residuals " +
                             std::to_string( rBottom ) + ", " + std::to_string( rTop ) + ")." );
}

void testCenterOfLinearSimplices()
{
  // the center is the centroid, not node 0 at the origin of the unit simplex
  namespace Quadrature = Marmot::Discretizations::Elements::Quadrature;

  DisplacementFiniteStrainULElement< 2, 3 > tri( 1,
                                                 Quadrature::gaussExactToDegree( 2 ),
                                                 DisplacementFiniteStrainULElement< 2, 3 >::PlaneStrain );
  const std::vector< double >               triCoordinates = { 0, 0, 2, 0, 0.5, 1 };
  tri.assignNodeCoordinates( triCoordinates.data() );
  const auto triCenter = tri.getCoordinatesAtCenter();
  throwExceptionOnFailure( std::abs( triCenter[0] - 2.5 / 3 ) < 1e-14 && std::abs( triCenter[1] - 1. / 3 ) < 1e-14,
                           "The center of a triangle must be its centroid." );

  DisplacementFiniteStrainULElement< 3, 4 > tet( 1,
                                                 Quadrature::gaussExactToDegree( 1 ),
                                                 DisplacementFiniteStrainULElement< 3, 4 >::Solid );
  const std::vector< double >               tetCoordinates = { 0, 0, 0, 2, 0, 0, 0.5, 1, 0, 0, 0.5, 3 };
  tet.assignNodeCoordinates( tetCoordinates.data() );
  const auto tetCenter = tet.getCoordinatesAtCenter();
  throwExceptionOnFailure( std::abs( tetCenter[0] - 2.5 / 4 ) < 1e-14 && std::abs( tetCenter[1] - 1.5 / 4 ) < 1e-14 &&
                             std::abs( tetCenter[2] - 3. / 4 ) < 1e-14,
                           "The center of a tetrahedron must be its centroid." );
}

// ---------------------------------------------------------------------------------------------
// The axisymmetric elements CX8UL, CX8RUL: the ring, and the checks of the critical time step
// ---------------------------------------------------------------------------------------------

namespace {

  /// The 8-node ring section r in [1, 2], z in [0, 1].
  const std::vector< double > ringSectionCoordinates =
    { 1.0, 0.0, 2.0, 0.0, 2.0, 1.0, 1.0, 1.0, 1.5, 0.0, 2.0, 0.5, 1.5, 1.0, 1.0, 0.5 };

  /// The density of the compressible Neo-Hooke material.
  constexpr double neoHookeDensity = 2.0;

  /// A compressible Neo-Hooke material with E = 1000, nu = 0.3, as COMPRESSIBLEHYPERELASTICITY:
  /// NeoHooke, DollSchweizerhof: G, K, alpha, beta, density.
  const std::vector< double > neoHookeProperties =
    { 0.0, 6.0, 1000.0 / ( 2 * ( 1 + 0.3 ) ), 1000.0 / ( 3 * ( 1 - 2 * 0.3 ) ), 1.0, 3.0, neoHookeDensity };

  Marmot::Testing::ElementUnderTest ringSection( const std::string& type )
  {
    // the thickness, which the ring does not use
    return Marmot::Testing::ElementUnderTest( type,
                                              ringSectionCoordinates,
                                              { 7.0 },
                                              "COMPRESSIBLEHYPERELASTICITY",
                                              neoHookeProperties );
  }

  /// The quadrature points of an axisymmetric element, to give one of them another material.
  auto& quadraturePointsOf( Marmot::Discretizations::Elements::Element& element )
  {
    return dynamic_cast< DisplacementFiniteStrainULElement< 2, 8 >& >( element ).qps;
  }

  constexpr double notANumber = std::numeric_limits< double >::quiet_NaN();

  struct NeoHookeWithoutAWaveSpeed : Marmot::Materials::CompressibleHyperelasticity {
    using CompressibleHyperelasticity::CompressibleHyperelasticity;
    double getMaximumWaveSpeed( const double*, const Fastor::Tensor< double, 3, 3 >& ) const override
    {
      return notANumber;
    }
  };

  struct NeoHookeWithoutADensity : Marmot::Materials::CompressibleHyperelasticity {
    using CompressibleHyperelasticity::CompressibleHyperelasticity;
    double getDensity( const double* ) const override { return notANumber; }
  };

  /// The default wave speed, from finite differences of a stress whose 22 component is not a number.
  struct NeoHookeWithoutAStressIn22 : Marmot::Materials::CompressibleHyperelasticity {
    using CompressibleHyperelasticity::CompressibleHyperelasticity;
    void computeStressExplicit( ConstitutiveResponse< 3 >& response,
                                const Deformation< 3 >&    deformation,
                                const TimeIncrement&       timeIncrement ) const override
    {
      CompressibleHyperelasticity::computeStressExplicit( response, deformation, timeIncrement );
      response.tau( 1, 1 ) = notANumber;
    }
  };

  /// Whether a call throws an exception of type E whose message contains every one of the given parts.
  template < typename E, typename F >
  bool throwsNaming( F&& call, const std::vector< std::string >& parts )
  {
    try {
      call();
    }
    catch ( const E& e ) {
      const std::string message = e.what();
      for ( const auto& part : parts )
        if ( message.find( part ) == std::string::npos )
          return false;
      return true;
    }
    return false;
  }

} // namespace

void testAxiSymmetricMassAndBodyForceAreThoseOfTheRing()
{
  // the volume of the ring r in [1, 2], z in [0, 1]
  const double volume = Marmot::Math::Constants::Pi * ( 2.0 * 2.0 - 1.0 * 1.0 ) * 1.0;
  const double rho    = neoHookeDensity;

  for ( const std::string type : { "CX8UL", "CX8RUL" } ) {
    auto      underTest = ringSection( type );
    auto&     element   = *underTest.element;
    const int nDof      = element.getNDofPerElement();

    Eigen::VectorXd lumpedMass( nDof );
    element.computeLumpedInertia( lumpedMass.data() );

    Eigen::MatrixXd consistentMass( nDof, nDof );
    element.computeConsistentInertia( consistentMass.data() );

    Eigen::VectorXd       bodyForce = Eigen::VectorXd::Zero( nDof );
    Eigen::MatrixXd       K         = Eigen::MatrixXd::Zero( nDof, nDof );
    const Eigen::Vector2d b( 3.0, -5.0 );
    const Eigen::VectorXd QTotal = Eigen::VectorXd::Zero( nDof );
    element.computeBodyForce( bodyForce.data(), K.data(), b.data(), QTotal.data(), 0.0, 1.0 );

    for ( int d = 0; d < 2; d++ ) {
      Eigen::VectorXd translation = Eigen::VectorXd::Zero( nDof );
      for ( int A = 0; A < 8; A++ )
        translation[2 * A + d] = 1.0;

      throwExceptionOnFailure( checkIfEqual( translation.dot( lumpedMass ), rho * volume, 1e-12 ),
                               type + ": the lumped mass is not rho times the volume of the ring." );
      throwExceptionOnFailure( checkIfEqual( translation.dot( consistentMass * translation ), rho * volume, 1e-12 ),
                               type + ": the consistent mass is not rho times the volume of the ring." );
      throwExceptionOnFailure( checkIfEqual( translation.dot( bodyForce ), b[d] * volume, 1e-12 ),
                               type + ": the body force is not the load times the volume of the ring." );
    }
  }
}

namespace {
  /// The nodal loads of a distributed load on a face of an element, and their tangent.
  struct DistributedLoad {
    /// The nodal loads.
    Eigen::VectorXd P;
    /// The tangent, as computeDistributedLoad() assembles it.
    Eigen::MatrixXd K;
  };

  /**
   * @brief The distributed load on a face of an element at a displacement.
   * @param element The element.
   * @param loadType Pressure or surface traction.
   * @param face The face, 1-based.
   * @param load The pressure, or the traction vector.
   * @param QTotal The displacement of the element.
   * @return The nodal loads and their tangent.
   */
  DistributedLoad distributedLoadOf( Marmot::Discretizations::Elements::Element&                      element,
                                     Marmot::Discretizations::Elements::Element::DistributedLoadTypes loadType,
                                     int                                                              face,
                                     const std::vector< double >&                                     load,
                                     const Eigen::VectorXd&                                           QTotal )
  {
    const int       nDof = element.getNDofPerElement();
    DistributedLoad result{ Eigen::VectorXd::Zero( nDof ), Eigen::MatrixXd::Zero( nDof, nDof ) };
    element
      .computeDistributedLoad( loadType, result.P.data(), result.K.data(), face, load.data(), QTotal.data(), 0.0, 1.0 );
    return result;
  }

  /**
   * @brief The resultant of the nodal loads of an 8-node 2D element in a direction.
   * @param P The nodal loads.
   * @param d The direction.
   * @return The sum of the loads in direction @p d.
   */
  double resultantOf( const Eigen::VectorXd& P, int d )
  {
    double resultant = 0.0;
    for ( int A = 0; A < 8; A++ )
      resultant += P[2 * A + d];
    return resultant;
  }
} // namespace

void testAxiSymmetricSurfaceLoadsAreThoseOfTheRing()
{
  // The ring r in [1, 2], z in [0, 1] (faces 1: z = 0, 2: r = 2, 3: z = 1, 4: r = 1), expanded radially by u_r = (s -
  // 1) r. A pressure p acts on the current face, against its outward normal, with the resultant p 2 pi int r ds: the
  // faces r = r_0 are at s r_0 with the length 1, int r ds = s r_0; the faces z = z_0 reach from s to 2 s, int r ds =
  // 3/2 s^2. The thickness 7 of ringSection() is not used.
  const double p     = 3.0;
  const double twoPi = 2.0 * Marmot::Math::Constants::Pi;

  struct Face {
    int    id;
    int    normalDirection;
    double outwardSign;
  };
  const std::vector< Face > faces = { { 1, 1, -1.0 }, { 2, 0, +1.0 }, { 3, 1, +1.0 }, { 4, 0, -1.0 } };

  for ( const std::string type : { "CX8UL", "CX8RUL" } )
    for ( const double s : { 1.0, 1.1 } ) {
      auto  underTest = ringSection( type );
      auto& element   = *underTest.element;

      Eigen::VectorXd QTotal = Eigen::VectorXd::Zero( 16 );
      for ( int A = 0; A < 8; A++ )
        QTotal[2 * A] = ( s - 1.0 ) * ringSectionCoordinates[2 * A];

      for ( const auto& face : faces ) {
        const auto        load          = distributedLoadOf( element, Element::Pressure, face.id, { p }, QTotal );
        const double      integralOfRds = face.normalDirection == 0 ? s * ( face.id == 2 ? 2.0 : 1.0 ) : 1.5 * s * s;
        const std::string at            = type + ", face " + std::to_string( face.id ) + ", s = " + std::to_string( s );

        throwExceptionOnFailure( checkIfEqual( resultantOf( load.P, face.normalDirection ),
                                               -face.outwardSign * p * twoPi * integralOfRds,
                                               1e-12 ),
                                 at + ": the resultant of the pressure is not p 2 pi int r ds of the current face." );
        throwExceptionOnFailure( checkIfEqual( resultantOf( load.P, 1 - face.normalDirection ), 0.0, 1e-12 ),
                                 at + ": the pressure has a resultant along the face." );
      }

      // a surface traction acts on the reference face z = 1: 2 pi int r ds = 2 pi 3/2
      const std::vector< double > traction = { 0.3, -1.7 };
      const auto                  load = distributedLoadOf( element, Element::SurfaceTraction, 3, traction, QTotal );
      for ( int d = 0; d < 2; d++ )
        throwExceptionOnFailure( checkIfEqual( resultantOf( load.P, d ), traction[d] * twoPi * 1.5, 1e-12 ),
                                 type + ": the resultant of the surface traction is not t 2 pi int r ds of the "
                                        "reference face." );
    }
}

void testPressureStiffnessMatchesNumericalDifferentiation()
{
  // the pressure acts on the current face: its stiffness is the derivative of the nodal loads, negated as the
  // element's stiffness is that of the residual; for the ring with the derivative of 2 pi r
  for ( const std::string type : { "CX8UL", "CX8RUL", "CPE8RUL" } ) {
    auto  underTest = ringSection( type );
    auto& element   = *underTest.element;

    Eigen::VectorXd Q0( 16 );
    for ( int i = 0; i < 16; i++ )
      Q0[i] = 0.05 * std::sin( 1.3 * ( i + 1 ) );

    for ( int face = 1; face <= 4; face++ ) {
      const std::vector< double >             p     = { 3.0 };
      NumDiff::vector_to_vector_function_type loads = [&]( const Eigen::VectorXd& Q ) -> Eigen::VectorXd {
        return distributedLoadOf( element, Element::Pressure, face, p, Q ).P;
      };

      throwExceptionOnFailure( checkIfEqual( Eigen::MatrixXd(
                                               -distributedLoadOf( element, Element::Pressure, face, p, Q0 ).K ),
                                             NumDiff::centralDifference( loads, Q0 ),
                                             1e-6 ),
                               type + ", face " + std::to_string( face ) +
                                 ": the pressure stiffness does not match the numerical derivative." );
    }
  }
}

void testAxiSymmetricCriticalTimeStepRefusesAWaveSpeedOrDensityThatIsNotANumber()
{
  const auto criticalTimeStep = []( Marmot::Discretizations::Elements::Element& element ) {
    const std::vector< double > QTotal( element.getNDofPerElement(), 0.0 );
    double                      timeStep = 0.0;
    element.computeCriticalTimeStepForExplicitDynamics( timeStep, QTotal.data() );
  };

  {
    auto underTest = ringSection( "CX8UL" );
    quadraturePointsOf( *underTest.element )[2]
      .material = std::make_unique< NeoHookeWithoutAWaveSpeed >( neoHookeProperties.data(),
                                                                 static_cast< int >( neoHookeProperties.size() ),
                                                                 1 );
    throwExceptionOnFailure( throwsNaming< std::runtime_error >( [&]() { criticalTimeStep( *underTest.element ); },
                                                                 { "element 1", "quadrature point 2" } ),
                             "A wave speed that is not a number must stop the critical time step, naming the "
                             "element and the quadrature point." );
  }
  {
    auto underTest = ringSection( "CX8UL" );
    quadraturePointsOf( *underTest.element )[2]
      .material = std::make_unique< NeoHookeWithoutADensity >( neoHookeProperties.data(),
                                                               static_cast< int >( neoHookeProperties.size() ),
                                                               1 );
    throwExceptionOnFailure( throwsNaming< std::runtime_error >( [&]() { criticalTimeStep( *underTest.element ); },
                                                                 { "element 1", "quadrature point 2" } ),
                             "A density that is not a number must stop the critical time step." );
  }
  {
    // the default wave speed of MaterialFiniteStrain: a NaN stiffness in one direction must not be dropped
    auto underTest = ringSection( "CX8UL" );
    quadraturePointsOf( *underTest.element )[2]
      .material = std::make_unique< NeoHookeWithoutAStressIn22 >( neoHookeProperties.data(),
                                                                  static_cast< int >( neoHookeProperties.size() ),
                                                                  1 );
    throwExceptionOnFailure( throwsNaming< std::runtime_error >( [&]() { criticalTimeStep( *underTest.element ); },
                                                                 { "element 1", "quadrature point 2" } ),
                             "A stiffness that is not a number in one direction must stop the critical time step." );
  }
}

void testAxiSymmetricWaveSpeedIsTakenAtTheHoopStretch()
{
  // a uniform radial expansion u_r = epsilon r: F = diag( 1 + epsilon, 1, 1 + epsilon ) at every point
  const double epsilon   = 0.2;
  auto         underTest = ringSection( "CX8UL" );
  auto&        element   = dynamic_cast< DisplacementFiniteStrainULElement< 2, 8 >& >( *underTest.element );

  Eigen::VectorXd QTotal = Eigen::VectorXd::Zero( element.getNDofPerElement() );
  for ( int A = 0; A < 8; A++ )
    QTotal[2 * A] = epsilon * ringSectionCoordinates[2 * A];

  const Marmot::Materials::CompressibleHyperelasticity material( neoHookeProperties.data(),
                                                                 static_cast< int >( neoHookeProperties.size() ),
                                                                 1 );
  const auto                                           pWaveModulusAt = [&]( double F33 ) {
    Fastor::Tensor< double, 3, 3 > F( 0.0 );
    F( 0, 0 )      = 1.0 + epsilon;
    F( 1, 1 )      = 1.0;
    F( 2, 2 )      = F33;
    const double c = material.getMaximumWaveSpeed( nullptr, F );
    return neoHookeDensity * c * c;
  };

  const double ofTheRing  = pWaveModulusAt( 1.0 + epsilon );
  const double ofThePlane = pWaveModulusAt( 1.0 );
  throwExceptionOnFailure( std::abs( ofTheRing - ofThePlane ) > 1e-3 * ofTheRing,
                           "The test needs a material whose wave speed depends on the hoop stretch." );
  throwExceptionOnFailure( checkIfEqual( element.largestPWaveModulus( QTotal.data() ), ofTheRing, 1e-6 ),
                           "The P-wave modulus of the critical time step must be the one at the hoop stretch "
                           "1 + u_r / r, the deformation the kernels integrate." );
}

void testAxiSymmetricElementsRefuseARingThroughTheAxis()
{
  // a node at r < 0, when the coordinates are assigned
  std::unique_ptr< Marmot::Discretizations::Elements::Element > element(
    Marmot::Registry::ElementFactory::createElement( "CX8UL", 1 ) );
  auto beyond = ringSectionCoordinates;
  beyond[0]   = -0.5;
  throwExceptionOnFailure( throwsNaming<
                             std::invalid_argument >( [&]() { element->assignNodeCoordinates( beyond.data() ); },
                                                      { "element 1", "r = x_1 = -0.5" } ),
                           "A node at r < 0 must be refused when the coordinates are assigned." );

  // an increment that pulls the ring through the axis, u_r <= -r
  auto            underTest = ringSection( "CX8UL" );
  const int       nDof      = underTest.element->getNDofPerElement();
  Eigen::VectorXd QTotal    = Eigen::VectorXd::Zero( nDof );
  for ( int A = 0; A < 8; A++ )
    QTotal[2 * A] = -1.5 * ringSectionCoordinates[2 * A];
  Eigen::VectorXd P = Eigen::VectorXd::Zero( nDof );
  Eigen::MatrixXd K = Eigen::MatrixXd::Zero( nDof, nDof );
  throwExceptionOnFailure( throwsNaming< std::runtime_error >(
                             [&]() {
                               underTest.element
                                 ->computeKernels( QTotal.data(), QTotal.data(), P.data(), K.data(), 0.0, 1.0 );
                             },
                             { "element 1", "hoop stretch" } ),
                           "An increment with u_r <= -r must be refused with a message." );
}

void testStableTimeIncrementRefusesALumpedMassThatIsNotANumber()
{
  Marmot::Discretizations::Elements::CriticalTimeStep::IsotropicElasticStiffnessBound bound( 2 );
  bound.addQuadraturePoint( Eigen::Matrix< double, 1, 2 >( 1.0, -1.0 ), 1, 1.0 );

  for ( const double entry : { notANumber, 0.0, -1.0 } ) {
    const Eigen::Vector2d lumpedMass( 1.0, entry );
    throwExceptionOnFailure( throwsNaming<
                               std::invalid_argument >( [&]() { bound.criticalTimeStep( lumpedMass, 1.0 ); },
                                                        { "lumped mass" } ),
                             "A lumped mass entry " + std::to_string( entry ) + " must be refused." );
  }
}

int main()
{
  auto tests = std::vector< std::function< void() > >{
    testCenterOfLinearSimplices,
    testLumpedInertiaHexa8RegularElementIsPositiveAndConservesMass,
    testLumpedInertiaQuad8Gauss3x3MatchesAnalyticValues,
    testLumpedInertiaQuad8Gauss2x2MatchesAnalyticValues,
    testLumpedInertiaHexa20Gauss3x3x3MatchesAnalyticValues,
    testLumpedInertiaHexa20Gauss2x2x2MatchesAnalyticValues,
    testBasicAccessorsHexa8,
    testComputeKernelsSolid3DTangentMatchesNumericalDifferentiation,
    testComputeKernelsPlaneStrainTangentMatchesNumericalDifferentiation,
    testComputeKernelsPlaneStressThrowsNotImplemented,
    testComputeKernelsExplicitMatchesImplicitResidualSolid3D,
    testComputeKernelsExplicitMatchesImplicitResidualPlaneStrain,
    testSetInitialConditionsMaterialInitializationSetsUnitEigenDeformation,
    testSetInitialConditionsGeostaticStressMatchesPrescribedStress,
    testComputeKernelsPlaneStrainWithEigenDeformationTangentMatchesNumericalDifferentiation,
    testKernelsOfEverySectionKeepTheGeostaticStressAndStoreF,
    testComputeConsistentInertiaConservesTotalMassPerDirection,
    testConsistentInertiaHexa20IsIndependentOfTheElementRule,
    testComputeBodyForceConservesTotalForcePerDirection,
    testCriticalTimeStepBoundsTheStableIncrementOfTheElement,
    testComputeInternalEnergyMatchesSumOverQuadraturePoints,
    testGetStateViewReturnsQuadraturePointManagedState,
    testComputeDistributedLoadThrowsForUnhandledLoadType,
    testAxiSymmetricComputeKernelsTangentMatchesNumericalDifferentiation,
    testAxiSymmetricComputeKernelsExplicitMatchesImplicitResidual,
    testAxiSymmetricHomogeneousRadialExpansionIsInEquilibrium,
    testAxiSymmetricMassAndBodyForceAreThoseOfTheRing,
    testAxiSymmetricSurfaceLoadsAreThoseOfTheRing,
    testPressureStiffnessMatchesNumericalDifferentiation,
    testAxiSymmetricCriticalTimeStepRefusesAWaveSpeedOrDensityThatIsNotANumber,
    testAxiSymmetricWaveSpeedIsTakenAtTheHoopStretch,
    testAxiSymmetricElementsRefuseARingThroughTheAxis,
    testStableTimeIncrementRefusesALumpedMassThatIsNotANumber,
  };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
