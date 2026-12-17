#include "Marmot/GeneralGradientEnhancedDisplacementFiniteElement.h"
#include "Marmot/MarmotElasticity.h"
#include "Marmot/MarmotElementFactory.h"
#include "Marmot/MarmotElementProperty.h"
#include "Marmot/MarmotElementTesting.h"
#include "Marmot/MarmotEnergyGradientProvider.h"
#include "Marmot/MarmotFiniteElement.h"
#include "Marmot/MarmotMaterialGeneralGradientEnhancedHypoElasticFactory.h"
#include "Marmot/MarmotMaterialGradientEnhancedHypoElasticEnergyTangents.h"
#include "Marmot/MarmotNumericalDifferentiation.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/MarmotWaveSpeedContract.h"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

using namespace Marmot;
using namespace Marmot::Discretizations::Elements;
using namespace Marmot::Testing;
namespace NumDiff = Marmot::Math::Differentiation::Numerical;

void testBasicPropertiesQuad4PlaneStress()
{
  // Test static structural properties of the GCPS4 element:
  // 2D, 4-node quad, 1 nonlocal variable, plane stress
  constexpr int nDim          = 2;
  constexpr int nNodes        = 4;
  constexpr int nNonlocalVars = 1;
  const int     elId          = 1;
  const auto    intType       = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  auto element = std::make_unique< ElemType >( elId, intType, ElemType::SectionType::PlaneStress );

  throwExceptionOnFailure( element->getNNodes() == nNodes,
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << ": incorrect nNodes" );
  throwExceptionOnFailure( element->getNSpatialDimensions() == nDim,
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << ": incorrect nDim" );

  // sizeLoadVector = nNodes*nDim + nNodes*nNonlocalVars = 4*2 + 4*1 = 12
  throwExceptionOnFailure( element->getNDofPerElement() == 12,
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << ": incorrect nDof" );

  throwExceptionOnFailure( element->getElementShape() == "quad4",
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << ": incorrect element shape" );

  // gaussExactToDegree( 2 ) on Quad4 has 2x2 = 4 points
  throwExceptionOnFailure( element->getNumberOfQuadraturePoints() == 4,
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << ": incorrect number of QPs" );
}

void testBasicPropertiesQuad8PlaneStrain()
{
  // Test static structural properties of the GCPE8 element:
  // 2D, 8-node serendipity quad, 1 nonlocal variable, plane strain
  constexpr int nDim          = 2;
  constexpr int nNodes        = 8;
  constexpr int nNonlocalVars = 1;
  const int     elId          = 2;
  const auto    intType       = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 4 );
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  auto element = std::make_unique< ElemType >( elId, intType, ElemType::SectionType::PlaneStrain );

  throwExceptionOnFailure( element->getNNodes() == nNodes,
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << ": incorrect nNodes" );
  throwExceptionOnFailure( element->getNSpatialDimensions() == nDim,
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << ": incorrect nDim" );

  // sizeLoadVector = 8*2 + 8*1 = 24
  throwExceptionOnFailure( element->getNDofPerElement() == 24,
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << ": incorrect nDof" );

  throwExceptionOnFailure( element->getElementShape() == "quad8",
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << ": incorrect element shape" );

  // gaussExactToDegree( 4 ) on Quad8 has 3x3 = 9 points
  throwExceptionOnFailure( element->getNumberOfQuadraturePoints() == 9,
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << ": incorrect number of QPs" );
}

void testBasicPropertiesHex8Solid()
{
  // Test static structural properties of the GC3D8 element:
  // 3D, 8-node hex, 1 nonlocal variable, solid
  constexpr int nDim          = 3;
  constexpr int nNodes        = 8;
  constexpr int nNonlocalVars = 1;
  const int     elId          = 3;
  const auto    intType       = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  auto element = std::make_unique< ElemType >( elId, intType, ElemType::SectionType::Solid );

  throwExceptionOnFailure( element->getNNodes() == nNodes,
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << ": incorrect nNodes" );
  throwExceptionOnFailure( element->getNSpatialDimensions() == nDim,
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << ": incorrect nDim" );

  // sizeLoadVector = 8*3 + 8*1 = 32
  throwExceptionOnFailure( element->getNDofPerElement() == 32,
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << ": incorrect nDof" );

  throwExceptionOnFailure( element->getElementShape() == "hexa8",
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << ": incorrect element shape" );

  // gaussExactToDegree( 2 ) on Hex8 has 2x2x2 = 8 points
  throwExceptionOnFailure( element->getNumberOfQuadraturePoints() == 8,
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << ": incorrect number of QPs" );
}

void testDofIndicesPermutationPatternQuad4()
{
  // Permutation pattern for GCPS4: maps from split [u-block | k-block] to
  // interleaved [u1x, u1y, k1, u2x, u2y, k2, ...] DOF layout used in the solver
  // For nDim=2, nNodes=4, nNonlocalVars=1, nNonLocalNodes=4:
  // Expected: {0, 1, 3, 4, 6, 7, 9, 10, 2, 5, 8, 11}
  constexpr int nDim          = 2;
  constexpr int nNodes        = 4;
  constexpr int nNonlocalVars = 1;
  const int     elId          = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  auto       element        = std::make_unique< ElemType >( elId, quadratureRule, ElemType::SectionType::PlaneStress );

  const std::vector< int > pattern  = element->getDofIndicesPermutationPattern();
  const std::vector< int > expected = { 0, 1, 3, 4, 6, 7, 9, 10, 2, 5, 8, 11 };

  throwExceptionOnFailure( pattern.size() == expected.size(),
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << ": pattern size mismatch" );
  for ( std::size_t i = 0; i < expected.size(); ++i ) {
    throwExceptionOnFailure( pattern[i] == expected[i],
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__ << ": pattern[" << i << "] mismatch" );
  }
}

void testDofIndicesPermutationPatternQuad4TwoNonlocalVars()
{
  // Permutation pattern for G2GCPS4: nDim=2, nNodes=4, nNonlocalVars=2
  // Expected: {0, 1, 4, 5, 8, 9, 12, 13, 2, 6, 10, 14, 3, 7, 11, 15}
  constexpr int nDim          = 2;
  constexpr int nNodes        = 4;
  constexpr int nNonlocalVars = 2;
  const int     elId          = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  auto       element        = std::make_unique< ElemType >( elId, quadratureRule, ElemType::SectionType::PlaneStress );

  const std::vector< int > pattern  = element->getDofIndicesPermutationPattern();
  const std::vector< int > expected = { 0, 1, 4, 5, 8, 9, 12, 13, 2, 6, 10, 14, 3, 7, 11, 15 };

  throwExceptionOnFailure( pattern.size() == expected.size(),
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << ": pattern size mismatch" );
  for ( std::size_t i = 0; i < expected.size(); ++i ) {
    throwExceptionOnFailure( pattern[i] == expected[i],
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__ << ": pattern[" << i << "] mismatch" );
  }
}

void testNodeFieldsOneNonlocalVar()
{
  // Node fields for nDim=2, nNodes=4, nNonlocalVars=1:
  // every node should have {"displacement", "nonlocal damage"}
  constexpr int nDim          = 2;
  constexpr int nNodes        = 4;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  auto       element        = std::make_unique< ElemType >( 1, quadratureRule, ElemType::SectionType::PlaneStress );

  const auto nodeFields = element->getNodeFields();
  throwExceptionOnFailure( static_cast< int >( nodeFields.size() ) == nNodes,
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << ": nodeFields size mismatch" );
  for ( int i = 0; i < nNodes; ++i ) {
    throwExceptionOnFailure( nodeFields[i].size() == 2,
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__ << ": node " << i << " should have 2 fields" );
    throwExceptionOnFailure( nodeFields[i][0] == "displacement",
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__ << ": node " << i << " first field != displacement" );
    throwExceptionOnFailure( nodeFields[i][1] == "nonlocal damage",
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__ << ": node " << i << " second field != nonlocal damage" );
  }
}

void testCoordinatesAtCenter()
{
  // For a unit square element [0,1]x[0,1], the center should be at (0.5, 0.5)
  constexpr int nDim          = 2;
  constexpr int nNodes        = 4;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  auto       element        = std::make_unique< ElemType >( 1, quadratureRule, ElemType::SectionType::PlaneStress );

  const std::vector< double > nodeCoords = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };
  element->assignNodeCoordinates( nodeCoords.data() );

  const auto centerCoords = element->getCoordinatesAtCenter();
  throwExceptionOnFailure( static_cast< int >( centerCoords.size() ) == nDim,
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__ << ": wrong dimension of center coordinates" );
  throwExceptionOnFailure( checkIfEqual( centerCoords[0], 0.5 ),
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << ": wrong x-coordinate at center" );
  throwExceptionOnFailure( checkIfEqual( centerCoords[1], 0.5 ),
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << ": wrong y-coordinate at center" );
}

void testCoordinatesAtQuadraturePoints()
{
  // For a unit square, all 4 QPs must lie strictly inside [0,1]x[0,1]
  constexpr int nDim          = 2;
  constexpr int nNodes        = 4;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  auto       element        = std::make_unique< ElemType >( 1, quadratureRule, ElemType::SectionType::PlaneStress );

  const std::vector< double > nodeCoords = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };
  element->assignNodeCoordinates( nodeCoords.data() );

  const auto qpCoords = element->getCoordinatesAtQuadraturePoints();
  throwExceptionOnFailure( static_cast< int >( qpCoords.size() ) == element->getNumberOfQuadraturePoints(),
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__ << ": wrong number of QP coordinate sets" );

  for ( const auto& coords : qpCoords ) {
    throwExceptionOnFailure( static_cast< int >( coords.size() ) == nDim,
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__ << ": wrong QP coordinate dimension" );
    throwExceptionOnFailure( coords[0] > 0.0 && coords[0] < 1.0,
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__ << ": QP x-coordinate out of element bounds" );
    throwExceptionOnFailure( coords[1] > 0.0 && coords[1] < 1.0,
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__ << ": QP y-coordinate out of element bounds" );
  }
}

// ---------------------------------------------------------------------------------------------
// Lumped (diagonal) mass/capacity matrix tests
//
// computeLumpedInertia() and computeLumpedDamping() both use the manifold-based scheme of Yang
// et al. (2017) for their non-zero block -- computeLumpedInertia() for the displacement block
// (using density), computeLumpedDamping() for the non-local field block (using non-local
// viscosity), mixing the high-order shape function N with the corresponding corner-node linear
// shape function N_lin via N_weighted = w*N + (1-w)*N_lin (only the corner entries receive the
// N_lin correction), with w = 1/2 by default and w = 1/3 special-cased for Hexa20: with the
// default split, the negative corner contribution of the Hexa20 serendipity shape function
// exactly cancels the positive corner contribution of the trilinear shape function for any
// regular element, producing exactly zero corner mass (see TestDisplacementFiniteElement.cpp for
// the derivation).
//
// Both tests below use equal-order interpolation (nNonLocalNodes == nNodes, the default), with
// density == non-local viscosity == 1, so the non-local block reduces to the exact same
// shape-function diagonal pattern as the displacement block, and the reference values (from an
// independent SymPy computation) apply identically to both blocks. No micro-inertia is assigned,
// so computeLumpedInertia()'s non-local block is exactly zero -- checked here too.
// ---------------------------------------------------------------------------------------------

void checkQuad8AnalyticLumpedMasses( Marmot::Discretizations::Elements::Quadrature::QuadratureRule intType,
                                     const std::string&                                            label )
{
  constexpr int nDim          = 2;
  constexpr int nNodes        = 8; // Quad8 (quadratic serendipity)
  constexpr int nNonlocalVars = 1;
  const int     elId          = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;
  const auto secType          = ElemType::SectionType::PlaneStrain;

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

  auto element = std::make_unique< ElemType >( elId, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  // AT2PhaseField properties: E, nu, Gc, l, density, nonlocalViscosity
  const std::vector< double >                matProps = { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0 };
  Marmot::Discretizations::MaterialSection   materialSection( "AT2PHASEFIELD",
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

  constexpr int sizeDoFU = nNodes * nDim;

  double totalMass = 0.0;
  for ( int i = 0; i < nNodes; i++ ) {
    const double expected = i < 4 ? expectedCorner : expectedMidside;
    throwExceptionOnFailure( M[i * nDim] > 0.0,
                             label + ": Quad8 displacement lumped mass entry is not strictly positive (node " +
                               std::to_string( i ) + ")." );
    throwExceptionOnFailure( checkIfEqual( M[i * nDim], expected, 1e-10 ),
                             label +
                               ": Quad8 displacement lumped mass entry does not match the analytic reference "
                               "(node " +
                               std::to_string( i ) + ")." );
    totalMass += M[i * nDim];
  }
  throwExceptionOnFailure( checkIfEqual( totalMass, 1.0, 1e-10 ),
                           label + ": Quad8 displacement block does not conserve the total element mass." );

  // No micro-inertia was assigned, so computeLumpedInertia()'s non-local block must be exactly
  // zero -- the field stays first order in time.
  for ( int i = 0; i < nNodes; i++ )
    throwExceptionOnFailure( M[sizeDoFU + i] == 0.0,
                             label +
                               ": Quad8 non-local lumped inertia entry is non-zero without a micro-inertia "
                               "assigned (node " +
                               std::to_string( i ) + ")." );

  std::vector< double > C( element->getNDofPerElement(), 0.0 );
  element->computeLumpedDamping( C.data() );

  double totalCapacity = 0.0;
  for ( int i = 0; i < nNodes; i++ ) {
    const double expected = i < 4 ? expectedCorner : expectedMidside;
    throwExceptionOnFailure( C[sizeDoFU + i] > 0.0,
                             label + ": Quad8 non-local lumped damping entry is not strictly positive (node " +
                               std::to_string( i ) + ")." );
    throwExceptionOnFailure( checkIfEqual( C[sizeDoFU + i], expected, 1e-10 ),
                             label +
                               ": Quad8 non-local lumped damping entry does not match the analytic "
                               "reference (node " +
                               std::to_string( i ) + ")." );
    totalCapacity += C[sizeDoFU + i];
  }
  throwExceptionOnFailure( checkIfEqual( totalCapacity, 1.0, 1e-10 ),
                           label + ": Quad8 non-local block does not conserve the total element capacity." );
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
  constexpr int nDim          = 3;
  constexpr int nNodes        = 20; // Hexa20 (quadratic serendipity)
  constexpr int nNonlocalVars = 1;
  const int     elId          = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;
  const auto secType          = ElemType::SectionType::Solid;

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

  auto element = std::make_unique< ElemType >( elId, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  // AT2PhaseField properties: E, nu, Gc, l, density, nonlocalViscosity
  const std::vector< double >              matProps = { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0 };
  Marmot::Discretizations::MaterialSection materialSection( "AT2PHASEFIELD",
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

  constexpr int sizeDoFU = nNodes * nDim;

  double totalMass = 0.0;
  for ( int i = 0; i < nNodes; i++ ) {
    const double expected = i < 8 ? expectedCorner : expectedEdge;
    throwExceptionOnFailure( M[i * nDim] > 0.0,
                             label + ": Hexa20 displacement lumped mass entry is not strictly positive (node " +
                               std::to_string( i ) + ")." );
    throwExceptionOnFailure( checkIfEqual( M[i * nDim], expected, 1e-10 ),
                             label +
                               ": Hexa20 displacement lumped mass entry does not match the analytic "
                               "reference (node " +
                               std::to_string( i ) + ")." );
    totalMass += M[i * nDim];
  }
  throwExceptionOnFailure( checkIfEqual( totalMass, 1.0, 1e-10 ),
                           label + ": Hexa20 displacement block does not conserve the total element mass." );

  // No micro-inertia was assigned, so computeLumpedInertia()'s non-local block must be exactly
  // zero -- the field stays first order in time.
  for ( int i = 0; i < nNodes; i++ )
    throwExceptionOnFailure( M[sizeDoFU + i] == 0.0,
                             label +
                               ": Hexa20 non-local lumped inertia entry is non-zero without a micro-inertia "
                               "assigned (node " +
                               std::to_string( i ) + ")." );

  std::vector< double > C( element->getNDofPerElement(), 0.0 );
  element->computeLumpedDamping( C.data() );

  double totalCapacity = 0.0;
  for ( int i = 0; i < nNodes; i++ ) {
    const double expected = i < 8 ? expectedCorner : expectedEdge;
    throwExceptionOnFailure( C[sizeDoFU + i] > 0.0,
                             label + ": Hexa20 non-local lumped damping entry is not strictly positive (node " +
                               std::to_string( i ) + ")." );
    throwExceptionOnFailure( checkIfEqual( C[sizeDoFU + i], expected, 1e-10 ),
                             label +
                               ": Hexa20 non-local lumped damping entry does not match the analytic "
                               "reference (node " +
                               std::to_string( i ) + ")." );
    totalCapacity += C[sizeDoFU + i];
  }
  throwExceptionOnFailure( checkIfEqual( totalCapacity, 1.0, 1e-10 ),
                           label + ": Hexa20 non-local block does not conserve the total element capacity." );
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

void testNodeFieldsTwoNonlocalVars()
{
  // With nNonlocalVariables=2, every node should have {"displacement", "nonlocal damage",
  // "nonlocal damage 2"}.
  constexpr int nDim          = 2;
  constexpr int nNodes        = 4;
  constexpr int nNonlocalVars = 2;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  auto       element        = std::make_unique< ElemType >( 1, quadratureRule, ElemType::SectionType::PlaneStress );

  const auto nodeFields = element->getNodeFields();
  throwExceptionOnFailure( static_cast< int >( nodeFields.size() ) == nNodes,
                           "testNodeFieldsTwoNonlocalVars: nodeFields size mismatch" );
  for ( int i = 0; i < nNodes; ++i ) {
    throwExceptionOnFailure( nodeFields[i].size() == 3, "testNodeFieldsTwoNonlocalVars: node should have 3 fields" );
    throwExceptionOnFailure( nodeFields[i][0] == "displacement",
                             "testNodeFieldsTwoNonlocalVars: first field != displacement" );
    throwExceptionOnFailure( nodeFields[i][1] == "nonlocal damage",
                             "testNodeFieldsTwoNonlocalVars: second field != nonlocal damage" );
    throwExceptionOnFailure( nodeFields[i][2] == "nonlocal damage 2",
                             "testNodeFieldsTwoNonlocalVars: third field != nonlocal damage 2" );
  }
}

// ---------------------------------------------------------------------------------------------
// computeKernels() / computeKernelsExplicit(): tangent consistency
//
// This element uses an INCREMENTAL (hypoelastic) formulation: the strain increment used inside
// computeKernels() is B*dQU, built from the "dQ" parameter -- not from QTotal's displacement
// block -- while the nonlocal field value K is interpolated directly from QTotal's "qK" block.
// computeKernels()'s consistent tangent is therefore the Jacobian of the residual with respect to
// the INCREMENT, evaluated at a given starting state. To get a well-defined, reproducible check
// with MarmotMathCore's numerical differentiation (per AGENTS.md), every evaluation below resets
// the quadrature points to a fresh (zero stress/strain/state) baseline and then applies the full
// vector Q as a single increment from that baseline: computeKernels(QTotal=Q, dQ=Q, ...).
// ---------------------------------------------------------------------------------------------

void testComputeKernelsPlaneStrainTangentMatchesNumericalDifferentiation()
{
  constexpr int nDim          = 2;
  constexpr int nNodes        = 4;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto secType = ElemType::SectionType::PlaneStrain;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };

  auto element = std::make_unique< ElemType >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  // AT2PhaseField properties: E, nu, Gc, l, density, nonlocalViscosity
  const std::vector< double >                matProps = { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0 };
  Marmot::Discretizations::MaterialSection   materialSection( "AT2PHASEFIELD",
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

  throwExceptionOnFailure( checkIfEqual( K, numK, 1e-5 ),
                           "computeKernels() stiffness matrix does not match the numerical tangent "
                           "(PlaneStrain)." );
}

void testComputeKernelsPlaneStressTangentMatchesNumericalDifferentiation()
{
  constexpr int nDim          = 2;
  constexpr int nNodes        = 4;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto secType = ElemType::SectionType::PlaneStress;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };

  auto element = std::make_unique< ElemType >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double >                matProps = { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0 };
  Marmot::Discretizations::MaterialSection   materialSection( "AT2PHASEFIELD",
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

  const int  nDof       = element->getNDofPerElement();
  const auto resetState = [&]() { std::fill( stateVars.begin(), stateVars.end(), 0.0 ); };

  Eigen::VectorXd Q0( nDof );
  for ( int i = 0; i < nDof; i++ )
    Q0[i] = 0.01 * std::sin( 1.7 * ( i + 1 ) );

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

  throwExceptionOnFailure( checkIfEqual( K, numK, 1e-4 ),
                           "computeKernels() stiffness matrix does not match the numerical tangent "
                           "(PlaneStress)." );
}

void testComputeKernelsSolid3DTangentMatchesNumericalDifferentiation()
{
  constexpr int nDim          = 3;
  constexpr int nNodes        = 8;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto secType = ElemType::SectionType::Solid;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };

  auto element = std::make_unique< ElemType >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double >              matProps = { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0 };
  Marmot::Discretizations::MaterialSection materialSection( "AT2PHASEFIELD",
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

  throwExceptionOnFailure( checkIfEqual( K, numK, 1e-5 ),
                           "computeKernels() stiffness matrix does not match the numerical tangent (Solid, 3D)." );
}

void testComputeKernelsThrowsForMismatchedSectionType()
{
  // 2D element with Solid section (only PlaneStress/PlaneStrain are valid for nDim=2)
  {
    constexpr int nDim          = 2;
    constexpr int nNodes        = 4;
    constexpr int nNonlocalVars = 1;
    using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

    const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };

    const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
    auto       element        = std::make_unique< ElemType >( 1, quadratureRule, ElemType::SectionType::Solid );
    element->assignNodeCoordinates( nodeCoordsVec.data() );

    const std::vector< double >                matProps = { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0 };
    Marmot::Discretizations::MaterialSection   materialSection( "AT2PHASEFIELD",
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
    std::vector< double > K( nDof * nDof, 0.0 );

    bool threw = false;
    try {
      element->computeKernels( Q.data(), Q.data(), P.data(), K.data(), 0.0, 1.0 );
    }
    catch ( const std::invalid_argument& ) {
      threw = true;
    }
    throwExceptionOnFailure( threw, "computeKernels() must throw for an invalid 2D section type." );
  }

  // 3D element with PlaneStrain section (only Solid is valid for nDim=3)
  {
    constexpr int nDim          = 3;
    constexpr int nNodes        = 8;
    constexpr int nNonlocalVars = 1;
    using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

    const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                  0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };

    const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
    auto       element        = std::make_unique< ElemType >( 1, quadratureRule, ElemType::SectionType::PlaneStrain );
    element->assignNodeCoordinates( nodeCoordsVec.data() );

    const std::vector< double >              matProps = { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0 };
    Marmot::Discretizations::MaterialSection materialSection( "AT2PHASEFIELD",
                                                              matProps.data(),
                                                              static_cast< int >( matProps.size() ) );
    element->assignProperty( materialSection );

    const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
    std::vector< double > stateVars( nStateVarsTotal, 0.0 );
    element->assignStateVars( stateVars.data(), nStateVarsTotal );
    element->initializeYourself();

    const int             nDof = element->getNDofPerElement();
    std::vector< double > Q( nDof, 0.0 );
    std::vector< double > P( nDof, 0.0 );
    std::vector< double > K( nDof * nDof, 0.0 );

    bool threw = false;
    try {
      element->computeKernels( Q.data(), Q.data(), P.data(), K.data(), 0.0, 1.0 );
    }
    catch ( const std::invalid_argument& ) {
      threw = true;
    }
    throwExceptionOnFailure( threw, "computeKernels() must throw for an invalid 3D section type." );
  }
}

void testComputeKernelsExplicitMatchesImplicitResidual()
{
  constexpr int nDim          = 2;
  constexpr int nNodes        = 4;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto secType = ElemType::SectionType::PlaneStrain;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };
  const std::vector< double > matProps      = { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0 };
  const std::vector< double > elPropsVec    = { 1.0 };

  auto elementImplicit = std::make_unique< ElemType >( 1, intType, secType );
  elementImplicit->assignNodeCoordinates( nodeCoordsVec.data() );
  Marmot::Discretizations::MaterialSection   materialSectionImplicit( "AT2PHASEFIELD",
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

  auto elementExplicit = std::make_unique< ElemType >( 1, intType, secType );
  elementExplicit->assignNodeCoordinates( nodeCoordsVec.data() );
  Marmot::Discretizations::MaterialSection   materialSectionExplicit( "AT2PHASEFIELD",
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
                           "computeKernelsExplicit() residual does not match computeKernels()." );
}

void testComputeKernelsExplicitMatchesImplicitResidualPlaneStress()
{
  constexpr int nDim          = 2;
  constexpr int nNodes        = 4;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto secType = ElemType::SectionType::PlaneStress;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };
  const std::vector< double > matProps      = { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0 };
  const std::vector< double > elPropsVec    = { 1.0 };

  auto elementImplicit = std::make_unique< ElemType >( 1, intType, secType );
  elementImplicit->assignNodeCoordinates( nodeCoordsVec.data() );
  Marmot::Discretizations::MaterialSection   materialSectionImplicit( "AT2PHASEFIELD",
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

  auto elementExplicit = std::make_unique< ElemType >( 1, intType, secType );
  elementExplicit->assignNodeCoordinates( nodeCoordsVec.data() );
  Marmot::Discretizations::MaterialSection   materialSectionExplicit( "AT2PHASEFIELD",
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
    Q[i] = 0.01 * std::sin( 1.2 * ( i + 1 ) );

  Eigen::VectorXd PImplicit( nDof );
  Eigen::MatrixXd K( nDof, nDof );
  PImplicit.setZero();
  K.setZero();
  elementImplicit->computeKernels( Q.data(), Q.data(), PImplicit.data(), K.data(), 0.0, 1.0 );

  Eigen::VectorXd PExplicit( nDof );
  PExplicit.setZero();
  elementExplicit->computeKernelsExplicit( Q.data(), Q.data(), PExplicit.data(), 0.0, 1.0 );

  throwExceptionOnFailure( checkIfEqual( Eigen::MatrixXd( PImplicit ), Eigen::MatrixXd( PExplicit ), 1e-6 ),
                           "computeKernelsExplicit() residual does not match computeKernels() (PlaneStress)." );
}

void testComputeKernelsExplicitMatchesImplicitResidualSolid3D()
{
  constexpr int nDim          = 3;
  constexpr int nNodes        = 8;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const auto secType = ElemType::SectionType::Solid;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };
  const std::vector< double > matProps      = { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0 };

  auto elementImplicit = std::make_unique< ElemType >( 1, intType, secType );
  elementImplicit->assignNodeCoordinates( nodeCoordsVec.data() );
  Marmot::Discretizations::MaterialSection materialSectionImplicit( "AT2PHASEFIELD",
                                                                    matProps.data(),
                                                                    static_cast< int >( matProps.size() ) );
  elementImplicit->assignProperty( materialSectionImplicit );
  const int             nStateVarsTotalImplicit = elementImplicit->getNumberOfRequiredStateVars();
  std::vector< double > stateVarsImplicit( nStateVarsTotalImplicit, 0.0 );
  elementImplicit->assignStateVars( stateVarsImplicit.data(), nStateVarsTotalImplicit );
  elementImplicit->initializeYourself();

  auto elementExplicit = std::make_unique< ElemType >( 1, intType, secType );
  elementExplicit->assignNodeCoordinates( nodeCoordsVec.data() );
  Marmot::Discretizations::MaterialSection materialSectionExplicit( "AT2PHASEFIELD",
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

void testComputeKernelsExplicitThrowsForMismatchedSectionType()
{
  // 2D element with Solid section (only PlaneStress/PlaneStrain are valid for nDim=2)
  constexpr int nDim          = 2;
  constexpr int nNodes        = 4;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };

  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  auto       element        = std::make_unique< ElemType >( 1, quadratureRule, ElemType::SectionType::Solid );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double >                matProps = { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0 };
  Marmot::Discretizations::MaterialSection   materialSection( "AT2PHASEFIELD",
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
  catch ( const std::invalid_argument& ) {
    threw = true;
  }
  throwExceptionOnFailure( threw, "computeKernelsExplicit() must throw for an invalid 2D section type." );
}

// ---------------------------------------------------------------------------------------------
// setInitialConditions()
// ---------------------------------------------------------------------------------------------

void testSetInitialConditionsGeostaticStressAssignsInterpolatedStress()
{
  constexpr int nDim          = 2;
  constexpr int nNodes        = 4;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };

  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  auto       element        = std::make_unique< ElemType >( 1, quadratureRule, ElemType::SectionType::PlaneStrain );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double >                matProps = { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0 };
  Marmot::Discretizations::MaterialSection   materialSection( "AT2PHASEFIELD",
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
    const Eigen::Vector2d physicalCoords = element->localGeometryElement.NB( qp.N ) *
                                           element->localGeometryElement.coordinates;
    const double y              = physicalCoords[1];
    const double expectedSigmaY = -10.0 + ( -20.0 - ( -10.0 ) ) * y;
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
  constexpr int nDim          = 2;
  constexpr int nNodes        = 4;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };

  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  auto       element        = std::make_unique< ElemType >( 1, quadratureRule, ElemType::SectionType::PlaneStrain );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double >                matProps = { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0 };
  Marmot::Discretizations::MaterialSection   materialSection( "AT2PHASEFIELD",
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
  constexpr int nDim          = 2;
  constexpr int nNodes        = 4;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  auto       element        = std::make_unique< ElemType >( 1, quadratureRule, ElemType::SectionType::PlaneStrain );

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
// computeConsistentInertia(), computeBodyForce(): both integrate a shape-function-weighted field,
// so a uniform ("rigid-body") field in one direction integrates to exactly that field times the
// corresponding total (mass, capacity, or force), since the shape functions form a partition of
// unity -- independent of element distortion.
// ---------------------------------------------------------------------------------------------

void testComputeConsistentInertiaConservesTotalMassAndMicroInertia()
{
  // The non-local block of the consistent inertia carries the MICRO-INERTIA, the coefficient of
  // that field's second time derivative -- the same one computeLumpedInertia() assembles there.
  // It carried the non-local viscosity until inertia and damping were told apart, which left this
  // path and the lumped one disagreeing about what the matrix is; the viscosity is now reported
  // by computeLumpedDamping() alone. Without a micro-inertia the block is zero, which is correct:
  // the field is then first order in time and has no inertia at all.
  constexpr int nDim          = 2;
  constexpr int nNodes        = 4;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };

  /* The micro-inertia is a MATERIAL property, so it is given to the material section rather than
   * assigned to a built element -- which is why both variants below are whole elements. matProps
   * is AT2PhaseField's { E, nu, Gc, l, density, nonlocalViscosity } plus, where given, the
   * micro-inertia. Density and viscosity are 1, so the admissible eta^2/4 is 1/4.
   */
  /* matProps and stateVars are held OUT here, and the material properties are moved into
   * matPropsStorage rather than read from the argument: Marmot::Discretizations::MaterialSection keeps a bare
   * `const double*`, and the material instantiated from it keeps that same pointer for its whole
   * life -- it does not copy. A `const std::vector&` parameter bound to a braced temporary at the
   * call site therefore dangles the moment buildElement() returns, and every later read of the
   * density is undefined. It is not even a reliable crash: on Linux the freed buffer still held
   * the old values and every assertion passed, while macOS read a zero density and the total mass
   * came out 0 instead of 1.
   */
  std::vector< double > matPropsStorage;
  std::vector< double > stateVars;
  // the element keeps a view on its element properties as well, and reads the thickness again for the mass
  const std::vector< double > elPropsVec = { 1.0 };
  std::unique_ptr< ElemType > element;
  const auto                  buildElement = [&]( std::vector< double > matProps ) {
    // Destroyed BEFORE the buffers it points into are replaced, so no element ever holds a
    // pointer to freed storage, not even briefly between the two statements below.
    element.reset();
    matPropsStorage = std::move( matProps );

    const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
    element = std::make_unique< ElemType >( 1, quadratureRule, ElemType::SectionType::PlaneStrain );
    element->assignNodeCoordinates( nodeCoordsVec.data() );

    Marmot::Discretizations::MaterialSection   materialSection( "AT2PHASEFIELD",
                                                              matPropsStorage.data(),
                                                              static_cast< int >( matPropsStorage.size() ) );
    Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );
    element->assignProperty( elProps );
    element->assignProperty( materialSection );

    stateVars.assign( element->getNumberOfRequiredStateVars(), 0.0 );
    element->assignStateVars( stateVars.data(), static_cast< int >( stateVars.size() ) );
    element->initializeYourself();
  };

  buildElement( { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0 } );

  const int nDof    = element->getNDofPerElement();
  const int nNodes_ = nNodes;

  double totalVolume = 0.0;
  for ( const auto& qp : element->qps )
    totalVolume += qp.J0xW;

  std::vector< double > M( nDof * nDof, 0.0 );
  element->computeConsistentInertia( M.data() );

  Eigen::Map< Eigen::MatrixXd > Mmat( M.data(), nDof, nDof );
  throwExceptionOnFailure( Mmat.isApprox( Mmat.transpose(), 1e-12 ), "Consistent mass matrix is not symmetric." );

  // Displacement (mass) block: rigid translation in direction d.
  for ( int d = 0; d < nDim; d++ ) {
    Eigen::VectorXd uRigid = Eigen::VectorXd::Zero( nDof );
    for ( int a = 0; a < nNodes_; a++ )
      uRigid[a * nDim + d] = 1.0;
    const double massInDirection = uRigid.transpose() * Mmat * uRigid;
    throwExceptionOnFailure( checkIfEqual( massInDirection, totalVolume, 1e-10 ),
                             "computeConsistentInertia() does not conserve the total displacement-block mass." );
  }

  // Non-local (micro-inertia) block: uniform unit non-local field. Zero here, because this
  // element's material provides no micro-inertia.
  Eigen::VectorXd kRigid   = Eigen::VectorXd::Zero( nDof );
  constexpr int   sizeDoFU = nNodes * nDim;
  for ( int a = 0; a < nNodes; a++ )
    kRigid[sizeDoFU + a] = 1.0;
  throwExceptionOnFailure( checkIfEqual( double( kRigid.transpose() * Mmat * kRigid ), 0.0, 1e-14 ),
                           "computeConsistentInertia() assembles a non-local inertia where the material gives none." );

  // And with one, the block sums to m_k times the volume, exactly as the displacement block sums
  // to rho times the volume. 0.25 is eta^2/4 for this material's eta of 1, i.e. the largest
  // admissible micro-inertia and hence the recommended one.
  const double microInertia = 0.25;
  buildElement( { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0, microInertia } );

  std::vector< double > MWithMicroInertia( nDof * nDof, 0.0 );
  element->computeConsistentInertia( MWithMicroInertia.data() );
  Eigen::Map< Eigen::MatrixXd > MmatWithMicroInertia( MWithMicroInertia.data(), nDof, nDof );

  const double microInertiaTotal = kRigid.transpose() * MmatWithMicroInertia * kRigid;
  throwExceptionOnFailure( checkIfEqual( microInertiaTotal, microInertia * totalVolume, 1e-10 ),
                           "computeConsistentInertia() does not conserve the total non-local micro-inertia." );
}

// The consistent inertia is integrated with its own rule gaussExactToDegree( 2p ), whatever the rule of the element
// (see Marmot::Discretizations::Elements::ConsistentMass): on a distorted Hexa20, GC3D20R (gaussExactToDegree( 3 )) and
// GC3D20 (gaussExactToDegree( 4 )) must produce the same, positive definite matrix, displacement block and
// micro-inertia block alike. With the 8 points of gaussExactToDegree( 3 ) the displacement block would have rank 24 out
// of 60.
void testConsistentInertiaHexa20IsIndependentOfTheElementRule()
{
  using ElemType = GeneralGradientEnhancedDisplacementFiniteElement< 3, 20 >;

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

  // AT2PhaseField's { E, nu, Gc, l, density, nonlocalViscosity, microInertia }. Held for the whole
  // test: the material keeps a bare pointer into it (see
  // testComputeConsistentInertiaConservesTotalMassAndMicroInertia).
  const std::vector< double > matProps   = { 20000.0, 0.2, 1.0, 1.0, 2.5, 1.0, 0.25 };
  const std::vector< double > elPropsVec = { 1.0 };

  const auto consistentInertia = [&]( Marmot::Discretizations::Elements::Quadrature::QuadratureRule intType ) {
    ElemType element( 1, intType, ElemType::SectionType::Solid );
    element.assignNodeCoordinates( nodeCoordsVec.data() );

    Marmot::Discretizations::MaterialSection   materialSection( "AT2PHASEFIELD",
                                                              matProps.data(),
                                                              static_cast< int >( matProps.size() ) );
    Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );
    element.assignProperty( elProps );
    element.assignProperty( materialSection );

    std::vector< double > stateVars( element.getNumberOfRequiredStateVars(), 0.0 );
    element.assignStateVars( stateVars.data(), static_cast< int >( stateVars.size() ) );
    element.initializeYourself();

    const int             nDof = element.getNDofPerElement();
    std::vector< double > M( nDof * nDof, 0.0 );
    element.computeConsistentInertia( M.data() );
    return Eigen::MatrixXd( Eigen::Map< Eigen::MatrixXd >( M.data(), nDof, nDof ) );
  };

  const Eigen::MatrixXd withGauss3 = consistentInertia(
    Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 3 ) );
  const Eigen::MatrixXd withGauss4 = consistentInertia(
    Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 4 ) );

  throwExceptionOnFailure( ( withGauss3 - withGauss4 ).norm() <= 1e-13 * withGauss4.norm(),
                           "the consistent inertia of the gaussExactToDegree( 3 ) element differs from the "
                           "gaussExactToDegree( 4 ) one." );

  const Eigen::VectorXd eigenvalues = Eigen::SelfAdjointEigenSolver< Eigen::MatrixXd >( withGauss3 ).eigenvalues();
  throwExceptionOnFailure( eigenvalues.minCoeff() > 1e-6 * eigenvalues.maxCoeff(),
                           "the consistent inertia of the gaussExactToDegree( 3 ) element is not positive definite." );
}

void testComputeBodyForceConservesTotalForcePerDirection()
{
  constexpr int nDim          = 2;
  constexpr int nNodes        = 4;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };

  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  auto       element        = std::make_unique< ElemType >( 1, quadratureRule, ElemType::SectionType::PlaneStrain );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double >                matProps = { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0 };
  Marmot::Discretizations::MaterialSection   materialSection( "AT2PHASEFIELD",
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

  const int nDof    = element->getNDofPerElement();
  const int nNodes_ = nNodes;

  double totalVolume = 0.0;
  for ( const auto& qp : element->qps )
    totalVolume += qp.J0xW;

  const std::vector< double > load( { 1.0, 2.0 } );
  const std::vector< double > QTotal( nDof, 0.0 );
  std::vector< double >       P( nDof, 0.0 );
  std::vector< double >       K( nDof * nDof, 0.0 ); // unused

  element->computeBodyForce( P.data(), K.data(), load.data(), QTotal.data(), 0.0, 1.0 );

  Eigen::Map< Eigen::VectorXd > Pvec( P.data(), nDof );

  for ( int d = 0; d < nDim; d++ ) {
    Eigen::VectorXd uRigid = Eigen::VectorXd::Zero( nDof );
    for ( int a = 0; a < nNodes_; a++ )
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
  const std::vector< Case > cases = { { "GCPE8", 2, 8, { 1.0 } },
                                      { "GCAX8", 2, 8, { 1.0 } },
                                      { "GC3D8", 3, 8, {} },
                                      { "GC3D20R", 3, 20, {} } };

  for ( const auto& c : cases )
    for ( const double lengthOfLastAxis : { 1.0, 0.25 } ) {
      Marmot::Testing::ElementUnderTest underTest( c.type,
                                                   Marmot::Testing::unitElementCoordinates( c.nDim,
                                                                                            c.nNodes,
                                                                                            lengthOfLastAxis ),
                                                   c.properties,
                                                   "AT2PHASEFIELD",
                                                   { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0 } );
      const std::vector< double >       QTotal( underTest.element->getNDofPerElement(), 0.0 );
      double                            criticalTimeStep = 0.0;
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
  constexpr int nDim          = 2;
  constexpr int nNodes        = 4;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };

  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  auto       element        = std::make_unique< ElemType >( 1, quadratureRule, ElemType::SectionType::PlaneStrain );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double >                matProps = { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0 };
  Marmot::Discretizations::MaterialSection   materialSection( "AT2PHASEFIELD",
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

void testGetStateViewVariants()
{
  constexpr int nDim          = 2;
  constexpr int nNodes        = 4;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };

  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  auto       element        = std::make_unique< ElemType >( 1, quadratureRule, ElemType::SectionType::PlaneStrain );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double >                matProps = { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0 };
  Marmot::Discretizations::MaterialSection   materialSection( "AT2PHASEFIELD",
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

  // "stress" is managed directly by the quadrature point.
  const auto stressView = element->getStateView( "stress", 0 );
  throwExceptionOnFailure( stressView.stateSize == 6, "getStateView(\"stress\") returned the wrong size." );
  for ( int i = 0; i < 6; i++ )
    throwExceptionOnFailure( checkIfEqual( stressView.stateLocation[i], element->qps[0].managedStateVars->stress( i ) ),
                             "getStateView(\"stress\") does not point at the quadrature point's managed stress." );

  // "sdv" is the deprecated raw material state vector accessor.
  const auto sdvView = element->getStateView( "sdv", 0 );
  throwExceptionOnFailure( sdvView.stateSize ==
                             static_cast< int >( element->qps[0].managedStateVars->materialStateVars.size() ),
                           "getStateView(\"sdv\") returned the wrong size." );
  throwExceptionOnFailure( sdvView.stateLocation == element->qps[0].managedStateVars->materialStateVars.data(),
                           "getStateView(\"sdv\") does not point at the material state vector." );

  // An unrecognized name falls through to the material and fails.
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
  constexpr int nDim          = 2;
  constexpr int nNodes        = 4;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };

  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  auto       element        = std::make_unique< ElemType >( 1, quadratureRule, ElemType::SectionType::PlaneStrain );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double >                matProps = { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0 };
  Marmot::Discretizations::MaterialSection   materialSection( "AT2PHASEFIELD",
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

  // This element only implements the Pressure case; anything else (including SurfaceTraction,
  // unlike the sibling DisplacementFiniteStrainULElement) must fall through to the default throw.
  const std::vector< double > load( 2, 0.0 );
  const std::vector< double > QTotal( nDof, 0.0 );
  std::vector< double >       P( nDof, 0.0 );
  std::vector< double >       K( nDof * nDof, 0.0 );

  bool threw = false;
  try {
    element->computeDistributedLoad( Marmot::Discretizations::Elements::Element::SurfaceTraction,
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

/**
 * @brief Build a cube of the given edge length with AT2PhaseField and, optionally, a micro-inertia.
 * @param edgeLength Edge length of the cube.
 * @param microInertia Micro-inertia the MATERIAL is given, in seconds squared; the material
 *        property is left off entirely if zero, which is how a first-order non-local field is
 *        asked for. It must not exceed \f$\eta^2/4\f$, which the material enforces.
 * @param nonlocalViscosity The material's non-local viscosity, which is the damping of the
 *        non-local field once that field carries a micro-inertia.
 * @param density Material density; raising it slows the mechanical waves and so pushes the
 *        mechanical limit out of the way of the non-local one.
 * @return The critical time step the element reports.
 */
double criticalTimeStepOfCube( double edgeLength, double microInertia, double nonlocalViscosity, double density )
{
  constexpr int nDim          = 3;
  constexpr int nNodes        = 8;
  constexpr int nNonlocalVars = 1;
  const int     elId          = 1;
  const auto    intType       = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const double                h             = edgeLength;
  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, h, 0.0, 0.0, h, h, 0.0, 0.0, h, 0.0,
                                                0.0, 0.0, h,   h, 0.0, h,   h, h, h,   0.0, h, h };

  auto element = std::make_unique< ElemType >( elId, intType, ElemType::SectionType::Solid );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  /* AT2PhaseField properties: E, nu, Gc, l, density, nonlocalViscosity and, last and optional, the
   * micro-inertia. The internal length l enters the element as c = l^2, and l >> h is what puts the
   * non-local field in the regime where its limit is set by the Laplacian rather than by the
   * reaction term.
   *
   * l is 10 against element sizes of 0.1 - 0.2 rather than the 1 it once was, because the damping
   * the callers below must now carry is bounded BELOW by the admissibility condition: the smallest
   * damping ratio a legal (m_k, eta) pair can have is zeta = 1/sqrt(1 + C l^2/h^2), reached exactly
   * at m_k = eta^2/4. Only l/h buys that back, and at l/h = 50 it is a fraction of a percent, small
   * enough for the scaling ratios below to stay inside the tolerances they were written with.
   */
  std::vector< double > matProps = { 20000.0, 0.2, 1.0, 10.0, density, nonlocalViscosity };
  if ( microInertia > 0.0 )
    matProps.push_back( microInertia );

  Marmot::Discretizations::MaterialSection   materialSection( "AT2PHASEFIELD",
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

  const std::vector< double > QTotal( element->getNDofPerElement(), 0.0 );

  double criticalTimeStep = 0.0;
  element->computeCriticalTimeStepForExplicitDynamics( criticalTimeStep, QTotal.data() );

  return criticalTimeStep;
}

void testNonlocalMicroInertiaIsZeroUnlessAssigned()
{
  constexpr int nDim          = 3;
  constexpr int nNodes        = 8;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };

  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  auto       element        = std::make_unique< ElemType >( 1, quadratureRule, ElemType::SectionType::Solid );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double >                matProps = { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0 };
  Marmot::Discretizations::MaterialSection   materialSection( "AT2PHASEFIELD",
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

  // Deliberately dirtied: the contract is that the element WRITES the whole vector, so an element
  // whose material provides no micro-inertia has to zero its non-local block rather than leave what
  // happened to be there. The displacement block is not checked against zero here: it legitimately
  // carries the density-based mass computeLumpedInertia() now reports for every field at once.
  constexpr int         sizeDoFU = nNodes * nDim;
  std::vector< double > microInertia( element->getNDofPerElement(), 12345.0 );
  element->computeLumpedInertia( microInertia.data() );

  for ( size_t i = sizeDoFU; i < microInertia.size(); i++ )
    throwExceptionOnFailure( microInertia[i] == 0.0,
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__
                               << ": an element whose material gives no micro-inertia reported one at dof " << i );
}

void testNonlocalMicroInertiaSumsToMicroInertiaTimesVolume()
{
  constexpr int nDim          = 3;
  constexpr int nNodes        = 8;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const double                h             = 2.0;
  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, h, 0.0, 0.0, h, h, 0.0, 0.0, h, 0.0,
                                                0.0, 0.0, h,   h, 0.0, h,   h, h, h,   0.0, h, h };

  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  auto       element        = std::make_unique< ElemType >( 1, quadratureRule, ElemType::SectionType::Solid );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  // eta = 1 admits any micro-inertia up to 1/4, so the value below is far inside the bound.
  const double                               microInertiaValue = 3.0e-7;
  const std::vector< double >                matProps = { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0, microInertiaValue };
  Marmot::Discretizations::MaterialSection   materialSection( "AT2PHASEFIELD",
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

  // The displacement block carries the ordinary density-based mass now, not the micro-inertia --
  // that only ever lands in the non-local block, which is what is summed below.
  constexpr int         sizeDoFU = nNodes * nDim;
  std::vector< double > microInertia( element->getNDofPerElement(), 0.0 );
  element->computeLumpedInertia( microInertia.data() );

  double total = 0.0;
  for ( size_t i = sizeDoFU; i < microInertia.size(); i++ )
    total += microInertia[i];

  // Row-summing a consistent mass matrix conserves its total exactly, whatever the lumping weights
  // do between nodes, so this is an exact statement and not a tolerance-fitted one. It also fails
  // loudly on a mis-ordered node list, which would fold the cube inside out and change its volume.
  throwExceptionOnFailure( checkIfEqual( total, microInertiaValue * h * h * h, 1e-14 ),
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__ << ": the lumped micro-inertia sums to " << total << " instead of "
                             << microInertiaValue * h * h * h );
}

void testRetiredNonlocalMicroInertiaElementPropertyIsRejected()
{
  /* The micro-inertia was an element property and is now a material one. A deck that still assigns
   * it here has to FAIL, not be quietly ignored: ignored, the non-local field would stay first
   * order in time -- with a critical time step falling off as h^2 and nothing checking it -- while
   * the deck's author reads the property in their own input file and believes otherwise. The
   * element must also not advertise it, or a front end validating against getPropertyNames() would
   * accept the deck before the element ever saw the value.
   */
  constexpr int nDim          = 3;
  constexpr int nNodes        = 8;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  auto       element        = std::make_unique< ElemType >( 1, quadratureRule, ElemType::SectionType::Solid );

  Marmot::Discretizations::Elements::Element* base = element.get();

  const double value = 1.0e-12;
  bool         threw = false;
  try {
    base->assignProperty( "nonlocal micro inertia", &value, 1 );
  }
  catch ( const std::invalid_argument& ) {
    threw = true;
  }
  throwExceptionOnFailure( threw,
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__
                             << ": the retired 'nonlocal micro inertia' element property was accepted" );

  const auto names = base->getPropertyNames();
  throwExceptionOnFailure( std::find( names.begin(), names.end(), "nonlocal micro inertia" ) == names.end(),
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__
                             << ": the retired property is still reported by getPropertyNames()" );
}

void testBulkViscosityDamageDegradationIsValidated()
{
  constexpr int nDim          = 3;
  constexpr int nNodes        = 8;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  auto       element        = std::make_unique< ElemType >( 1, quadratureRule, ElemType::SectionType::Solid );

  // reached through the base pointer, the way the EdelweissFE wrapper reaches it
  Marmot::Discretizations::Elements::Element* base = element.get();

  const auto rejects = [&]( const double* values, int nValues ) {
    try {
      base->assignProperty( "bulk viscosity damage degradation", values, nValues );
    }
    catch ( const std::invalid_argument& ) {
      return true;
    }
    return false;
  };

  const std::vector< double > twoValues = { 2.0, 2.0 };
  throwExceptionOnFailure( rejects( twoValues.data(), 2 ),
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__ << ": the single-value arity was not enforced" );

  const double negative = -1.0;
  throwExceptionOnFailure( rejects( &negative, 1 ),
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__
                             << ": a negative exponent was accepted, which would amplify the viscous stress "
                                "as "
                                "the material fails" );

  const double exponent = 2.0;
  throwExceptionOnFailure( !rejects( &exponent, 1 ),
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__ << ": a valid exponent was rejected" );

  // The element must also report the name, or a deck asking for it would be silently ignored by
  // whatever validates against getPropertyNames().
  const auto names = base->getPropertyNames();
  throwExceptionOnFailure( std::find( names.begin(), names.end(), "bulk viscosity damage degradation" ) != names.end(),
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__
                             << ": the degradation is assignable but not reported by getPropertyNames()" );
}

void testNonlocalCriticalTimeStepScalesWithSqrtOfMicroInertia()
{
  /* Both variants are given their OWN recommended viscosity, eta = 2 sqrt(m_k), which is what makes
   * the expected ratio exact rather than approximate: the damping ratio of the highest mode is then
   * zeta = eta / (2 sqrt(m_k A)) = 1 / sqrt(A) whatever m_k is, so the damping factor
   * sqrt(1+zeta^2) - zeta is identical for the two and cancels out of the ratio entirely. It cannot
   * be removed instead by setting eta to zero, which is what this test did while the micro-inertia
   * was an element property: an undamped second-order field rings forever, and the material now
   * rejects the pairing.
   *
   * A high density keeps the mechanical limit far above the non-local one, so what is measured is
   * the non-local branch.
   */
  const double density = 1.0e4;

  const double dtBase      = criticalTimeStepOfCube( 0.2, 1.0e-4, 2.0e-2, density );
  const double dtFourfold  = criticalTimeStepOfCube( 0.2, 4.0e-4, 4.0e-2, density );
  const double dtMechanica = criticalTimeStepOfCube( 0.2, 0.0, 0.0, density );

  throwExceptionOnFailure( dtBase < dtMechanica,
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__
                             << ": the non-local field did not govern, so the ratio below would be "
                                "measuring the mechanical limit instead" );

  // A second-order field's limit goes with the square root of its inertia. A first-order (viscous)
  // one would go with the coefficient itself, so this ratio is what separates the two.
  throwExceptionOnFailure( checkIfEqual( dtFourfold / dtBase, 2.0, 1e-12 ),
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__ << ": expected a ratio of 2, got " << dtFourfold / dtBase );
}

void testNonlocalCriticalTimeStepScalesLinearlyWithElementSize()
{
  const double density = 1.0e4;

  /* h << l on both meshes, so the Laplacian dominates the reaction term and the limit is in its
   * asymptotic regime. Unlike the ratio above, this one does not cancel its damping exactly: with
   * m_k and eta the same on both meshes, zeta = 1/sqrt(1 + C l^2/h^2) is twice as large on the
   * coarse mesh as on the fine one, and the ratio is biased by about zeta/2. That is why the
   * helper's internal length is 50 element sizes and not five -- at l/h = 50 the bias is a few
   * parts in a thousand, well inside the tolerance below, whereas at l/h = 5 it would be 2.5 %
   * and this test would fail on a correct implementation.
   */
  const double dtCoarse = criticalTimeStepOfCube( 0.2, 1.0e-4, 2.0e-2, density );
  const double dtFine   = criticalTimeStepOfCube( 0.1, 1.0e-4, 2.0e-2, density );

  throwExceptionOnFailure( dtFine < criticalTimeStepOfCube( 0.1, 0.0, 0.0, density ),
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__ << ": the non-local field did not govern" );

  // This is the whole point of the micro-inertia: halving the element size halves the stable
  // increment. The parabolic scheme it replaces would have quartered it, so 0.25 is what this test
  // exists to exclude.
  const double ratio = dtFine / dtCoarse;
  throwExceptionOnFailure( std::abs( ratio - 0.5 ) < 0.01,
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__ << ": expected a ratio of 0.5, got " << ratio );
}

namespace {

  /* The VISCOUS part of the internal force alone, isolated by differencing two otherwise
   * identical elements -- one with the bulk viscosity, one without -- at the same non-local field.
   * The constitutive stress is degraded by that field too, so differencing at a fixed field
   * cancels it exactly.
   */
  Eigen::VectorXd viscousForceAtNonlocalField( double nonlocalField, double degradationExponent )
  {
    constexpr int nDim          = 3;
    constexpr int nNodes        = 8;
    constexpr int nNonlocalVars = 1;
    using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

    const auto intType = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
    const auto secType = ElemType::SectionType::Solid;

    const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                  0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };
    const std::vector< double > matProps      = { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0 };

    const std::vector< double > bulkViscosity = { 0.06, 1.2 };

    // A uniform volumetric COMPRESSION, so that both the linear and the quadratic term are active.
    const double    strainPerAxis = -1.0e-4;
    constexpr int   sizeDoFU      = nNodes * nDim;
    Eigen::VectorXd Q             = Eigen::VectorXd::Zero( sizeDoFU + nNodes );
    for ( int a = 0; a < nNodes; a++ )
      for ( int d = 0; d < nDim; d++ )
        Q[a * nDim + d] = strainPerAxis * nodeCoordsVec[a * nDim + d];
    for ( int a = 0; a < nNodes; a++ )
      Q[sizeDoFU + a] = nonlocalField;

    const auto internalForce = [&]( bool withBulkViscosity ) {
      auto element = std::make_unique< ElemType >( 1, intType, secType );
      element->assignNodeCoordinates( nodeCoordsVec.data() );
      Marmot::Discretizations::MaterialSection materialSection( "AT2PHASEFIELD",
                                                                matProps.data(),
                                                                static_cast< int >( matProps.size() ) );
      element->assignProperty( materialSection );

      if ( withBulkViscosity ) {
        element->assignProperty( "bulk viscosity", bulkViscosity.data(), static_cast< int >( bulkViscosity.size() ) );
        element->assignProperty( "bulk viscosity damage degradation", &degradationExponent, 1 );
      }

      const int             nStateVars = element->getNumberOfRequiredStateVars();
      std::vector< double > stateVars( nStateVars, 0.0 );
      element->assignStateVars( stateVars.data(), nStateVars );
      element->initializeYourself();

      Eigen::VectorXd P = Eigen::VectorXd::Zero( Q.size() );
      element->computeKernelsExplicit( Q.data(), Q.data(), P.data(), 0.0, 1.0e-3 );
      return P;
    };

    return internalForce( true ) - internalForce( false );
  }

} // namespace

/* The degradation end to end through the element rather than as a formula. AT2 is degraded by the
 * non-local field alone, so its wave speed at a field of phi is (1 - phi) times the undamaged one
 * and (c/c_0)^n is exactly (1 - phi)^n. Every query used to be made at a zeroed field, making the
 * ratio identically 1.0 -- which the unit tests on degradationFactor() could not see, because they
 * never went through the element.
 */
void testBulkViscosityDegradesWithTheNonlocalField()
{
  const Eigen::VectorXd undamaged = viscousForceAtNonlocalField( 0.0, 2.0 );

  throwExceptionOnFailure( undamaged.norm() > 0.0,
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__ << ": the viscous force vanishes at phi = 0, so this "
                             << "test would pass on any implementation" );

  for ( const double phi : { 0.25, 0.5, 0.75 } ) {
    for ( const double exponent : { 1.0, 2.0 } ) {

      const Eigen::VectorXd damaged  = viscousForceAtNonlocalField( phi, exponent );
      const double          expected = std::pow( 1.0 - phi, exponent );

      throwExceptionOnFailure( checkIfEqual( Eigen::MatrixXd( damaged ),
                                             Eigen::MatrixXd( expected * undamaged ),
                                             1e-12 ),
                               Marmot::Utilities::MakeString()
                                 << __PRETTY_FUNCTION__ << ": at a non-local field of " << phi << " and exponent "
                                 << exponent << " the viscous force is not " << expected
                                 << " times the undamaged one" );
    }
  }
}

/* And with the exponent at its default it must NOT degrade -- the same viscous force at every
 * field value. Asserted because it is the shape the defect had: before the fix both the degraded
 * and the undegraded case behaved like this one.
 */
void testBulkViscosityIsUndegradedByDefault()
{
  const Eigen::VectorXd atZero = viscousForceAtNonlocalField( 0.0, 0.0 );

  for ( const double phi : { 0.25, 0.75 } )
    throwExceptionOnFailure( checkIfEqual( Eigen::MatrixXd( viscousForceAtNonlocalField( phi, 0.0 ) ),
                                           Eigen::MatrixXd( atZero ),
                                           1e-12 ),
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__
                               << ": the viscous force depends on the non-local field although the "
                               << "degradation was not requested" );
}

namespace {

  /* A linear elastic material degraded by its non-local field alone, (1 - K) C_el, that counts how
   * often its wave speed is asked for. Created by the element the ordinary way, from a registered
   * name, so that what is counted is what a real material sees.
   */
  class WaveSpeedQueryCountingMaterial : public Marmot::Materials::MaterialGradientEnhancedHypoElastic< 1 > {
  public:
    /// @brief Calls to getMaximumWaveSpeed() since the last reset, over all instances.
    static inline int nWaveSpeedQueries = 0;

    /**
     * @brief Construct from E, nu, the density and the non-local viscosity.
     * @param materialProperties The four properties, in that order.
     * @param nMaterialProperties Their number.
     * @param materialNumber The material's label.
     */
    WaveSpeedQueryCountingMaterial( const double* materialProperties, int nMaterialProperties, int materialNumber )
      : Marmot::Materials::MaterialGradientEnhancedHypoElastic< 1 >( materialProperties,
                                                                     nMaterialProperties,
                                                                     materialNumber )
    {
      stateLayout.add( "unused", 1 );
      stateLayout.finalize();
    }

    /**
     * @brief The degraded linear elastic stress update.
     * @param[in,out] res The response.
     * @param[out] tan The tangents.
     * @param[in] inc The increment.
     */
    void computeStress( response& res, tangents& tan, const increment& inc ) const override
    {
      tan.dStressddStrain = ( 1.0 - inc.K[0] ) *
                            ContinuumMechanics::Elasticity::Isotropic::stiffnessTensor( this->materialProperties[0],
                                                                                        this->materialProperties[1] );
      res.stress += tan.dStressddStrain * inc.dStrain;
      res.KLocal.setZero();
      res.c.setZero();
    }

    /**
     * @brief The density.
     * @param stateVars Unused.
     * @return The third property.
     */
    double getDensity( const double* stateVars ) const override { return this->materialProperties[2]; }

    /**
     * @brief The non-local viscosity.
     * @param stateVars Unused.
     * @return The fourth property.
     */
    std::vector< double > getNonlocalViscosity( const double* stateVars ) const override
    {
      return { this->materialProperties[3] };
    }

    /**
     * @brief The base class' default, counted.
     * @param currentResponse The current response.
     * @param K The non-local field.
     * @return The wave speed the default returns.
     */
    double getMaximumWaveSpeed(
      const response&                   currentResponse,
      const Eigen::Vector< double, 1 >& K = Eigen::Vector< double, 1 >::Zero() ) const override
    {
      nWaveSpeedQueries++;
      return Marmot::Materials::MaterialGradientEnhancedHypoElastic< 1 >::getMaximumWaveSpeed( currentResponse, K );
    }
  };

  [[maybe_unused]] const bool waveSpeedQueryCountingMaterialRegistered = Marmot::Registry::
    MaterialGradientEnhancedHypoElasticFactory< 1 >::registerMaterial< WaveSpeedQueryCountingMaterial >(
      "WAVESPEEDQUERYCOUNTINGMATERIAL" );

  /// @brief The material's wave-speed queries over two explicit increments, and the element's quadrature points.
  struct WaveSpeedQueries {
    int firstIncrement;
    int secondIncrement;
    int nQuadraturePoints;
  };

  /* The material's wave-speed queries over the first and over the second explicit increment of a
   * GC3D8 element under volumetric compression at a non-zero field.
   */
  WaveSpeedQueries waveSpeedQueriesOverTwoIncrements( bool   withBulkViscosity,
                                                      double degradationExponent,
                                                      double density = 2.0e-9 )
  {
    constexpr int nDim          = 3;
    constexpr int nNodes        = 8;
    constexpr int nNonlocalVars = 1;
    using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

    const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                  0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };
    const std::vector< double > matProps      = { 20000.0, 0.2, density, 1.0e-6 };
    const std::vector< double > bulkViscosity = { 0.06, 1.2 };

    const auto quadratureRule = Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
    auto       element        = std::make_unique< ElemType >( 1, quadratureRule, ElemType::SectionType::Solid );
    element->assignNodeCoordinates( nodeCoordsVec.data() );
    Marmot::Discretizations::MaterialSection materialSection( "WAVESPEEDQUERYCOUNTINGMATERIAL",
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

    constexpr int   sizeDoFU = nNodes * nDim;
    Eigen::VectorXd Q        = Eigen::VectorXd::Zero( sizeDoFU + nNodes );
    for ( int a = 0; a < nNodes; a++ )
      for ( int d = 0; d < nDim; d++ )
        Q[a * nDim + d] = -1.0e-4 * nodeCoordsVec[a * nDim + d];
    for ( int a = 0; a < nNodes; a++ )
      Q[sizeDoFU + a] = 0.3;
    Eigen::VectorXd P = Eigen::VectorXd::Zero( Q.size() );

    WaveSpeedQueryCountingMaterial::nWaveSpeedQueries = 0;
    element->computeKernelsExplicit( Q.data(), Q.data(), P.data(), 0.0, 1.0e-3 );
    const int overTheFirstIncrement = WaveSpeedQueryCountingMaterial::nWaveSpeedQueries;

    WaveSpeedQueryCountingMaterial::nWaveSpeedQueries = 0;
    element->computeKernelsExplicit( Q.data(), Q.data(), P.data(), 1.0e-3, 1.0e-3 );
    const int overTheSecondIncrement = WaveSpeedQueryCountingMaterial::nWaveSpeedQueries;

    return { overTheFirstIncrement, overTheSecondIncrement, element->getNumberOfQuadraturePoints() };
  }

} // namespace

/* What the degradation costs is what the material makes of ONE wave-speed query per quadrature
 * point per increment, and nothing else: the reference is cached on the first increment, and with
 * the exponent at its default -- or with no bulk viscosity at all -- the material is never asked for
 * its current speed, which is what makes such a deck bit-identical to one built before the feature
 * existed. Pinned through the count because a second query per increment, or a reference that is
 * no longer cached, would change no result and would go unnoticed by every other test here while
 * doubling the material cost of an explicit run.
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
  {
    const auto [first, second, nQuadraturePoints] = waveSpeedQueriesOverTwoIncrements( true, 2.0 );
    throwExceptionOnFailure( first == 2 * nQuadraturePoints && second == nQuadraturePoints,
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__ << ": degraded, the material was asked " << first << " and "
                               << second << " times; expected the reference plus one current "
                               << "query per quadrature point, then one current query per quadrature point" );
  }
}

/* A material that reports a reference wave speed of zero -- no density here -- must be asked for it
 * ONCE, like any other: a reference of zero is a value, not "not yet computed". Re-asking every
 * increment would put a full constitutive evaluation per quadrature point per increment back, for
 * exactly the materials whose answer never changes.
 */
void testBulkViscosityReferenceWaveSpeedOfZeroIsCachedToo()
{
  const auto [first, second, nQuadraturePoints] = waveSpeedQueriesOverTwoIncrements( true, 2.0, 0.0 );

  throwExceptionOnFailure( first == 2 * nQuadraturePoints && second == nQuadraturePoints,
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__ << ": with a reference wave speed of zero the material "
                             << "was asked " << first << " and " << second
                             << " times; expected the reference once per quadrature point, then only the "
                             << "current speed" );
}

namespace {

  /* The two ways of overriding getMaximumWaveSpeed() with a closed form for the material of the
   * counting test, (1 - K) C_el: the right one, and one that ignores the field.
   */
  class ClosedFormWaveSpeedMaterial : public WaveSpeedQueryCountingMaterial {
  public:
    using WaveSpeedQueryCountingMaterial::WaveSpeedQueryCountingMaterial;

    /**
     * @brief The closed form: the largest diagonal entry of the degraded stiffness over the density.
     * @param currentResponse Unused.
     * @param K The non-local field.
     * @return The wave speed the default returns, to the bit.
     */
    double getMaximumWaveSpeed(
      const response&                   currentResponse,
      const Eigen::Vector< double, 1 >& K = Eigen::Vector< double, 1 >::Zero() ) const override
    {
      const double
        maxStiffnessDiagonal = ( 1.0 - K[0] ) *
                               ContinuumMechanics::Elasticity::Isotropic::stiffnessTensor( this->materialProperties[0],
                                                                                           this->materialProperties[1] )
                                 .diagonal()
                                 .maxCoeff();
      return std::sqrt( std::max( 0.0, maxStiffnessDiagonal ) / this->materialProperties[2] );
    }
  };

  class FieldBlindWaveSpeedMaterial : public ClosedFormWaveSpeedMaterial {
  public:
    using ClosedFormWaveSpeedMaterial::ClosedFormWaveSpeedMaterial;

    /**
     * @brief The closed form at a zero field, whatever the field: what the degradation silently turns inert with.
     * @param currentResponse The current response.
     * @param K Ignored.
     * @return The undamaged wave speed.
     */
    double getMaximumWaveSpeed(
      const response&                   currentResponse,
      const Eigen::Vector< double, 1 >& K = Eigen::Vector< double, 1 >::Zero() ) const override
    {
      return ClosedFormWaveSpeedMaterial::getMaximumWaveSpeed( currentResponse, Eigen::Vector< double, 1 >::Zero() );
    }
  };

} // namespace

/* The contract an override of getMaximumWaveSpeed() has to keep is checked against the default, over
 * a range of fields. An override that ignores the field must be caught: it would make the degradation
 * factor identically 1 and the property inert, which is what the element's comments say happened once.
 */
void testWaveSpeedOverrideCheckAcceptsTheClosedFormAndRejectsAnOverrideThatIgnoresTheField()
{
  using Response = Marmot::Materials::MaterialGradientEnhancedHypoElastic< 1 >::response;

  const std::vector< double >       matProps = { 20000.0, 0.2, 2.0e-9, 1.0e-6 };
  const ClosedFormWaveSpeedMaterial closedForm( matProps.data(), static_cast< int >( matProps.size() ), 1 );
  const FieldBlindWaveSpeedMaterial fieldBlind( matProps.data(), static_cast< int >( matProps.size() ), 2 );

  std::vector< double > stateVars( closedForm.getNumberOfRequiredStateVars(), 0.0 );
  Response              response;
  response.stress               = Marmot::Math::Vector6d::Zero();
  response.elasticEnergyDensity = 0.0;
  response.dissipation          = 0.0;
  response.KLocal.setZero();
  response.c.setZero();
  response.stateVars = stateVars.data();

  const std::vector< Eigen::Vector< double, 1 > > fields = { Eigen::Vector< double, 1 >::Zero(),
                                                             Eigen::Vector< double, 1 >::Constant( 0.3 ),
                                                             Eigen::Vector< double, 1 >::Constant( 0.9 ) };

  checkMaximumWaveSpeedOverrideMatchesDefault< 1 >( closedForm, response, fields );

  bool rejected = false;
  try {
    checkMaximumWaveSpeedOverrideMatchesDefault< 1 >( fieldBlind, response, fields );
  }
  catch ( const std::runtime_error& ) {
    rejected = true;
  }
  throwExceptionOnFailure( rejected,
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__ << ": an override that ignores the non-local field "
                             << "passed the contract check" );
}

/* A rejected property assignment must leave the element as it was -- checked through the assembled
 * inertia, since a half-applied assignment is only visible in what the element then produces.
 */
void testRejectedPropertyAssignmentLeavesTheElementUnchanged()
{
  constexpr int nDim          = 3;
  constexpr int nNodes        = 8;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };
  const std::vector< double > matProps      = { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0 };

  // Fully built, because the assembled inertia is read back at the end: computeLumpedInertia()
  // asks every quadrature point's material for its density, and a quadrature point without one
  // has no material to ask.
  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  auto       element        = std::make_unique< ElemType >( 1, quadratureRule, ElemType::SectionType::Solid );
  element->assignNodeCoordinates( nodeCoordsVec.data() );
  Marmot::Discretizations::MaterialSection materialSection( "AT2PHASEFIELD",
                                                            matProps.data(),
                                                            static_cast< int >( matProps.size() ) );
  element->assignProperty( materialSection );

  const int             nStateVars = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVars, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVars );
  element->initializeYourself();

  const std::vector< double > valid = { 0.06, 1.2 };
  element->assignProperty( "bulk viscosity", valid.data(), static_cast< int >( valid.size() ) );

  const double                               nan      = std::numeric_limits< double >::quiet_NaN();
  const std::vector< std::vector< double > > rejected = { { -1.0, 1.2 }, { 0.06, -1.0 }, { nan, 1.2 }, { 0.06, nan } };

  for ( const auto& values : rejected ) {
    bool threw = false;
    try {
      element->assignProperty( "bulk viscosity", values.data(), static_cast< int >( values.size() ) );
    }
    catch ( const std::invalid_argument& ) {
      threw = true;
    }
    throwExceptionOnFailure( threw,
                             Marmot::Utilities::MakeString()
                               << __PRETTY_FUNCTION__
                               << ": a negative or non-finite bulk viscosity coefficient was accepted" );
  }

  // A rejected coefficient must not reach the assembled quantities either.
  Eigen::VectorXd lumpedInertia = Eigen::VectorXd::Zero( element->getNDofPerElement() );
  element->computeLumpedInertia( lumpedInertia.data() );
  throwExceptionOnFailure( lumpedInertia.allFinite(),
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__ << ": a rejected coefficient reached the assembled inertia" );
}

void testTinyMicroInertiaIsNotTreatedAsAbsent()
{
  /* A micro-inertia is a time SQUARED, so ordinary values are very small: eta^2/4 is 2.5e-13 for a
   * viscosity of 1e-6 s. Eigen's isZero() tests against a precision threshold of 1e-12 by default,
   * which would call such a value absent -- the property assigned, the field integrated with no
   * second-order term, and its stability limit unchecked, all silently. Hence an exact comparison,
   * and hence this test, whose value sits two orders BELOW that threshold.
   */
  const double tinyMicroInertia = 1.0e-14;
  const double tinyViscosity    = 2.0e-7; // 2 sqrt(m_k): the smallest viscosity that admits it
  const double density          = 1.0e4;

  const double dtWithTiny   = criticalTimeStepOfCube( 0.2, tinyMicroInertia, tinyViscosity, density );
  const double dtMechanical = criticalTimeStepOfCube( 0.2, 0.0, 0.0, density );

  throwExceptionOnFailure( dtWithTiny < dtMechanical,
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__ << ": a micro-inertia of " << tinyMicroInertia
                             << " was ignored -- the critical time step stayed at the mechanical " << dtMechanical );

  // And it reaches the assembled vector, not just the time step.
  constexpr int nDim          = 3;
  constexpr int nNodes        = 8;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };

  const auto quadratureRule = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  auto       element        = std::make_unique< ElemType >( 1, quadratureRule, ElemType::SectionType::Solid );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  // eta = 1 here rather than the 2e-7 above, so the tiny value is admissible by a wide margin: what
  // is under test is that it is not ROUNDED AWAY, not where the admissibility bound lies.
  const std::vector< double >                matProps = { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0, tinyMicroInertia };
  Marmot::Discretizations::MaterialSection   materialSection( "AT2PHASEFIELD",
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

  std::vector< double > microInertia( element->getNDofPerElement(), 0.0 );
  element->computeLumpedInertia( microInertia.data() );

  double total = 0.0;
  for ( size_t i = nNodes * nDim; i < microInertia.size(); i++ )
    total += microInertia[i];

  throwExceptionOnFailure( checkIfEqual( total, tinyMicroInertia, 1e-24 ),
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__ << ": the lumped micro-inertia sums to " << total << " instead of "
                             << tinyMicroInertia );
}

void testNonlocalViscosityLowersTheCriticalTimeStep()
{
  const double density = 1.0e4;

  /* The baseline is the LEAST damped admissible pairing, eta = 2 sqrt(m_k), rather than the
   * undamped one this test used to compare against: m_k > 0 with eta = 0 is exactly what the
   * material now rejects, since an undamped second-order field rings forever. Raising eta tenfold
   * at a fixed m_k raises the damping ratio tenfold, which is all this test needs.
   */
  const double dtLeastDamped = criticalTimeStepOfCube( 0.2, 1.0e-4, 2.0e-2, density );
  const double dtDamped      = criticalTimeStepOfCube( 0.2, 1.0e-4, 2.0e-1, density );

  // Damping never buys time step under central differences, it costs it. Getting the sign of that
  // wrong would leave a damped run integrating above its limit while the estimate reported safety.
  throwExceptionOnFailure( dtDamped < dtLeastDamped,
                           Marmot::Utilities::MakeString()
                             << __PRETTY_FUNCTION__ << ": damping did not lower the critical time step (" << dtDamped
                             << " against " << dtLeastDamped << ")" );
}

// ---------------------------------------------------------------------------------------------
// Consistency of the kernels: the tangent against numerical differentiation of the residual, and the
// explicit residual against the implicit one, for
//  - mixed-order elements: the non-local field is interpolated with fewer nodes than the displacement
//    (Quad8/Quad4, Hexa20/Hexa8). The quadrature points then hold their own non-local shape
//    functions, a code path the equal-order elements never take. The registered G6GCPS8M and G6GC3D20M
//    are instances of it, and
//  - a material whose gradient coefficient c depends on the non-local field, which makes the tangent
//    term with dc/dK non-zero. The AT2 phase field has a constant c, so no other test here sees it.
// ---------------------------------------------------------------------------------------------

// Unit element with mildly perturbed corners and midside nodes (non-affine, so that the Jacobian
// varies over the element). The midside nodes sit halfway between the corners they connect, in the
// order the Marmot geometry elements expect: the edges are listed per element.
std::vector< double > distortedElementCoordinates( int                                         nDim,
                                                   const std::vector< double >&                corners,
                                                   const std::vector< std::pair< int, int > >& edges )
{
  std::vector< double > coordinates = corners;
  for ( const auto& edge : edges )
    for ( int d = 0; d < nDim; d++ )
      coordinates.push_back( 0.5 * ( corners[edge.first * nDim + d] + corners[edge.second * nDim + d] ) );

  for ( size_t k = 0; k < coordinates.size(); k++ )
    coordinates[k] += 0.04 * std::sin( 2.3 * static_cast< double >( k ) + 0.7 );
  return coordinates;
}

namespace {

  /* A linear elastic material with a gradient coefficient c = c0 (1 + 10 K) that depends on the
   * non-local field, and nothing else non-trivial: the residual's gradient term then depends on K
   * through c as well as through the gradient, and the tangent needs dc/dK = 10 c0.
   */
  class VariableGradientCoefficientMaterial : public Marmot::Materials::MaterialGradientEnhancedHypoElastic< 1 > {
  public:
    /**
     * @brief Construct from E, nu, the density, the non-local viscosity and c0.
     * @param materialProperties The five properties, in that order.
     * @param nMaterialProperties Their number.
     * @param materialNumber The material's label.
     */
    VariableGradientCoefficientMaterial( const double* materialProperties, int nMaterialProperties, int materialNumber )
      : Marmot::Materials::MaterialGradientEnhancedHypoElastic< 1 >( materialProperties,
                                                                     nMaterialProperties,
                                                                     materialNumber )
    {
      stateLayout.add( "unused", 1 );
      stateLayout.finalize();
    }

    /**
     * @brief The linear elastic stress update with the field dependent gradient coefficient.
     * @param[in,out] res The response.
     * @param[out] tan The tangents.
     * @param[in] inc The increment.
     */
    void computeStress( response& res, tangents& tan, const increment& inc ) const override
    {
      tan.dStressddStrain = ContinuumMechanics::Elasticity::Isotropic::stiffnessTensor( this->materialProperties[0],
                                                                                        this->materialProperties[1] );
      res.stress += tan.dStressddStrain * inc.dStrain;
      res.KLocal.setZero();
      res.c( 0 )        = this->materialProperties[4] * ( 1.0 + 10.0 * inc.K[0] );
      tan.dcddK( 0, 0 ) = 10.0 * this->materialProperties[4];
    }

    /**
     * @brief The density.
     * @param stateVars Unused.
     * @return The third property.
     */
    double getDensity( const double* stateVars ) const override { return this->materialProperties[2]; }

    /**
     * @brief The non-local viscosity.
     * @param stateVars Unused.
     * @return The fourth property.
     */
    std::vector< double > getNonlocalViscosity( const double* stateVars ) const override
    {
      return { this->materialProperties[3] };
    }
  };

  [[maybe_unused]] const bool variableGradientCoefficientMaterialRegistered = Marmot::Registry::
    MaterialGradientEnhancedHypoElasticFactory< 1 >::registerMaterial< VariableGradientCoefficientMaterial >(
      "VARIABLEGRADIENTCOEFFICIENTMATERIAL" );

} // namespace

template < int nDim, int nNodes, int nNonLocalNodes >
void checkKernelsAreConsistent(
  const std::vector< double >& nodeCoordsVec,
  typename GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, 1, nNonLocalNodes >::SectionType secType,
  const std::string&           materialName,
  const std::vector< double >& matProps,
  const std::string&           label )
{
  using ElemType = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, 1, nNonLocalNodes >;

  const auto intType = Discretizations::Elements::Quadrature::gaussExactToDegree(
    2 * Discretizations::Elements::getInterpolationOrder(
          Discretizations::Elements::getElementShapeByMetric( nDim, nNodes ) ) );

  // The two evaluations need independent elements: they update the stress and strain they store.
  struct Fixture {
    std::unique_ptr< ElemType > element;
    std::vector< double >       stateVars;
  };
  const auto makeElement = [&]() {
    Fixture fixture;
    fixture.element = std::make_unique< ElemType >( 1, intType, secType );
    fixture.element->assignNodeCoordinates( nodeCoordsVec.data() );

    Marmot::Discretizations::MaterialSection   materialSection( materialName,
                                                              matProps.data(),
                                                              static_cast< int >( matProps.size() ) );
    const std::vector< double >                elPropsVec = { 1.0 }; // thickness, ignored in 3D
    Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );
    fixture.element->assignProperty( elProps );
    fixture.element->assignProperty( materialSection );

    fixture.stateVars.assign( fixture.element->getNumberOfRequiredStateVars(), 0.0 );
    fixture.element->assignStateVars( fixture.stateVars.data(), static_cast< int >( fixture.stateVars.size() ) );
    fixture.element->initializeYourself();
    return fixture;
  };

  Fixture implicitFixture = makeElement();
  Fixture explicitFixture = makeElement();

  const int nDof = implicitFixture.element->getNDofPerElement();
  throwExceptionOnFailure( nDof == nNodes * nDim + nNonLocalNodes,
                           label + ": the mixed-order element does not have nNonLocalNodes non-local DOFs." );

  Eigen::VectorXd Q( nDof );
  for ( int i = 0; i < nDof; i++ )
    Q[i] = 0.01 * std::sin( 1.1 * ( i + 1 ) );

  // The non-local field must be interpolated: a residual that ignored it would not see its DOFs.
  Eigen::VectorXd PImplicit = Eigen::VectorXd::Zero( nDof );
  Eigen::MatrixXd K         = Eigen::MatrixXd::Zero( nDof, nDof );
  implicitFixture.element->computeKernels( Q.data(), Q.data(), PImplicit.data(), K.data(), 0.0, 1.0 );
  throwExceptionOnFailure( PImplicit.tail( nNonLocalNodes ).norm() > 0.0,
                           label + ": the non-local part of the residual is zero." );

  Eigen::VectorXd PExplicit = Eigen::VectorXd::Zero( nDof );
  explicitFixture.element->computeKernelsExplicit( Q.data(), Q.data(), PExplicit.data(), 0.0, 1.0 );
  throwExceptionOnFailure( checkIfEqual( Eigen::MatrixXd( PImplicit ), Eigen::MatrixXd( PExplicit ), 1e-10 ),
                           label + ": computeKernelsExplicit() residual does not match computeKernels()." );

  Fixture tangentFixture = makeElement();

  NumDiff::vector_to_vector_function_type residual = [&]( const Eigen::VectorXd& q ) -> Eigen::VectorXd {
    std::fill( tangentFixture.stateVars.begin(), tangentFixture.stateVars.end(), 0.0 );
    Eigen::VectorXd Ptmp = Eigen::VectorXd::Zero( nDof );
    Eigen::MatrixXd Ktmp = Eigen::MatrixXd::Zero( nDof, nDof );
    tangentFixture.element->computeKernels( q.data(), q.data(), Ptmp.data(), Ktmp.data(), 0.0, 1.0 );
    return Ptmp;
  };
  const Eigen::MatrixXd numK = NumDiff::centralDifference( residual, Q );

  throwExceptionOnFailure( checkIfEqual( K, numK, 1e-5 ),
                           label + ": computeKernels() stiffness matrix does not match the numerical tangent." );
}

namespace {
  // E, nu, Gc, l, density, non-local viscosity
  const std::vector< double > at2Properties = { 20000.0, 0.2, 1.0, 1.0, 1.0, 1.0 };
  // E, nu, density, non-local viscosity, c0
  const std::vector< double > variableCoefficientProperties = { 20000.0, 0.2, 1.0, 1.0, 50.0 };
} // namespace

void testMixedOrderQuad8Quad4PlaneStrain()
{
  using ElemType                      = GeneralGradientEnhancedDisplacementFiniteElement< 2, 8, 1, 4 >;
  const std::vector< double > corners = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };
  checkKernelsAreConsistent< 2, 8, 4 >( distortedElementCoordinates( 2,
                                                                     corners,
                                                                     { { 0, 1 }, { 1, 2 }, { 2, 3 }, { 3, 0 } } ),
                                        ElemType::SectionType::PlaneStrain,
                                        "AT2PHASEFIELD",
                                        at2Properties,
                                        "Quad8/Quad4 PlaneStrain" );
}

void testMixedOrderHexa20Hexa8Solid()
{
  using ElemType                      = GeneralGradientEnhancedDisplacementFiniteElement< 3, 20, 1, 8 >;
  const std::vector< double > corners = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                          0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };
  checkKernelsAreConsistent< 3, 20, 8 >( distortedElementCoordinates( 3,
                                                                      corners,
                                                                      { { 0, 1 },
                                                                        { 1, 2 },
                                                                        { 2, 3 },
                                                                        { 3, 0 },
                                                                        { 4, 5 },
                                                                        { 5, 6 },
                                                                        { 6, 7 },
                                                                        { 7, 4 },
                                                                        { 0, 4 },
                                                                        { 1, 5 },
                                                                        { 2, 6 },
                                                                        { 3, 7 } } ),
                                         ElemType::SectionType::Solid,
                                         "AT2PHASEFIELD",
                                         at2Properties,
                                         "Hexa20/Hexa8 Solid" );
}

void testFieldDependentGradientCoefficientHexa8()
{
  using ElemType                      = GeneralGradientEnhancedDisplacementFiniteElement< 3, 8, 1, 8 >;
  const std::vector< double > corners = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                          0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };
  checkKernelsAreConsistent< 3, 8, 8 >( distortedElementCoordinates( 3, corners, {} ),
                                        ElemType::SectionType::Solid,
                                        "VARIABLEGRADIENTCOEFFICIENTMATERIAL",
                                        variableCoefficientProperties,
                                        "Hexa8 variable gradient coefficient" );
}

void testFieldDependentGradientCoefficientHexa20Hexa8()
{
  using ElemType                      = GeneralGradientEnhancedDisplacementFiniteElement< 3, 20, 1, 8 >;
  const std::vector< double > corners = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                          0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };
  checkKernelsAreConsistent< 3, 20, 8 >( distortedElementCoordinates( 3,
                                                                      corners,
                                                                      { { 0, 1 },
                                                                        { 1, 2 },
                                                                        { 2, 3 },
                                                                        { 3, 0 },
                                                                        { 4, 5 },
                                                                        { 5, 6 },
                                                                        { 6, 7 },
                                                                        { 7, 4 },
                                                                        { 0, 4 },
                                                                        { 1, 5 },
                                                                        { 2, 6 },
                                                                        { 3, 7 } } ),
                                         ElemType::SectionType::Solid,
                                         "VARIABLEGRADIENTCOEFFICIENTMATERIAL",
                                         variableCoefficientProperties,
                                         "Hexa20/Hexa8 variable gradient coefficient" );
}

void testFieldDependentGradientCoefficientQuad4PlaneStrain()
{
  using ElemType                      = GeneralGradientEnhancedDisplacementFiniteElement< 2, 4, 1, 4 >;
  const std::vector< double > corners = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };
  checkKernelsAreConsistent< 2, 4, 4 >( distortedElementCoordinates( 2, corners, {} ),
                                        ElemType::SectionType::PlaneStrain,
                                        "VARIABLEGRADIENTCOEFFICIENTMATERIAL",
                                        variableCoefficientProperties,
                                        "Quad4 variable gradient coefficient" );
}

/* Plane stress with a material whose out-of-plane stress depends on the non-local field and whose local driving
 * variable depends on the out-of-plane strain (Rankine gradient softening plasticity, plastic and not at the zero
 * floor of the yield stress): the coupling blocks kUK, kKU and kKK need the condensation of the out-of-plane strain.
 */
void testPlaneStressCouplingTangentsMatchNumericalDifferentiation()
{
  using ElemType                 = GeneralGradientEnhancedDisplacementFiniteElement< 2, 4, 1, 4 >;
  using GradientEnhancedMaterial = Marmot::Materials::MaterialGradientEnhancedHypoElastic< 1 >;

  // E, nu, fy0, HLin, deltaYieldStress, delta, nonlocal length, m, density, nonlocal viscosity
  const std::vector< double >                    props = { 30000., 0.2, 3., -2000., 0., 0., 2., 2., 7.85e-9, 1e-3 };
  const Marmot::Discretizations::MaterialSection section( "RANKINEGRADIENTSOFTENINGPLASTICITY",
                                                          props.data(),
                                                          static_cast< int >( props.size() ) );

  // the terms the condensation acts on do not vanish in a plastic plane stress state
  const std::unique_ptr< GradientEnhancedMaterial > material(
    Marmot::Registry::MaterialGradientEnhancedHypoElasticFactory< 1 >::createMaterial( section.materialName,
                                                                                       section.materialProperties,
                                                                                       section.nMaterialProperties,
                                                                                       1 ) );
  std::vector< double >                     materialStateVars( material->getNumberOfRequiredStateVars(), 0.0 );
  GradientEnhancedMaterial::response        res{ Marmot::Math::Vector6d::Zero(),
                                          Eigen::Vector< double, 1 >::Zero(),
                                          Eigen::Vector< double, 1 >::Zero(),
                                          materialStateVars.data(),
                                          0.,
                                          0. };
  GradientEnhancedMaterial::tangents        tan;
  const GradientEnhancedMaterial::increment inc{ ( Marmot::Math::Vector6d() << 3e-4, 1e-4, 0., 1e-4, 0., 0. )
                                                   .finished(),
                                                 Eigen::Vector< double, 1 >::Constant( 1e-4 ),
                                                 Eigen::Vector< double, 1 >::Constant( 1e-4 ),
                                                 0.,
                                                 1. };
  material->computePlaneStress( res, tan, inc );
  throwExceptionOnFailure( std::abs( tan.dStressddK( 2, 0 ) ) > 1e-2 * tan.dStressddK.cwiseAbs().maxCoeff() &&
                             std::abs( tan.dKLocalddStrain( 0, 2 ) ) > 1e-2 * tan.dKLocalddStrain.cwiseAbs().maxCoeff(),
                           "the plane stress coupling terms vanish, so the test would not see the condensation" );

  ElemType element( 1, Discretizations::Elements::Quadrature::gaussExactToDegree( 2 ), ElemType::PlaneStress );
  const std::vector< double >                coordinates = distortedElementCoordinates( 2,
                                                                                        { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 },
                                                                                        {} );
  const std::vector< double >                elPropsVec  = { 1.0 };
  Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );
  element.assignNodeCoordinates( coordinates.data() );
  element.assignProperty( elProps );
  element.assignProperty( section );
  std::vector< double > stateVars( element.getNumberOfRequiredStateVars(), 0.0 );
  element.assignStateVars( stateVars.data(), static_cast< int >( stateVars.size() ) );
  element.initializeYourself();

  // a single increment from the virgin state, plastic but short of the zero floor of the yield stress
  const int       nDof = element.getNDofPerElement();
  Eigen::VectorXd Q( nDof );
  for ( int i = 0; i < nDof; i++ )
    Q[i] = 3e-4 * std::sin( 1.1 * ( i + 1 ) );

  Eigen::VectorXd P = Eigen::VectorXd::Zero( nDof );
  Eigen::MatrixXd K = Eigen::MatrixXd::Zero( nDof, nDof );
  element.computeKernels( Q.data(), Q.data(), P.data(), K.data(), 0.0, 1.0 );
  throwExceptionOnFailure( element.getStateView( "acYield", 0 ).stateLocation[0] == 1.,
                           "no plastic flow in the plane stress coupling test" );

  // central differences of the residual, each evaluation from the virgin state
  Eigen::MatrixXd KNumerical( nDof, nDof );
  const double    h = 1e-9;
  for ( int j = 0; j < nDof; j++ ) {
    Eigen::VectorXd PPlusMinus[2];
    for ( int side = 0; side < 2; side++ ) {
      Eigen::VectorXd q = Q;
      q[j] += side == 0 ? h : -h;
      std::fill( stateVars.begin(), stateVars.end(), 0.0 );
      PPlusMinus[side]     = Eigen::VectorXd::Zero( nDof );
      Eigen::MatrixXd Ktmp = Eigen::MatrixXd::Zero( nDof, nDof );
      element.computeKernels( q.data(), q.data(), PPlusMinus[side].data(), Ktmp.data(), 0.0, 1.0 );
    }
    KNumerical.col( j ) = ( PPlusMinus[0] - PPlusMinus[1] ) / ( 2. * h );
  }

  const double relError = ( K - KNumerical ).cwiseAbs().maxCoeff() / K.cwiseAbs().maxCoeff();
  throwExceptionOnFailure( relError < 1e-6,
                           Marmot::Utilities::MakeString()
                             << "plane stress stiffness does not match central differences, relative error "
                             << relError );
}

void testCenterAndCharacteristicLengthOfLinearSimplices()
{
  // the center is the centroid, not node 0 at the origin of the unit simplex, and the characteristic element length is
  // 1 / sqrt( sum_i h_i^-2 ) with the altitudes h_i: 2 / sqrt( 3.25 ), 2 / sqrt( 1.25 ) and 1 for this triangle of area
  // 1
  using Tri3 = GeneralGradientEnhancedDisplacementFiniteElement< 2, 3, 1 >;
  Tri3 tri( 1, Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 ), Tri3::PlaneStrain );
  const std::vector< double > triCoordinates = { 0, 0, 2, 0, 0.5, 1 };
  tri.assignNodeCoordinates( triCoordinates.data() );
  const auto triCenter = tri.getCoordinatesAtCenter();
  throwExceptionOnFailure( std::abs( triCenter[0] - 2.5 / 3 ) < 1e-14 && std::abs( triCenter[1] - 1. / 3 ) < 1e-14,
                           "The center of a triangle must be its centroid." );
  throwExceptionOnFailure( checkIfEqual( tri.localGeometryElement.smallestElementExtentAt( Tri3::XiSized::Zero() ),
                                         1.0 / std::sqrt( 2.125 ),
                                         1e-14 ),
                           "The characteristic element length of a triangle must be 1 / sqrt( sum h^-2 )." );

  using Tetra4 = GeneralGradientEnhancedDisplacementFiniteElement< 3, 4, 1 >;
  Tetra4 tet( 1, Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 1 ), Tetra4::Solid );
  const std::vector< double > tetCoordinates = { 0, 0, 0, 2, 0, 0, 0.5, 1, 0, 0, 0.5, 3 };
  tet.assignNodeCoordinates( tetCoordinates.data() );
  const auto tetCenter = tet.getCoordinatesAtCenter();
  throwExceptionOnFailure( std::abs( tetCenter[0] - 2.5 / 4 ) < 1e-14 && std::abs( tetCenter[1] - 1.5 / 4 ) < 1e-14 &&
                             std::abs( tetCenter[2] - 3. / 4 ) < 1e-14,
                           "The center of a tetrahedron must be its centroid." );
}

namespace {

  /* A damaging elastic material with the energy tangent capability: psi = (1 - omega(K)) psi0(eps) with
   * omega = 1 - exp(-alpha K^2), the local driving variable tr(eps), and the dissipation increment
   * psi0 (omega(K) - omega(K - dK)). Smooth in the strain and the non-local field, so central differences of the
   * energies check the energy tangents everywhere. In general, the damage acts on a stiffness D of its own:
   * psi = psi0(eps) - omega(K) psiD(eps), psiD = eps . D eps / 2, the dissipation increment psiD (omega(K) -
   * omega(K - dK)) and the driving variable w . eps. Here, C is isotropic, D = C and w the trace;
   * CoupledEnergyTangentDamageMaterial replaces these members.
   */
  class EnergyTangentDamageMaterial : public Marmot::Materials::MaterialGradientEnhancedHypoElastic< 1 >,
                                      public Marmot::Materials::GradientEnhancedHypoElasticEnergyTangentProvider< 1 > {
  public:
    using Base = Marmot::Materials::MaterialGradientEnhancedHypoElastic< 1 >;

    /**
     * @brief Construct from E, nu, the density, the non-local viscosity, c and alpha.
     * @param materialProperties The six properties, in that order.
     * @param nMaterialProperties Their number.
     * @param materialNumber The material's label.
     */
    EnergyTangentDamageMaterial( const double* materialProperties, int nMaterialProperties, int materialNumber )
      : Base( materialProperties, nMaterialProperties, materialNumber ),
        C( ContinuumMechanics::Elasticity::Isotropic::stiffnessTensor( materialProperties[0], materialProperties[1] ) ),
        D( C ),
        drivingWeights( ( Marmot::Math::Vector6d() << 1., 1., 1., 0., 0., 0. ).finished() )
    {
      stateLayout.add( "strain", 6 );
      stateLayout.finalize();
    }

    /**
     * @brief The stress update.
     * @param[in,out] res The response.
     * @param[out] tan The tangents.
     * @param[in] inc The increment.
     */
    void computeStress( Base::response& res, Base::tangents& tan, const Base::increment& inc ) const override
    {
      update( res, tan, inc, nullptr );
    }

    /**
     * @brief The stress update with the energy tangents.
     * @param[in,out] res The response.
     * @param[out] tan The tangents.
     * @param[in] inc The increment.
     * @param[out] energyTan The energy tangents.
     */
    void computeStressWithEnergyTangents( Base::response&        res,
                                          Base::tangents&        tan,
                                          const Base::increment& inc,
                                          energyTangents&        energyTan ) const override
    {
      update( res, tan, inc, &energyTan );
    }

    /**
     * @brief The density.
     * @param stateVars Unused.
     * @return The third property.
     */
    double getDensity( const double* stateVars ) const override { return this->materialProperties[2]; }

    /**
     * @brief The non-local viscosity.
     * @param stateVars Unused.
     * @return The fourth property.
     */
    std::vector< double > getNonlocalViscosity( const double* stateVars ) const override
    {
      return { this->materialProperties[3] };
    }

  protected:
    /// @brief The elastic stiffness.
    Marmot::Math::Matrix6d C;
    /// @brief The stiffness the damage acts on.
    Marmot::Math::Matrix6d D;
    /// @brief The weights w of the local driving variable w . eps.
    Marmot::Math::Vector6d drivingWeights;

  private:
    void update( Base::response& res, Base::tangents& tan, const Base::increment& inc, energyTangents* energyTan ) const
    {
      using Marmot::Math::Vector6d;
      const double alpha  = this->materialProperties[5];
      auto         strain = stateLayout.getAs< Eigen::Map< Vector6d > >( res.stateVars, "strain" );
      strain += inc.dStrain;

      const double   K        = inc.K( 0 );
      const double   KOld     = K - inc.dK( 0 );
      const double   omega    = 1. - std::exp( -alpha * K * K );
      const double   omegaOld = 1. - std::exp( -alpha * KOld * KOld );
      const double   dOmegadK = 2. * alpha * K * std::exp( -alpha * K * K );
      const Vector6d Ceps     = C * strain;
      const Vector6d Deps     = D * strain;
      const double   psi0     = 0.5 * strain.dot( Ceps );
      const double   psiD     = 0.5 * strain.dot( Deps );

      res.stress               = Ceps - omega * Deps;
      res.KLocal( 0 )          = drivingWeights.dot( strain );
      res.c( 0 )               = this->materialProperties[4];
      res.elasticEnergyDensity = psi0 - omega * psiD;
      res.dissipation += psiD * ( omega - omegaOld );

      tan.dStressddStrain    = C - omega * D;
      tan.dStressddK         = -dOmegadK * Deps;
      tan.dKLocalddStrain    = drivingWeights.transpose();
      tan.dKLocalddK( 0, 0 ) = 0.;
      tan.dcddK( 0, 0 )      = 0.;

      if ( energyTan ) {
        energyTan->dElasticEnergyDensity_dStrain = Ceps - omega * Deps;
        energyTan->dElasticEnergyDensity_dK( 0 ) = -dOmegadK * psiD;
        energyTan->dDissipation_dStrain          = ( omega - omegaOld ) * Deps;
        energyTan->dDissipation_dK( 0 )          = dOmegadK * psiD;
      }
    }
  };

  [[maybe_unused]] const bool energyTangentDamageMaterialRegistered = Marmot::Registry::
    MaterialGradientEnhancedHypoElasticFactory< 1 >::registerMaterial< EnergyTangentDamageMaterial >(
      "ENERGYTANGENTDAMAGEMATERIAL" );

  /* EnergyTangentDamageMaterial with normal - shear coupling: an orthotropic stiffness C with its axes rotated out
   * of the 1-2 plane, damage on an isotropic D (if D = C, d sigma_f / dK is proportional to sigma_f, which vanishes in
   * plane stress), and a driving variable that depends on all six strains. In plane stress, the out-of-plane shear
   * strains 13, 23 are then coupled to the in-plane strains and to K, so that the rows 13, 23 of the element's
   * dStrain_dK and the columns 13, 23 of dKLocal_dStrain do not vanish (they do for an isotropic material).
   */
  class CoupledEnergyTangentDamageMaterial : public EnergyTangentDamageMaterial {
  public:
    /**
     * @brief Construct from the properties of EnergyTangentDamageMaterial; E and nu scale the orthotropic stiffness.
     * @param materialProperties The six properties.
     * @param nMaterialProperties Their number.
     * @param materialNumber The material's label.
     */
    CoupledEnergyTangentDamageMaterial( const double* materialProperties, int nMaterialProperties, int materialNumber )
      : EnergyTangentDamageMaterial( materialProperties, nMaterialProperties, materialNumber )
    {
      using namespace ContinuumMechanics;
      const double                 E  = materialProperties[0];
      const double                 nu = materialProperties[1];
      const Marmot::Math::Matrix6d C0 = Elasticity::Orthotropic::stiffnessTensor( E,
                                                                                  0.4 * E,
                                                                                  0.6 * E,
                                                                                  nu,
                                                                                  1.2 * nu,
                                                                                  0.8 * nu,
                                                                                  0.3 * E,
                                                                                  0.2 * E,
                                                                                  0.25 * E );
      const Marmot::Math::Matrix3d R  = ( Eigen::AngleAxisd( 0.7, Eigen::Vector3d::UnitZ() ) *
                                         Eigen::AngleAxisd( 0.5, Eigen::Vector3d::UnitX() ) *
                                         Eigen::AngleAxisd( 0.3, Eigen::Vector3d::UnitY() ) )
                                         .toRotationMatrix();
      const Marmot::Math::Matrix6d T = Voigt::Transformations::transformationMatrixStressVoigt( R );
      C                              = T * C0 * T.transpose();
      D                              = Elasticity::Isotropic::stiffnessTensor( 0.1 * E, nu );
      drivingWeights << 1., 0.8, 1.2, 0.5, 0.9, -0.7;
    }
  };

  [[maybe_unused]] const bool coupledEnergyTangentDamageMaterialRegistered = Marmot::Registry::
    MaterialGradientEnhancedHypoElasticFactory< 1 >::registerMaterial< CoupledEnergyTangentDamageMaterial >(
      "COUPLEDENERGYTANGENTDAMAGEMATERIAL" );

  // E, nu, density, non-local viscosity, c, alpha
  const std::vector< double > energyTangentDamageProperties = { 20000.0, 0.2, 1.0, 1.0, 1.0, 2.0e4 };

  // E, nu, fy0, HLin, deltaYieldStress, delta, nonlocal length, m, density, nonlocal viscosity
  const std::vector< double > rankineGradientSofteningProperties =
    { 30000., 0.2, 3., -2000., 0., 0., 2., 2., 7.85e-9, 1e-3 };

} // namespace

/* Plane stress with normal - shear coupling (CoupledEnergyTangentDamageMaterial): the tangent of computeKernels()
 * against central differences. The plane stress test with AT2PhaseField does not see the 13, 23 part of the element's
 * condensation (dStrain_dK, dKLocal_dStrain), which vanishes for an isotropic material; here it does not, as the first
 * check shows.
 */
void testComputeKernelsPlaneStressTangentWithNormalShearCoupling()
{
  using namespace ContinuumMechanics::ReducedStress;
  using Material = Marmot::Materials::MaterialGradientEnhancedHypoElastic< 1 >;
  const Marmot::Discretizations::MaterialSection section( "COUPLEDENERGYTANGENTDAMAGEMATERIAL",
                                                          energyTangentDamageProperties.data(),
                                                          static_cast< int >( energyTangentDamageProperties.size() ) );

  // the material point: the 13, 23 rows of dStrainF_dK and the 13, 23 weights of the driving variable are not zero
  {
    std::unique_ptr< Material > material(
      Marmot::Registry::MaterialGradientEnhancedHypoElasticFactory< 1 >::createMaterial( section.materialName,
                                                                                         section.materialProperties,
                                                                                         section.nMaterialProperties,
                                                                                         1 ) );
    std::vector< double > stateVars( material->getNumberOfRequiredStateVars(), 0.0 );
    Material::response    res{ Marmot::Math::Vector6d::Zero(), {}, {}, stateVars.data(), 0., 0. };
    Material::tangents    tan;
    Material::increment   inc{ ( Marmot::Math::Vector6d() << 4e-3, -1e-3, 0., 2e-3, 0., 0. ).finished(),
                             Eigen::Vector< double, 1 >( 6e-3 ),
                             Eigen::Vector< double, 1 >( 6e-3 ),
                             0.,
                             1. };
    material->computePlaneStress( res, tan, inc );

    const auto condensation = condense( tan.dStressddStrain, planeStressPrescribed, planeStressFree );
    Eigen::Matrix< double, 3, 1 > dStressF_dK;
    for ( int j = 0; j < 3; j++ )
      dStressF_dK( j ) = tan.dStressddK( planeStressFree[j], 0 );
    const Eigen::Matrix< double, 3, 1 > dStrainF_dK = freeStrainSensitivity( condensation, dStressF_dK );
    // scales: the strain change of a K change that changes the stress by its in-plane sensitivity
    const double dStrainScale = tan.dStressddK.cwiseAbs().maxCoeff() / tan.dStressddStrain.cwiseAbs().maxCoeff();
    throwExceptionOnFailure( dStrainF_dK.tail( 2 ).cwiseAbs().minCoeff() > 0.05 * dStrainScale &&
                               condensation.dStrainF_dStrainP.bottomRows( 2 ).cwiseAbs().minCoeff() > 1e-2,
                             "the coupled material must couple the out-of-plane shear strains in plane stress" );
    throwExceptionOnFailure( std::abs( res.stress( 4 ) ) + std::abs( res.stress( 5 ) ) <=
                               1e-12 * res.stress.cwiseAbs().maxCoeff(),
                             "the coupled material is not in plane stress" );
  }

  // the element
  constexpr int nDim          = 2;
  constexpr int nNodes        = 4;
  constexpr int nNonlocalVars = 1;
  using ElemType              = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVars >;

  const auto                  intType       = Marmot::Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  const std::vector< double > nodeCoordsVec = { 0.0, 0.0, 1.0, 0.1, 1.1, 0.9, -0.1, 1.0 };

  auto element = std::make_unique< ElemType >( 1, intType, ElemType::SectionType::PlaneStress );
  element->assignNodeCoordinates( nodeCoordsVec.data() );
  const std::vector< double >                elPropsVec = { 1.0 };
  Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );
  element->assignProperty( elProps );
  element->assignProperty( section );

  const int             nStateVarsTotal = element->getNumberOfRequiredStateVars();
  std::vector< double > stateVars( nStateVarsTotal, 0.0 );
  element->assignStateVars( stateVars.data(), nStateVarsTotal );
  element->initializeYourself();

  const int  nDof       = element->getNDofPerElement();
  const auto resetState = [&]() { std::fill( stateVars.begin(), stateVars.end(), 0.0 ); };

  Eigen::VectorXd Q0( nDof );
  for ( int i = 0; i < nDof; i++ )
    Q0[i] = 0.01 * std::sin( 1.7 * ( i + 1 ) );

  NumDiff::vector_to_vector_function_type residual = [&]( const Eigen::VectorXd& Q ) -> Eigen::VectorXd {
    resetState();
    Eigen::VectorXd Ptmp = Eigen::VectorXd::Zero( nDof );
    Eigen::MatrixXd Ktmp = Eigen::MatrixXd::Zero( nDof, nDof );
    element->computeKernels( Q.data(), Q.data(), Ptmp.data(), Ktmp.data(), 0.0, 1.0 );
    return Ptmp;
  };

  resetState();
  Eigen::VectorXd P = Eigen::VectorXd::Zero( nDof );
  Eigen::MatrixXd K = Eigen::MatrixXd::Zero( nDof, nDof );
  element->computeKernels( Q0.data(), Q0.data(), P.data(), K.data(), 0.0, 1.0 );

  // block by block (u, K), relative to each block: the K blocks are small against the displacement stiffness
  const Eigen::MatrixXd numK = NumDiff::centralDifference( residual, Q0 );
  const int             nU   = nNodes * nDim;
  const int             nK   = nDof - nU;
  for ( auto [r0, nRows, c0, nCols, block] : { std::tuple{ 0, nU, 0, nU, "uu" },
                                               std::tuple{ 0, nU, nU, nK, "uK" },
                                               std::tuple{ nU, nK, 0, nU, "Ku" },
                                               std::tuple{ nU, nK, nU, nK, "KK" } } ) {
    const double relativeError = ( K - numK ).block( r0, c0, nRows, nCols ).cwiseAbs().maxCoeff() /
                                 K.block( r0, c0, nRows, nCols ).cwiseAbs().maxCoeff();
    throwExceptionOnFailure( relativeError < 1e-6,
                             Marmot::Utilities::MakeString() << "computeKernels() stiffness matrix does not match the "
                                                                "numerical tangent (PlaneStress, "
                                                                "normal - shear coupling), block "
                                                             << block << ", relative error " << relativeError );
  }
}

/* Energy gradients of computeKernels() against central differences of the summed quadrature point energies, for a
 * second increment dQ2 = a2 cos(...) + r dQ1 from the state after a first increment dQ1 = a1 sin(...).
 */
template < int nDim, int nNodes >
void checkEnergyGradients(
  const std::vector< double >&                                                                      nodeCoordsVec,
  typename GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, 1, nNodes >::SectionType secType,
  const Marmot::Discretizations::MaterialSection&                                                   materialSection,
  double                                                                                            a1,
  double                                                                                            a2,
  double                                                                                            r,
  const std::string&                                                                                label )
{
  using ElemType     = GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, 1, nNodes >;
  const auto intType = Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  auto       element = std::make_unique< ElemType >( 1, intType, secType );
  element->assignNodeCoordinates( nodeCoordsVec.data() );

  const std::vector< double >                elPropsVec = { 1.0 };
  Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );
  element->assignProperty( elProps );
  element->assignProperty( materialSection );

  std::vector< double > stateVars( element->getNumberOfRequiredStateVars(), 0.0 );
  element->assignStateVars( stateVars.data(), static_cast< int >( stateVars.size() ) );
  element->initializeYourself();

  const int       nDof = element->getNDofPerElement();
  Eigen::VectorXd P( nDof ), dQ1( nDof ), dQ2( nDof ), dPsi_dQ( nDof ), dD_dQ( nDof );
  Eigen::MatrixXd K( nDof, nDof );
  for ( int i = 0; i < nDof; i++ ) {
    dQ1[i] = a1 * std::sin( 1.5 * ( i + 1 ) );
    dQ2[i] = a2 * std::cos( 0.7 * ( i + 1 ) ) + r * dQ1[i];
  }

  // first increment, then evaluate the second one always from that state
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
  throwExceptionOnFailure( std::abs( reference.second ) > 0.0, label + ": no dissipation in the energy gradient test" );
  throwExceptionOnFailure( checkIfEqual( Eigen::MatrixXd( P ), Eigen::MatrixXd( PPlain ), 1e-12 ) &&
                             checkIfEqual( K, KPlain, 1e-12 ),
                           label + ": the energy gradient outputs change the residual or the stiffness." );

  Eigen::VectorXd dPsiNumerical( nDof ), dDNumerical( nDof );
  const double    h = 1e-8;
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
                           label + ": elastic energy gradient does not match central differences." );
  throwExceptionOnFailure( ( dD_dQReference - dDNumerical ).cwiseAbs().maxCoeff() < 1e-5 * scale,
                           label + ": dissipation gradient does not match central differences." );
  throwExceptionOnFailure( dD_dQReference.tail( nNodes ).cwiseAbs().maxCoeff() > 1e-3 * scale,
                           label + ": the dissipation gradient wrt the non-local field is not exercised." );
}

void testEnergyGradients()
{
  using Quad4                                         = GeneralGradientEnhancedDisplacementFiniteElement< 2, 4, 1, 4 >;
  using Hexa8                                         = GeneralGradientEnhancedDisplacementFiniteElement< 3, 8, 1, 8 >;
  const std::vector< double >                    quad = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };
  const std::vector< double >                    hexa = { 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0,
                                                          0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 };
  const Marmot::Discretizations::MaterialSection damageSection( "ENERGYTANGENTDAMAGEMATERIAL",
                                                                energyTangentDamageProperties.data(),
                                                                static_cast< int >(
                                                                  energyTangentDamageProperties.size() ) );
  const Marmot::Discretizations::MaterialSection coupledDamageSection( "COUPLEDENERGYTANGENTDAMAGEMATERIAL",
                                                                       energyTangentDamageProperties.data(),
                                                                       static_cast< int >(
                                                                         energyTangentDamageProperties.size() ) );
  const Marmot::Discretizations::MaterialSection rankineSection( "RANKINEGRADIENTSOFTENINGPLASTICITY",
                                                                 rankineGradientSofteningProperties.data(),
                                                                 static_cast< int >(
                                                                   rankineGradientSofteningProperties.size() ) );

  checkEnergyGradients< 2, 4 >( distortedElementCoordinates( 2, quad, {} ),
                                Quad4::SectionType::PlaneStrain,
                                damageSection,
                                2e-3,
                                1e-3,
                                0.,
                                "Quad4 PlaneStrain" );
  checkEnergyGradients< 2, 4 >( distortedElementCoordinates( 2, quad, {} ),
                                Quad4::SectionType::PlaneStress,
                                damageSection,
                                2e-3,
                                1e-3,
                                0.,
                                "Quad4 PlaneStress" );
  checkEnergyGradients< 2, 4 >( distortedElementCoordinates( 2, quad, {} ),
                                Quad4::SectionType::PlaneStress,
                                coupledDamageSection,
                                2e-3,
                                1e-3,
                                0.,
                                "Quad4 PlaneStress normal - shear coupling" );
  checkEnergyGradients< 3, 8 >( distortedElementCoordinates( 3, hexa, {} ),
                                Hexa8::SectionType::Solid,
                                damageSection,
                                2e-3,
                                1e-3,
                                0.,
                                "Hexa8 Solid" );

  // plastic loading in plane stress, where the condensation of the out-of-plane strain enters the energy gradients
  checkEnergyGradients< 2, 4 >( distortedElementCoordinates( 2, quad, {} ),
                                Quad4::SectionType::PlaneStress,
                                rankineSection,
                                3e-4,
                                3e-5,
                                0.5,
                                "Quad4 PlaneStress Rankine" );
}

/* The out-of-plane derivatives of the energies, which the element condenses in plane stress, do not vanish for
 * Rankine gradient softening plasticity in a plastic plane stress state: the plane stress energy gradient test with
 * that material would fail without the condensation.
 */
void testPlaneStressEnergyTangentsHaveOutOfPlaneComponents()
{
  using GradientEnhancedMaterial = Marmot::Materials::MaterialGradientEnhancedHypoElastic< 1 >;
  using Provider                 = Marmot::Materials::GradientEnhancedHypoElasticEnergyTangentProvider< 1 >;

  const std::unique_ptr< GradientEnhancedMaterial > material(
    Marmot::Registry::MaterialGradientEnhancedHypoElasticFactory<
      1 >::createMaterial( "RANKINEGRADIENTSOFTENINGPLASTICITY",
                           rankineGradientSofteningProperties.data(),
                           static_cast< int >( rankineGradientSofteningProperties.size() ),
                           1 ) );
  const auto* provider = dynamic_cast< const Provider* >( material.get() );
  throwExceptionOnFailure( provider != nullptr, "RankineGradientSofteningPlasticity provides no energy tangents" );

  std::vector< double >                     stateVars( material->getNumberOfRequiredStateVars(), 0.0 );
  GradientEnhancedMaterial::response        res{ Marmot::Math::Vector6d::Zero(),
                                          Eigen::Vector< double, 1 >::Zero(),
                                          Eigen::Vector< double, 1 >::Zero(),
                                          stateVars.data(),
                                          0.,
                                          0. };
  GradientEnhancedMaterial::tangents        tan;
  Provider::energyTangents                  energyTan;
  const GradientEnhancedMaterial::increment inc{ ( Marmot::Math::Vector6d() << 3e-4, 1e-4, 0., 1e-4, 0., 0. )
                                                   .finished(),
                                                 Eigen::Vector< double, 1 >::Constant( 1e-4 ),
                                                 Eigen::Vector< double, 1 >::Constant( 1e-4 ),
                                                 0.,
                                                 1. };
  provider->computePlaneStressWithEnergyTangents( res, tan, inc, energyTan );

  throwExceptionOnFailure( res.dissipation > 0. &&
                             std::abs( energyTan.dDissipation_dStrain( 2 ) ) >
                               1e-2 * energyTan.dDissipation_dStrain.cwiseAbs().maxCoeff() &&
                             std::abs( energyTan.dElasticEnergyDensity_dStrain( 2 ) ) >
                               1e-2 * energyTan.dElasticEnergyDensity_dStrain.cwiseAbs().maxCoeff(),
                           "the out-of-plane energy tangents vanish, so the plane stress energy gradient test would "
                           "not see their condensation" );
}

// assignEnergyGradientOutput() rejects a material without the capability
void testEnergyGradientOutputIsRejectedWithoutSupport()
{
  using ElemType     = GeneralGradientEnhancedDisplacementFiniteElement< 2, 4, 1, 4 >;
  const auto intType = Discretizations::Elements::Quadrature::gaussExactToDegree( 2 );
  auto       element = std::make_unique< ElemType >( 1, intType, ElemType::SectionType::PlaneStrain );

  const std::vector< double >                nodeCoordsVec = { 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0 };
  const std::vector< double >                elPropsVec    = { 1.0 };
  Marmot::Discretizations::ElementProperties elProps( elPropsVec.data(), static_cast< int >( elPropsVec.size() ) );
  element->assignNodeCoordinates( nodeCoordsVec.data() );
  element->assignProperty( elProps );
  Eigen::VectorXd dPsi_dQ( element->getNDofPerElement() ), dD_dQ( element->getNDofPerElement() );

  auto rejects = [&]( double* dPsi_dQ_, double* dD_dQ_ ) {
    try {
      element->assignEnergyGradientOutput( dPsi_dQ_, dD_dQ_ );
    }
    catch ( const std::invalid_argument& ) {
      return true;
    }
    return false;
  };

  throwExceptionOnFailure( rejects( dPsi_dQ.data(), dD_dQ.data() ),
                           "assignEnergyGradientOutput() must reject an element without a material." );

  Marmot::Discretizations::MaterialSection at2Section( "AT2PHASEFIELD",
                                                       at2Properties.data(),
                                                       static_cast< int >( at2Properties.size() ) );
  element->assignProperty( at2Section );
  throwExceptionOnFailure( rejects( dPsi_dQ.data(), dD_dQ.data() ),
                           "assignEnergyGradientOutput() must reject a material without energy tangents." );

  Marmot::Discretizations::MaterialSection section( "ENERGYTANGENTDAMAGEMATERIAL",
                                                    energyTangentDamageProperties.data(),
                                                    static_cast< int >( energyTangentDamageProperties.size() ) );
  element->assignProperty( section );
  throwExceptionOnFailure( rejects( nullptr, dD_dQ.data() ),
                           "assignEnergyGradientOutput() must reject a single output." );
  throwExceptionOnFailure( !rejects( dPsi_dQ.data(), dD_dQ.data() ),
                           "assignEnergyGradientOutput() must accept a material with energy tangents." );

  // a material without the capability, assigned while the outputs are active
  bool threw = false;
  try {
    element->assignProperty( at2Section );
  }
  catch ( const std::invalid_argument& ) {
    threw = true;
  }
  throwExceptionOnFailure( threw,
                           "assignProperty() must reject a material without energy tangents while the energy "
                           "gradient outputs are assigned." );

  // the element keeps its material and its outputs, and still writes the energy gradients
  std::vector< double > stateVars( element->getNumberOfRequiredStateVars(), 0.0 );
  element->assignStateVars( stateVars.data(), static_cast< int >( stateVars.size() ) );
  element->initializeYourself();
  const int       nDof = element->getNDofPerElement();
  Eigen::VectorXd Q( nDof ), P = Eigen::VectorXd::Zero( nDof );
  Eigen::MatrixXd K = Eigen::MatrixXd::Zero( nDof, nDof );
  for ( int i = 0; i < nDof; i++ )
    Q[i] = 1e-3 * std::sin( 1.3 * ( i + 1 ) );
  dPsi_dQ.setConstant( std::numeric_limits< double >::quiet_NaN() );
  element->computeKernels( Q.data(), Q.data(), P.data(), K.data(), 0.0, 1.0 );
  throwExceptionOnFailure( dPsi_dQ.allFinite() && dPsi_dQ.norm() > 0.,
                           "after a rejected material, the element no longer writes its energy gradients" );

  // the density and the non-local viscosity of the test material
  const EnergyTangentDamageMaterial material( energyTangentDamageProperties.data(),
                                              static_cast< int >( energyTangentDamageProperties.size() ),
                                              1 );
  throwExceptionOnFailure( material.getDensity( nullptr ) == energyTangentDamageProperties[2] &&
                             material.getNonlocalViscosity( nullptr ) ==
                               std::vector< double >{ energyTangentDamageProperties[3] },
                           "density or non-local viscosity of the energy tangent test material wrong" );
  throwExceptionOnFailure( dynamic_cast< EnergyGradientProvider* >( static_cast< Element* >( element.get() ) ) !=
                             nullptr,
                           "GeneralGradientEnhancedDisplacementFiniteElement is not an EnergyGradientProvider." );
}

namespace {
  // the Gauss rules of the registered axisymmetric elements
  constexpr Quadrature::QuadratureRule ruleOfGCAX4  = Quadrature::gaussExactToDegree( 2 );
  constexpr Quadrature::QuadratureRule ruleOfGCAX8R = Quadrature::gaussExactToDegree( 3 );
  constexpr Quadrature::QuadratureRule ruleOfGCAX8  = Quadrature::gaussExactToDegree( 4 );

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
    double height() const { return z1 - z0; }
    double crossSection() const { return Marmot::Math::Constants::Pi * ( r1 * r1 - r0 * r0 ); }
    double volume() const { return crossSection() * height(); }
    // int r^n dr over [r0, r1]
    double momentInR( int n ) const { return ( std::pow( r1, n + 1 ) - std::pow( r0, n + 1 ) ) / ( n + 1 ); }
  };

  RingGeometry ringGeometry( const std::vector< double >& coordinates )
  {
    return { coordinates[0], coordinates[2], coordinates[1], coordinates[5] };
  }

  // E, nu, density, non-local viscosity, c, alpha: undamaged (linear elastic) as long as the non-local field is zero
  constexpr double            axisymmetricYoungsModulus    = 20000.0;
  constexpr double            axisymmetricPoissonsRatio    = 0.2;
  constexpr double            axisymmetricDensity          = 2.5;
  constexpr double            axisymmetricGradientCoeff    = 0.3;
  const std::vector< double > axisymmetricDamageProperties = { axisymmetricYoungsModulus,
                                                               axisymmetricPoissonsRatio,
                                                               axisymmetricDensity,
                                                               1.0,
                                                               axisymmetricGradientCoeff,
                                                               2.0e4 };

  template < int nNodes >
  using AxisymmetricQuad = GeneralGradientEnhancedDisplacementFiniteElement< 2, nNodes >;

  // axisymmetric gradient-enhanced quad, by default with the damage material on r in [1, 2]
  template < int nNodes >
  std::unique_ptr< AxisymmetricQuad< nNodes > > makeAxisymmetricQuad(
    std::vector< double >&       stateVars,
    Quadrature::QuadratureRule   quadratureRule,
    const std::vector< double >& coordinates        = ringAwayFromTheAxis,
    const std::string&           materialName       = "ENERGYTANGENTDAMAGEMATERIAL",
    const std::vector< double >& materialProperties = axisymmetricDamageProperties )
  {
    using ElementType = AxisymmetricQuad< nNodes >;

    auto element = std::make_unique< ElementType >( 1, quadratureRule, ElementType::SectionType::Axisymmetric );
    element->assignNodeCoordinates( coordinates.data() );

    Marmot::Discretizations::MaterialSection materialSection( materialName,
                                                              materialProperties.data(),
                                                              static_cast< int >( materialProperties.size() ) );
    element->assignProperty( materialSection );

    stateVars.assign( element->getNumberOfRequiredStateVars(), 0.0 );
    element->assignStateVars( stateVars.data(), static_cast< int >( stateVars.size() ) );
    element->initializeYourself();

    return element;
  }

  // the displacement degrees of freedom of a field u_r( r, z ), u_z( r, z ), the non-local ones zero
  template < int nNodes >
  Eigen::VectorXd displacementField( const std::vector< double >&                     coordinates,
                                     const std::function< double( double, double ) >& uR,
                                     const std::function< double( double, double ) >& uZ )
  {
    Eigen::VectorXd Q = Eigen::VectorXd::Zero( 3 * nNodes );
    for ( int i = 0; i < nNodes; i++ ) {
      Q[2 * i]     = uR( coordinates[2 * i], coordinates[2 * i + 1] );
      Q[2 * i + 1] = uZ( coordinates[2 * i], coordinates[2 * i + 1] );
    }
    return Q;
  }

  // sum of the radial and of the axial entries of the displacement block of a nodal vector
  template < int nNodes >
  Eigen::Vector2d sumPerDirection( const Eigen::VectorXd& P )
  {
    Eigen::Vector2d sum = Eigen::Vector2d::Zero();
    for ( int i = 0; i < nNodes; i++ )
      sum += P.segment< 2 >( 2 * i );
    return sum;
  }

  // sum_i r_i P_{z,i}, which is exact for any field interpolated isoparametrically, since sum_i r_i N_i = r
  template < int nNodes >
  double axialFirstMomentInR( const Eigen::VectorXd& P, const std::vector< double >& coordinates )
  {
    double moment = 0.0;
    for ( int i = 0; i < nNodes; i++ )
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

  // residual of an increment Q from the virgin state
  template < typename ElementType >
  Eigen::VectorXd residualFromTheVirginState( ElementType&           element,
                                              std::vector< double >& stateVars,
                                              const Eigen::VectorXd& Q,
                                              Eigen::MatrixXd*       K = nullptr )
  {
    std::fill( stateVars.begin(), stateVars.end(), 0.0 );
    const int       nDof = element.getNDofPerElement();
    Eigen::VectorXd P    = Eigen::VectorXd::Zero( nDof );
    Eigen::MatrixXd Ktmp = Eigen::MatrixXd::Zero( nDof, nDof );
    element.computeKernels( Q.data(), Q.data(), P.data(), Ktmp.data(), 0.0, 1.0 );
    if ( K )
      *K = Ktmp;
    return P;
  }

  /* An element with Rankine gradient softening plasticity, in a plastic state after an increment Q from the virgin
   * state (by default 3e-4 sin( 1.1 ( i + 1 ) )): the stiffness, including the coupling blocks with the non-local
   * field, against central differences of the residual.
   */
  template < typename ElementType >
  void checkTangentInAPlasticState( ElementType&           element,
                                    std::vector< double >& stateVars,
                                    const std::string&     name,
                                    Eigen::VectorXd        Q = Eigen::VectorXd() )
  {
    const int nDof = element.getNDofPerElement();
    if ( Q.size() == 0 ) {
      Q.resize( nDof );
      for ( int i = 0; i < nDof; i++ )
        Q[i] = 3e-4 * std::sin( 1.1 * ( i + 1 ) );
    }

    Eigen::MatrixXd       K;
    const Eigen::VectorXd P = residualFromTheVirginState( element, stateVars, Q, &K );

    double dissipation = 0.0;
    for ( const auto& qp : element.qps )
      dissipation += qp.managedStateVars->dissipation;
    throwExceptionOnFailure( dissipation > 0.0, name + ": the tangent test must start from a plastic state." );

    const int sizeDoFU = ElementType::sizeDoFU, sizeDoFK = ElementType::sizeDoFK;
    throwExceptionOnFailure( K.topRightCorner( sizeDoFU, sizeDoFK ).norm() > 1e-3 * K.norm() &&
                               K.bottomLeftCorner( sizeDoFK, sizeDoFU ).norm() > 0.0,
                             name + ": the coupling blocks vanish, so the test would not check them." );

    Eigen::MatrixXd KNumerical( nDof, nDof );
    const double    h = 1e-9;
    for ( int j = 0; j < nDof; j++ ) {
      Eigen::VectorXd plus = Q, minus = Q;
      plus[j] += h;
      minus[j] -= h;
      KNumerical.col( j ) = ( residualFromTheVirginState( element, stateVars, plus ) -
                              residualFromTheVirginState( element, stateVars, minus ) ) /
                            ( 2. * h );
    }

    const double relativeError = ( K - KNumerical ).cwiseAbs().maxCoeff() / K.cwiseAbs().maxCoeff();
    throwExceptionOnFailure( relativeError < 1e-6,
                             Marmot::Utilities::MakeString()
                               << name << ": stiffness does not match central differences, relative error "
                               << relativeError );
  }

  template < int nNodes >
  void checkAxisymmetricTangent( Quadrature::QuadratureRule quadratureRule, const std::string& name )
  {
    std::vector< double > stateVars;
    auto                  element = makeAxisymmetricQuad< nNodes >( stateVars,
                                                   quadratureRule,
                                                   ringAwayFromTheAxis,
                                                   "RANKINEGRADIENTSOFTENINGPLASTICITY",
                                                   rankineGradientSofteningProperties );
    checkTangentInAPlasticState( *element, stateVars, name );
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

    const Eigen::VectorXd Q = displacementField< nNodes >(
      coordinates, [&]( double r, double ) { return a * r; }, [&]( double, double z ) { return b * z; } );
    const Eigen::VectorXd P = residualFromTheVirginState( *element, stateVars, Q );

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

      const Eigen::VectorXd Q = displacementField< nNodes >(
        *coordinates, [&]( double, double z ) { return c * z; }, []( double, double ) { return 0.0; } );
      residualFromTheVirginState( *element, stateVars, Q );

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

  /* The Helmholtz equation of the non-local field is integrated over the ring. For a field K = alpha + beta r without
   * displacement (so that the local driving variable is zero), the shape functions sum to one and reproduce r, so
   *   sum_i fK_i     = int K dV                     = 2 pi h int ( alpha + beta r ) r dr,
   *   sum_i r_i fK_i = int ( r K + c dK/dr ) dV     = 2 pi h int ( alpha r + beta r^2 + c beta ) r dr,
   * which fail if either the reaction or the gradient term is not weighted with 2 pi r.
   */
  template < int nNodes >
  void checkAxisymmetricNonlocalResidual( Quadrature::QuadratureRule quadratureRule, const std::string& name )
  {
    const double alpha = 0.7, beta = -0.4, c = axisymmetricGradientCoeff;
    const double twoPi = 2.0 * Marmot::Math::Constants::Pi;

    for ( const auto* coordinates : { &ringAwayFromTheAxis, &ringAtTheAxis } ) {
      const auto            ring = ringGeometry( *coordinates );
      std::vector< double > stateVars;
      auto                  element = makeAxisymmetricQuad< nNodes >( stateVars, quadratureRule, *coordinates );

      Eigen::VectorXd Q = Eigen::VectorXd::Zero( 3 * nNodes );
      for ( int i = 0; i < nNodes; i++ )
        Q[2 * nNodes + i] = alpha + beta * ( *coordinates )[2 * i];
      const Eigen::VectorXd fK = residualFromTheVirginState( *element, stateVars, Q ).tail( nNodes );

      double firstMoment = 0.0;
      for ( int i = 0; i < nNodes; i++ )
        firstMoment += ( *coordinates )[2 * i] * fK[i];

      const double expectedSum = twoPi * ring.height() * ( alpha * ring.momentInR( 1 ) + beta * ring.momentInR( 2 ) );
      const double expectedFirstMoment = twoPi * ring.height() *
                                         ( alpha * ring.momentInR( 2 ) + beta * ring.momentInR( 3 ) +
                                           c * beta * ring.momentInR( 1 ) );

      throwExceptionOnFailure( checkIfEqual( fK.sum(), expectedSum, 1e-12 ),
                               name +
                                 ": the reaction term of the non-local residual is not integrated over the ring." );
      throwExceptionOnFailure( checkIfEqual( firstMoment, expectedFirstMoment, 1e-12 ),
                               name + ": the first moment of the non-local residual is not that of the ring." );
    }
  }

  // pressure acts against the outward normal, -z on the top and -r on the outer face
  template < int nNodes >
  void checkAxisymmetricPressure( Quadrature::QuadratureRule quadratureRule, const std::string& name )
  {
    const double twoPi = 2.0 * Marmot::Math::Constants::Pi;

    for ( const auto* coordinates : { &ringAwayFromTheAxis, &ringAtTheAxis } ) {
      std::vector< double > stateVars;
      auto                  element = makeAxisymmetricQuad< nNodes >( stateVars, quadratureRule, *coordinates );
      const auto            ring    = ringGeometry( *coordinates );

      const int       nDof   = element->getNDofPerElement();
      Eigen::VectorXd QTotal = Eigen::VectorXd::Zero( nDof );
      Eigen::MatrixXd K      = Eigen::MatrixXd::Zero( nDof, nDof );
      const double    p      = 2.5;

      const auto pressureOn = [&]( int face ) {
        Eigen::VectorXd P = Eigen::VectorXd::Zero( nDof );
        element->computeDistributedLoad( Element::Pressure, P.data(), K.data(), face, &p, QTotal.data(), 0.0, 1.0 );
        return P;
      };

      const Eigen::VectorXd onTop = pressureOn( 3 );
      throwExceptionOnFailure( checkIfEqual( sumPerDirection< nNodes >( onTop )( 0 ), 0.0, 1e-12 ) &&
                                 checkIfEqual( sumPerDirection< nNodes >( onTop )( 1 ),
                                               -p * ring.crossSection(),
                                               1e-12 ),
                               name + ": pressure resultant on the top face." );
      throwExceptionOnFailure( checkIfEqual( axialFirstMomentInR< nNodes >( onTop, *coordinates ),
                                             -p * twoPi * ring.momentInR( 2 ),
                                             1e-12 ),
                               name + ": first moment of the pressure on the top face is not -2 pi p int r^2 dr." );
      throwExceptionOnFailure( onTop.tail( nNodes ).isZero( 0.0 ),
                               name + ": the pressure must not act on the non-local field." );

      const Eigen::VectorXd onOuter = pressureOn( 2 );
      throwExceptionOnFailure( checkIfEqual( sumPerDirection< nNodes >( onOuter )( 0 ),
                                             -p * twoPi * ring.r1 * ring.height(),
                                             1e-10 ) &&
                                 checkIfEqual( sumPerDirection< nNodes >( onOuter )( 1 ), 0.0, 1e-10 ),
                               name + ": pressure resultant on the outer face." );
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

      const int    nDof     = element->getNDofPerElement();
      const int    sizeDoFU = 2 * nNodes;
      const double mass     = axisymmetricDensity * ring.volume();
      // int r dV: the first moment in r of a quantity distributed over the ring
      const double firstMoment = twoPi * ring.momentInR( 2 ) * ring.height();

      // the shape functions sum to one, so the entries of a direction sum to the mass of the ring
      Eigen::MatrixXd M = Eigen::MatrixXd::Zero( nDof, nDof );
      element->computeConsistentInertia( M.data() );
      const Eigen::MatrixXd MU             = M.topLeftCorner( sizeDoFU, sizeDoFU );
      const auto            axial          = Eigen::seq( 1, sizeDoFU - 1, 2 );
      const double          consistentMass = MU( axial, axial ).sum();
      throwExceptionOnFailure( checkIfEqual( consistentMass, mass, 1e-10 ),
                               name + ": consistent mass is not the mass of the ring." );
      throwExceptionOnFailure( checkIfEqual( axialFirstMomentInR< nNodes >( MU.rowwise().sum(), *coordinates ),
                                             axisymmetricDensity * firstMoment,
                                             1e-10 ),
                               name + ": first moment of the consistent mass is not rho 2 pi int r^2 dA." );

      Eigen::VectorXd lumped = Eigen::VectorXd::Zero( nDof );
      element->computeLumpedInertia( lumped.data() );
      throwExceptionOnFailure( ( sumPerDirection< nNodes >( lumped ) - Eigen::Vector2d::Constant( mass ) ).norm() <
                                 1e-10,
                               name + ": lumped mass is not the mass of the ring." );

      const Eigen::Vector2d bodyForce( 0.3, -9.81 );
      Eigen::VectorXd       P      = Eigen::VectorXd::Zero( nDof );
      Eigen::VectorXd       QTotal = Eigen::VectorXd::Zero( nDof );
      element->computeBodyForce( P.data(), M.data(), bodyForce.data(), QTotal.data(), 0.0, 1.0 );
      throwExceptionOnFailure( ( sumPerDirection< nNodes >( P ) - bodyForce * ring.volume() ).norm() < 1e-10,
                               name + ": body force resultant is not the force on the ring." );
      throwExceptionOnFailure( checkIfEqual( axialFirstMomentInR< nNodes >( P, *coordinates ),
                                             bodyForce( 1 ) * firstMoment,
                                             1e-10 ),
                               name + ": first moment of the body force is not f_z 2 pi int r^2 dA." );
    }
  }

  // number of zero eigenvalues of the undamaged displacement block on r in [1, 2]
  template < int nNodes >
  int numberOfZeroEnergyModes( Quadrature::QuadratureRule quadratureRule )
  {
    std::vector< double > stateVars;
    auto                  element = makeAxisymmetricQuad< nNodes >( stateVars, quadratureRule );

    Eigen::MatrixXd K;
    residualFromTheVirginState( *element, stateVars, Eigen::VectorXd::Zero( element->getNDofPerElement() ), &K );
    const Eigen::MatrixXd KUU = K.topLeftCorner( 2 * nNodes, 2 * nNodes );

    const Eigen::VectorXd eigenvalues = Eigen::SelfAdjointEigenSolver< Eigen::MatrixXd >( KUU ).eigenvalues();
    return static_cast< int >( ( eigenvalues.array().abs() < 1e-10 * eigenvalues.cwiseAbs().maxCoeff() ).count() );
  }

  // true if initializeYourself() throws std::invalid_argument for these nodes
  bool axisymmetricQuad4Rejects( const std::vector< double >& coordinates )
  {
    AxisymmetricQuad< 4 > element( 1, ruleOfGCAX4, AxisymmetricQuad< 4 >::SectionType::Axisymmetric );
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
  const auto sectionOf = []( Element* element ) {
    if ( const auto* quad4 = dynamic_cast< AxisymmetricQuad< 4 >* >( element ) )
      return static_cast< int >( quad4->sectionType );
    if ( const auto* quad8 = dynamic_cast< AxisymmetricQuad< 8 >* >( element ) )
      return static_cast< int >( quad8->sectionType );
    return -1;
  };

  for ( const auto& [name, nNodes, nQuadraturePoints] :
        { std::make_tuple( "GCAX4", 4, 4 ), std::make_tuple( "GCAX8R", 8, 4 ), std::make_tuple( "GCAX8", 8, 9 ) } ) {
    const std::string          elementName( name );
    std::unique_ptr< Element > element( Marmot::Registry::ElementFactory::createElement( elementName, 1 ) );
    throwExceptionOnFailure( element->getNNodes() == nNodes, elementName + ": number of nodes." );
    throwExceptionOnFailure( element->getNDofPerElement() == 3 * nNodes,
                             elementName + ": two displacements and one non-local field per node." );
    throwExceptionOnFailure( element->getNumberOfQuadraturePoints() == nQuadraturePoints,
                             elementName + ": number of quadrature points." );
    throwExceptionOnFailure( sectionOf( element.get() ) == AxisymmetricQuad< 4 >::SectionType::Axisymmetric,
                             elementName + ": the section must be axisymmetric." );
  }

  bool threw = false;
  try {
    GeneralGradientEnhancedDisplacementFiniteElement< 3, 8 >
      solid( 1, ruleOfGCAX4, GeneralGradientEnhancedDisplacementFiniteElement< 3, 8 >::Axisymmetric );
  }
  catch ( const std::invalid_argument& ) {
    threw = true;
  }
  throwExceptionOnFailure( threw, "a three-dimensional element must reject the axisymmetric section." );
}

void testComputeKernelsAxisymmetricTangentMatchesNumericalDifferentiation()
{
  checkAxisymmetricTangent< 4 >( ruleOfGCAX4, "GCAX4" );
  checkAxisymmetricTangent< 8 >( ruleOfGCAX8R, "GCAX8R" );
  checkAxisymmetricTangent< 8 >( ruleOfGCAX8, "GCAX8" );
}

void testComputeKernelsAxisymmetricReproducesUniformStrainField()
{
  for ( const auto* coordinates : { &ringAwayFromTheAxis, &ringAtTheAxis } ) {
    checkAxisymmetricUniformStrainField< 4 >( ruleOfGCAX4, *coordinates, "GCAX4" );
    checkAxisymmetricUniformStrainField< 8 >( ruleOfGCAX8R, *coordinates, "GCAX8R" );
    checkAxisymmetricUniformStrainField< 8 >( ruleOfGCAX8, *coordinates, "GCAX8" );
  }
}

void testComputeKernelsAxisymmetricReproducesShearField()
{
  checkAxisymmetricShearField< 4 >( ruleOfGCAX4, "GCAX4" );
  checkAxisymmetricShearField< 8 >( ruleOfGCAX8R, "GCAX8R" );
  checkAxisymmetricShearField< 8 >( ruleOfGCAX8, "GCAX8" );
}

void testAxisymmetricNonlocalResidualIsIntegratedOverTheRing()
{
  checkAxisymmetricNonlocalResidual< 4 >( ruleOfGCAX4, "GCAX4" );
  checkAxisymmetricNonlocalResidual< 8 >( ruleOfGCAX8R, "GCAX8R" );
  checkAxisymmetricNonlocalResidual< 8 >( ruleOfGCAX8, "GCAX8" );
}

// explicit and implicit residual and the stiffness, on distorted elements, for equal and mixed order
void testAxisymmetricKernelsAreConsistent()
{
  using Quad8                                        = GeneralGradientEnhancedDisplacementFiniteElement< 2, 8, 1, 8 >;
  using Quad8Quad4                                   = GeneralGradientEnhancedDisplacementFiniteElement< 2, 8, 1, 4 >;
  const std::vector< double >                corners = { 1.0, 0.0, 2.0, 0.0, 2.0, 1.0, 1.0, 1.0 };
  const std::vector< std::pair< int, int > > edges   = { { 0, 1 }, { 1, 2 }, { 2, 3 }, { 3, 0 } };

  checkKernelsAreConsistent< 2, 4, 4 >( distortedElementCoordinates( 2, corners, {} ),
                                        AxisymmetricQuad< 4 >::SectionType::Axisymmetric,
                                        "VARIABLEGRADIENTCOEFFICIENTMATERIAL",
                                        variableCoefficientProperties,
                                        "Quad4 Axisymmetric" );
  checkKernelsAreConsistent< 2, 8, 8 >( distortedElementCoordinates( 2, corners, edges ),
                                        Quad8::SectionType::Axisymmetric,
                                        "AT2PHASEFIELD",
                                        at2Properties,
                                        "Quad8 Axisymmetric" );
  checkKernelsAreConsistent< 2, 8, 4 >( distortedElementCoordinates( 2, corners, edges ),
                                        Quad8Quad4::SectionType::Axisymmetric,
                                        "AT2PHASEFIELD",
                                        at2Properties,
                                        "Quad8/Quad4 Axisymmetric" );
}

void testComputeDistributedLoadAxisymmetricIntegratesOverTheRing()
{
  checkAxisymmetricPressure< 4 >( ruleOfGCAX4, "GCAX4" );
  checkAxisymmetricPressure< 8 >( ruleOfGCAX8R, "GCAX8R" );
  checkAxisymmetricPressure< 8 >( ruleOfGCAX8, "GCAX8" );
}

// the pressure on a plane element is that of its thickness, not of the ring
void testComputeDistributedLoadPlaneIsScaledByTheThickness()
{
  using ElementType                     = GeneralGradientEnhancedDisplacementFiniteElement< 2, 4 >;
  const std::vector< double > thickness = { 2.5 };
  ElementType                 element( 1, ruleOfGCAX4, ElementType::SectionType::PlaneStrain );
  element.assignNodeCoordinates( ringAwayFromTheAxis.data() );
  element.assignProperty( Marmot::Discretizations::ElementProperties( thickness.data(), 1 ) );
  element.initializeYourself();

  const double    p = 1.5;
  Eigen::VectorXd P = Eigen::VectorXd::Zero( element.getNDofPerElement() ), QTotal = P;
  Eigen::MatrixXd K = Eigen::MatrixXd::Zero( P.size(), P.size() );
  element.computeDistributedLoad( Element::Pressure, P.data(), K.data(), 3, &p, QTotal.data(), 0.0, 1.0 );

  // top face of width 1
  throwExceptionOnFailure( checkIfEqual( sumPerDirection< 4 >( P )( 1 ), -p * 1.0 * thickness[0], 1e-12 ),
                           "GCPE4: the pressure resultant is not that of the thickness." );
}

void testAxisymmetricMassAndBodyForceAreThoseOfTheRing()
{
  checkAxisymmetricMassAndBodyForce< 4 >( ruleOfGCAX4, "GCAX4" );
  checkAxisymmetricMassAndBodyForce< 8 >( ruleOfGCAX8R, "GCAX8R" );
  checkAxisymmetricMassAndBodyForce< 8 >( ruleOfGCAX8, "GCAX8" );
}

void testAxisymmetricEnergyGradients()
{
  const std::vector< double >                    corners = { 1.0, 0.0, 2.0, 0.0, 2.0, 1.0, 1.0, 1.0 };
  const Marmot::Discretizations::MaterialSection damageSection( "ENERGYTANGENTDAMAGEMATERIAL",
                                                                energyTangentDamageProperties.data(),
                                                                static_cast< int >(
                                                                  energyTangentDamageProperties.size() ) );
  const Marmot::Discretizations::MaterialSection rankineSection( "RANKINEGRADIENTSOFTENINGPLASTICITY",
                                                                 rankineGradientSofteningProperties.data(),
                                                                 static_cast< int >(
                                                                   rankineGradientSofteningProperties.size() ) );

  checkEnergyGradients< 2, 4 >( distortedElementCoordinates( 2, corners, {} ),
                                AxisymmetricQuad< 4 >::SectionType::Axisymmetric,
                                damageSection,
                                2e-3,
                                1e-3,
                                0.,
                                "Quad4 Axisymmetric" );
  checkEnergyGradients< 2, 8 >( distortedElementCoordinates( 2, corners, { { 0, 1 }, { 1, 2 }, { 2, 3 }, { 3, 0 } } ),
                                AxisymmetricQuad< 8 >::SectionType::Axisymmetric,
                                damageSection,
                                2e-3,
                                1e-3,
                                0.,
                                "Quad8 Axisymmetric" );
  checkEnergyGradients< 2, 4 >( distortedElementCoordinates( 2, corners, {} ),
                                AxisymmetricQuad< 4 >::SectionType::Axisymmetric,
                                rankineSection,
                                3e-4,
                                3e-5,
                                0.5,
                                "Quad4 Axisymmetric Rankine" );
}

// the only rigid body mode of an axisymmetric element is the axial translation; reduced integration adds one
// hourglass mode to the quad8
void testAxisymmetricZeroEnergyModes()
{
  throwExceptionOnFailure( numberOfZeroEnergyModes< 4 >( ruleOfGCAX4 ) == 1, "GCAX4: one zero energy mode expected." );
  throwExceptionOnFailure( numberOfZeroEnergyModes< 8 >( ruleOfGCAX8 ) == 1, "GCAX8: one zero energy mode expected." );
  throwExceptionOnFailure( numberOfZeroEnergyModes< 8 >( ruleOfGCAX8R ) == 2,
                           "GCAX8R: two zero energy modes expected." );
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
  const std::vector< double > thickness = { 5.0 };
  AxisymmetricQuad< 4 >       element( 1, ruleOfGCAX4, AxisymmetricQuad< 4 >::SectionType::Axisymmetric );
  element.assignNodeCoordinates( ringAwayFromTheAxis.data() );
  element.assignProperty( Marmot::Discretizations::ElementProperties( thickness.data(), 1 ) );
  element.initializeYourself();

  double volume = 0.0;
  for ( const auto& qp : element.qps )
    volume += qp.J0xW;
  throwExceptionOnFailure( checkIfEqual( volume, ringGeometry( ringAwayFromTheAxis ).volume(), 1e-10 ),
                           "GCAX4: the thickness must not scale the ring." );
}

/* The bulk viscosity acts on the volumetric strain including the hoop strain: u_r = s r, u_z = s z is a uniform
 * volumetric strain 3 s, and the viscous work is the viscous stress times 3 s times the ring volume.
 */
void testAxisymmetricBulkViscosityDissipatesVolumetricWork()
{
  const double                timeIncrement = 1.0e-3;
  const std::vector< double > coefficients  = { 0.06, 0.0 };

  for ( const double strainPerAxis : { -1.0e-4, 1.0e-4 } ) {
    const Eigen::VectorXd dQ = displacementField< 4 >(
      ringAwayFromTheAxis,
      [&]( double r, double ) { return strainPerAxis * r; },
      [&]( double, double z ) { return strainPerAxis * z; } );

    const auto internalForce = [&]( bool withBulkViscosity, double& referenceWaveSpeed, double& length ) {
      std::vector< double > stateVars;
      auto                  element = makeAxisymmetricQuad< 4 >( stateVars, ruleOfGCAX4 );
      if ( withBulkViscosity )
        element->assignProperty( "bulk viscosity", coefficients.data(), 2 );

      const Eigen::VectorXd U = Eigen::VectorXd::Zero( dQ.size() );
      Eigen::VectorXd       P = Eigen::VectorXd::Zero( dQ.size() );
      element->computeKernelsExplicit( U.data(), dQ.data(), P.data(), 0.0, timeIncrement );

      const auto& qp     = element->qps[0];
      referenceWaveSpeed = qp.referenceWaveSpeed.value_or( 0.0 );
      length             = qp.smallestElementExtent;
      return P;
    };

    double                waveSpeed = 0.0, length = 0.0, unused = 0.0;
    const Eigen::VectorXd withViscosity    = internalForce( true, waveSpeed, length );
    const Eigen::VectorXd withoutViscosity = internalForce( false, unused, unused );
    throwExceptionOnFailure( waveSpeed > 0.0, "GCAX4: the bulk viscosity was not evaluated." );

    BulkViscosity::Coefficients bulkViscosity;
    bulkViscosity.linear             = coefficients[0];
    const double volumetricStrain    = 3.0 * strainPerAxis;
    const double expectedViscousWork = BulkViscosity::viscousStressFromIncrement( volumetricStrain,
                                                                                  timeIncrement,
                                                                                  axisymmetricDensity,
                                                                                  waveSpeed,
                                                                                  length,
                                                                                  bulkViscosity ) *
                                       volumetricStrain * ringGeometry( ringAwayFromTheAxis ).volume();
    const double viscousWork = ( withViscosity - withoutViscosity ).dot( dQ );

    throwExceptionOnFailure( checkIfEqual( viscousWork, expectedViscousWork, 1e-12 * std::abs( expectedViscousWork ) ),
                             "GCAX4: the viscous internal force does not match the bulk viscosity work of the ring." );
  }
}

namespace {
  // the Gauss rules of the registered 1D elements
  constexpr Quadrature::QuadratureRule ruleOfGC1D2  = Quadrature::gaussExactToDegree( 2 );
  constexpr Quadrature::QuadratureRule ruleOfGC1D3  = Quadrature::gaussExactToDegree( 4 );
  constexpr Quadrature::QuadratureRule ruleOfGC1D3R = Quadrature::gaussExactToDegree( 3 );

  template < int nNodes >
  using Bar = GeneralGradientEnhancedDisplacementFiniteElement< 1, nNodes >;

  // bars on x in [1, 3]: straight (midside node at the center) and with the midside node off the center; the elements
  // keep a view on the coordinates
  const std::vector< double > bar2Coordinates          = { 1.0, 3.0 };
  const std::vector< double > bar3Coordinates          = { 1.0, 3.0, 2.0 };
  const std::vector< double > distortedBar3Coordinates = { 1.0, 3.0, 2.3 };
  constexpr double            barLength                = 2.0;
  constexpr double            barCrossSection          = 2.5;

  template < int nNodes >
  const std::vector< double >& straightBarCoordinates()
  {
    return nNodes == 2 ? bar2Coordinates : bar3Coordinates;
  }

  template < int nNodes >
  const std::vector< double >& distortedBarCoordinates()
  {
    return nNodes == 2 ? bar2Coordinates : distortedBar3Coordinates;
  }

  // gradient-enhanced bar, by default with the damage material of the axisymmetric tests (linear elastic as long as
  // the non-local field is zero)
  template < int nNodes >
  std::unique_ptr< Bar< nNodes > > makeBar(
    std::vector< double >&       stateVars,
    Quadrature::QuadratureRule   quadratureRule,
    const std::vector< double >& coordinates,
    const std::string&           materialName       = "ENERGYTANGENTDAMAGEMATERIAL",
    const std::vector< double >& materialProperties = axisymmetricDamageProperties )
  {
    auto element = std::make_unique< Bar< nNodes > >( 1, quadratureRule, Bar< nNodes >::SectionType::UniaxialStress );
    element->assignNodeCoordinates( coordinates.data() );

    static const std::vector< double > crossSection = { barCrossSection };
    element->assignProperty( Marmot::Discretizations::ElementProperties( crossSection.data(), 1 ) );
    element->assignProperty(
      Marmot::Discretizations::MaterialSection( materialName,
                                                materialProperties.data(),
                                                static_cast< int >( materialProperties.size() ) ) );

    stateVars.assign( element->getNumberOfRequiredStateVars(), 0.0 );
    element->assignStateVars( stateVars.data(), static_cast< int >( stateVars.size() ) );
    element->initializeYourself();
    return element;
  }

  // true if constructing the element, or its initializeYourself() with the cross section, throws std::invalid_argument
  template < int nDim, int nNodes >
  bool rejects( typename GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes >::SectionType sectionType,
                const std::vector< double >& crossSection = { 1.0 } )
  {
    try {
      GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes > element( 1, ruleOfGC1D2, sectionType );
      if constexpr ( nDim == 1 ) {
        element.assignNodeCoordinates( bar2Coordinates.data() );
        element.assignProperty(
          Marmot::Discretizations::ElementProperties( crossSection.data(),
                                                      static_cast< int >( crossSection.size() ) ) );
        element.initializeYourself();
      }
    }
    catch ( const std::invalid_argument& ) {
      return true;
    }
    return false;
  }

  // u = a x and a zero non-local field: sigma_11 = E a in every quadrature point and the end forces -+ E a A, whatever
  // Poisson's ratio
  template < int nNodes >
  void checkUniaxialStressOfAHomogeneousStrain( Quadrature::QuadratureRule   quadratureRule,
                                                const std::vector< double >& coordinates,
                                                const std::string&           name )
  {
    const double a = 1e-3;
    for ( const double nu : { 0.2, 0.45 } ) {
      std::vector< double > properties = axisymmetricDamageProperties;
      properties[1]                    = nu;
      std::vector< double > stateVars;
      auto                  element = makeBar< nNodes >( stateVars,
                                        quadratureRule,
                                        coordinates,
                                        "ENERGYTANGENTDAMAGEMATERIAL",
                                        properties );

      Eigen::VectorXd Q = Eigen::VectorXd::Zero( 2 * nNodes );
      for ( int i = 0; i < nNodes; i++ )
        Q[i] = a * coordinates[i];
      const Eigen::VectorXd P = residualFromTheVirginState( *element, stateVars, Q );

      const double                 E              = axisymmetricYoungsModulus;
      const Marmot::Math::Vector6d expectedStress = ( Marmot::Math::Vector6d() << E * a, 0., 0., 0., 0., 0. )
                                                      .finished();
      for ( int i = 0; i < element->getNumberOfQuadraturePoints(); i++ ) {
        const Eigen::Map< const Marmot::Math::Vector6d > stress( element->getStateView( "stress", i ).stateLocation );
        throwExceptionOnFailure( ( stress - expectedStress ).cwiseAbs().maxCoeff() < 1e-9 * E * a,
                                 name + ": the stress of a homogeneous strain is not uniaxial, E a." );
      }

      Eigen::VectorXd expectedForce = Eigen::VectorXd::Zero( nNodes );
      expectedForce[0]              = -E * a * barCrossSection;
      expectedForce[1]              = E * a * barCrossSection;
      throwExceptionOnFailure( ( P.head( nNodes ) - expectedForce ).cwiseAbs().maxCoeff() <
                                 1e-9 * E * a * barCrossSection,
                               name + ": the nodal forces are not those of the uniaxial stress E a." );

      double internalEnergy = 0.0;
      element->computeInternalEnergy( internalEnergy );
      throwExceptionOnFailure( checkIfEqual( internalEnergy, 0.5 * E * a * a * barCrossSection * barLength, 1e-12 ),
                               name + ": the internal energy is not 1/2 E a^2 A L." );
    }
  }

  /* The Helmholtz equation of the non-local field is integrated over the cross section. For a field K = alpha + beta x
   * without displacement (so that the local driving variable is zero), the shape functions sum to one and reproduce x,
   * so sum_i fK_i = A int K dx and sum_i x_i fK_i = A int ( x K + c beta ) dx.
   */
  template < int nNodes >
  void checkUniaxialStressNonlocalResidual( Quadrature::QuadratureRule quadratureRule, const std::string& name )
  {
    const double                 alpha = 0.7, beta = -0.4, c = axisymmetricGradientCoeff;
    const std::vector< double >& x = straightBarCoordinates< nNodes >();
    std::vector< double >        stateVars;
    auto                         element = makeBar< nNodes >( stateVars, quadratureRule, x );

    Eigen::VectorXd Q = Eigen::VectorXd::Zero( 2 * nNodes );
    for ( int i = 0; i < nNodes; i++ )
      Q[nNodes + i] = alpha + beta * x[i];
    const Eigen::VectorXd fK = residualFromTheVirginState( *element, stateVars, Q ).tail( nNodes );

    double firstMoment = 0.0;
    for ( int i = 0; i < nNodes; i++ )
      firstMoment += x[i] * fK[i];

    // int x^n dx over [1, 3]
    const auto moment = []( int n ) { return ( std::pow( 3.0, n + 1 ) - 1.0 ) / ( n + 1 ); };
    throwExceptionOnFailure( checkIfEqual( fK.sum(),
                                           barCrossSection * ( alpha * moment( 0 ) + beta * moment( 1 ) ),
                                           1e-12 ),
                             name + ": the reaction term of the non-local residual is not that of the cross section." );
    throwExceptionOnFailure( checkIfEqual( firstMoment,
                                           barCrossSection *
                                             ( alpha * moment( 1 ) + beta * moment( 2 ) + c * beta * moment( 0 ) ),
                                           1e-12 ),
                             name + ": the gradient term of the non-local residual is not that of the cross section." );
  }

  // consistent and lumped mass rho A L, and the body force f A L
  template < int nNodes >
  void checkUniaxialStressMassAndBodyForce( Quadrature::QuadratureRule quadratureRule, const std::string& name )
  {
    std::vector< double > stateVars;
    auto                  element = makeBar< nNodes >( stateVars, quadratureRule, distortedBarCoordinates< nNodes >() );
    const int             nDof    = element->getNDofPerElement();
    const double          mass    = axisymmetricDensity * barCrossSection * barLength;

    Eigen::MatrixXd M = Eigen::MatrixXd::Zero( nDof, nDof );
    element->computeConsistentInertia( M.data() );
    throwExceptionOnFailure( checkIfEqual( M.topLeftCorner( nNodes, nNodes ).sum(), mass, 1e-10 ),
                             name + ": the consistent mass is not rho A L." );

    Eigen::VectorXd lumped = Eigen::VectorXd::Zero( nDof );
    element->computeLumpedInertia( lumped.data() );
    throwExceptionOnFailure( checkIfEqual( lumped.head( nNodes ).sum(), mass, 1e-10 ) &&
                               ( lumped.head( nNodes ).array() > 0.0 ).all(),
                             name + ": the lumped mass is not positive or not rho A L." );

    const double    f = -9.81;
    Eigen::VectorXd P = Eigen::VectorXd::Zero( nDof ), QTotal = Eigen::VectorXd::Zero( nDof );
    element->computeBodyForce( P.data(), M.data(), &f, QTotal.data(), 0.0, 1.0 );
    throwExceptionOnFailure( checkIfEqual( P.head( nNodes ).sum(), f * barCrossSection * barLength, 1e-10 ) &&
                               P.tail( nNodes ).isZero( 0.0 ),
                             name + ": the body force resultant is not f A L." );
  }

  // an axial strain of about 3e-4, beyond the yield strain 1e-4 of the Rankine material, and a non-local field of about
  // 1e-4, both slightly perturbed
  Eigen::VectorXd tensileIncrementOfABar( const std::vector< double >& coordinates )
  {
    const int       nNodes = static_cast< int >( coordinates.size() );
    Eigen::VectorXd Q( 2 * nNodes );
    for ( int i = 0; i < nNodes; i++ ) {
      Q[i]          = 3e-4 * coordinates[i] + 2e-5 * std::sin( 1.1 * ( i + 1 ) );
      Q[nNodes + i] = 1e-4 * ( 1.0 + 0.3 * std::sin( 1.7 * ( i + 1 ) ) );
    }
    return Q;
  }

  // number of zero eigenvalues of the undamaged displacement block
  template < int nNodes >
  int numberOfZeroEnergyModesOfABar( Quadrature::QuadratureRule quadratureRule )
  {
    std::vector< double > stateVars;
    auto                  element = makeBar< nNodes >( stateVars, quadratureRule, straightBarCoordinates< nNodes >() );

    Eigen::MatrixXd K;
    residualFromTheVirginState( *element, stateVars, Eigen::VectorXd::Zero( element->getNDofPerElement() ), &K );
    const Eigen::VectorXd
      eigenvalues = Eigen::SelfAdjointEigenSolver< Eigen::MatrixXd >( K.topLeftCorner( nNodes, nNodes ) ).eigenvalues();
    return static_cast< int >( ( eigenvalues.array().abs() < 1e-10 * eigenvalues.cwiseAbs().maxCoeff() ).count() );
  }
} // namespace

void testUniaxialStressElementsAreRegistered()
{
  for ( const auto& [name, nNodes, nQuadraturePoints, shape] : { std::make_tuple( "GC1D2", 2, 2, "bar2" ),
                                                                 std::make_tuple( "GC1D3", 3, 3, "bar3" ),
                                                                 std::make_tuple( "GC1D3R", 3, 2, "bar3" ) } ) {
    const std::string          elementName( name );
    std::unique_ptr< Element > element( Marmot::Registry::ElementFactory::createElement( elementName, 1 ) );
    throwExceptionOnFailure( element->getNNodes() == nNodes && element->getNSpatialDimensions() == 1,
                             elementName + ": number of nodes or dimensions." );
    throwExceptionOnFailure( element->getNDofPerElement() == 2 * nNodes,
                             elementName + ": one displacement and one non-local field per node." );
    throwExceptionOnFailure( element->getNumberOfQuadraturePoints() == nQuadraturePoints,
                             elementName + ": number of quadrature points." );
    throwExceptionOnFailure( element->getElementShape() == shape, elementName + ": element shape." );
    throwExceptionOnFailure( element->getNodeFields()[0] ==
                               std::vector< std::string >{ "displacement", "nonlocal damage" },
                             elementName + ": node fields." );

    int section = -1;
    if ( const auto* bar2 = dynamic_cast< Bar< 2 >* >( element.get() ) )
      section = bar2->sectionType;
    else if ( const auto* bar3 = dynamic_cast< Bar< 3 >* >( element.get() ) )
      section = bar3->sectionType;
    throwExceptionOnFailure( section == Bar< 2 >::SectionType::UniaxialStress,
                             elementName + ": the section must be uniaxial stress." );
  }
}

// 1D elements and the uniaxial stress section go together; a 1D element needs a positive cross section
void testUniaxialStressSectionIsChecked()
{
  throwExceptionOnFailure( !rejects< 1, 2 >( Bar< 2 >::UniaxialStress ),
                           "a bar must accept the uniaxial stress section." );
  throwExceptionOnFailure( rejects< 1, 2 >( Bar< 2 >::PlaneStrain ), "a bar must reject the plane strain section." );
  throwExceptionOnFailure( rejects< 1, 2 >( Bar< 2 >::Solid ), "a bar must reject the solid section." );
  throwExceptionOnFailure( rejects< 2, 4 >( GeneralGradientEnhancedDisplacementFiniteElement< 2, 4 >::UniaxialStress ),
                           "a 2D element must reject the uniaxial stress section." );
  throwExceptionOnFailure( rejects< 3, 8 >( GeneralGradientEnhancedDisplacementFiniteElement< 3, 8 >::UniaxialStress ),
                           "a 3D element must reject the uniaxial stress section." );

  throwExceptionOnFailure( rejects< 1, 2 >( Bar< 2 >::UniaxialStress, {} ),
                           "a bar must reject a missing cross section." );
  throwExceptionOnFailure( rejects< 1, 2 >( Bar< 2 >::UniaxialStress, { 0.0 } ),
                           "a bar must reject a zero cross section." );
  throwExceptionOnFailure( rejects< 1, 2 >( Bar< 2 >::UniaxialStress, { -1.0 } ),
                           "a bar must reject a negative cross section." );
  throwExceptionOnFailure( rejects< 1, 2 >( Bar< 2 >::UniaxialStress, { std::numeric_limits< double >::quiet_NaN() } ),
                           "a bar must reject a cross section that is not a number." );
}

void testUniaxialStressReproducesAHomogeneousStrain()
{
  checkUniaxialStressOfAHomogeneousStrain< 2 >( ruleOfGC1D2, bar2Coordinates, "GC1D2" );
  checkUniaxialStressOfAHomogeneousStrain< 3 >( ruleOfGC1D3, distortedBar3Coordinates, "GC1D3" );
  checkUniaxialStressOfAHomogeneousStrain< 3 >( ruleOfGC1D3R, distortedBar3Coordinates, "GC1D3R" );
}

void testUniaxialStressNonlocalResidualIsIntegratedOverTheCrossSection()
{
  checkUniaxialStressNonlocalResidual< 2 >( ruleOfGC1D2, "GC1D2" );
  checkUniaxialStressNonlocalResidual< 3 >( ruleOfGC1D3, "GC1D3" );
  checkUniaxialStressNonlocalResidual< 3 >( ruleOfGC1D3R, "GC1D3R" );
}

/* Rankine gradient softening plasticity in a plastic uniaxial stress state: the lateral stresses depend on the
 * non-local field and the local driving variable on the lateral strains, so the coupling blocks need the condensation
 * of the free strains.
 */
void testUniaxialStressTangentMatchesNumericalDifferentiation()
{
  using GradientEnhancedMaterial = Marmot::Materials::MaterialGradientEnhancedHypoElastic< 1 >;
  using namespace ContinuumMechanics::ReducedStress;

  const std::unique_ptr< GradientEnhancedMaterial > material(
    Marmot::Registry::MaterialGradientEnhancedHypoElasticFactory<
      1 >::createMaterial( "RANKINEGRADIENTSOFTENINGPLASTICITY",
                           rankineGradientSofteningProperties.data(),
                           static_cast< int >( rankineGradientSofteningProperties.size() ),
                           1 ) );
  std::vector< double >                     stateVars( material->getNumberOfRequiredStateVars(), 0.0 );
  GradientEnhancedMaterial::response        res{ Marmot::Math::Vector6d::Zero(), {}, {}, stateVars.data(), 0., 0. };
  GradientEnhancedMaterial::tangents        tan;
  const GradientEnhancedMaterial::increment inc{ ( Marmot::Math::Vector6d() << 3e-4, 0., 0., 0., 0., 0. ).finished(),
                                                 Eigen::Vector< double, 1 >::Constant( 1e-4 ),
                                                 Eigen::Vector< double, 1 >::Constant( 1e-4 ),
                                                 0.,
                                                 1. };
  material->computeUniaxialStress( res, tan, inc );
  throwExceptionOnFailure( res.dissipation > 0. &&
                             std::abs( tan.dStressddK( 1, 0 ) ) > 1e-2 * tan.dStressddK.cwiseAbs().maxCoeff() &&
                             std::abs( tan.dKLocalddStrain( 0, 1 ) ) > 1e-2 * tan.dKLocalddStrain.cwiseAbs().maxCoeff(),
                           "the uniaxial stress coupling terms vanish, so the test would not see the condensation" );
  throwExceptionOnFailure( res.stress.tail( 5 ).cwiseAbs().maxCoeff() <= 1e-12 * std::abs( res.stress( 0 ) ),
                           "the Rankine material is not in uniaxial stress" );

  std::vector< double > elementStateVars;
  auto                  bar2 = makeBar< 2 >( elementStateVars,
                            ruleOfGC1D2,
                            bar2Coordinates,
                            "RANKINEGRADIENTSOFTENINGPLASTICITY",
                            rankineGradientSofteningProperties );
  checkTangentInAPlasticState( *bar2, elementStateVars, "GC1D2", tensileIncrementOfABar( bar2Coordinates ) );
  auto bar3 = makeBar< 3 >( elementStateVars,
                            ruleOfGC1D3,
                            distortedBar3Coordinates,
                            "RANKINEGRADIENTSOFTENINGPLASTICITY",
                            rankineGradientSofteningProperties );
  checkTangentInAPlasticState( *bar3, elementStateVars, "GC1D3", tensileIncrementOfABar( distortedBar3Coordinates ) );
  auto bar3R = makeBar< 3 >( elementStateVars,
                             ruleOfGC1D3R,
                             distortedBar3Coordinates,
                             "RANKINEGRADIENTSOFTENINGPLASTICITY",
                             rankineGradientSofteningProperties );
  checkTangentInAPlasticState( *bar3R, elementStateVars, "GC1D3R", tensileIncrementOfABar( distortedBar3Coordinates ) );
}

// explicit and implicit residual and the stiffness, for equal and mixed order, with a field dependent coefficient and
// with normal - shear coupling, where all five free strains follow the axial strain and the non-local field
void testUniaxialStressKernelsAreConsistent()
{
  const std::vector< double > bar3 = distortedElementCoordinates( 1, bar2Coordinates, { { 0, 1 } } );

  checkKernelsAreConsistent< 1, 2, 2 >( distortedElementCoordinates( 1, bar2Coordinates, {} ),
                                        Bar< 2 >::SectionType::UniaxialStress,
                                        "VARIABLEGRADIENTCOEFFICIENTMATERIAL",
                                        variableCoefficientProperties,
                                        "Bar2 UniaxialStress" );
  checkKernelsAreConsistent< 1, 3, 3 >( bar3,
                                        Bar< 3 >::SectionType::UniaxialStress,
                                        "AT2PHASEFIELD",
                                        at2Properties,
                                        "Bar3 UniaxialStress" );
  checkKernelsAreConsistent< 1, 3, 2 >( bar3,
                                        GeneralGradientEnhancedDisplacementFiniteElement< 1, 3, 1, 2 >::SectionType::
                                          UniaxialStress,
                                        "AT2PHASEFIELD",
                                        at2Properties,
                                        "Bar3/Bar2 UniaxialStress" );
  checkKernelsAreConsistent< 1, 3, 3 >( bar3,
                                        Bar< 3 >::SectionType::UniaxialStress,
                                        "COUPLEDENERGYTANGENTDAMAGEMATERIAL",
                                        energyTangentDamageProperties,
                                        "Bar3 UniaxialStress normal - shear coupling" );
}

void testUniaxialStressEnergyGradients()
{
  const std::vector< double >                    bar3 = distortedElementCoordinates( 1, bar2Coordinates, { { 0, 1 } } );
  const Marmot::Discretizations::MaterialSection damageSection( "ENERGYTANGENTDAMAGEMATERIAL",
                                                                energyTangentDamageProperties.data(),
                                                                static_cast< int >(
                                                                  energyTangentDamageProperties.size() ) );
  const Marmot::Discretizations::MaterialSection coupledDamageSection( "COUPLEDENERGYTANGENTDAMAGEMATERIAL",
                                                                       energyTangentDamageProperties.data(),
                                                                       static_cast< int >(
                                                                         energyTangentDamageProperties.size() ) );
  const Marmot::Discretizations::MaterialSection rankineSection( "RANKINEGRADIENTSOFTENINGPLASTICITY",
                                                                 rankineGradientSofteningProperties.data(),
                                                                 static_cast< int >(
                                                                   rankineGradientSofteningProperties.size() ) );

  checkEnergyGradients< 1, 2 >( distortedElementCoordinates( 1, bar2Coordinates, {} ),
                                Bar< 2 >::SectionType::UniaxialStress,
                                damageSection,
                                2e-3,
                                1e-3,
                                0.,
                                "Bar2 UniaxialStress" );
  checkEnergyGradients< 1, 3 >( bar3,
                                Bar< 3 >::SectionType::UniaxialStress,
                                coupledDamageSection,
                                2e-3,
                                1e-3,
                                0.,
                                "Bar3 UniaxialStress normal - shear coupling" );
  checkEnergyGradients< 1, 3 >( bar3,
                                Bar< 3 >::SectionType::UniaxialStress,
                                rankineSection,
                                3e-4,
                                3e-5,
                                0.5,
                                "Bar3 UniaxialStress Rankine" );
}

/* The lateral derivatives of the energies, which the element condenses in uniaxial stress, do not vanish for Rankine
 * gradient softening plasticity in a plastic uniaxial stress state, and the variant with energy tangents gives the
 * update of computeUniaxialStress().
 */
void testUniaxialStressEnergyTangentsHaveLateralComponents()
{
  using GradientEnhancedMaterial = Marmot::Materials::MaterialGradientEnhancedHypoElastic< 1 >;
  using Provider                 = Marmot::Materials::GradientEnhancedHypoElasticEnergyTangentProvider< 1 >;

  const std::unique_ptr< GradientEnhancedMaterial > material(
    Marmot::Registry::MaterialGradientEnhancedHypoElasticFactory<
      1 >::createMaterial( "RANKINEGRADIENTSOFTENINGPLASTICITY",
                           rankineGradientSofteningProperties.data(),
                           static_cast< int >( rankineGradientSofteningProperties.size() ),
                           1 ) );
  const auto* provider = dynamic_cast< const Provider* >( material.get() );

  const GradientEnhancedMaterial::increment inc{ ( Marmot::Math::Vector6d() << 3e-4, 0., 0., 0., 0., 0. ).finished(),
                                                 Eigen::Vector< double, 1 >::Constant( 1e-4 ),
                                                 Eigen::Vector< double, 1 >::Constant( 1e-4 ),
                                                 0.,
                                                 1. };

  std::vector< double >              stateVarsPlain( material->getNumberOfRequiredStateVars(), 0.0 );
  std::vector< double >              stateVarsWith = stateVarsPlain;
  GradientEnhancedMaterial::response plain{ Marmot::Math::Vector6d::Zero(), {}, {}, stateVarsPlain.data(), 0., 0. };
  GradientEnhancedMaterial::response with{ Marmot::Math::Vector6d::Zero(), {}, {}, stateVarsWith.data(), 0., 0. };
  GradientEnhancedMaterial::tangents tanPlain, tanWith;
  Provider::energyTangents           energyTan;
  material->computeUniaxialStress( plain, tanPlain, inc );
  provider->computeUniaxialStressWithEnergyTangents( with, tanWith, inc, energyTan );

  throwExceptionOnFailure( with.stress == plain.stress && with.KLocal == plain.KLocal &&
                             with.dissipation == plain.dissipation && stateVarsWith == stateVarsPlain &&
                             tanWith.dStressddStrain == tanPlain.dStressddStrain,
                           "the uniaxial stress update depends on the energy tangents" );
  throwExceptionOnFailure( with.dissipation > 0. &&
                             std::abs( energyTan.dDissipation_dStrain( 1 ) ) >
                               1e-2 * energyTan.dDissipation_dStrain.cwiseAbs().maxCoeff() &&
                             std::abs( energyTan.dElasticEnergyDensity_dStrain( 1 ) ) >
                               1e-2 * energyTan.dElasticEnergyDensity_dStrain.cwiseAbs().maxCoeff(),
                           "the lateral energy tangents vanish, so the uniaxial stress energy gradient test would not "
                           "see their condensation" );
}

void testUniaxialStressMassAndBodyForce()
{
  checkUniaxialStressMassAndBodyForce< 2 >( ruleOfGC1D2, "GC1D2" );
  checkUniaxialStressMassAndBodyForce< 3 >( ruleOfGC1D3, "GC1D3" );
  checkUniaxialStressMassAndBodyForce< 3 >( ruleOfGC1D3R, "GC1D3R" );
}

// the only zero energy mode of a bar is the axial translation, also with the reduced rule of GC1D3R
void testUniaxialStressZeroEnergyModes()
{
  throwExceptionOnFailure( numberOfZeroEnergyModesOfABar< 2 >( ruleOfGC1D2 ) == 1,
                           "GC1D2: one zero energy mode expected." );
  throwExceptionOnFailure( numberOfZeroEnergyModesOfABar< 3 >( ruleOfGC1D3 ) == 1,
                           "GC1D3: one zero energy mode expected." );
  throwExceptionOnFailure( numberOfZeroEnergyModesOfABar< 3 >( ruleOfGC1D3R ) == 1,
                           "GC1D3R: one zero energy mode expected." );
}

// the material is initialized in 1D as well; a geostatic stress, which needs the vertical coordinate x_2, is rejected
void testUniaxialStressInitialConditions()
{
  std::vector< double > stateVars;
  auto                  element = makeBar< 2 >( stateVars, ruleOfGC1D2, bar2Coordinates );

  auto& materialStateVars = element->qps[0].managedStateVars->materialStateVars;
  materialStateVars( 0 )  = 1.0;
  element->setInitialConditions( Element::MarmotMaterialInitialization, nullptr );
  throwExceptionOnFailure( materialStateVars.isZero( 0.0 ), "GC1D2: the material was not initialized." );

  const std::vector< double > geostatic = { -1.0, 0.0, -2.0, 1.0, 0.5, 0.5 };
  bool                        threw     = false;
  try {
    element->setInitialConditions( Element::GeostaticStress, geostatic.data() );
  }
  catch ( const std::invalid_argument& ) {
    threw = true;
  }
  throwExceptionOnFailure( threw, "GC1D2: a geostatic stress must be rejected." );
}

/* The critical time step of a linear elastic GC1D2 is that of the bar, L / c with the lumped mass, but with the P-wave
 * speed sqrt( M / rho ) of the 3D tangent rather than the bar speed sqrt( E / rho ), which is on the safe side.
 */
void testUniaxialStressCriticalTimeStep()
{
  std::vector< double > stateVars;
  auto                  element = makeBar< 2 >( stateVars, ruleOfGC1D2, bar2Coordinates );

  const double E = axisymmetricYoungsModulus, nu = axisymmetricPoissonsRatio;
  const double pWaveModulus = E * ( 1 - nu ) / ( ( 1 + nu ) * ( 1 - 2 * nu ) );

  double                criticalTimeStep = 0.0;
  const Eigen::VectorXd QTotal           = Eigen::VectorXd::Zero( element->getNDofPerElement() );
  element->computeCriticalTimeStepForExplicitDynamics( criticalTimeStep, QTotal.data() );
  throwExceptionOnFailure( checkIfEqual( criticalTimeStep,
                                         barLength * std::sqrt( axisymmetricDensity / pWaveModulus ),
                                         1e-12 ),
                           "GC1D2: the critical time step is not L / sqrt( M / rho )." );
}

/* The bulk viscosity acts on the axial strain: the viscous work is the viscous stress times the axial strain times the
 * volume A L.
 */
void testUniaxialStressBulkViscosityDissipatesAxialWork()
{
  const double                timeIncrement = 1.0e-3;
  const std::vector< double > coefficients  = { 0.06, 0.0 };

  for ( const double strain : { -1.0e-4, 1.0e-4 } ) {
    Eigen::VectorXd dQ = Eigen::VectorXd::Zero( 4 );
    dQ[0]              = strain * bar2Coordinates[0];
    dQ[1]              = strain * bar2Coordinates[1];

    const auto internalForce = [&]( bool withBulkViscosity, double& referenceWaveSpeed, double& length ) {
      std::vector< double > stateVars;
      auto                  element = makeBar< 2 >( stateVars, ruleOfGC1D2, bar2Coordinates );
      if ( withBulkViscosity )
        element->assignProperty( "bulk viscosity", coefficients.data(), 2 );

      const Eigen::VectorXd U = Eigen::VectorXd::Zero( dQ.size() );
      Eigen::VectorXd       P = Eigen::VectorXd::Zero( dQ.size() );
      element->computeKernelsExplicit( U.data(), dQ.data(), P.data(), 0.0, timeIncrement );

      const auto& qp     = element->qps[0];
      referenceWaveSpeed = qp.referenceWaveSpeed.value_or( 0.0 );
      length             = qp.smallestElementExtent;
      return P;
    };

    double                waveSpeed = 0.0, length = 0.0, unused = 0.0;
    const Eigen::VectorXd withViscosity    = internalForce( true, waveSpeed, length );
    const Eigen::VectorXd withoutViscosity = internalForce( false, unused, unused );
    throwExceptionOnFailure( waveSpeed > 0.0, "GC1D2: the bulk viscosity was not evaluated." );

    BulkViscosity::Coefficients bulkViscosity;
    bulkViscosity.linear             = coefficients[0];
    const double expectedViscousWork = BulkViscosity::viscousStressFromIncrement( strain,
                                                                                  timeIncrement,
                                                                                  axisymmetricDensity,
                                                                                  waveSpeed,
                                                                                  length,
                                                                                  bulkViscosity ) *
                                       strain * barCrossSection * barLength;
    const double viscousWork = ( withViscosity - withoutViscosity ).dot( dQ );

    throwExceptionOnFailure( checkIfEqual( viscousWork, expectedViscousWork, 1e-12 * std::abs( expectedViscousWork ) ),
                             "GC1D2: the viscous internal force does not match the bulk viscosity work of the bar." );
  }
}

// a bar has no faces with a normal for a pressure: apply nodal forces instead
void testUniaxialStressRejectsDistributedLoads()
{
  std::vector< double > stateVars;
  auto                  element = makeBar< 2 >( stateVars, ruleOfGC1D2, bar2Coordinates );

  const double    p = 1.0;
  Eigen::VectorXd P = Eigen::VectorXd::Zero( 4 ), QTotal = P;
  Eigen::MatrixXd K     = Eigen::MatrixXd::Zero( 4, 4 );
  bool            threw = false;
  try {
    element->computeDistributedLoad( Element::Pressure, P.data(), K.data(), 1, &p, QTotal.data(), 0.0, 1.0 );
  }
  catch ( const std::invalid_argument& ) {
    threw = true;
  }
  throwExceptionOnFailure( threw, "GC1D2: a pressure must be rejected." );
}

int main()
{
  auto tests = std::vector< std::function< void() > >{
    testCenterAndCharacteristicLengthOfLinearSimplices,
    testBasicPropertiesQuad4PlaneStress,
    testBasicPropertiesQuad8PlaneStrain,
    testBasicPropertiesHex8Solid,
    testDofIndicesPermutationPatternQuad4,
    testDofIndicesPermutationPatternQuad4TwoNonlocalVars,
    testNodeFieldsOneNonlocalVar,
    testCoordinatesAtCenter,
    testCoordinatesAtQuadraturePoints,
    testLumpedInertiaQuad8Gauss3x3MatchesAnalyticValues,
    testLumpedInertiaQuad8Gauss2x2MatchesAnalyticValues,
    testLumpedInertiaHexa20Gauss3x3x3MatchesAnalyticValues,
    testLumpedInertiaHexa20Gauss2x2x2MatchesAnalyticValues,
    testNonlocalMicroInertiaIsZeroUnlessAssigned,
    testNonlocalMicroInertiaSumsToMicroInertiaTimesVolume,
    testRetiredNonlocalMicroInertiaElementPropertyIsRejected,
    testBulkViscosityDamageDegradationIsValidated,
    testNonlocalCriticalTimeStepScalesWithSqrtOfMicroInertia,
    testNonlocalCriticalTimeStepScalesLinearlyWithElementSize,
    testNonlocalViscosityLowersTheCriticalTimeStep,
    testTinyMicroInertiaIsNotTreatedAsAbsent,
    testBulkViscosityDegradesWithTheNonlocalField,
    testBulkViscosityIsUndegradedByDefault,
    testBulkViscosityDegradationAsksForTheWaveSpeedOncePerQuadraturePointPerIncrement,
    testBulkViscosityReferenceWaveSpeedOfZeroIsCachedToo,
    testWaveSpeedOverrideCheckAcceptsTheClosedFormAndRejectsAnOverrideThatIgnoresTheField,
    testRejectedPropertyAssignmentLeavesTheElementUnchanged,
    testNodeFieldsTwoNonlocalVars,
    testComputeKernelsPlaneStrainTangentMatchesNumericalDifferentiation,
    testComputeKernelsPlaneStressTangentMatchesNumericalDifferentiation,
    testComputeKernelsPlaneStressTangentWithNormalShearCoupling,
    testComputeKernelsSolid3DTangentMatchesNumericalDifferentiation,
    testComputeKernelsThrowsForMismatchedSectionType,
    testComputeKernelsExplicitMatchesImplicitResidual,
    testComputeKernelsExplicitMatchesImplicitResidualPlaneStress,
    testComputeKernelsExplicitMatchesImplicitResidualSolid3D,
    testComputeKernelsExplicitThrowsForMismatchedSectionType,
    testMixedOrderQuad8Quad4PlaneStrain,
    testMixedOrderHexa20Hexa8Solid,
    testFieldDependentGradientCoefficientHexa8,
    testFieldDependentGradientCoefficientHexa20Hexa8,
    testFieldDependentGradientCoefficientQuad4PlaneStrain,
    testPlaneStressCouplingTangentsMatchNumericalDifferentiation,
    testSetInitialConditionsGeostaticStressAssignsInterpolatedStress,
    testSetInitialConditionsMaterialInitializationDoesNotThrow,
    testSetInitialConditionsRejectsUnsupportedStateTypes,
    testComputeConsistentInertiaConservesTotalMassAndMicroInertia,
    testConsistentInertiaHexa20IsIndependentOfTheElementRule,
    testComputeBodyForceConservesTotalForcePerDirection,
    testCriticalTimeStepBoundsTheStableIncrementOfTheElement,
    testComputeInternalEnergyMatchesSumOverQuadraturePoints,
    testGetStateViewVariants,
    testComputeDistributedLoadThrowsForUnhandledLoadType,
    testEnergyGradients,
    testPlaneStressEnergyTangentsHaveOutOfPlaneComponents,
    testEnergyGradientOutputIsRejectedWithoutSupport,
    testAxisymmetricElementsAreRegistered,
    testComputeKernelsAxisymmetricTangentMatchesNumericalDifferentiation,
    testComputeKernelsAxisymmetricReproducesUniformStrainField,
    testComputeKernelsAxisymmetricReproducesShearField,
    testAxisymmetricNonlocalResidualIsIntegratedOverTheRing,
    testAxisymmetricKernelsAreConsistent,
    testComputeDistributedLoadAxisymmetricIntegratesOverTheRing,
    testComputeDistributedLoadPlaneIsScaledByTheThickness,
    testAxisymmetricMassAndBodyForceAreThoseOfTheRing,
    testAxisymmetricEnergyGradients,
    testAxisymmetricZeroEnergyModes,
    testAxisymmetricElementsRejectNegativeRadii,
    testAxisymmetricElementsIgnoreTheThickness,
    testAxisymmetricBulkViscosityDissipatesVolumetricWork,
    testUniaxialStressElementsAreRegistered,
    testUniaxialStressSectionIsChecked,
    testUniaxialStressReproducesAHomogeneousStrain,
    testUniaxialStressNonlocalResidualIsIntegratedOverTheCrossSection,
    testUniaxialStressTangentMatchesNumericalDifferentiation,
    testUniaxialStressKernelsAreConsistent,
    testUniaxialStressEnergyGradients,
    testUniaxialStressEnergyTangentsHaveLateralComponents,
    testUniaxialStressMassAndBodyForce,
    testUniaxialStressZeroEnergyModes,
    testUniaxialStressInitialConditions,
    testUniaxialStressCriticalTimeStep,
    testUniaxialStressBulkViscosityDissipatesAxialWork,
    testUniaxialStressRejectsDistributedLoads,
  };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
