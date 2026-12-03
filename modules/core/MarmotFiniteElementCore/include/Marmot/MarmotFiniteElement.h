/* ---------------------------------------------------------------------
 *                                       _
 *  _ __ ___   __ _ _ __ _ __ ___   ___ | |_
 * | '_ ` _ \ / _` | '__| '_ ` _ \ / _ \| __|
 * | | | | | | (_| | |  | | | | | | (_) | |_
 * |_| |_| |_|\__,_|_|  |_| |_| |_|\___/ \__|
 *
 * Unit of Strength of Materials and Structural Analysis
 * University of Innsbruck,
 * 2020 - today
 *
 * festigkeitslehre@uibk.ac.at
 *
 * This file is part of the MAteRialMOdellingToolbox (marmot).
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 *
 * The full text of the license can be found in the file LICENSE.md at
 * the top level directory of marmot.
 * ---------------------------------------------------------------------
 */
#pragma once
#include "Marmot/MarmotTypedefs.h"
#include <functional>
#include <stdexcept>
#include <vector>

/**
 * @file MarmotFiniteElement.h
 * @brief Core finite element utilities: element shapes, shape functions, Jacobian,
 *        and B-operator for 1-D, 2-D and 3-D isoparametric elements.
 */

namespace Marmot::Discretizations::Elements {
  /**
   * @brief Supported isoparametric element shapes.
   */
  enum ElementShapes {
    Bar2,    ///< 1-D 2-node bar
    Bar3,    ///< 1-D 3-node bar
    Tri3,    ///< 2-D 3-node triangle
    Quad4,   ///< 2-D 4-node quadrilateral
    Quad8,   ///< 2-D 8-node serendipity quadrilateral
    Quad9,   ///< 2-D 9-node quadrilateral
    Quad16,  ///< 2-D 16-node quadrilateral
    Tetra4,  ///< 3-D 4-node tetrahedron
    Tetra10, ///< 3-D 10-node tetrahedron
    Hexa8,   ///< 3-D 8-node hexahedron
    Hexa20,  ///< 3-D 20-node serendipity hexahedron
    Hexa27,  ///< 3-D 27-node hexahedron
    Hexa64,  ///< 3-D 64-node hexahedron
  };

  /**
   * @brief Determine the element shape from spatial dimension and node count.
   * @param[in] nDim   Number of spatial dimensions.
   * @param[in] nNodes Number of element nodes.
   * @return Matching @ref Marmot::Discretizations::Elements::ElementShapes enumerator.
   * @throws std::invalid_argument For an unknown combination; in a constant expression that is a compile error.
   */
  constexpr ElementShapes getElementShapeByMetric( int nDim, int nNodes )
  {
    switch ( nDim ) {
    case 1: {
      switch ( nNodes ) {
      case 2: return ElementShapes::Bar2;
      case 3: return ElementShapes::Bar3;
      default: throw std::invalid_argument( "Invalid number of nodes for nDim=1" );
      }
    }
    case 2: {
      switch ( nNodes ) {
      case 3: return ElementShapes::Tri3;
      case 4: return ElementShapes::Quad4;
      case 8: return ElementShapes::Quad8;
      case 9: return ElementShapes::Quad9;
      case 16: return ElementShapes::Quad16;
      default: throw std::invalid_argument( "Invalid number of nodes for nDim=2" );
      }
    }
    case 3: {
      switch ( nNodes ) {
      case 4: return ElementShapes::Tetra4;
      case 10: return ElementShapes::Tetra10;
      case 8: return ElementShapes::Hexa8;
      case 20: return ElementShapes::Hexa20;
      case 27: return ElementShapes::Hexa27;
      case 64: return ElementShapes::Hexa64;
      default: throw std::invalid_argument( "Invalid number of nodes for nDim=3" );
      }
    }
    default: throw std::invalid_argument( "Invalid dimension specified" );
    }
  }

  /**
   * @brief Reference domains on which shape functions and quadrature rules are defined.
   *
   * @details The corners of a domain have a fixed order, the node order of its linear element (Bar2, Tri3, Quad4,
   * Tetra4, Hexa8). The higher-order shapes list their corners first, in the same order, followed by their other
   * nodes; the manifold-based mass lumping and the Newton-Cotes rules rely on this.
   */
  enum class ReferenceDomain {
    Line,          ///< [-1, 1]
    Triangle,      ///< unit triangle, vertices (0, 0), (1, 0), (0, 1)
    Quadrilateral, ///< [-1, 1]^2
    Tetrahedron,   ///< unit tetrahedron, vertices (0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)
    Hexahedron,    ///< [-1, 1]^3
  };

  /**
   * @brief The reference domain of an element shape.
   * @param[in] shape Element shape.
   * @return Line for bars, Triangle, Quadrilateral, Tetrahedron or Hexahedron.
   */
  constexpr ReferenceDomain getReferenceDomain( ElementShapes shape )
  {
    switch ( shape ) {
    case ElementShapes::Bar2:
    case ElementShapes::Bar3: return ReferenceDomain::Line;
    case ElementShapes::Tri3: return ReferenceDomain::Triangle;
    case ElementShapes::Quad4:
    case ElementShapes::Quad8:
    case ElementShapes::Quad9:
    case ElementShapes::Quad16: return ReferenceDomain::Quadrilateral;
    case ElementShapes::Tetra4:
    case ElementShapes::Tetra10: return ReferenceDomain::Tetrahedron;
    case ElementShapes::Hexa8:
    case ElementShapes::Hexa20:
    case ElementShapes::Hexa27:
    case ElementShapes::Hexa64: return ReferenceDomain::Hexahedron;
    }
    throw std::invalid_argument( "getReferenceDomain(): invalid element shape" );
  }

  /**
   * @brief The number of corner nodes of a reference domain, i.e. the nodes of its linear element.
   * @param[in] domain Reference domain.
   * @return 2 for Line, 3 for Triangle, 4 for Quadrilateral and Tetrahedron, 8 for Hexahedron.
   */
  constexpr int getNumberOfCornerNodes( ReferenceDomain domain )
  {
    switch ( domain ) {
    case ReferenceDomain::Line: return 2;
    case ReferenceDomain::Triangle: return 3;
    case ReferenceDomain::Quadrilateral:
    case ReferenceDomain::Tetrahedron: return 4;
    case ReferenceDomain::Hexahedron: return 8;
    }
    throw std::invalid_argument( "getNumberOfCornerNodes(): invalid reference domain" );
  }

  /**
   * @brief The polynomial order p of the shape functions of an element shape.
   * @param[in] shape Element shape.
   * @return 1 for Bar2, Tri3, Quad4, Tetra4 and Hexa8; 2 for Bar3, Quad8, Quad9, Tetra10, Hexa20 and Hexa27; 3 for
   * Quad16 and Hexa64.
   */
  constexpr int getInterpolationOrder( ElementShapes shape )
  {
    switch ( shape ) {
    case ElementShapes::Bar2:
    case ElementShapes::Tri3:
    case ElementShapes::Quad4:
    case ElementShapes::Tetra4:
    case ElementShapes::Hexa8: return 1;
    case ElementShapes::Bar3:
    case ElementShapes::Quad8:
    case ElementShapes::Quad9:
    case ElementShapes::Tetra10:
    case ElementShapes::Hexa20:
    case ElementShapes::Hexa27: return 2;
    case ElementShapes::Quad16:
    case ElementShapes::Hexa64: return 3;
    }
    throw std::invalid_argument( "getInterpolationOrder(): invalid element shape" );
  }

  /**
   * @brief Whether a reference domain is a simplex, the unit triangle or the unit tetrahedron.
   * @param[in] domain Reference domain.
   * @return true for Triangle and Tetrahedron; false for Line and for the cubes Quadrilateral and Hexahedron.
   */
  constexpr bool isSimplex( ReferenceDomain domain )
  {
    return domain == ReferenceDomain::Triangle || domain == ReferenceDomain::Tetrahedron;
  }

  /**
   * @brief The length, area or volume of a reference domain.
   * @param[in] domain Reference domain.
   * @return 2 for Line, 4 for Quadrilateral and 8 for Hexahedron (the cube [-1, 1]^nDim); 1/2 for Triangle and 1/6 for
   * Tetrahedron (the unit simplex, 1 / nDim!). An element's measure is this times det J, where J is constant.
   */
  constexpr double getReferenceMeasure( ReferenceDomain domain )
  {
    switch ( domain ) {
    case ReferenceDomain::Line: return 2.0;
    case ReferenceDomain::Triangle: return 1.0 / 2.0;
    case ReferenceDomain::Quadrilateral: return 4.0;
    case ReferenceDomain::Tetrahedron: return 1.0 / 6.0;
    case ReferenceDomain::Hexahedron: return 8.0;
    }
    throw std::invalid_argument( "getReferenceMeasure(): invalid reference domain" );
  }

  /**
   * @brief Each natural coordinate of the centroid of a reference domain; all of them are equal.
   * @param[in] domain Reference domain.
   * @return 0 for the cubes and the line, whose centroid is the origin; 1 / ( nDim + 1 ) for the unit simplex, i.e.
   * 1/3 for Triangle and 1/4 for Tetrahedron, where all shape functions of the linear element are equal.
   */
  constexpr double getReferenceCentroidCoordinate( ReferenceDomain domain )
  {
    switch ( domain ) {
    case ReferenceDomain::Line:
    case ReferenceDomain::Quadrilateral:
    case ReferenceDomain::Hexahedron: return 0.0;
    case ReferenceDomain::Triangle: return 1.0 / 3.0;
    case ReferenceDomain::Tetrahedron: return 1.0 / 4.0;
    }
    throw std::invalid_argument( "getReferenceCentroidCoordinate(): invalid reference domain" );
  }

  /**
   * @brief Compute the expanded interpolation operator N_B (dynamic version).
   * @param[in] N           Shape function row vector.
   * @param[in] nDoFPerNode Number of degrees of freedom per node.
   * @return Expanded matrix of size @c nDoFPerNode × (nNodes * nDoFPerNode).
   */
  Eigen::MatrixXd NB( const Eigen::VectorXd& N,
                      const int              nDoFPerNode ); // Dynamic version

  /**
   * @brief Compute the expanded interpolation operator N_B (compile-time size version).
   * @tparam nDim   Number of spatial dimensions.
   * @tparam nNodes Number of element nodes.
   * @param[in] N Shape function row vector.
   * @return Expanded matrix of size @c nDim × (nDim * nNodes).
   */
  template < int nDim, int nNodes >
  Eigen::Matrix< double, nDim, nDim * nNodes > NB( const Eigen::Matrix< double, 1, nNodes >& N )
  {
    // Alternative Templated version of Interpolation operator NBold;
    Eigen::Matrix< double, nDim, nDim* nNodes > N_ = Eigen::Matrix< double, nDim, nDim * nNodes >::Zero();
    for ( int i = 0; i < nNodes; i++ ) {
      for ( int j = 0; j < nDim; j++ ) {
        N_( j, nDim * i + j ) = N( i );
      }
    }
    return N_;
  }

  /**
   * @brief Compute the element Jacobian matrix (dynamic version).
   * @param[in] dN_dXi    Matrix of shape function natural derivatives.
   * @param[in] coordinates Flat vector of nodal coordinates.
   * @return Jacobian matrix.
   */
  Eigen::MatrixXd Jacobian( const Eigen::MatrixXd& dN_dXi,
                            const Eigen::VectorXd& coordinates ); // Dynamic version

  /**
   * @brief Compute the element Jacobian matrix (compile-time size version).
   * @tparam nDim   Number of spatial dimensions.
   * @tparam nNodes Number of element nodes.
   * @param[in] dNdXi       Matrix of shape function natural derivatives.
   * @param[in] coordinates Flat nodal-coordinate vector.
   * @return Square Jacobian matrix of size @c nDim × nDim.
   */
  template < int nDim, int nNodes >
  Eigen::Matrix< double, nDim, nDim > Jacobian( const Eigen::Matrix< double, nDim, nNodes >&     dNdXi,
                                                const Eigen::Matrix< double, nDim * nNodes, 1 >& coordinates )
  {
    // Alternative Templated version of Jacobian for compile time known
    // sizes
    Eigen::Matrix< double, nDim, nDim > J_ = Eigen::Matrix< double, nDim, nDim >::Zero();
    for ( int i = 0; i < nDim; i++ )       // loop over global dimensions
      for ( int j = 0; j < nDim; j++ )     // loop over local dimensions
        for ( int k = 0; k < nNodes; k++ ) // Loop over nodes
          J_( i, j ) += dNdXi( j, k ) * coordinates( i + k * nDim );
    return J_;
  }

  /**
   * @brief Expand scalar node indices to coordinate (DOF) indices.
   * @param[in] nodeIndices Vector of node indices.
   * @param[in] nDim        Number of spatial dimensions (DOFs per node).
   * @return Vector of coordinate indices.
   */
  Eigen::VectorXi expandNodeIndicesToCoordinateIndices( const Eigen::VectorXi& nodeIndices, int nDim );

  namespace Spatial1D {
    namespace Bar2 {

      constexpr int nNodes = 2;                                  ///< Number of nodes for a Bar2 element.
      using NSized         = Eigen::Matrix< double, 1, nNodes >; ///< Row vector of shape function values.
      using dNdXiSized     = Eigen::Matrix< double, 1, nNodes >; ///< Row vector of shape function natural derivatives.

      /// @brief Evaluate Bar2 shape functions at natural coordinate @p xi.
      NSized N( double xi );
      /// @brief Evaluate Bar2 shape function derivatives at natural coordinate @p xi.
      dNdXiSized dNdXi( double xi );
      /// @brief Evaluate the second derivatives of the Bar2 shape functions (constant, zero).
      dNdXiSized d2NdXi2( double xi );
    } // namespace Bar2

    namespace Bar3 {

      constexpr int nNodes = 3;                                  ///< Number of nodes for a Bar3 element.
      using NSized         = Eigen::Matrix< double, 1, nNodes >; ///< Row vector of shape function values.
      using dNdXiSized     = Eigen::Matrix< double, 1, nNodes >; ///< Row vector of shape function natural derivatives.

      /// @brief Evaluate Bar3 shape functions at natural coordinate @p xi.
      NSized N( double xi );
      /// @brief Evaluate Bar3 shape function derivatives at natural coordinate @p xi.
      dNdXiSized dNdXi( double xi );
      /// @brief Evaluate the second derivatives of the Bar3 shape functions (constant).
      dNdXiSized d2NdXi2( double xi );
    } // namespace Bar3
  }   // namespace Spatial1D

  namespace Spatial2D {
    constexpr int nDim      = 2; ///< Number of spatial dimensions for 2-D elements.
    constexpr int voigtSize = 3; ///< Voigt vector size for 2-D plane elements (σ₁₁, σ₂₂, σ₁₂).

    /**
     * @brief Compute the 2-D linear B-operator from physical derivatives.
     * @tparam nNodes Number of element nodes.
     * @param[in] dNdX Physical shape function derivatives (2 × nNodes).
     * @return B-operator matrix of size 3 × (2 * nNodes).
     */
    template < int nNodes >
    Eigen::Matrix< double, voigtSize, nNodes * nDim > B( const Eigen::Matrix< double, nDim, nNodes >& dNdX )
    {

      Eigen::Matrix< double, voigtSize, nNodes* nDim > B_ = Eigen::Matrix< double, voigtSize, nNodes * nDim >::Zero();
      for ( int i = 0; i < nNodes; i++ ) {
        B_( 0, 2 * i )     = dNdX( 0, i );
        B_( 1, 2 * i + 1 ) = dNdX( 1, i );
        B_( 2, 2 * i )     = dNdX( 1, i );
        B_( 2, 2 * i + 1 ) = dNdX( 0, i );
      }
      return B_;
    }
    namespace Axisymmetric {
      constexpr int voigtSize = 4; ///< Voigt vector size for axisymmetric elements (σ_rr, σ_zz, σ_θθ, σ_rz).

      /**
       * @brief Compute the axisymmetric B-operator from the planar one: the rows rr, zz and rz are the planar rows
       * (11, 22, 12), the hoop row is \f$N_i / r\f$.
       * @tparam nNodes Number of element nodes.
       * @param[in] BPlanar Planar B-operator (3 × 2 nNodes), see Spatial2D::B.
       * @param[in] N       Shape function values (1 × nNodes).
       * @param[in] r       Radius of the point.
       * @return B-operator matrix of size 4 × (2 * nNodes).
       */
      template < int nNodes >
      Eigen::Matrix< double, voigtSize, nNodes * nDim > BFromPlanarB(
        const Eigen::Matrix< double, Spatial2D::voigtSize, nNodes * nDim >& BPlanar,
        const Eigen::Matrix< double, 1, nNodes >&                           N,
        double                                                              r )
      {
        Eigen::Matrix< double, voigtSize, nNodes* nDim > B_ = Eigen::Matrix< double, voigtSize, nNodes * nDim >::Zero();
        B_.template topRows< 2 >()                          = BPlanar.template topRows< 2 >();
        B_.row( 3 )                                         = BPlanar.row( 2 );
        for ( int i = 0; i < nNodes; i++ )
          B_( 2, 2 * i ) = N( i ) / r;
        return B_;
      }

      /**
       * @brief Compute the axisymmetric B-operator from physical derivatives, see BFromPlanarB().
       * @tparam nNodes Number of element nodes.
       * @param[in] dNdX    Physical shape function derivatives (2 × nNodes).
       * @param[in] N       Shape function values (1 × nNodes).
       * @param[in] x_gauss Physical coordinates of the Gauss point (r, z).
       * @return B-operator matrix of size 4 × (2 * nNodes).
       */
      template < int nNodes >
      Eigen::Matrix< double, voigtSize, nNodes * nDim > B( const Eigen::Matrix< double, nDim, nNodes >& dNdX,
                                                           const Eigen::Matrix< double, 1, nNodes >&    N,
                                                           const Eigen::Matrix< double, nDim, 1 >&      x_gauss )
      {
        return BFromPlanarB< nNodes >( Spatial2D::B< nNodes >( dNdX ), N, x_gauss( 0 ) );
      }

      /**
       * @brief Tolerance for nodes on the axis, relative to the element size: accepts the round-off of a mesher,
       * rejects a mesh drawn in \f$r < 0\f$.
       */
      constexpr double axisTolerance = 1e-12;

      /**
       * @brief Rejects an element with a node at \f$r < -\epsilon\, h\f$, with the tolerance \f$\epsilon\f$
       * (axisTolerance) and the diagonal \f$h\f$ of the element's bounding box.
       * @details A mesh drawn in \f$r < 0\f$, or straddling the axis, gives a negative volume and an infinite hoop
       * strain \f$N_i / r\f$.
       * @param[in] nodes        Nodal coordinates, one column \f$(r, z)\f$ per node.
       * @param[in] elementLabel Label of the element, for the message.
       * @throws std::invalid_argument if a node lies at \f$r < -\epsilon\, h\f$.
       */
      void checkNodesAreInTheMeridianHalfPlane(
        const Eigen::Ref< const Eigen::Matrix< double, nDim, Eigen::Dynamic > >& nodes,
        int                                                                      elementLabel );

      /**
       * @brief Rejects a quadrature point at \f$r \leq 0\f$, where the hoop strain \f$N_i / r\f$ is undefined.
       * @details Gauss points are interior, so this happens only for an element collapsed onto the axis.
       * @param[in] r            Radius of the quadrature point.
       * @param[in] elementLabel Label of the element, for the message.
       * @throws std::invalid_argument if \f$r \leq 0\f$.
       */
      void checkRadiusOfQuadraturePoint( double r, int elementLabel );

      /**
       * @brief The block of a 3D tangent carried by the axisymmetric section, rows and columns (rr, zz,
       * \f$\theta\theta\f$, rz).
       * @details The block is exact for any 3D material: \f$\gamma_{r\theta} = \gamma_{z\theta} = 0\f$ is kinematic.
       * @param[in] C Tangent in 3D Voigt notation.
       * @return The 4 × 4 block.
       */
      Eigen::Matrix4d sectionTangent( const Marmot::Math::Matrix6d& C );
    } // namespace Axisymmetric

    /**
     * @brief Compute the 2-D Green–Lagrange B-operator.
     * @tparam nNodes Number of element nodes.
     * @param[in] dNdX Physical shape function derivatives (2 × nNodes).
     * @param[in] F    2×2 deformation gradient.
     * @return Green–Lagrange B-operator of size 3 × (2 * nNodes).
     */
    template < int nNodes >
    Eigen::Matrix< double, voigtSize, nNodes * nDim > BGreen( const Eigen::Matrix< double, nDim, nNodes >& dNdX,
                                                              const Eigen::Matrix2d&                       F )
    {
      // Green-Lagrange Strain Operator for given dNdX and Deformationgradient F
      // Belytschko et. al pp. 213
      Eigen::Matrix< double, voigtSize, nNodes* nDim > B_ = Eigen::Matrix< double, voigtSize, nNodes * nDim >::Zero();
      for ( int i = 0; i < nNodes; i++ ) {
        B_( 0, 2 * i )     = dNdX( 0, i ) * F( 0, 0 );
        B_( 0, 2 * i + 1 ) = dNdX( 0, i ) * F( 1, 0 );
        B_( 1, 2 * i )     = dNdX( 1, i ) * F( 0, 1 );
        B_( 1, 2 * i + 1 ) = dNdX( 1, i ) * F( 1, 1 );
        B_( 2, 2 * i )     = dNdX( 0, i ) * F( 0, 1 ) + dNdX( 1, i ) * F( 0, 0 );
        B_( 2, 2 * i + 1 ) = dNdX( 0, i ) * F( 1, 1 ) + dNdX( 1, i ) * F( 1, 0 );
      }
      return B_;
    }

    namespace Quad4 {
      constexpr int nNodes = 4;                                          ///< Number of nodes for a Quad4 element.

      using CoordinateSized = Eigen::Matrix< double, nNodes * nDim, 1 >; ///< Flat vector of nodal coordinates.
      using NSized          = Eigen::Matrix< double, 1, nNodes >;        ///< Row vector of shape function values.
      using dNdXiSized      = Eigen::Matrix< double, nDim, nNodes >; ///< Matrix of shape function natural derivatives.

      /// @brief Evaluate Quad4 shape functions at natural coordinates @p xi.
      NSized N( const Eigen::Vector2d& xi );
      /// @brief Evaluate Quad4 shape function natural derivatives at @p xi.
      dNdXiSized dNdXi( const Eigen::Vector2d& xi );

      /// @brief Return the local node indices for boundary face @p faceID.
      Eigen::Vector2i getBoundaryElementIndices( int faceID );

      /**
       * @brief Evaluate the natural derivatives of the bubble function \f$ b = (1 - \xi^2)(1 - \eta^2) \f$ at
       * @p xi.
       *
       * The bubble vanishes on the boundary of the element and enriches an interpolation with an element-internal
       * mode, as in the MINI element.
       *
       * @param[in] xi natural coordinates
       * @return the derivatives of the bubble function with respect to the natural coordinates
       */
      Eigen::Vector2d dBubbleDXi( const Eigen::Vector2d& xi );
    } // namespace Quad4

    namespace Quad8 {
      constexpr int nNodes = 8;                                          ///< Number of nodes for a Quad8 element.

      using CoordinateSized = Eigen::Matrix< double, nNodes * nDim, 1 >; ///< Flat vector of nodal coordinates.
      using NSized          = Eigen::Matrix< double, 1, nNodes >;        ///< Row vector of shape function values.
      using dNdXiSized      = Eigen::Matrix< double, nDim, nNodes >; ///< Matrix of shape function natural derivatives.

      /// @brief Evaluate Quad8 shape functions at natural coordinates @p xi.
      NSized N( const Eigen::Vector2d& xi );
      /// @brief Evaluate Quad8 shape function natural derivatives at @p xi.
      dNdXiSized dNdXi( const Eigen::Vector2d& xi );

      /// @brief Return the local node indices for boundary face @p faceID.
      Eigen::Vector3i getBoundaryElementIndices( int faceID );
    } // namespace Quad8

    namespace Tri3 {
      constexpr int nNodes = 3;                                          ///< Number of nodes for a Tri3 element.

      using CoordinateSized = Eigen::Matrix< double, nNodes * nDim, 1 >; ///< Flat vector of nodal coordinates.
      using NSized          = Eigen::Matrix< double, 1, nNodes >;        ///< Row vector of shape function values.
      using dNdXiSized      = Eigen::Matrix< double, nDim, nNodes >; ///< Matrix of shape function natural derivatives.

      /// @brief Evaluate Tri3 shape functions at the area coordinates @p xi, with nodes at (0,0), (1,0), (0,1).
      NSized N( const Eigen::Vector2d& xi );
      /// @brief Evaluate Tri3 shape function natural derivatives at @p xi (constant over the element).
      dNdXiSized dNdXi( const Eigen::Vector2d& xi );

      /// @brief Return the local node indices for boundary face @p faceID.
      Eigen::Vector2i getBoundaryElementIndices( int faceID );
    } // namespace Tri3

  }   // end of namespace Spatial2D

  namespace Spatial3D {
    constexpr int nDim = 3; ///< Number of spatial dimensions for 3-D elements.
    constexpr int voigtSize = 6; ///< Voigt vector size for 3-D elements (σ₁₁, σ₂₂, σ₃₃, σ₁₂, σ₁₃, σ₂₃).

    /**
     * @brief Compute the 3-D linear B-operator from physical derivatives.
     * @tparam nNodes Number of element nodes.
     * @param[in] dNdX Physical shape function derivatives (3 × nNodes).
     * @return B-operator matrix of size 6 × (3 * nNodes).
     */
    template < int nNodes >
    Eigen::Matrix< double, voigtSize, nNodes * nDim > B( const Eigen::Matrix< double, nDim, nNodes >& dNdX )
    {
      // ABAQUS like notation of strain: ( ε11, ε22, ε33, γ12, γ13, γ23 )
      //   _                                 _
      //  |   dN/dx1    0           0         |
      //  |   0         dN/dx2      0         |
      //  |   0         0           dN/dx3    |
      //  |   dN/dx2    dN/dx1      0         |
      //  |   dN/dx3    0           dN/dx1    |
      //  |_  0         dN/dx3      dN/dx2   _|

      Eigen::Matrix< double, voigtSize, nNodes* nDim > B_ = Eigen::Matrix< double, voigtSize, nNodes * nDim >::Zero();

      for ( int i = 0; i < nNodes; i++ ) {
        B_( 0, nDim * i )     = dNdX( 0, i );
        B_( 1, nDim * i + 1 ) = dNdX( 1, i );
        B_( 2, nDim * i + 2 ) = dNdX( 2, i );
        B_( 3, nDim * i + 0 ) = dNdX( 1, i );
        B_( 3, nDim * i + 1 ) = dNdX( 0, i );
        B_( 4, nDim * i + 0 ) = dNdX( 2, i );
        B_( 4, nDim * i + 2 ) = dNdX( 0, i );
        B_( 5, nDim * i + 1 ) = dNdX( 2, i );
        B_( 5, nDim * i + 2 ) = dNdX( 1, i );
      }

      return B_;
    }

    /**
     * @brief Compute the 3-D B̄-operator using the B-bar method (Hughes, 1980).
     * @tparam nNodes Number of element nodes.
     * @param[in] dNdX  Physical shape function derivatives at the integration point.
     * @param[in] dNdX0 Physical shape function derivatives at the element centre.
     * @return Modified B-operator matrix of size 6 × (3 * nNodes).
     */
    template < int nNodes >
    Eigen::Matrix< double, voigtSize, nNodes * nDim > B_bar( const Eigen::Matrix< double, nDim, nNodes >& dNdX,
                                                             const Eigen::Matrix< double, nDim, nNodes >& dNdX0 )
    {
      // ABAQUS like notation of strain: ( ε11, ε22, ε33, γ12, γ13, γ23 )

      // Implementation of selective reduced integration using the B-bar method (T.J.R. Hughes, 1980).
      // The matrix dNdX0 is evaluated at the center of the element (Xi_i = 0).
      // The B-bar method modifies the strain-displacement matrix (B matrix) such that the volumetric part
      // of the strain is replaced by its average over all quadrature points. This technique helps to
      // alleviate volumetric locking in nearly incompressible materials.
      // The modified B matrix for the node a is defined as:
      /*
      B̄_a =
          [ B5   B6   B8 ]
          [ B4   B7   B8 ]
          [ B4   B6   B9 ]
          [ B2   B1    0 ]
          [  0   B3   B2 ]
          [ B3    0   B1 ]
      */

      Eigen::Matrix< double, voigtSize, nNodes* nDim > B_ = Eigen::Matrix< double, voigtSize, nNodes * nDim >::Zero();

      double B1, B2, B3, B4, B5, B6, B7, B8, B9;
      double B1_bar, B2_bar, B3_bar;

      for ( int i = 0; i < nNodes; i++ ) {
        B1                    = dNdX( 0, i );
        B2                    = dNdX( 1, i );
        B3                    = dNdX( 2, i );
        B1_bar                = dNdX0( 0, i );
        B2_bar                = dNdX0( 1, i );
        B3_bar                = dNdX0( 2, i );
        B4                    = ( B1_bar - B1 ) / 3.;
        B5                    = B1 + B4;
        B6                    = ( B2_bar - B2 ) / 3.;
        B7                    = B2 + B6;
        B8                    = ( B3_bar - B3 ) / 3.;
        B9                    = B3 + B8;
        B_( 0, nDim * i )     = B5;
        B_( 0, nDim * i + 1 ) = B6;
        B_( 0, nDim * i + 2 ) = B8;
        B_( 1, nDim * i )     = B4;
        B_( 1, nDim * i + 1 ) = B7;
        B_( 1, nDim * i + 2 ) = B8;
        B_( 2, nDim * i )     = B4;
        B_( 2, nDim * i + 1 ) = B6;
        B_( 2, nDim * i + 2 ) = B9;

        // shear part is the same as in the normal B matrix
        B_( 3, nDim * i + 0 ) = dNdX( 1, i );
        B_( 3, nDim * i + 1 ) = dNdX( 0, i );
        B_( 4, nDim * i + 0 ) = dNdX( 2, i );
        B_( 4, nDim * i + 2 ) = dNdX( 0, i );
        B_( 5, nDim * i + 1 ) = dNdX( 2, i );
        B_( 5, nDim * i + 2 ) = dNdX( 1, i );
      }

      return B_;
    }

    /**
     * @brief Compute the 3-D Green–Lagrange B-operator.
     * @tparam nNodes Number of element nodes.
     * @param[in] dNdX Physical shape function derivatives (3 × nNodes).
     * @param[in] F    3×3 deformation gradient.
     * @return Green–Lagrange B-operator of size 6 × (3 * nNodes).
     */
    template < int nNodes >
    Eigen::Matrix< double, voigtSize, nNodes * nDim > BGreen( const Eigen::Matrix< double, nDim, nNodes >& dNdX,
                                                              const Eigen::Matrix3d&                       F )
    {
      // Green-Lagrange Strain Operator for given dNdX and Deformationgradient F
      // Belytschko et. al pp. 213

      Eigen::Matrix< double, voigtSize, nNodes* nDim > B_ = Eigen::Matrix< double, voigtSize, nNodes * nDim >::Zero();
      for ( int i = 0; i < nNodes; i++ ) {
        B_( 0, nDim * i )     = dNdX( 0, i ) * F( 0, 0 );
        B_( 0, nDim * i + 1 ) = dNdX( 0, i ) * F( 1, 0 );
        B_( 0, nDim * i + 2 ) = dNdX( 0, i ) * F( 2, 0 );

        B_( 1, nDim * i )     = dNdX( 1, i ) * F( 0, 1 );
        B_( 1, nDim * i + 1 ) = dNdX( 1, i ) * F( 1, 1 );
        B_( 1, nDim * i + 2 ) = dNdX( 1, i ) * F( 2, 1 );

        B_( 2, nDim * i )     = dNdX( 2, i ) * F( 0, 2 );
        B_( 2, nDim * i + 1 ) = dNdX( 2, i ) * F( 1, 2 );
        B_( 2, nDim * i + 2 ) = dNdX( 2, i ) * F( 2, 2 );

        B_( 3, nDim * i )     = dNdX( 0, i ) * F( 0, 1 ) + dNdX( 1, i ) * F( 0, 0 );
        B_( 3, nDim * i + 1 ) = dNdX( 0, i ) * F( 1, 1 ) + dNdX( 1, i ) * F( 1, 0 );
        B_( 3, nDim * i + 2 ) = dNdX( 0, i ) * F( 2, 1 ) + dNdX( 1, i ) * F( 2, 0 );

        B_( 4, nDim * i )     = dNdX( 0, i ) * F( 0, 2 ) + dNdX( 2, i ) * F( 0, 0 );
        B_( 4, nDim * i + 1 ) = dNdX( 0, i ) * F( 1, 2 ) + dNdX( 2, i ) * F( 1, 0 );
        B_( 4, nDim * i + 2 ) = dNdX( 0, i ) * F( 2, 2 ) + dNdX( 2, i ) * F( 2, 0 );

        B_( 5, nDim * i )     = dNdX( 2, i ) * F( 0, 1 ) + dNdX( 1, i ) * F( 0, 2 );
        B_( 5, nDim * i + 1 ) = dNdX( 2, i ) * F( 1, 1 ) + dNdX( 1, i ) * F( 1, 2 );
        B_( 5, nDim * i + 2 ) = dNdX( 2, i ) * F( 2, 1 ) + dNdX( 1, i ) * F( 2, 2 );
      }
      return B_;
    }

    namespace Tetra4 {

      constexpr int nNodes  = 4;                                         ///< Number of nodes for a Tetra4 element.
      using CoordinateSized = Eigen::Matrix< double, nNodes * nDim, 1 >; ///< Flat vector of nodal coordinates.
      using NSized          = Eigen::Matrix< double, 1, nNodes >;        ///< Row vector of shape function values.
      using dNdXiSized      = Eigen::Matrix< double, nDim, nNodes >; ///< Matrix of shape function natural derivatives.

      /// @brief Evaluate Tetra4 shape functions at natural coordinates @p xi.
      NSized N( const Eigen::Vector3d& xi );
      /// @brief Evaluate Tetra4 shape function natural derivatives at @p xi.
      dNdXiSized dNdXi( const Eigen::Vector3d& xi );

      /// @brief Return the local node indices for boundary face @p faceID.
      Eigen::Vector3i getBoundaryElementIndices( int faceID );

    } // namespace Tetra4

    namespace Tetra10 {

      constexpr int nNodes  = 10;                                        ///< Number of nodes for a Tetra10 element.
      using CoordinateSized = Eigen::Matrix< double, nNodes * nDim, 1 >; ///< Flat vector of nodal coordinates.
      using NSized          = Eigen::Matrix< double, 1, nNodes >;        ///< Row vector of shape function values.
      using dNdXiSized      = Eigen::Matrix< double, nDim, nNodes >; ///< Matrix of shape function natural derivatives.

      /// @brief Evaluate Tetra10 shape functions at natural coordinates @p xi.
      NSized N( const Eigen::Vector3d& xi );
      /// @brief Evaluate Tetra10 shape function natural derivatives at @p xi.
      dNdXiSized dNdXi( const Eigen::Vector3d& xi );

      /// @brief Return the local node indices for boundary face @p faceID.
      Eigen::Vector3i getBoundaryElementIndices( int faceID );

    } // namespace Tetra10

    namespace Hexa8 {
      constexpr int nNodes  = 8;                                         ///< Number of nodes for a Hexa8 element.
      using CoordinateSized = Eigen::Matrix< double, nNodes * nDim, 1 >; ///< Flat vector of nodal coordinates.
      using NSized          = Eigen::Matrix< double, 1, nNodes >;        ///< Row vector of shape function values.
      using dNdXiSized      = Eigen::Matrix< double, nDim, nNodes >; ///< Matrix of shape function natural derivatives.

      /// @brief Evaluate Hexa8 shape functions at natural coordinates @p xi.
      NSized N( const Eigen::Vector3d& xi );
      /// @brief Evaluate Hexa8 shape function natural derivatives at @p xi.
      dNdXiSized dNdXi( const Eigen::Vector3d& xi );

      /// @brief Return the local node indices for boundary face @p faceID.
      Eigen::Vector4i getBoundaryElementIndices( int faceID );
    } // namespace Hexa8

    namespace Hexa20 {
      constexpr int nNodes  = 20;                                        ///< Number of nodes for a Hexa20 element.
      using CoordinateSized = Eigen::Matrix< double, nNodes * nDim, 1 >; ///< Flat vector of nodal coordinates.
      using NSized          = Eigen::Matrix< double, 1, nNodes >;        ///< Row vector of shape function values.
      using dNdXiSized      = Eigen::Matrix< double, nDim, nNodes >; ///< Matrix of shape function natural derivatives.

      /// @brief Evaluate Hexa20 shape functions at natural coordinates @p xi.
      NSized N( const Eigen::Vector3d& xi );
      /// @brief Evaluate Hexa20 shape function natural derivatives at @p xi.
      dNdXiSized dNdXi( const Eigen::Vector3d& xi );

      /// @brief Return the local node indices for boundary face @p faceID.
      Marmot::Math::Vector8i getBoundaryElementIndices( int faceID );
    } // namespace Hexa20
  }   // namespace Spatial3D

  /**
   * @brief Boundary (surface/edge) element for computing distributed load vectors.
   *
   * Constructed from a parent element shape and a face number, this class
   * sets up the boundary quadrature points and provides methods for computing
   * scalar (pressure) and vectorial (traction) load vectors together with
   * their derivatives with respect to the parent node coordinates.
   */
  class BoundaryElement {

    /// @brief Internal data for a single quadrature point on the boundary face.
    struct BoundaryElementQuadraturePoint {
      double          weight;     ///< Quadrature weight.
      double          ringFactor; ///< 2 pi r of an axisymmetric boundary element, 1 otherwise.
      double          JxW;        ///< Jacobian determinant times quadrature weight (times ringFactor).
      Eigen::VectorXd xi;         ///< Natural coordinates of the quadrature point.
      Eigen::VectorXd N;          ///< Shape function values at the quadrature point.
      Eigen::MatrixXd dNdXi;      ///< Shape function natural derivatives.
      Eigen::MatrixXd dx_dXi;     ///< Tangent vectors on the boundary (dx/dXi).
      Eigen::VectorXd areaVector; ///< Outward-normal area vector at the quadrature point.
    };

    const int  nDim;                                                ///< Number of spatial dimensions.
    const bool axisymmetric;                                        ///< Integrate over the ring (r = x_1).

    ElementShapes boundaryShape;                                    ///< Shape of the boundary (face/edge) element.
    int           nNodes;                                           ///< Number of nodes on the boundary element.
    int           nParentCoordinates;                               ///< Total number of parent nodal coordinates.

    std::vector< BoundaryElementQuadraturePoint > quadraturePoints; ///< Quadrature points on the boundary.

    Eigen::VectorXi mapBoundaryToParentScalar;    ///< Index map: boundary scalar DOFs → parent scalar DOFs.
    Eigen::VectorXi mapBoundaryToParentVectorial; ///< Index map: boundary vectorial DOFs → parent vectorial DOFs.
    Eigen::VectorXd coordinates;                  ///< Boundary nodal coordinates (extracted from parent).

  public:
    /**
     * @brief Construct a BoundaryElement from a parent shape and face number.
     * @param[in] parentShape        Shape enum of the parent volume element.
     * @param[in] parentFaceNumber   Zero-based index of the boundary face on the parent element.
     * @param[in] nDim               Number of spatial dimensions.
     * @param[in] parentCoordinates  Flat vector of parent nodal coordinates.
     * @param[in] axisymmetric       Face of an axisymmetric element (nDim = 2, r = x_1): the load vectors are
     *                               integrated over the ring, \f$\mathrm{d}\Gamma = 2\pi r\, \mathrm{d}s\f$.
     */
    BoundaryElement( ElementShapes          parentShape,
                     int                    parentFaceNumber,
                     int                    nDim,
                     const Eigen::VectorXd& parentCoordinates,
                     bool                   axisymmetric = false );

    /// @brief Compute the scalar (pressure) load vector for a unit pressure.
    Eigen::VectorXd computeScalarLoadVector();

    /**
     * @brief Integrate a scalar surface load density which depends on a scalar field on the face, e.g. a convective
     * (film) or a radiative heat flux.
     * @details With the field \f$u = \mathbf{N}\,\mathbf{u}_b\f$ interpolated from its values \f$\mathbf{u}_b\f$ at
     * the boundary nodes and the load density \f$f(u)\f$ per unit area:
     * \f[
     *   \mathbf{P} = \int_{\Gamma} \mathbf{N}^\mathsf{T} f(u)\,\mathrm{d}\Gamma,\qquad
     *   \frac{\partial\mathbf{P}}{\partial\mathbf{u}_b}
     *     = \int_{\Gamma} \mathbf{N}^\mathsf{T} f'(u)\,\mathbf{N}\,\mathrm{d}\Gamma,
     * \f]
     * integrated over the ring for an axisymmetric boundary element. Both results are boundary-element-sized.
     * @param[in] boundaryField The nodal values \f$\mathbf{u}_b\f$ at the boundary nodes, in boundary node order.
     * @param[in] loadDensity Evaluates \f$f(u)\f$ and \f$f'(u)\f$: called as loadDensity( u, f, dF_du ).
     * @param[out] P The load vector.
     * @param[out] dP_dField Its derivative with respect to \f$\mathbf{u}_b\f$.
     */
    void computeFieldDependentScalarLoadVector( const Eigen::VectorXd&                                   boundaryField,
                                                const std::function< void( double, double&, double& ) >& loadDensity,
                                                Eigen::VectorXd&                                         P,
                                                Eigen::MatrixXd& dP_dField ) const;

    /**
     * @brief The local node numbers in the parent element of the nodes of the boundary element.
     * @return One zero based parent node number per boundary node, in boundary node order.
     */
    const Eigen::VectorXi& getBoundaryNodeIndicesInParent() const { return mapBoundaryToParentScalar; }
    /// @brief Compute the derivative of the scalar load vector with respect to nodal coordinates.
    Eigen::MatrixXd computeDScalarLoadVector_dCoordinates();

    /// compute the element load vector for a unit vectorial load normal to the surface.
    Eigen::VectorXd computeSurfaceNormalVectorialLoadVector();
    /**
     * @brief Compute the normal-traction load vector for axisymmetric elements.
     * @deprecated Construct the boundary element with @c axisymmetric = true and use
     * computeSurfaceNormalVectorialLoadVector().
     */
    Eigen::VectorXd computeSurfaceNormalVectorialLoadVectorForAxisymmetricElements();
    /**
     * @brief Compute the derivative of the surface-normal load vector with respect to nodal coordinates; for an
     * axisymmetric boundary element including the derivative of the ring \f$2\pi r\f$ with respect to the radius.
     */
    Eigen::MatrixXd computeDSurfaceNormalVectorialLoadVector_dCoordinates();

    /// compute the element load vector for a unit vectorial load in a given direction.
    Eigen::VectorXd computeVectorialLoadVector( const Eigen::VectorXd& direction );
    /// @brief Compute the derivative of the directional load vector with respect to nodal coordinates.
    Eigen::MatrixXd computeDVectorialLoadVector_dCoordinates( const Eigen::VectorXd& direction );

    /// @brief Extract the boundary-node entries from a parent scalar vector.
    Eigen::VectorXd condenseParentToBoundaryScalar( const Eigen::VectorXd& parentVector );
    /// @brief Assemble a boundary scalar vector into the parent scalar vector.
    void assembleIntoParentScalar( const Eigen::VectorXd& boundaryVector, Eigen::Ref< Eigen::VectorXd > ParentVector );
    /// @brief Assemble a boundary scalar stiffness matrix into the parent stiffness matrix.
    void assembleIntoParentStiffnessScalar( const Eigen::MatrixXd& KBoundary, Eigen::Ref< Eigen::MatrixXd > KParent );

    /// @brief Extract the boundary-node entries from a parent vectorial vector.
    Eigen::VectorXd condenseParentToBoundaryVectorial( const Eigen::VectorXd& parentVector );
    /// @brief Assemble a boundary vectorial vector into the parent vectorial vector.
    void assembleIntoParentVectorial( const Eigen::VectorXd&        boundaryVector,
                                      Eigen::Ref< Eigen::VectorXd > ParentVector );
    /// @brief Assemble a boundary vectorial stiffness matrix into the parent stiffness matrix.
    void assembleIntoParentStiffnessVectorial( const Eigen::MatrixXd&        KBoundary,
                                               Eigen::Ref< Eigen::MatrixXd > KParent );
  };

  namespace Quadrature {

    /**
     * @brief Natural coordinates and weight for one quadrature point.
     */
    struct QuadraturePointInfo {
      Eigen::VectorXd xi;     ///< Natural coordinates of the quadrature point.
      double          weight; ///< Quadrature weight.
    };

    /**
     * @brief Family of a quadrature rule.
     */
    enum class QuadratureFamily {
      Gauss,        ///< Gauss-type rules with interior points and positive weights: Gauss-Legendre on Line,
                    ///< Quadrilateral and Hexahedron, symmetric Gauss rules on Triangle and Tetrahedron.
      NewtonCotes,  ///< Closed Newton-Cotes rules: the points form an evenly spaced lattice that includes the
                    ///< boundary, the weights are the integrals of the Lagrange polynomials on that lattice.
      GaussLobatto, ///< Gauss-Lobatto rules on Line: both end points and the roots of P'_{n-1} in between,
                    ///< positive weights, degree of exactness 2n - 3 for n points.
    };

    /**
     * @brief One quadrature rule of the catalogue quadratureRules(): its reference domain, family and degree of
     * exactness, and its points.
     *
     * @details The rule integrates every polynomial up to `degree` exactly: Q_degree (degree at most `degree` in each
     * coordinate) on Line, Quadrilateral and Hexahedron, P_degree (total degree at most `degree`) on Triangle and
     * Tetrahedron.
     */
    struct QuadratureRuleData {
      ReferenceDomain                    domain;            ///< Reference domain the points are given on.
      QuadratureFamily                   family;            ///< Gauss, Newton-Cotes or Gauss-Lobatto.
      int                                degreeOfExactness; ///< Degree of exactness.
      std::vector< QuadraturePointInfo > points;            ///< Points and weights, in a fixed order.
    };

    /**
     * @brief The catalogue of all quadrature rules.
     *
     * @details Within each pair of domain and family the rules are sorted by increasing number of points and degree,
     * so the first rule that reaches a requested degree is the cheapest. A new rule is added here, at its place in
     * that order; the lookup getQuadraturePoints() needs no change.
     *
     * | Domain        | Gauss: points -> degree        | Newton-Cotes | Gauss-Lobatto                  |
     * |---------------|--------------------------------|--------------|--------------------------------|
     * | Line          | 1 -> 1, 2 -> 3, 3 -> 5, 4 -> 7 | 2 -> 1       | 2 -> 1, 3 -> 3, 4 -> 5, 5 -> 7 |
     * | Quadrilateral | 1x1 -> 1, 2x2 -> 3, 3x3 -> 5   | 2x2 -> 1     | -                              |
     * | Hexahedron    | 1 -> 1, 8 -> 3, 27 -> 5        | -            | -                              |
     * | Triangle      | 1 -> 1, 3 -> 2, 7 -> 5         | 3 -> 1       | -                              |
     * | Tetrahedron   | 1 -> 1, 4 -> 2, 14 -> 5        | -            | -                              |
     *
     * The Newton-Cotes rules of degree 1 are the trapezoidal rule on Line (also the 2-point Gauss-Lobatto rule), its
     * tensor product on Quadrilateral and the vertex rule on Triangle. Their points are the corners of the domain in
     * corner order (ReferenceDomain), i.e. the nodes of the linear element in node order. For a linear element
     * N_i(xi_j) = delta_ij, so the rule makes the mass and the interface stiffness diagonal in the nodes (nodal
     * integration). They are used for zero-thickness interface elements with a high penalty stiffness, where Gauss
     * points cause spurious traction oscillations. An element that relies on its points being its nodes must check
     * that itself: on a quadratic element the rule integrates with the corners only, and the shape functions of the
     * other nodes vanish at all points.
     *
     * The Gauss-Lobatto rules include both end points of the line and are used along embedded bars, where the bond
     * stress at the ends of a bar part is needed and a stiff bond would oscillate between Gauss points.
     *
     * @return The catalogue; its entries live for the whole program.
     */
    const std::vector< QuadratureRuleData >& quadratureRules();

    /**
     * @brief The quadrature rule an element asks for: a family and the degree of exactness it needs.
     *
     * @details A structural type, so that element registrations can pass it as a template argument. It is built
     * with gaussExactToDegree() or newtonCotesExactToDegree().
     */
    struct QuadratureRule {
      QuadratureFamily family;            ///< Gauss, Newton-Cotes or Gauss-Lobatto.
      int              degreeOfExactness; ///< Degree of exactness required.

      /**
       * @brief Memberwise comparison, as required for a structural type.
       * @return Whether family and degree are equal.
       */
      constexpr bool operator==( const QuadratureRule& ) const = default;
    };

    /**
     * @brief Request the Gauss rule with the fewest points that integrates polynomials up to a degree exactly.
     * @param[in] degree Degree of exactness, e.g. 2 for the stiffness of a bilinear quadrilateral (2x2 points) or
     * 2p for the consistent mass of an element with shape functions of order p.
     * @return The request.
     */
    constexpr QuadratureRule gaussExactToDegree( int degree )
    {
      return { QuadratureFamily::Gauss, degree };
    }

    /**
     * @brief Request the closed Newton-Cotes rule with the fewest points that integrates polynomials up to a degree
     * exactly.
     * @param[in] degree Degree of exactness, e.g. 1 for the nodal integration of a linear element, whose nodes are the
     * points of the rule.
     * @return The request.
     */
    constexpr QuadratureRule newtonCotesExactToDegree( int degree )
    {
      return { QuadratureFamily::NewtonCotes, degree };
    }

    /**
     * @brief Request the Gauss-Lobatto rule with the fewest points that integrates polynomials up to a degree exactly.
     * @param[in] degree Degree of exactness; the n-point rule has the degree 2n - 3.
     * @return The request.
     */
    constexpr QuadratureRule gaussLobattoExactToDegree( int degree )
    {
      return { QuadratureFamily::GaussLobatto, degree };
    }

    /**
     * @brief The quadrature points of a requested rule on a reference domain.
     * @param[in] domain Reference domain.
     * @param[in] rule   Requested family and degree of exactness, e.g. gaussExactToDegree( 3 ) or
     * newtonCotesExactToDegree( 1 ).
     * @return The points and weights of the first rule of quadratureRules() on the domain that reaches the requested
     * degree, i.e. the one with the fewest points.
     * @throws std::invalid_argument If the catalogue holds no such rule.
     */
    const std::vector< QuadraturePointInfo >& getQuadraturePoints( ReferenceDomain domain, QuadratureRule rule );

    /**
     * @brief The quadrature points of a requested rule on the reference domain of an element shape.
     * @param[in] shape Element shape; it selects the reference domain (getReferenceDomain()).
     * @param[in] rule  Requested family and degree of exactness, e.g. gaussExactToDegree( 3 ) or
     * newtonCotesExactToDegree( 1 ).
     * @return getQuadraturePoints() on the reference domain of the shape: all shapes of a domain get the same rule.
     * @throws std::invalid_argument If the catalogue holds no such rule.
     */
    inline const std::vector< QuadraturePointInfo >& getQuadraturePoints( ElementShapes shape, QuadratureRule rule )
    {
      return getQuadraturePoints( getReferenceDomain( shape ), rule );
    }

    namespace Spatial1D {
      constexpr int nDim = 1; ///< Number of spatial dimensions for 1-D quadrature.
    }                         // namespace Spatial1D

    namespace Spatial2D {
      constexpr int nDim = 2; ///< Number of spatial dimensions for 2-D quadrature.

      /**
       * @brief Scale the characteristic element length in an ABAQUS-like manner.
       * @param[in,out] charElemLength Characteristic element length to be modified.
       * @param[in]     intPoint       Integration point index.
       */
      void modifyCharElemLengthAbaqusLike( double& charElemLength, int intPoint );
    } // namespace Spatial2D

    namespace Spatial3D {
      constexpr int nDim = 3; ///< Number of spatial dimensions for 3-D quadrature.
    }                         // namespace Spatial3D
  }                           // namespace Quadrature
} // namespace Marmot::Discretizations::Elements
