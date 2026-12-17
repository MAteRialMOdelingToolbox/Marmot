#include "Marmot/MarmotGeometryElement.h"

using namespace Eigen;

/* Template Specialization for Shape functions.
 * These (full) specializations are precompiled into the current static marmotMechanics.
 * Thus, they act as static links to the corresponding FiniteElement functions.
 *
 * For a new element, please specialize ALL functions.
 *
 * */

// Bar2
template <>
Marmot::Discretizations::Elements::GeometryElement< 1, 2 >::NSized Marmot::Discretizations::Elements::
  GeometryElement< 1, 2 >::N( const XiSized& xi ) const
{
  return Marmot::Discretizations::Elements::Spatial1D::Bar2::N( xi( 0 ) );
}
// Bar3
template <>
Marmot::Discretizations::Elements::GeometryElement< 1, 3 >::NSized Marmot::Discretizations::Elements::
  GeometryElement< 1, 3 >::N( const XiSized& xi ) const
{
  return Marmot::Discretizations::Elements::Spatial1D::Bar3::N( xi( 0 ) );
}
// Tri3
template <>
Marmot::Discretizations::Elements::GeometryElement< 2, 3 >::NSized Marmot::Discretizations::Elements::
  GeometryElement< 2, 3 >::N( const XiSized& xi ) const
{
  return Marmot::Discretizations::Elements::Spatial2D::Tri3::N( xi );
}
// Quad4
template <>
Marmot::Discretizations::Elements::GeometryElement< 2, 4 >::NSized Marmot::Discretizations::Elements::
  GeometryElement< 2, 4 >::N( const XiSized& xi ) const
{
  return Marmot::Discretizations::Elements::Spatial2D::Quad4::N( xi );
}
// Quad8
template <>
Marmot::Discretizations::Elements::GeometryElement< 2, 8 >::NSized Marmot::Discretizations::Elements::
  GeometryElement< 2, 8 >::N( const XiSized& xi ) const
{
  return Marmot::Discretizations::Elements::Spatial2D::Quad8::N( xi );
}
// Tetra4
template <>
Marmot::Discretizations::Elements::GeometryElement< 3, 4 >::NSized Marmot::Discretizations::Elements::
  GeometryElement< 3, 4 >::N( const XiSized& xi ) const
{
  return Marmot::Discretizations::Elements::Spatial3D::Tetra4::N( xi );
}
// Tetra10
template <>
Marmot::Discretizations::Elements::GeometryElement< 3, 10 >::NSized Marmot::Discretizations::Elements::
  GeometryElement< 3, 10 >::N( const XiSized& xi ) const
{
  return Marmot::Discretizations::Elements::Spatial3D::Tetra10::N( xi );
}
// Hexa8
template <>
Marmot::Discretizations::Elements::GeometryElement< 3, 8 >::NSized Marmot::Discretizations::Elements::
  GeometryElement< 3, 8 >::N( const XiSized& xi ) const
{
  return Marmot::Discretizations::Elements::Spatial3D::Hexa8::N( xi );
}
// Hexa20
template <>
Marmot::Discretizations::Elements::GeometryElement< 3, 20 >::NSized Marmot::Discretizations::Elements::
  GeometryElement< 3, 20 >::N( const XiSized& xi ) const
{
  return Marmot::Discretizations::Elements::Spatial3D::Hexa20::N( xi );
}

/* Template Specialization for Shape functions derivatives.
 * */
// Bar2
template <>
Marmot::Discretizations::Elements::GeometryElement< 1, 2 >::dNdXiSized Marmot::Discretizations::Elements::
  GeometryElement< 1, 2 >::dNdXi( const XiSized& xi ) const
{
  return Marmot::Discretizations::Elements::Spatial1D::Bar2::dNdXi( xi( 0 ) );
}
// Bar3
template <>
Marmot::Discretizations::Elements::GeometryElement< 1, 3 >::dNdXiSized Marmot::Discretizations::Elements::
  GeometryElement< 1, 3 >::dNdXi( const XiSized& xi ) const
{
  return Marmot::Discretizations::Elements::Spatial1D::Bar3::dNdXi( xi( 0 ) );
}
// Tri3
template <>
Marmot::Discretizations::Elements::GeometryElement< 2, 3 >::dNdXiSized Marmot::Discretizations::Elements::
  GeometryElement< 2, 3 >::dNdXi( const XiSized& xi ) const
{
  return Marmot::Discretizations::Elements::Spatial2D::Tri3::dNdXi( xi );
}
// Quad4
template <>
Marmot::Discretizations::Elements::GeometryElement< 2, 4 >::dNdXiSized Marmot::Discretizations::Elements::
  GeometryElement< 2, 4 >::dNdXi( const XiSized& xi ) const
{
  return Marmot::Discretizations::Elements::Spatial2D::Quad4::dNdXi( xi );
}
// Quad8
template <>
Marmot::Discretizations::Elements::GeometryElement< 2, 8 >::dNdXiSized Marmot::Discretizations::Elements::
  GeometryElement< 2, 8 >::dNdXi( const XiSized& xi ) const
{
  return Marmot::Discretizations::Elements::Spatial2D::Quad8::dNdXi( xi );
}
// Tetra4
template <>
Marmot::Discretizations::Elements::GeometryElement< 3, 4 >::dNdXiSized Marmot::Discretizations::Elements::
  GeometryElement< 3, 4 >::dNdXi( const XiSized& xi ) const
{
  return Marmot::Discretizations::Elements::Spatial3D::Tetra4::dNdXi( xi );
}
// Tetra10
template <>
Marmot::Discretizations::Elements::GeometryElement< 3, 10 >::dNdXiSized Marmot::Discretizations::Elements::
  GeometryElement< 3, 10 >::dNdXi( const XiSized& xi ) const
{
  return Marmot::Discretizations::Elements::Spatial3D::Tetra10::dNdXi( xi );
}
// Hexa8
template <>
Marmot::Discretizations::Elements::GeometryElement< 3, 8 >::dNdXiSized Marmot::Discretizations::Elements::
  GeometryElement< 3, 8 >::dNdXi( const XiSized& xi ) const
{
  return Marmot::Discretizations::Elements::Spatial3D::Hexa8::dNdXi( xi );
}
// Hexa20
template <>
Marmot::Discretizations::Elements::GeometryElement< 3, 20 >::dNdXiSized Marmot::Discretizations::Elements::
  GeometryElement< 3, 20 >::dNdXi( const XiSized& xi ) const
{
  return Marmot::Discretizations::Elements::Spatial3D::Hexa20::dNdXi( xi );
}

/* Template Specialization for B Operator
 * Note that partial template specialization (i.e., for all nDim=2 and all nDim=3) is not valid for
 * methods (only for classes) in C++, and, hence, the B Operator must be specialized for each
 * nDim/nNodes combination individually.
 * */

/* TODO: Replace by constexpr if expression for each dimension -> get rid of partial specializations; full
 * specialization should be possible
 *
 * */

// Bar2
template <>
typename Marmot::Discretizations::Elements::GeometryElement< 1, 2 >::BSized Marmot::Discretizations::Elements::
  GeometryElement< 1, 2 >::B( const dNdXiSized& dNdX ) const
{
  return dNdX;
}
// Bar3
template <>
typename Marmot::Discretizations::Elements::GeometryElement< 1, 3 >::BSized Marmot::Discretizations::Elements::
  GeometryElement< 1, 3 >::B( const dNdXiSized& dNdX ) const
{
  return dNdX;
}
// Tri3
template <>
typename Marmot::Discretizations::Elements::GeometryElement< 2, 3 >::BSized Marmot::Discretizations::Elements::
  GeometryElement< 2, 3 >::B( const dNdXiSized& dNdX ) const
{
  return Marmot::Discretizations::Elements::Spatial2D::B< 3 >( dNdX );
}
// Quad4
template <>
typename Marmot::Discretizations::Elements::GeometryElement< 2, 4 >::BSized Marmot::Discretizations::Elements::
  GeometryElement< 2, 4 >::B( const dNdXiSized& dNdX ) const
{
  return Marmot::Discretizations::Elements::Spatial2D::B< 4 >( dNdX );
}
// axisymmetric quad8
template <>
typename Marmot::Discretizations::Elements::GeometryElement< 2, 4 >::BSizedAxisymmetric Marmot::Discretizations::
  Elements::GeometryElement< 2, 4 >::B_axisymmetric( const dNdXiSized& dNdX,
                                                     const NSized&     N,
                                                     const XiSized&    x_gauss ) const
{
  return Marmot::Discretizations::Elements::Spatial2D::Axisymmetric::B< 4 >( dNdX, N, x_gauss );
}
// Quad8
template <>
typename Marmot::Discretizations::Elements::GeometryElement< 2, 8 >::BSized Marmot::Discretizations::Elements::
  GeometryElement< 2, 8 >::B( const dNdXiSized& dNdX ) const
{
  return Marmot::Discretizations::Elements::Spatial2D::B< 8 >( dNdX );
}
// axisymmetric quad8
template <>
typename Marmot::Discretizations::Elements::GeometryElement< 2, 8 >::BSizedAxisymmetric Marmot::Discretizations::
  Elements::GeometryElement< 2, 8 >::B_axisymmetric( const dNdXiSized& dNdX,
                                                     const NSized&     N,
                                                     const XiSized&    x_gauss ) const
{
  return Marmot::Discretizations::Elements::Spatial2D::Axisymmetric::B< 8 >( dNdX, N, x_gauss );
}
// Tetra4
template <>
typename Marmot::Discretizations::Elements::GeometryElement< 3, 4 >::BSized Marmot::Discretizations::Elements::
  GeometryElement< 3, 4 >::B( const dNdXiSized& dNdX ) const
{
  return Marmot::Discretizations::Elements::Spatial3D::B< 4 >( dNdX );
}
// Tetra10
template <>
typename Marmot::Discretizations::Elements::GeometryElement< 3, 10 >::BSized Marmot::Discretizations::Elements::
  GeometryElement< 3, 10 >::B( const dNdXiSized& dNdX ) const
{
  return Marmot::Discretizations::Elements::Spatial3D::B< 10 >( dNdX );
}
// Hexa8
template <>
typename Marmot::Discretizations::Elements::GeometryElement< 3, 8 >::BSized Marmot::Discretizations::Elements::
  GeometryElement< 3, 8 >::B( const dNdXiSized& dNdX ) const
{
  return Marmot::Discretizations::Elements::Spatial3D::B< 8 >( dNdX );
}
// Hexa8 B-bar
template <>
typename Marmot::Discretizations::Elements::GeometryElement< 3, 8 >::BSized Marmot::Discretizations::Elements::
  GeometryElement< 3, 8 >::B_bar( const dNdXiSized& dNdX, const dNdXiSized& dNdX0 ) const
{
  return Marmot::Discretizations::Elements::Spatial3D::B_bar< 8 >( dNdX, dNdX0 );
}
// Hexa20
template <>
typename Marmot::Discretizations::Elements::GeometryElement< 3, 20 >::BSized Marmot::Discretizations::Elements::
  GeometryElement< 3, 20 >::B( const dNdXiSized& dNdX ) const
{
  return Marmot::Discretizations::Elements::Spatial3D::B< 20 >( dNdX );
}

// Bar2
template <>
typename Marmot::Discretizations::Elements::GeometryElement< 1, 2 >::BSized Marmot::Discretizations::Elements::
  GeometryElement< 1, 2 >::BGreen( const dNdXiSized& dNdX, const JacobianSized& F ) const
{
  return dNdX * F( 0, 0 );
}
// Tri3
template <>
typename Marmot::Discretizations::Elements::GeometryElement< 2, 3 >::BSized Marmot::Discretizations::Elements::
  GeometryElement< 2, 3 >::BGreen( const dNdXiSized& dNdX, const JacobianSized& F ) const
{
  return Marmot::Discretizations::Elements::Spatial2D::BGreen< 3 >( dNdX, F );
}
// Quad4
template <>
typename Marmot::Discretizations::Elements::GeometryElement< 2, 4 >::BSized Marmot::Discretizations::Elements::
  GeometryElement< 2, 4 >::BGreen( const dNdXiSized& dNdX, const JacobianSized& F ) const
{
  return Marmot::Discretizations::Elements::Spatial2D::BGreen< 4 >( dNdX, F );
}
// Quad8
template <>
typename Marmot::Discretizations::Elements::GeometryElement< 2, 8 >::BSized Marmot::Discretizations::Elements::
  GeometryElement< 2, 8 >::BGreen( const dNdXiSized& dNdX, const JacobianSized& F ) const
{
  return Marmot::Discretizations::Elements::Spatial2D::BGreen< 8 >( dNdX, F );
}
// Tetra4
template <>
typename Marmot::Discretizations::Elements::GeometryElement< 3, 4 >::BSized Marmot::Discretizations::Elements::
  GeometryElement< 3, 4 >::BGreen( const dNdXiSized& dNdX, const JacobianSized& F ) const
{
  return Marmot::Discretizations::Elements::Spatial3D::BGreen< 4 >( dNdX, F );
}
// Tetra10
template <>
typename Marmot::Discretizations::Elements::GeometryElement< 3, 10 >::BSized Marmot::Discretizations::Elements::
  GeometryElement< 3, 10 >::BGreen( const dNdXiSized& dNdX, const JacobianSized& F ) const
{
  return Marmot::Discretizations::Elements::Spatial3D::BGreen< 10 >( dNdX, F );
}
// Hexa8
template <>
typename Marmot::Discretizations::Elements::GeometryElement< 3, 8 >::BSized Marmot::Discretizations::Elements::
  GeometryElement< 3, 8 >::BGreen( const dNdXiSized& dNdX, const JacobianSized& F ) const
{
  return Marmot::Discretizations::Elements::Spatial3D::BGreen< 8 >( dNdX, F );
}
// Hexa20
template <>
typename Marmot::Discretizations::Elements::GeometryElement< 3, 20 >::BSized Marmot::Discretizations::Elements::
  GeometryElement< 3, 20 >::BGreen( const dNdXiSized& dNdX, const JacobianSized& F ) const
{
  return Marmot::Discretizations::Elements::Spatial3D::BGreen< 20 >( dNdX, F );
}
