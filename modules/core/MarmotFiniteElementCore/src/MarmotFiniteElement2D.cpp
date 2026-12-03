#include "Marmot/MarmotFiniteElement.h"
#include "Marmot/MarmotJournal.h"
#include "Marmot/MarmotTypedefs.h"
#include <iostream>

using namespace Eigen;

namespace Marmot::Discretizations::Elements {
  namespace Spatial2D {
    namespace Axisymmetric {

      void checkNodesAreInTheMeridianHalfPlane( const Ref< const Matrix< double, nDim, Dynamic > >& nodes,
                                                int                                                 elementLabel )
      {
        const double h = ( nodes.rowwise().maxCoeff() - nodes.rowwise().minCoeff() ).norm();
        Eigen::Index i = 0;
        const double r = nodes.row( 0 ).minCoeff( &i );
        if ( r < -axisTolerance * h )
          throw std::invalid_argument( Marmot::Utilities::MakeString()
                                       << "axisymmetric element " << elementLabel << ": node " << i + 1
                                       << " (local) lies at r = x_1 = " << r
                                       << " < 0; axisymmetric elements are meshed in r >= 0." );
      }

      void checkRadiusOfQuadraturePoint( double r, int elementLabel )
      {
        if ( r <= 0.0 )
          throw std::invalid_argument( Marmot::Utilities::MakeString()
                                       << "axisymmetric element " << elementLabel << ": a quadrature point lies at r = "
                                       << r << " <= 0; axisymmetric elements are meshed in r >= 0." );
      }

      Matrix4d sectionTangent( const Marmot::Math::Matrix6d& C )
      {
        return C.topLeftCorner< 4, 4 >();
      }

    } // namespace Axisymmetric

    namespace Quad4 {

      NSized N( const Vector2d& xi )
      {
        /*
         *   Shape functions
         *    (3) _______(2)
         *       |       |
         *       |       |
         *       |_______|
         *    (0)        (1)
         */

        NSized N_;
        // clang-format off
                    N_ <<   1./4 * (1.-xi (0)) * (1.-xi (1)),
                            1./4 * (1.+xi (0)) * (1.-xi (1)),
                            1./4 * (1.+xi (0)) * (1.+xi (1)),
                            1./4 * (1.-xi (0)) * (1.+xi (1));
        // clang-format on
        return N_;
      }

      dNdXiSized dNdXi( const Vector2d& xi )
      {

        dNdXiSized result;

        // clang-format off
                    result <<   /*          (0)                 (1)                 (2)                 (3) */
                           /* ,xi1 */ -1./4* (1-xi (1)), +1./4* (1-xi (1)),  +1./4* (1+xi (1)),    -1./4* (1+xi (1)),
                           /*, xi2 */ -1./4* (1-xi (0)), -1./4* (1+xi (0)),  +1./4* (1+xi (0)),    +1./4* (1-xi (0));
        // clang-format on
        return result;
      }

      Vector2i getBoundaryElementIndices( int faceID )
      {
        /*
         *               face 3
         *           (3) _______(2)
         *              |       |
         *       face 4 |       | face 2
         *              |_______|
         *           (0)        (1)
         *               face 1
         * */
        switch ( faceID ) {
        case 1: {
          return ( Vector2i() << 0, 1 ).finished();
        }
        case 2: {
          return ( Vector2i() << 1, 2 ).finished();
        }
        case 3: {
          return ( Vector2i() << 2, 3 ).finished();
        }
        case 4: {
          return ( Vector2i() << 3, 0 ).finished();
        }
        default: {
          throw std::invalid_argument( "Quad4: invalid face ID specifed" );
        }
        }
      }

      Vector2d dBubbleDXi( const Vector2d& xi )
      {
        Vector2d result;
        result( 0 ) = -2.0 * xi( 0 ) * ( 1.0 - xi( 1 ) * xi( 1 ) );
        result( 1 ) = -2.0 * xi( 1 ) * ( 1.0 - xi( 0 ) * xi( 0 ) );
        return result;
      }

    } // end of namespace Quad4

    namespace Tri3 {

      NSized N( const Vector2d& xi )
      {
        /*
         *   Shape functions
         *    (2)
         *     |\
         *     | \
         *     |__\
         *    (0)  (1)
         */

        NSized N_;
        N_ << 1. - xi( 0 ) - xi( 1 ), xi( 0 ), xi( 1 );
        return N_;
      }

      dNdXiSized dNdXi( const Vector2d& )
      {
        dNdXiSized result;
        // clang-format off
          result << /*          (0)   (1)   (2) */
                    /* ,xi1 */ -1.,   1.,   0.,
                    /* ,xi2 */ -1.,   0.,   1.;
        // clang-format on
        return result;
      }

      Vector2i getBoundaryElementIndices( int faceID )
      {
        /*
         *    (2)
         *     |\
         *     | \ face 2
         *  face 3 \
         *     |___\
         *    (0)   (1)
         *    face 1
         *
         * counter-clockwise, as for Quad4, so that the area vector of the boundary element points outward
         * */
        switch ( faceID ) {
        case 1: {
          return ( Vector2i() << 0, 1 ).finished();
        }
        case 2: {
          return ( Vector2i() << 1, 2 ).finished();
        }
        case 3: {
          return ( Vector2i() << 2, 0 ).finished();
        }
        default: {
          throw std::invalid_argument( "Tri3: invalid face ID specifed" );
        }
        }
      }

    } // end of namespace Tri3
    namespace Quad8 {
      NSized N( const Vector2d& xi )
      {
        /* Shape functions
         *
         *         (6)
         *   (3) _______(2)
         *      |       |
         *  (7) |       | (5)
         *      |_______|
         *   (0)        (1)
         *         (4)
         *
         * */

        const double                xi0 = xi( 0 );
        const double                xi1 = xi( 1 );
        Matrix< double, nNodes, 1 > N_;
        // clang-format off
                    N_ <<   (1.-xi0 ) * (1.-xi1 ) * (-1-xi0-xi1 ) /4,
                            (1.+xi0 ) * (1.-xi1 ) * (-1+xi0-xi1 ) /4,
                            (1.+xi0 ) * (1.+xi1 ) * (-1+xi0+xi1 ) /4,
                            (1.-xi0 ) * (1.+xi1 ) * (-1-xi0+xi1 ) /4,
                            (1-xi0*xi0 )       * (1-xi1      ) /2,
                            (1+xi0      )     * (1-xi1*xi1 ) /2,
                            (1-xi0*xi0 )       * (1+xi1     ) /2,
                            (1-xi0      )     * (1-xi1*xi1 ) /2;

        // clang-format on
        return N_;
      }

      dNdXiSized dNdXi( const Vector2d& xi )
      {

        Matrix< double, nDim, nNodes > result;

        const double xi0 = xi( 0 );
        const double xi1 = xi( 1 );
        // clang-format off
                    result <<
                           /*                  1                           2                           3                           4
                            *                  5                           6                           7                           8 */
                           /* ,Xi1 */     (1-xi1) * (2*xi0+xi1) /4,  (1-xi1) * (2*xi0-xi1) /4, (1+xi1) * (2*xi0+xi1) /4, (1+xi1) * (2*xi0-xi1) /4,
                           /* ,Xi1 */     -xi0* (1-xi1),               (1-xi1*xi1) /2,              -xi0* (1+xi1),               - (1-xi1*xi1) /2,
                           /*                  1                           2                           3                           4
                            *                  5                           6                           7                           8*/
                           /* ,Xi2 */     (1-xi0) * (xi0+2*xi1) /4,      - (1+xi0) * (xi0-2*xi1) /4,     (1+xi0) * (xi0+2*xi1) /4,      (1-xi0) * (-xi0+2*xi1) /4,
                           /* ,Xi2 */     - (1-xi0*xi0) /2,             -xi1* (1+xi0),               + (1-xi0*xi0) /2,             -xi1* (1-xi0);
        // clang-format on

        return result;
      }

      Vector3i getBoundaryElementIndices( int faceID )
      {
        switch ( faceID ) {
        case 1: {
          return ( Vector3i() << 0, 1, 4 ).finished();
        }
        case 2: {
          return ( Vector3i() << 1, 2, 5 ).finished();
        }
        case 3: {
          return ( Vector3i() << 2, 3, 6 ).finished();
        }
        case 4: {
          return ( Vector3i() << 3, 0, 7 ).finished();
        }
        default: {
          throw std::invalid_argument( "Quad8: invalid face ID specifed" );
        }
        }
      }

    } // end of namespace Quad8

  }   // end of namespace Spatial2D

  // Declared under Marmot::Discretizations::Elements::Quadrature::Spatial2D (see MarmotFiniteElement.h); this
  // definition previously lived one namespace level too shallow (Marmot::Discretizations::Elements::Spatial2D,
  // missing the Quadrature level), so it could never actually be linked against its own
  // declaration -- and, with no callers anywhere in the codebase, nothing noticed.
  namespace Quadrature::Spatial2D {
    void modifyCharElemLengthAbaqusLike( double& charElemLength, int intPoint )
    {
      switch ( intPoint ) {
      case 0: // central node
        charElemLength *= 2. / 3.;
        break;
      case 1: // corner nodes
      case 2:
      case 3:
      case 4: charElemLength *= 5. / 12; break;
      case 5: // middle nodes
      case 6:
      case 7:
      case 8: charElemLength *= std::sqrt( 5. / 18. ); break;
      }
    }
  } // namespace Quadrature::Spatial2D
} // namespace Marmot::Discretizations::Elements
