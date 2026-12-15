#include "Marmot/MarmotLowerDimensionalStress.h"

using namespace Eigen;

namespace Marmot::ContinuumMechanics {

  namespace PlaneStrain {

    Marmot::Math::Matrix3d getPlaneStrainTangent( const Marmot::Math::Matrix6d& C )
    {
      Marmot::Math::Matrix3d CPlaneStrain = Marmot::Math::Matrix3d::Zero();
      CPlaneStrain.topLeftCorner( 2, 2 )  = C.topLeftCorner( 2, 2 );
      CPlaneStrain( 2, 2 )                = C( 3, 3 );
      CPlaneStrain.block< 1, 2 >( 2, 0 )  = C.block< 1, 2 >( 3, 0 );
      CPlaneStrain.block< 2, 1 >( 0, 2 )  = C.block< 2, 1 >( 0, 3 );

      return CPlaneStrain;
    }

  } // namespace PlaneStrain
} // namespace Marmot::ContinuumMechanics
