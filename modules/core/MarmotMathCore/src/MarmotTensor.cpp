#include "Marmot/MarmotTensor.h"
#include "Marmot/MarmotFastorTensorBasics.h"

namespace Marmot::Math::Tensors {
  Eigen::Matrix3d dyadicProduct( const Eigen::Vector3d& vector1, const Eigen::Vector3d& vector2 )
  {
    Eigen::Matrix3d dyade;

    for ( int i = 0; i < vector1.rows(); i++ )
      for ( int j = 0; j < vector1.rows(); j++ )
        dyade( i, j ) = vector1( i ) * vector2( j );

    return dyade;
  }

  Eigen::Matrix< double, 9, 3, Eigen::RowMajor > dyadicProductOperator( const Eigen::Vector3d& a )
  {
    Eigen::Matrix< double, 9, 3, Eigen::RowMajor > M = Eigen::Matrix< double, 9, 3, Eigen::RowMajor >::Zero();

    for ( int i = 0; i < 3; i++ )
      for ( int j = 0; j < 3; j++ )
        M( 3 * i + j, i ) = a( j );

    return M;
  }

  Eigen::Matrix< double, 3, 9, Eigen::RowMajor > contractionOperator( const Eigen::Vector3d& a )
  {
    Eigen::Matrix< double, 3, 9, Eigen::RowMajor > M = Eigen::Matrix< double, 3, 9, Eigen::RowMajor >::Zero();

    for ( int i = 0; i < 3; i++ )
      for ( int j = 0; j < 3; j++ )
        M( i, 3 * i + j ) = a( j );

    return M;
  }

} // namespace Marmot::Math::Tensors
