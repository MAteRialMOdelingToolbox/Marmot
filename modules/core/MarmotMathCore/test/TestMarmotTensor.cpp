#include "Marmot/MarmotTensor.h"
#include "Marmot/MarmotTesting.h"

using namespace Marmot::Math::Tensors;
using namespace Marmot::Math::Tensors;
using namespace Marmot::Testing;
using namespace Eigen;

auto testInitialize_IFourthOrder()
{
  // variable to use for check
  double ikjl;
  for ( int i = 0; i < 3; i++ )
    for ( int j = 0; j < 3; j++ )
      for ( int k = 0; k < 3; k++ )
        for ( int l = 0; l < 3; l++ ) {
          // assign value to variable
          ikjl = ( i == k ? 1 : 0 ) * ( j == l ? 1 : 0 );
          // check if they are the same
          throwExceptionOnFailure( checkIfEqual( ikjl, IFourthOrder( i, j, k, l ) ),
                                   Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << " Error in initializing IFourthOrder." );
        }
}

auto testInitialize_IFourthOrderTranspose()
{
  // variable to use for check
  double iljk;
  for ( int i = 0; i < 3; i++ )
    for ( int j = 0; j < 3; j++ )
      for ( int k = 0; k < 3; k++ )
        for ( int l = 0; l < 3; l++ ) {
          // assign value to variable
          iljk = ( i == l ? 1 : 0 ) * ( j == k ? 1 : 0 );
          // check if they are the same
          throwExceptionOnFailure( checkIfEqual( iljk, IFourthOrderTranspose( i, j, k, l ) ),
                                   Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << " Error in initializing IFourthOrderTranspose." );
        }
}

auto testInitialize_I2xI2()
{
  // variable to use for check
  double ijkl;
  for ( int i = 0; i < 3; i++ )
    for ( int j = 0; j < 3; j++ )
      for ( int k = 0; k < 3; k++ )
        for ( int l = 0; l < 3; l++ ) {
          // assign value to variable
          ijkl = ( i == j ? 1 : 0 ) * ( k == l ? 1 : 0 );
          // check if they are the same
          throwExceptionOnFailure( checkIfEqual( ijkl, I2xI2( i, j, k, l ) ),
                                   Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << " Error in initializing I2xI2." );
        }
}

auto testInitialize_Isym()
{
  // variable to use for check
  double ijklSym;
  for ( int i = 0; i < 3; i++ )
    for ( int j = 0; j < 3; j++ )
      for ( int k = 0; k < 3; k++ )
        for ( int l = 0; l < 3; l++ ) {
          // assign value to variable
          ijklSym = 0.5 * ( ( i == k ? 1 : 0 ) * ( j == l ? 1 : 0 ) + ( i == l ? 1 : 0 ) * ( j == k ? 1 : 0 ) );
          // check if they are the same
          throwExceptionOnFailure( checkIfEqual( ijklSym, Isym( i, j, k, l ) ),
                                   Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << " Error in initializing Isym." );
        }
}

auto testInitialize_Iskew()
{
  // variable to use for check
  double ijklSkew;
  for ( int i = 0; i < 3; i++ )
    for ( int j = 0; j < 3; j++ )
      for ( int k = 0; k < 3; k++ )
        for ( int l = 0; l < 3; l++ ) {
          // assign value to variable
          ijklSkew = 0.5 * ( ( i == k ? 1 : 0 ) * ( j == l ? 1 : 0 ) - ( i == l ? 1 : 0 ) * ( j == k ? 1 : 0 ) );
          // check if they are the same
          throwExceptionOnFailure( checkIfEqual( ijklSkew, Iskew( i, j, k, l ) ),
                                   Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << " Error in initializing Iskew." );
        }
}

auto testInitialize_dDeviatoricStress_dStress()
{
  // variable to use for check
  double Idev;
  for ( int i = 0; i < 3; i++ )
    for ( int j = 0; j < 3; j++ )
      for ( int k = 0; k < 3; k++ )
        for ( int l = 0; l < 3; l++ ) {
          // assign value to variable
          Idev = ( i == k ? 1 : 0 ) * ( j == l ? 1 : 0 ) - 1 / 3. * ( i == j ? 1 : 0 ) * ( k == l ? 1 : 0 );
          // check if they are the same
          throwExceptionOnFailure( checkIfEqual( Idev, dDeviatoricStress_dStress( i, j, k, l ) ),
                                   Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << " Error in initializing dDeviatoricStress_dStress." );
        }
}

auto testInitialize_LeviCivita3D()
{
  // variable to use for check
  double e;
  for ( int i = 0; i < 3; i++ )
    for ( int j = 0; j < 3; j++ )
      for ( int k = 0; k < 3; k++ ) {
        // assign value to variable
        e = ( ( i != j && j != k && k != i )
                ? ( ( ( i > j && ( j > k || k == 2 ) ) || ( i == 0 && k == 1 ) ) ? -1.0 : 1.0 )
                : 0.0 );
        // check if they are the same
        throwExceptionOnFailure( checkIfEqual( e, LeviCivita3D( i, j, k ) ),
                                 Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__ << " Error in initializing LeviCivita3D." );
      }
}

auto testInitialize_LeviCivita2D()
{
  // variable to use for check
  double e;
  for ( int j = 0; j < 2; j++ )
    for ( int k = 0; k < 2; k++ ) {
      // assign value to variable
      e = ( ( j != k ) ? ( ( j > k ) ? -1.0 : 1.0 ) : 0.0 );
      // check if they are the same
      throwExceptionOnFailure( checkIfEqual( e, LeviCivita2D( 0, j, k ) ),
                               Marmot::Utilities::MakeString()
                                 << __PRETTY_FUNCTION__ << " Error in initializing LeviCivita2D." );
    }
}

auto testDyadicProduct()
{
  Eigen::Matrix3d dyadicExpect;
  dyadicExpect << 4, 5, 6, 8, 10, 12, 12, 15, 18;
  Eigen::Vector3d a;
  a << 1, 2, 3;
  Eigen::Vector3d b;
  b << 4, 5, 6;
  throwExceptionOnFailure( checkIfEqual< double >( dyadicExpect, dyadicProduct( a, b ), 1e-15 ),
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << " Error in in dyadic product." );
}

void testVectorizedTensorOperators()
{
  Eigen::Vector3d a;
  a << 0.3, -1.2, 2.5;
  Eigen::Vector3d g;
  g << 1.5, 0.7, -0.4;
  Eigen::Matrix< double, 3, 3, Eigen::RowMajor > T;
  T << 1, 2, 3, 4, 5, 6, 7, 8, 10;
  const Eigen::Map< const Eigen::Matrix< double, 9, 1 > > vecT( T.data() );

  const Eigen::Matrix< double, 3, 3, Eigen::RowMajor > ga = g * a.transpose();
  throwExceptionOnFailure( checkIfEqual< double >( Eigen::Matrix< double, 9, 1 >( dyadicProductOperator( a ) * g ),
                                                   Eigen::Map< const Eigen::Matrix< double, 9, 1 > >( ga.data() ),
                                                   1e-15 ),
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << " Error in vec(g (x) a)." );

  throwExceptionOnFailure( checkIfEqual< double >( Eigen::Vector3d( contractionOperator( a ) * vecT ),
                                                   Eigen::Vector3d( T * a ),
                                                   1e-14 ),
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << " Error in T a." );

  Eigen::Matrix< double, 3, 3, Eigen::RowMajor > devT = T - T.trace() / 3.0 * Eigen::Matrix3d::Identity();
  throwExceptionOnFailure( checkIfEqual< double >( Eigen::Matrix< double, 9, 1 >( deviatoricProjector() * vecT ),
                                                   Eigen::Map< const Eigen::Matrix< double, 9, 1 > >( devT.data() ),
                                                   1e-14 ),
                           Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << " Error in dev(T)." );
}

int main()
{

  auto tests = std::vector< std::function< void() > >{ testInitialize_IFourthOrder,
                                                       testInitialize_IFourthOrderTranspose,
                                                       testInitialize_I2xI2,
                                                       testInitialize_Isym,
                                                       testInitialize_Iskew,
                                                       testInitialize_dDeviatoricStress_dStress,
                                                       testInitialize_LeviCivita3D,
                                                       testInitialize_LeviCivita2D,
                                                       testDyadicProduct,
                                                       testVectorizedTensorOperators };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
