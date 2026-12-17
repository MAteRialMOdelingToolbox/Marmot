#include "Marmot/GeneralGradientEnhancedDisplacementFiniteElement.h"
#include "Marmot/MarmotElementFactory.h"
#include "Marmot/MarmotFiniteElement.h"

namespace {
  using namespace Marmot::Discretizations::Elements;

  template < class T,
             Marmot::Discretizations::Elements::Quadrature::QuadratureRule quadratureRule,
             typename T::SectionType                                       sectionType >
  Marmot::Registry::ElementFactory::elementFactoryFunction makeFactoryFunction()
  {
    return []( int elementID ) -> Marmot::Discretizations::Elements::Element* {
      return new T( elementID, quadratureRule, sectionType );
    };
  }

  // bars of the uniaxial stress section: rules as for C1D2, C1D3 and C1D3R
  const static bool GC1D2_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "GC1D2",
                     makeFactoryFunction<
                       GeneralGradientEnhancedDisplacementFiniteElement< 1, 2 >,
                       Quadrature::gaussExactToDegree( 2 ),
                       GeneralGradientEnhancedDisplacementFiniteElement< 1, 2 >::UniaxialStress >() );

  const static bool GC1D3_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "GC1D3",
                     makeFactoryFunction<
                       GeneralGradientEnhancedDisplacementFiniteElement< 1, 3 >,
                       Quadrature::gaussExactToDegree( 4 ),
                       GeneralGradientEnhancedDisplacementFiniteElement< 1, 3 >::UniaxialStress >() );

  const static bool GC1D3R_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "GC1D3R",
                     makeFactoryFunction<
                       GeneralGradientEnhancedDisplacementFiniteElement< 1, 3 >,
                       Quadrature::gaussExactToDegree( 3 ),
                       GeneralGradientEnhancedDisplacementFiniteElement< 1, 3 >::UniaxialStress >() );

  const static bool GCPS4_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "GCPS4",
                     makeFactoryFunction< GeneralGradientEnhancedDisplacementFiniteElement< 2, 4 >,
                                          Quadrature::gaussExactToDegree( 2 ),
                                          GeneralGradientEnhancedDisplacementFiniteElement< 2, 4 >::PlaneStress >() );

  const static bool GCPS8_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "GCPS8",
                     makeFactoryFunction< GeneralGradientEnhancedDisplacementFiniteElement< 2, 8 >,
                                          Quadrature::gaussExactToDegree( 4 ),
                                          GeneralGradientEnhancedDisplacementFiniteElement< 2, 8 >::PlaneStress >() );

  const static bool GCPE4_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "GCPE4",
                     makeFactoryFunction< GeneralGradientEnhancedDisplacementFiniteElement< 2, 4 >,
                                          Quadrature::gaussExactToDegree( 2 ),
                                          GeneralGradientEnhancedDisplacementFiniteElement< 2, 4 >::PlaneStrain >() );

  const static bool GCPE8_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "GCPE8",
                     makeFactoryFunction< GeneralGradientEnhancedDisplacementFiniteElement< 2, 8 >,
                                          Quadrature::gaussExactToDegree( 4 ),
                                          GeneralGradientEnhancedDisplacementFiniteElement< 2, 8 >::PlaneStrain >() );
  const static bool GCPS8R_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "GCPS8R",
                     makeFactoryFunction< GeneralGradientEnhancedDisplacementFiniteElement< 2, 8 >,
                                          Quadrature::gaussExactToDegree( 3 ),
                                          GeneralGradientEnhancedDisplacementFiniteElement< 2, 8 >::PlaneStress >() );
  const static bool GCPE8R_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "GCPE8R",
                     makeFactoryFunction< GeneralGradientEnhancedDisplacementFiniteElement< 2, 8 >,
                                          Quadrature::gaussExactToDegree( 3 ),
                                          GeneralGradientEnhancedDisplacementFiniteElement< 2, 8 >::PlaneStrain >() );

  // axisymmetric: r = x_1, z = x_2, integrated over the full ring; rules as for GCPE4, GCPE8R and GCPE8
  const static bool GCAX4_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "GCAX4",
                     makeFactoryFunction< GeneralGradientEnhancedDisplacementFiniteElement< 2, 4 >,
                                          Quadrature::gaussExactToDegree( 2 ),
                                          GeneralGradientEnhancedDisplacementFiniteElement< 2, 4 >::Axisymmetric >() );

  const static bool GCAX8R_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "GCAX8R",
                     makeFactoryFunction< GeneralGradientEnhancedDisplacementFiniteElement< 2, 8 >,
                                          Quadrature::gaussExactToDegree( 3 ),
                                          GeneralGradientEnhancedDisplacementFiniteElement< 2, 8 >::Axisymmetric >() );

  const static bool GCAX8_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "GCAX8",
                     makeFactoryFunction< GeneralGradientEnhancedDisplacementFiniteElement< 2, 8 >,
                                          Quadrature::gaussExactToDegree( 4 ),
                                          GeneralGradientEnhancedDisplacementFiniteElement< 2, 8 >::Axisymmetric >() );

  const static bool GC3D8_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "GC3D8",
                     makeFactoryFunction<
                       GeneralGradientEnhancedDisplacementFiniteElement< 3, 8 >,
                       Quadrature::gaussExactToDegree( 2 ),
                       GeneralGradientEnhancedDisplacementFiniteElement< 3, 8 >::SectionType::Solid >() );

  const static bool GC3D20_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "GC3D20",
                     makeFactoryFunction<
                       GeneralGradientEnhancedDisplacementFiniteElement< 3, 20 >,
                       Quadrature::gaussExactToDegree( 4 ),
                       GeneralGradientEnhancedDisplacementFiniteElement< 3, 20 >::SectionType::Solid >() );

  const static bool GC3D20R_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "GC3D20R",
                     makeFactoryFunction<
                       GeneralGradientEnhancedDisplacementFiniteElement< 3, 20 >,
                       Quadrature::gaussExactToDegree( 3 ),
                       GeneralGradientEnhancedDisplacementFiniteElement< 3, 20 >::SectionType::Solid >() );

  const static bool G2GCPS4_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "G2GCPS4",
                     makeFactoryFunction<
                       GeneralGradientEnhancedDisplacementFiniteElement< 2, 4, 2 >,
                       Quadrature::gaussExactToDegree( 2 ),
                       GeneralGradientEnhancedDisplacementFiniteElement< 2, 4, 2 >::PlaneStress >() );

  const static bool G2GCPS8_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "G2GCPS8",
                     makeFactoryFunction<
                       GeneralGradientEnhancedDisplacementFiniteElement< 2, 8, 2 >,
                       Quadrature::gaussExactToDegree( 4 ),
                       GeneralGradientEnhancedDisplacementFiniteElement< 2, 8, 2 >::PlaneStress >() );

  const static bool G2GCPS8R_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "G2GCPS8R",
                     makeFactoryFunction<
                       GeneralGradientEnhancedDisplacementFiniteElement< 2, 8, 2 >,
                       Quadrature::gaussExactToDegree( 3 ),
                       GeneralGradientEnhancedDisplacementFiniteElement< 2, 8, 2 >::PlaneStress >() );

  const static bool G2GC3D8_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "G2GC3D8",
                     makeFactoryFunction<
                       GeneralGradientEnhancedDisplacementFiniteElement< 3, 8, 2 >,
                       Quadrature::gaussExactToDegree( 2 ),
                       GeneralGradientEnhancedDisplacementFiniteElement< 3, 8, 2 >::SectionType::Solid >() );

  const static bool G2GC3D20_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "G2GC3D20",
                     makeFactoryFunction<
                       GeneralGradientEnhancedDisplacementFiniteElement< 3, 20, 2 >,
                       Quadrature::gaussExactToDegree( 4 ),
                       GeneralGradientEnhancedDisplacementFiniteElement< 3, 20, 2 >::SectionType::Solid >() );

  const static bool G2GC3D20R_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "G2GC3D20R",
                     makeFactoryFunction<
                       GeneralGradientEnhancedDisplacementFiniteElement< 3, 20, 2 >,
                       Quadrature::gaussExactToDegree( 3 ),
                       GeneralGradientEnhancedDisplacementFiniteElement< 3, 20, 2 >::SectionType::Solid >() );

  const static bool G6GCPS8_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "G6GCPS8",
                     makeFactoryFunction<
                       GeneralGradientEnhancedDisplacementFiniteElement< 2, 8, 6 >,
                       Quadrature::gaussExactToDegree( 4 ),
                       GeneralGradientEnhancedDisplacementFiniteElement< 2, 8, 6 >::PlaneStress >() );

  const static bool G6GC3D8_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "G6GC3D8",
                     makeFactoryFunction<
                       GeneralGradientEnhancedDisplacementFiniteElement< 3, 8, 6 >,
                       Quadrature::gaussExactToDegree( 2 ),
                       GeneralGradientEnhancedDisplacementFiniteElement< 3, 8, 6 >::SectionType::Solid >() );

  const static bool G6GC3D20_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "G6GC3D20",
                     makeFactoryFunction<
                       GeneralGradientEnhancedDisplacementFiniteElement< 3, 20, 6 >,
                       Quadrature::gaussExactToDegree( 4 ),
                       GeneralGradientEnhancedDisplacementFiniteElement< 3, 20, 6 >::SectionType::Solid >() );

  const static bool G6GC3D20R_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "G6GC3D20R",
                     makeFactoryFunction<
                       GeneralGradientEnhancedDisplacementFiniteElement< 3, 20, 6 >,
                       Quadrature::gaussExactToDegree( 3 ),
                       GeneralGradientEnhancedDisplacementFiniteElement< 3, 20, 6 >::SectionType::Solid >() );

  const static bool G6GCPS8M_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "G6GCPS8M",
                     makeFactoryFunction<
                       GeneralGradientEnhancedDisplacementFiniteElement< 2, 8, 6, 4 >,
                       Quadrature::gaussExactToDegree( 4 ),
                       GeneralGradientEnhancedDisplacementFiniteElement< 2, 8, 6, 4 >::PlaneStress >() );

  const static bool G6GC3D20RM_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "G6GC3D20RM",
                     makeFactoryFunction<
                       GeneralGradientEnhancedDisplacementFiniteElement< 3, 20, 6, 8 >,
                       Quadrature::gaussExactToDegree( 3 ),
                       GeneralGradientEnhancedDisplacementFiniteElement< 3, 20, 6, 8 >::SectionType::Solid >() );

  const static bool G6GC3D20M_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "G6GC3D20M",
                     makeFactoryFunction<
                       GeneralGradientEnhancedDisplacementFiniteElement< 3, 20, 6, 8 >,
                       Quadrature::gaussExactToDegree( 4 ),
                       GeneralGradientEnhancedDisplacementFiniteElement< 3, 20, 6, 8 >::SectionType::Solid >() );

} // namespace
