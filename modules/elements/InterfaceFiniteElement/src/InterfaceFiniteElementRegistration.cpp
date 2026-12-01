#include "Marmot/EquilibratedInterfaceFiniteElement.h"
#include "Marmot/InterfaceFiniteElement.h"
#include "Marmot/MarmotElementFactory.h"
#include "Marmot/MarmotFiniteElement.h"
#include "Marmot/StabilizedPressureInterfaceFiniteElement.h"

namespace {
  using namespace Marmot::Discretizations::Elements;

  /**
   * @brief Create the factory function of an element type.
   *
   * @tparam T element type
   * @tparam integrationType integration type of the created elements
   * @tparam sectionType section type of the created elements
   * @return a function that creates an element of type T from an element number
   */
  template < class T,
             Marmot::Discretizations::Elements::Quadrature::IntegrationTypes integrationType,
             typename T::SectionType                                         sectionType >
  Marmot::Registry::ElementFactory::elementFactoryFunction makeFactoryFunction()
  {
    return []( int elementID ) -> Marmot::Discretizations::Elements::Element* {
      return new T( elementID, integrationType, sectionType );
    };
  }

  using namespace Marmot::Discretizations::Elements::Quadrature;

  const static bool ILINE2_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "ILINE2",
                     makeFactoryFunction< InterfaceFiniteElement< 2, 4 >,
                                          FullIntegration,
                                          InterfaceFiniteElement< 2, 4 >::SectionType::Interface >() );

  const static bool IQUAD4_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "IQUAD4",
                     makeFactoryFunction< InterfaceFiniteElement< 3, 8 >,
                                          FullIntegration,
                                          InterfaceFiniteElement< 3, 8 >::SectionType::Interface >() );

  const static bool YILINE2_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "YILINE2",
                     makeFactoryFunction< EquilibratedInterfaceFiniteElement< 2, 4 >,
                                          FullIntegration,
                                          EquilibratedInterfaceFiniteElement< 2, 4 >::SectionType::Interface >() );

  const static bool YIQUAD4_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "YIQUAD4",
                     makeFactoryFunction< EquilibratedInterfaceFiniteElement< 3, 8 >,
                                          FullIntegration,
                                          EquilibratedInterfaceFiniteElement< 3, 8 >::SectionType::Interface >() );

  const static bool YIQUAD4_STABP_MINI_isRegistered = Marmot::Registry::ElementFactory::
    registerElement( "YIQUAD4_STABP_MINI",
                     makeFactoryFunction<
                       StabilizedPressureInterfaceFiniteElement< 3, 8 >,
                       FullIntegration,
                       StabilizedPressureInterfaceFiniteElement< 3, 8 >::SectionType::Interface >() );

} // namespace