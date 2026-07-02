/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#define SOFA_COSSERAT_CPP_StrainAssemblyMapping

#include <Cosserat/mapping/StrainAssemblyMapping.inl>

#include <sofa/core/ObjectFactory.h>
#include <sofa/defaulttype/VecTypes.h>

namespace Cosserat::mapping {

template class SOFA_COSSERAT_API StrainAssemblyMapping<sofa::defaulttype::Vec6Types>;

} // namespace Cosserat::mapping

namespace Cosserat {

void registerStrainAssemblyMapping(sofa::core::ObjectFactory *factory)
{
	factory->registerObjects(
			sofa::core::ObjectRegistrationData(
					"Concatenates per-rod Vec6d strain states into one shell q vector.")
					.addAlias("RouteCStrainAssemblyMapping")
					.add<mapping::StrainAssemblyMapping<sofa::defaulttype::Vec6Types>>(true));
}

} // namespace Cosserat
