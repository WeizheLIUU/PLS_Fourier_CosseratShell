/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#define SOFA_COSSERAT_CPP_HighOrderAxialStrainMapping

#include <Cosserat/mapping/HighOrderAxialStrainMapping.inl>

#include <sofa/core/ObjectFactory.h>
#include <sofa/defaulttype/VecTypes.h>

namespace Cosserat::mapping {

template class SOFA_COSSERAT_API HighOrderAxialStrainMapping<sofa::defaulttype::Vec6Types>;

} // namespace Cosserat::mapping

namespace Cosserat {

void registerHighOrderAxialStrainMapping(sofa::core::ObjectFactory *factory)
{
	factory->registerObjects(
			sofa::core::ObjectRegistrationData(
					"Projects high-order axial Vec6 strain coefficients to virtual constant PCS sections.")
					.addAlias("RouteCHighOrderAxialStrainMapping")
					.add<mapping::HighOrderAxialStrainMapping<sofa::defaulttype::Vec6Types>>(true));
}

} // namespace Cosserat
