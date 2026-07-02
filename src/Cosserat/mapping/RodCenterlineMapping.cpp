/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#define SOFA_COSSERAT_CPP_RodCenterlineMapping

#include <Cosserat/mapping/RodCenterlineMapping.inl>

#include <sofa/core/ObjectFactory.h>
#include <sofa/defaulttype/VecTypes.h>

using namespace sofa::defaulttype;

namespace Cosserat::mapping {

template class SOFA_COSSERAT_API RodCenterlineMapping<Vec6Types, Vec3Types>;

} // namespace Cosserat::mapping

namespace Cosserat {

void registerRodCenterlineMapping(sofa::core::ObjectFactory *factory)
{
	factory->registerObjects(
		sofa::core::ObjectRegistrationData(
				"Maps one Cosserat rod PCS strain state to an SE(3)-sampled Vec3 centerline for smooth visualization.")
			.addAlias("RouteCRodCenterlineMapping")
			.add<mapping::RodCenterlineMapping<Vec6Types, Vec3Types>>());
}

} // namespace Cosserat
