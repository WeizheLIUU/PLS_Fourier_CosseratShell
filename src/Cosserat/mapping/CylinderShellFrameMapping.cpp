/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#define SOFA_COSSERAT_CPP_CylinderShellFrameMapping

#include <Cosserat/mapping/CylinderShellFrameMapping.inl>

#include <sofa/core/ObjectFactory.h>
#include <sofa/defaulttype/RigidTypes.h>
#include <sofa/defaulttype/VecTypes.h>

using namespace sofa::defaulttype;

namespace Cosserat::mapping {

template class SOFA_COSSERAT_API CylinderShellFrameMapping<Rigid3Types, Vec3Types>;

} // namespace Cosserat::mapping

namespace Cosserat {

void registerCylinderShellFrameMapping(sofa::core::ObjectFactory *factory)
{
	factory->registerObjects(
		sofa::core::ObjectRegistrationData(
			"Maps multiple Cosserat rod frame states to sampled shell closed cylindrical shell points. "
			"Designed to be used with the Frames2StrainCosseratMapping rod formulation.")
			.addAlias("RouteCCylinderShellMapping")
			.add<mapping::CylinderShellFrameMapping<Rigid3Types, Vec3Types>>());
}

} // namespace Cosserat
