/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#define SOFA_COSSERAT_CPP_ShellFrameMapping

#include <Cosserat/mapping/ShellFrameMapping.inl>

#include <sofa/core/ObjectFactory.h>
#include <sofa/defaulttype/RigidTypes.h>
#include <sofa/defaulttype/VecTypes.h>

using namespace sofa::defaulttype;

namespace Cosserat::mapping {

template class SOFA_COSSERAT_API ShellFrameMapping<Rigid3Types, Vec3Types>;

} // namespace Cosserat::mapping

namespace Cosserat {

void registerShellFrameMapping(sofa::core::ObjectFactory *factory)
{
	factory->registerObjects(
		sofa::core::ObjectRegistrationData(
			"Maps multiple Cosserat rod frame states to sampled open or closed shell surface points. "
			"Designed to be used with the Frames2StrainCosseratMapping rod formulation.")
			.add<mapping::ShellFrameMapping<Rigid3Types, Vec3Types>>());
}

} // namespace Cosserat
