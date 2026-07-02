/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#define SOFA_COSSERAT_CPP_ShellGaussPointMapping

#include <Cosserat/mapping/ShellGaussPointMapping.inl>

#include <sofa/core/ObjectFactory.h>
#include <sofa/defaulttype/VecTypes.h>

using namespace sofa::defaulttype;

namespace Cosserat::mapping {

template class SOFA_COSSERAT_API ShellGaussPointMapping<Vec6Types, Vec3Types>;

} // namespace Cosserat::mapping

namespace Cosserat {

void registerShellGaussPointMapping(sofa::core::ObjectFactory *factory)
{
	factory->registerObjects(
		sofa::core::ObjectRegistrationData(
			"Maps the concatenated PCS strain state to shell points using the shell Gauss-point pose interpolation.")
			.addAlias("RouteCShellGaussPointMapping")
			.add<mapping::ShellGaussPointMapping<Vec6Types, Vec3Types>>());
}

} // namespace Cosserat
