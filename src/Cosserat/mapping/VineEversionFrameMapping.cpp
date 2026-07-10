#define SOFA_COSSERAT_CPP_VineEversionFrameMapping

#include <Cosserat/mapping/VineEversionFrameMapping.inl>

#include <sofa/core/ObjectFactory.h>
#include <sofa/core/Mapping.inl>
#include <sofa/defaulttype/RigidTypes.h>
#include <sofa/defaulttype/VecTypes.h>

using namespace sofa::defaulttype;

namespace Cosserat::mapping {

template class SOFA_COSSERAT_API VineEversionFrameMapping<Vec1Types, Rigid3Types>;

} // namespace Cosserat::mapping

namespace sofa::core {

template class Mapping<sofa::defaulttype::Vec1Types, sofa::defaulttype::Rigid3Types>;

} // namespace sofa::core

namespace Cosserat {

void registerVineEversionFrameMapping(sofa::core::ObjectFactory *factory)
{
	factory->registerObjects(
		sofa::core::ObjectRegistrationData(
				"Maps a scalar vine eversion length to a Rigid3 frame chain.")
			.add<Cosserat::mapping::VineEversionFrameMapping<Vec1Types, Rigid3Types>>());
}

} // namespace Cosserat
