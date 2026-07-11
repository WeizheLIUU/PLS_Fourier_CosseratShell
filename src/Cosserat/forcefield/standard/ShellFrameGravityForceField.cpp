#define SOFA_COSSERAT_CPP_ShellFrameGravityForceField

#include <Cosserat/forcefield/standard/ShellFrameGravityForceField.h>

#include <sofa/core/MechanicalParams.h>
#include <sofa/core/ObjectFactory.h>

#include <algorithm>

namespace sofa::component::forcefield {

template<class DataTypes>
ShellFrameGravityForceField<DataTypes>::ShellFrameGravityForceField()
	: d_totalMass(this->initData(&d_totalMass, Real(0), "totalMass",
							 "Shell mass represented by this frame force field."))
	, d_indices(this->initData(&d_indices, "indices",
						 "Frame indices receiving gravity; empty selects all frames."))
	, d_massWeights(this->initData(&d_massWeights, "massWeights",
							 "Optional non-negative relative frame masses, normalized to totalMass."))
{
}

template<class DataTypes>
void ShellFrameGravityForceField<DataTypes>::addForce(const sofa::core::MechanicalParams *mparams,
												   DataVecDeriv &d_f,
												   const DataVecCoord &d_x,
												   const DataVecDeriv &d_v)
{
	SOFA_UNUSED(mparams);
	SOFA_UNUSED(d_v);
	const VecCoord &x = d_x.getValue();
	if (x.empty() || d_totalMass.getValue() <= Real(0))
		return;

	sofa::type::vector<unsigned int> indices = d_indices.getValue();
	if (indices.empty()) {
		indices.resize(x.size());
		for (std::size_t i = 0; i < x.size(); ++i)
			indices[i] = static_cast<unsigned int>(i);
	}
	const auto &weights = d_massWeights.getValue();
	Real weightSum = Real(0);
	if (weights.size() == indices.size()) {
		for (const Real weight : weights)
			weightSum += std::max(Real(0), weight);
	}
	const bool useUniformWeights = weightSum <= Real(0);
	if (useUniformWeights)
		weightSum = static_cast<Real>(indices.size());

	const auto &gravity = this->getContext()->getGravity();
	const Vec3 gravityForce(gravity[0], gravity[1], gravity[2]);
	VecDeriv &f = *d_f.beginEdit();
	if (f.size() < x.size())
		f.resize(x.size());
	for (std::size_t i = 0; i < indices.size(); ++i) {
		const std::size_t index = static_cast<std::size_t>(indices[i]);
		if (index >= x.size())
			continue;
		const Real weight = !useUniformWeights && weights.size() == indices.size()
			? std::max(Real(0), weights[i])
			: Real(1);
		const Real pointMass = d_totalMass.getValue() * weight / weightSum;
		f[index] += Deriv(pointMass * gravityForce, Vec3(0, 0, 0));
	}
	d_f.endEdit();
}

template<class DataTypes>
void ShellFrameGravityForceField<DataTypes>::addDForce(const sofa::core::MechanicalParams *mparams,
													DataVecDeriv &df,
													const DataVecDeriv &dx)
{
	SOFA_UNUSED(mparams);
	SOFA_UNUSED(df);
	SOFA_UNUSED(dx);
}

template<class DataTypes>
void ShellFrameGravityForceField<DataTypes>::addKToMatrix(sofa::linearalgebra::BaseMatrix *matrix,
													  SReal kFact,
													  unsigned int &offset)
{
	SOFA_UNUSED(matrix);
	SOFA_UNUSED(kFact);
	SOFA_UNUSED(offset);
}

template<class DataTypes>
double ShellFrameGravityForceField<DataTypes>::getPotentialEnergy(
	const sofa::core::MechanicalParams *mparams,
	const DataVecCoord &d_x) const
{
	SOFA_UNUSED(mparams);
	const VecCoord &x = d_x.getValue();
	if (x.empty() || d_totalMass.getValue() <= Real(0))
		return 0.0;

	sofa::type::vector<unsigned int> indices = d_indices.getValue();
	if (indices.empty()) {
		indices.resize(x.size());
		for (std::size_t i = 0; i < x.size(); ++i)
			indices[i] = static_cast<unsigned int>(i);
	}
	const auto &weights = d_massWeights.getValue();
	Real weightSum = Real(0);
	if (weights.size() == indices.size()) {
		for (const Real weight : weights)
			weightSum += std::max(Real(0), weight);
	}
	const bool useUniformWeights = weightSum <= Real(0);
	if (useUniformWeights)
		weightSum = static_cast<Real>(indices.size());

	const auto &gravity = this->getContext()->getGravity();
	double energy = 0.0;
	for (std::size_t i = 0; i < indices.size(); ++i) {
		const std::size_t index = static_cast<std::size_t>(indices[i]);
		if (index >= x.size())
			continue;
		const Real weight = !useUniformWeights && weights.size() == indices.size()
			? std::max(Real(0), weights[i])
			: Real(1);
		const Real pointMass = d_totalMass.getValue() * weight / weightSum;
		const auto &center = x[index].getCenter();
		energy -= static_cast<double>(pointMass)
			* (static_cast<double>(gravity[0]) * center[0]
			   + static_cast<double>(gravity[1]) * center[1]
			   + static_cast<double>(gravity[2]) * center[2]);
	}
	return energy;
}

template class SOFA_COSSERAT_API ShellFrameGravityForceField<sofa::defaulttype::Rigid3Types>;

} // namespace sofa::component::forcefield

namespace Cosserat {

void registerShellFrameGravityForceField(sofa::core::ObjectFactory *factory)
{
	factory->registerObjects(
		sofa::core::ObjectRegistrationData("Applies root gravity to shell frames without adding mass.")
			.add<sofa::component::forcefield::ShellFrameGravityForceField<sofa::defaulttype::Rigid3Types>>(true));
}

} // namespace Cosserat
