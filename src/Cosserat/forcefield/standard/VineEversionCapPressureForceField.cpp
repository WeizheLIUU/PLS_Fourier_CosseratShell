#define SOFA_COSSERAT_CPP_VineEversionCapPressureForceField

#include <Cosserat/forcefield/standard/VineEversionCapPressureForceField.h>

#include <sofa/core/MechanicalParams.h>
#include <sofa/core/ObjectFactory.h>

#include <algorithm>
#include <cmath>

namespace sofa::component::forcefield {

namespace {
template<typename Real>
Real piValue()
{
	return static_cast<Real>(3.141592653589793238462643383279502884);
}
} // namespace

template<class DataTypes>
VineEversionCapPressureForceField<DataTypes>::VineEversionCapPressureForceField()
	: d_pressure(this->initData(&d_pressure, Real(0), "pressure", "Internal pressure."))
	, d_radius(this->initData(&d_radius, Real(0.05), "radius", "Tube radius used when area <= 0."))
	, d_area(this->initData(&d_area, Real(0), "area", "Effective cap area for this force field."))
	, d_index(this->initData(&d_index, 0u, "index", "Frame index receiving the cap pressure resultant."))
	, d_direction(this->initData(&d_direction, Vec3(1, 0, 0), "direction", "World pressure thrust direction."))
	, d_followerDirection(this->initData(&d_followerDirection, false, "followerDirection", "Use the selected frame local x axis as thrust direction."))
	, d_lastForce(this->initData(&d_lastForce, Real(0), "lastForce", "Last scalar p*A pressure force."))
{
}

template<class DataTypes>
typename VineEversionCapPressureForceField<DataTypes>::Real
VineEversionCapPressureForceField<DataTypes>::capArea() const
{
	const Real explicitArea = d_area.getValue();
	if (explicitArea > Real(0))
		return explicitArea;
	const Real radius = std::max(Real(0), d_radius.getValue());
	return piValue<Real>() * radius * radius;
}

template<class DataTypes>
typename VineEversionCapPressureForceField<DataTypes>::Vec3
VineEversionCapPressureForceField<DataTypes>::forceDirection(const VecCoord &x) const
{
	const std::size_t idx = static_cast<std::size_t>(d_index.getValue());
	Vec3 dir = d_direction.getValue();
	if (d_followerDirection.getValue() && idx < x.size())
		dir = x[idx].getOrientation().rotate(Vec3(1, 0, 0));
	const Real n = dir.norm();
	if (n <= Real(1.0e-14))
		return Vec3(1, 0, 0);
	return dir / n;
}

template<class DataTypes>
void VineEversionCapPressureForceField<DataTypes>::addForce(const sofa::core::MechanicalParams *mparams,
															DataVecDeriv &d_f,
															const DataVecCoord &d_x,
															const DataVecDeriv &d_v)
{
	SOFA_UNUSED(mparams);
	SOFA_UNUSED(d_v);
	const VecCoord &x = d_x.getValue();
	const std::size_t idx = static_cast<std::size_t>(d_index.getValue());
	if (idx >= x.size())
		return;

	const Real force = std::max(Real(0), d_pressure.getValue()) * capArea();
	const Vec3 linearForce = forceDirection(x) * force;
	VecDeriv &f = *d_f.beginEdit();
	if (f.size() < x.size())
		f.resize(x.size());
	f[idx] += Deriv(linearForce, Vec3(0, 0, 0));
	d_f.endEdit();
	d_lastForce.setValue(force);
}

template<class DataTypes>
void VineEversionCapPressureForceField<DataTypes>::addDForce(const sofa::core::MechanicalParams *mparams,
															 DataVecDeriv &df,
															 const DataVecDeriv &dx)
{
	SOFA_UNUSED(mparams);
	SOFA_UNUSED(df);
	SOFA_UNUSED(dx);
}

template<class DataTypes>
void VineEversionCapPressureForceField<DataTypes>::addKToMatrix(sofa::linearalgebra::BaseMatrix *matrix,
																SReal kFact,
																unsigned int &offset)
{
	SOFA_UNUSED(matrix);
	SOFA_UNUSED(kFact);
	SOFA_UNUSED(offset);
}

template<class DataTypes>
double VineEversionCapPressureForceField<DataTypes>::getPotentialEnergy(
	const sofa::core::MechanicalParams *mparams,
	const DataVecCoord &d_x) const
{
	SOFA_UNUSED(mparams);
	const VecCoord &x = d_x.getValue();
	const std::size_t idx = static_cast<std::size_t>(d_index.getValue());
	if (idx >= x.size())
		return 0.0;
	const Real force = std::max(Real(0), d_pressure.getValue()) * capArea();
	return -static_cast<double>(force * (forceDirection(x) * x[idx].getCenter()));
}

template class SOFA_COSSERAT_API VineEversionCapPressureForceField<sofa::defaulttype::Rigid3Types>;

} // namespace sofa::component::forcefield

namespace Cosserat {

void registerVineEversionCapPressureForceField(sofa::core::ObjectFactory *factory)
{
	factory->registerObjects(
		sofa::core::ObjectRegistrationData("Cap pressure resultant for a vine robot eversion front.")
			.add<sofa::component::forcefield::VineEversionCapPressureForceField<sofa::defaulttype::Rigid3Types>>(true));
}

} // namespace Cosserat
