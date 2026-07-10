#define SOFA_COSSERAT_CPP_VineEversionPressureForceField

#include <Cosserat/forcefield/standard/VineEversionPressureForceField.h>

#include <sofa/core/ObjectFactory.h>
#include <sofa/core/behavior/MultiMatrixAccessor.h>
#include <sofa/core/behavior/BaseLocalForceFieldMatrix.h>
#include <sofa/core/visual/VisualParams.h>
#include <sofa/helper/AdvancedTimer.h>
#include <sofa/linearalgebra/BaseMatrix.h>

#include <algorithm>
#include <cmath>

namespace sofa::component::forcefield {

namespace {
template<typename T>
T piValue()
{
	return static_cast<T>(3.141592653589793238462643383279502884);
}
} // namespace

template<typename DataTypes>
VineEversionPressureForceField<DataTypes>::VineEversionPressureForceField()
	: d_pressure(initData(&d_pressure, Real(0.0), "pressure",
						  "Internal pressure that drives eversion growth."))
	, d_radius(initData(&d_radius, Real(0.05), "radius",
						"Tube radius used to compute cap area when area <= 0."))
	, d_area(initData(&d_area, Real(0.0), "area",
					  "Optional pressure cap area. If <= 0, pi*radius^2 is used."))
	, d_minLength(initData(&d_minLength, Real(0.0), "minLength",
						   "Lower bound of the active outer length."))
	, d_maxLength(initData(&d_maxLength, Real(1.0), "maxLength",
						   "Upper bound of the active outer length."))
	, d_contactResistance(initData(&d_contactResistance, Real(0.0), "contactResistance",
								   "Constant eversion/contact resistance opposing positive growth."))
	, d_viscousResistance(initData(&d_viscousResistance, Real(0.0), "viscousResistance",
								   "Linear resistance coefficient opposing growth velocity."))
	, d_stopStiffness(initData(&d_stopStiffness, Real(1.0e4), "stopStiffness",
							   "Unilateral length stop stiffness at minLength/maxLength."))
	, d_stopDamping(initData(&d_stopDamping, Real(100.0), "stopDamping",
							 "Unilateral length stop damping at minLength/maxLength."))
	, d_allowRetraction(initData(&d_allowRetraction, false, "allowRetraction",
								 "Allow negative pressure/resistance to pull the growth coordinate backward."))
	, d_index(initData(&d_index, 0u, "index",
					   "Scalar DOF index containing active outer length."))
	, d_lastPressureForce(initData(&d_lastPressureForce, Real(0.0), "lastPressureForce",
								   "Last p*A driving force."))
	, d_lastResistanceForce(initData(&d_lastResistanceForce, Real(0.0), "lastResistanceForce",
									 "Last contact plus viscous resistance."))
	, d_lastNetForce(initData(&d_lastNetForce, Real(0.0), "lastNetForce",
							  "Last generalized force added to the growth coordinate."))
{
}

template<typename DataTypes>
typename VineEversionPressureForceField<DataTypes>::Real
VineEversionPressureForceField<DataTypes>::capArea() const
{
	const Real explicitArea = d_area.getValue();
	if (explicitArea > Real(0))
		return explicitArea;
	const Real radius = std::max(Real(0), d_radius.getValue());
	return piValue<Real>() * radius * radius;
}

template<typename DataTypes>
typename VineEversionPressureForceField<DataTypes>::Real
VineEversionPressureForceField<DataTypes>::pressureForce() const
{
	return d_pressure.getValue() * capArea();
}

template<typename DataTypes>
typename VineEversionPressureForceField<DataTypes>::Real
VineEversionPressureForceField<DataTypes>::scalarCoord(const VecCoord &x) const
{
	const std::size_t idx = static_cast<std::size_t>(d_index.getValue());
	if (idx >= x.size())
		return Real(0);
	return x[idx][0];
}

template<typename DataTypes>
typename VineEversionPressureForceField<DataTypes>::Real
VineEversionPressureForceField<DataTypes>::scalarDeriv(const VecDeriv &v) const
{
	const std::size_t idx = static_cast<std::size_t>(d_index.getValue());
	if (idx >= v.size())
		return Real(0);
	return v[idx][0];
}

template<typename DataTypes>
void VineEversionPressureForceField<DataTypes>::addForce(const sofa::core::MechanicalParams *mparams,
														 DataVecDeriv &d_f,
														 const DataVecCoord &d_x,
														 const DataVecDeriv &d_v)
{
	SOFA_UNUSED(mparams);
	const VecCoord &x = d_x.getValue();
	const VecDeriv &v = d_v.getValue();
	const std::size_t idx = static_cast<std::size_t>(d_index.getValue());
	if (idx >= x.size())
		return;

	const Real l = scalarCoord(x);
	const Real ldot = scalarDeriv(v);
	const Real pressureDrive = pressureForce();
	const Real resistance = d_contactResistance.getValue()
			+ d_viscousResistance.getValue() * std::max(Real(0), ldot);
	Real net = pressureDrive - resistance;

	if (!d_allowRetraction.getValue())
		net = std::max(Real(0), net);
	if (l <= d_minLength.getValue() && net < Real(0))
		net = Real(0);
	if (l >= d_maxLength.getValue() && net > Real(0))
		net = Real(0);
	if (l > d_maxLength.getValue()) {
		net -= d_stopStiffness.getValue() * (l - d_maxLength.getValue());
		net -= d_stopDamping.getValue() * std::max(Real(0), ldot);
	}
	if (l < d_minLength.getValue()) {
		net += d_stopStiffness.getValue() * (d_minLength.getValue() - l);
		net -= d_stopDamping.getValue() * std::min(Real(0), ldot);
	}

	VecDeriv &f = *d_f.beginEdit();
	if (f.size() < x.size())
		f.resize(x.size());
	f[idx][0] += net;
	d_f.endEdit();

	d_lastPressureForce.setValue(pressureDrive);
	d_lastResistanceForce.setValue(resistance);
	d_lastNetForce.setValue(net);
}

template<typename DataTypes>
void VineEversionPressureForceField<DataTypes>::addDForce(const sofa::core::MechanicalParams *mparams,
														  DataVecDeriv &df,
														  const DataVecDeriv &dx)
{
	SOFA_UNUSED(mparams);
	SOFA_UNUSED(df);
	SOFA_UNUSED(dx);
}

template<typename DataTypes>
void VineEversionPressureForceField<DataTypes>::addKToMatrix(sofa::linearalgebra::BaseMatrix *matrix,
															 SReal kFact,
															 unsigned int &offset)
{
	SOFA_UNUSED(matrix);
	SOFA_UNUSED(kFact);
	SOFA_UNUSED(offset);
}

template<typename DataTypes>
double VineEversionPressureForceField<DataTypes>::getPotentialEnergy(const sofa::core::MechanicalParams *mparams,
																	 const DataVecCoord &d_x) const
{
	SOFA_UNUSED(mparams);
	return -static_cast<double>(pressureForce() * scalarCoord(d_x.getValue()));
}

template<typename DataTypes>
void VineEversionPressureForceField<DataTypes>::buildDampingMatrix(sofa::core::behavior::DampingMatrix *matrix)
{
	SOFA_UNUSED(matrix);
}

template class SOFA_COSSERAT_API VineEversionPressureForceField<sofa::defaulttype::Vec1Types>;

} // namespace sofa::component::forcefield

namespace Cosserat {

void registerVineEversionPressureForceField(sofa::core::ObjectFactory *factory)
{
	factory->registerObjects(
			sofa::core::ObjectRegistrationData(
					"Pressure potential force field for a vine robot eversion growth coordinate.")
					.add<sofa::component::forcefield::VineEversionPressureForceField<
							sofa::defaulttype::Vec1Types>>(true));
}

} // namespace Cosserat
