#pragma once

#include <Cosserat/config.h>

#include <sofa/core/behavior/ForceField.h>
#include <sofa/defaulttype/RigidTypes.h>
#include <sofa/linearalgebra/BaseMatrix.h>
#include <sofa/type/Vec.h>

namespace sofa::component::forcefield {

template<class DataTypes>
class VineEversionCapPressureForceField : public sofa::core::behavior::ForceField<DataTypes> {
public:
	SOFA_CLASS(SOFA_TEMPLATE(VineEversionCapPressureForceField, DataTypes),
			   SOFA_TEMPLATE(sofa::core::behavior::ForceField, DataTypes));

	using Inherit = sofa::core::behavior::ForceField<DataTypes>;
	using Real = typename DataTypes::Real;
	using VecCoord = typename DataTypes::VecCoord;
	using VecDeriv = typename DataTypes::VecDeriv;
	using Deriv = typename DataTypes::Deriv;
	using DataVecCoord = sofa::core::objectmodel::Data<VecCoord>;
	using DataVecDeriv = sofa::core::objectmodel::Data<VecDeriv>;
	using Vec3 = sofa::type::Vec<3, Real>;

	VineEversionCapPressureForceField();
	~VineEversionCapPressureForceField() override = default;

	void addForce(const sofa::core::MechanicalParams *mparams,
				  DataVecDeriv &f,
				  const DataVecCoord &x,
				  const DataVecDeriv &v) override;

	void addDForce(const sofa::core::MechanicalParams *mparams,
				   DataVecDeriv &df,
				   const DataVecDeriv &dx) override;

	void addKToMatrix(sofa::linearalgebra::BaseMatrix *matrix,
					  SReal kFact,
					  unsigned int &offset) override;

	double getPotentialEnergy(const sofa::core::MechanicalParams *mparams,
							  const DataVecCoord &x) const override;

protected:
	Real capArea() const;
	Vec3 forceDirection(const VecCoord &x) const;

	sofa::Data<Real> d_pressure;
	sofa::Data<Real> d_radius;
	sofa::Data<Real> d_area;
	sofa::Data<unsigned int> d_index;
	sofa::Data<Vec3> d_direction;
	sofa::Data<bool> d_followerDirection;
	sofa::Data<Real> d_lastForce;
};

#if !defined(SOFA_COSSERAT_CPP_VineEversionCapPressureForceField)
extern template class SOFA_COSSERAT_API VineEversionCapPressureForceField<sofa::defaulttype::Rigid3Types>;
#endif

} // namespace sofa::component::forcefield
