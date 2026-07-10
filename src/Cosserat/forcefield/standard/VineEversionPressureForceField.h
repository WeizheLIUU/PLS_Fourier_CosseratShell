/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Cosserat/config.h>

#include <sofa/core/behavior/ForceField.h>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/linearalgebra/BaseMatrix.h>

namespace sofa::component::forcefield {

/**
 * Pressure actuator for a vine-robot eversion growth coordinate.
 *
 * The mechanical state is a scalar active outer length l. The pressure potential is
 * Pi_p(l) = -p A l, so the generalized force is Q_l = p A. This component does
 * not push shell frames directly.
 */
template<typename DataTypes>
class VineEversionPressureForceField : public sofa::core::behavior::ForceField<DataTypes> {
public:
	SOFA_CLASS(SOFA_TEMPLATE(VineEversionPressureForceField, DataTypes),
			   SOFA_TEMPLATE(sofa::core::behavior::ForceField, DataTypes));

	using Inherit = sofa::core::behavior::ForceField<DataTypes>;
	using Real = typename DataTypes::Real;
	using VecCoord = typename DataTypes::VecCoord;
	using VecDeriv = typename DataTypes::VecDeriv;
	using DataVecCoord = sofa::Data<VecCoord>;
	using DataVecDeriv = sofa::Data<VecDeriv>;

	VineEversionPressureForceField();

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

	void buildDampingMatrix(sofa::core::behavior::DampingMatrix *matrix) override;

protected:
	sofa::Data<Real> d_pressure;
	sofa::Data<Real> d_radius;
	sofa::Data<Real> d_area;
	sofa::Data<Real> d_minLength;
	sofa::Data<Real> d_maxLength;
	sofa::Data<Real> d_contactResistance;
	sofa::Data<Real> d_viscousResistance;
	sofa::Data<Real> d_stopStiffness;
	sofa::Data<Real> d_stopDamping;
	sofa::Data<bool> d_allowRetraction;
	sofa::Data<unsigned int> d_index;
	sofa::Data<Real> d_lastPressureForce;
	sofa::Data<Real> d_lastResistanceForce;
	sofa::Data<Real> d_lastNetForce;

	Real capArea() const;
	Real pressureForce() const;
	Real scalarCoord(const VecCoord &x) const;
	Real scalarDeriv(const VecDeriv &v) const;
};

#if !defined(SOFA_COSSERAT_CPP_VineEversionPressureForceField)
extern template class SOFA_COSSERAT_API VineEversionPressureForceField<sofa::defaulttype::Vec1Types>;
#endif

} // namespace sofa::component::forcefield
