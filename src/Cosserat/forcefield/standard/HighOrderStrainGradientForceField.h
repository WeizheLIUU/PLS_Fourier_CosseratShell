/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Cosserat/config.h>

#include <sofa/core/behavior/ForceField.h>
#include <sofa/core/behavior/MultiMatrixAccessor.h>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/type/vector.h>

namespace sofa::component::forcefield {

/**
 * Modal strain-gradient regularization for high-order axial strain coefficients.
 *
 * The state layout matches HighOrderAxialStrainMapping:
 *
 *   ((rod * nSections + section) * (order + 1) + coefficient) -> Vec6
 *
 * coefficient 0 is the mean PCS strain and is never penalized. coefficient 1 and
 * 2 are the linear and quadratic axial modes. This force field adds
 *
 *   E = 1/2 sum_i k_i ||a_i||^2
 *
 * with k_i derived from a continuous ||d xi / ds||^2 strain-gradient energy.
 */
template<typename DataTypes>
class HighOrderStrainGradientForceField : public sofa::core::behavior::ForceField<DataTypes> {
public:
	SOFA_CLASS(SOFA_TEMPLATE(HighOrderStrainGradientForceField, DataTypes),
			   SOFA_TEMPLATE(sofa::core::behavior::ForceField, DataTypes));

	using Inherit = sofa::core::behavior::ForceField<DataTypes>;
	using Real = typename DataTypes::Real;
	using VecCoord = typename DataTypes::VecCoord;
	using VecDeriv = typename DataTypes::VecDeriv;
	using DataVecCoord = sofa::Data<VecCoord>;
	using DataVecDeriv = sofa::Data<VecDeriv>;

	HighOrderStrainGradientForceField();
	~HighOrderStrainGradientForceField() override = default;

	void init() override;
	void reinit() override;

	void addForce(const sofa::core::MechanicalParams *mparams,
				  DataVecDeriv &f,
				  const DataVecCoord &x,
				  const DataVecDeriv &v) override;

	void addDForce(const sofa::core::MechanicalParams *mparams,
				   DataVecDeriv &df,
				   const DataVecDeriv &dx) override;

	void addKToMatrix(const sofa::core::MechanicalParams *mparams,
					  const sofa::core::behavior::MultiMatrixAccessor *matrix) override;

	double getPotentialEnergy(const sofa::core::MechanicalParams *mparams,
							  const DataVecCoord &x) const override;

protected:
	sofa::Data<unsigned int> d_nRods;
	sofa::Data<unsigned int> d_nSections;
	sofa::Data<unsigned int> d_order;
	sofa::Data<Real> d_length;
	sofa::Data<Real> d_gradientStiffness;
	sofa::Data<Real> d_jumpStiffness;
	sofa::Data<Real> d_linearScale;
	sofa::Data<Real> d_quadraticScale;
	sofa::Data<bool> d_enableDiagnostics;
	sofa::Data<Real> d_lastEnergy;

private:
	unsigned int order() const;
	unsigned int coefficientCount() const;
	std::size_t expectedSize() const;
	std::size_t index(unsigned int rod, unsigned int section, unsigned int coefficient) const;
	double modalStiffness(unsigned int coefficient) const;
	double endpointBasis(unsigned int coefficient, bool rightEndpoint) const;
};

#if !defined(SOFA_COSSERAT_CPP_HighOrderStrainGradientForceField)
extern template class SOFA_COSSERAT_API HighOrderStrainGradientForceField<sofa::defaulttype::Vec6Types>;
#endif

} // namespace sofa::component::forcefield
