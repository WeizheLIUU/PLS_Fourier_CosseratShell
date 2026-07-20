#pragma once

#include <Cosserat/config.h>

#include <sofa/core/behavior/ForceField.h>
#include <sofa/defaulttype/RigidTypes.h>
#include <sofa/linearalgebra/BaseMatrix.h>
#include <sofa/type/Vec.h>
#include <sofa/type/vector.h>

#include <cstddef>
#include <vector>

namespace sofa::component::forcefield {

/**
 * Applies the context gravity to selected shell frame nodes without adding a
 * mass contribution to the SOFA system matrix.
 */
template<class DataTypes>
class ShellFrameGravityForceField : public sofa::core::behavior::ForceField<DataTypes> {
public:
	SOFA_CLASS(SOFA_TEMPLATE(ShellFrameGravityForceField, DataTypes),
			   SOFA_TEMPLATE(sofa::core::behavior::ForceField, DataTypes));

	using Inherit = sofa::core::behavior::ForceField<DataTypes>;
	using Real = typename DataTypes::Real;
	using VecCoord = typename DataTypes::VecCoord;
	using VecDeriv = typename DataTypes::VecDeriv;
	using Deriv = typename DataTypes::Deriv;
	using DataVecCoord = sofa::core::objectmodel::Data<VecCoord>;
	using DataVecDeriv = sofa::core::objectmodel::Data<VecDeriv>;
	using Vec3 = sofa::type::Vec<3, Real>;

	ShellFrameGravityForceField();
	~ShellFrameGravityForceField() override = default;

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
	struct FrameMass {
		std::size_t index = 0;
		Real value = Real(0);
	};

	std::vector<FrameMass> distributedMasses(const VecCoord &x) const;

	sofa::Data<Real> d_totalMass;
	sofa::Data<sofa::type::vector<unsigned int>> d_indices;
	sofa::Data<sofa::type::vector<Real>> d_massWeights;
};

#if !defined(SOFA_COSSERAT_CPP_ShellFrameGravityForceField)
extern template class SOFA_COSSERAT_API ShellFrameGravityForceField<sofa::defaulttype::Rigid3Types>;
#endif

} // namespace sofa::component::forcefield
