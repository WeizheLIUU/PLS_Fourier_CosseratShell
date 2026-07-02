/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Cosserat/config.h>

#include <sofa/core/MultiMapping.h>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/type/vector.h>

namespace Cosserat::mapping {

/**
 * Concatenates several rod strain MechanicalObjects into one shell q vector.
 *
 * Inputs are one Vec6d state per rod. The output is a single Vec6d state ordered
 * rod-major, section-major, matching the standalone Python q layout.
 */
template<class T>
class StrainAssemblyMapping : public sofa::core::MultiMapping<T, T> {
public:
	SOFA_CLASS(SOFA_TEMPLATE(StrainAssemblyMapping, T),
			   SOFA_TEMPLATE2(sofa::core::MultiMapping, T, T));

	using Inherit = sofa::core::MultiMapping<T, T>;
	using DataVecCoord = sofa::Data<typename T::VecCoord>;
	using DataVecDeriv = sofa::Data<typename T::VecDeriv>;
	using DataMatrixDeriv = sofa::Data<typename T::MatrixDeriv>;
	using VecCoord = typename T::VecCoord;
	using VecDeriv = typename T::VecDeriv;
	using MatrixDeriv = typename T::MatrixDeriv;
	using Deriv = typename T::Deriv;

	void init() override;

	void apply(const sofa::core::MechanicalParams *mparams,
			   const sofa::type::vector<DataVecCoord *> &dataVecOutPos,
			   const sofa::type::vector<const DataVecCoord *> &dataVecInPos) override;

	void applyJ(const sofa::core::MechanicalParams *mparams,
				const sofa::type::vector<DataVecDeriv *> &dataVecOutVel,
				const sofa::type::vector<const DataVecDeriv *> &dataVecInVel) override;

	void applyJT(const sofa::core::MechanicalParams *mparams,
				 const sofa::type::vector<DataVecDeriv *> &dataVecOutForce,
				 const sofa::type::vector<const DataVecDeriv *> &dataVecInForce) override;

	void applyDJT(const sofa::core::MechanicalParams * /*mparams*/,
				  sofa::core::MultiVecDerivId /*inForce*/,
				  sofa::core::ConstMultiVecDerivId /*outForce*/) override
	{
	}

	void applyJT(const sofa::core::ConstraintParams *cparams,
				 const sofa::type::vector<DataMatrixDeriv *> &dataMatOutConst,
				 const sofa::type::vector<const DataMatrixDeriv *> &dataMatInConst) override;

protected:
	StrainAssemblyMapping() = default;
	~StrainAssemblyMapping() override = default;

	std::vector<std::size_t> offsets(const sofa::type::vector<const DataVecCoord *> &inputs) const;
	std::size_t totalSize(const sofa::type::vector<const DataVecCoord *> &inputs) const;
};

#if !defined(SOFA_COSSERAT_CPP_StrainAssemblyMapping)
extern template class SOFA_COSSERAT_API StrainAssemblyMapping<sofa::defaulttype::Vec6Types>;
#endif

} // namespace Cosserat::mapping
