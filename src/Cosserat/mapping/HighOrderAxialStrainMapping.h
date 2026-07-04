/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Cosserat/config.h>

#include <sofa/core/Mapping.h>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/type/vector.h>

#include <array>

namespace Cosserat::mapping {

/**
 * Projects high-order axial strain coefficients to virtual constant-PCS sections.
 *
 * Input layout, rod-major:
 *
 *   ((rod * nSections + section) * coeffCount + coefficient) -> Vec6
 *
 * Output layout, rod-major:
 *
 *   rod * (nSections * virtualSubsections) + virtualSection -> Vec6
 *
 * For order 0, xi(t)=a0. For order 1, xi(t)=a0+a1*t. For order 2,
 * xi(t)=a0+a1*t+a2*(3*t*t-1)/2. The virtual value is evaluated at the
 * midpoint of each virtual subsection.
 */
template<class T>
class HighOrderAxialStrainMapping : public sofa::core::Mapping<T, T> {
public:
	SOFA_CLASS(SOFA_TEMPLATE(HighOrderAxialStrainMapping, T),
			   SOFA_TEMPLATE2(sofa::core::Mapping, T, T));

	using Inherit = sofa::core::Mapping<T, T>;
	using DataVecCoord = sofa::Data<typename T::VecCoord>;
	using DataVecDeriv = sofa::Data<typename T::VecDeriv>;
	using DataMatrixDeriv = sofa::Data<typename T::MatrixDeriv>;
	using VecCoord = typename T::VecCoord;
	using VecDeriv = typename T::VecDeriv;
	using MatrixDeriv = typename T::MatrixDeriv;
	using Coord = typename T::Coord;
	using Deriv = typename T::Deriv;
	using Real = typename T::Real;

	sofa::Data<unsigned int> d_nRods;
	sofa::Data<unsigned int> d_nSections;
	sofa::Data<unsigned int> d_order;
	sofa::Data<unsigned int> d_virtualSubsections;

	void init() override;
	void reinit() override;

	void apply(const sofa::core::MechanicalParams *mparams,
			   DataVecCoord &dataOutPos,
			   const DataVecCoord &dataInPos) override;

	void applyJ(const sofa::core::MechanicalParams *mparams,
				DataVecDeriv &dataOutVel,
				const DataVecDeriv &dataInVel) override;

	void applyJT(const sofa::core::MechanicalParams *mparams,
				 DataVecDeriv &dataOutForce,
				 const DataVecDeriv &dataInForce) override;

	void applyDJT(const sofa::core::MechanicalParams * /*mparams*/,
				  sofa::core::MultiVecDerivId /*parentForce*/,
				  sofa::core::ConstMultiVecDerivId /*childForce*/) override
	{
	}

	void applyJT(const sofa::core::ConstraintParams *cparams,
				 DataMatrixDeriv &dataMatOutConst,
				 const DataMatrixDeriv &dataMatInConst) override;

protected:
	HighOrderAxialStrainMapping();
	~HighOrderAxialStrainMapping() override = default;

	unsigned int order() const;
	unsigned int coefficientCount() const;
	unsigned int virtualSubsections() const;
	std::size_t inputSize() const;
	std::size_t outputSize() const;
	std::size_t inputIndex(unsigned int rod, unsigned int section, unsigned int coefficient) const;
	std::size_t outputIndex(unsigned int rod, unsigned int section, unsigned int virtualSubsection) const;
	std::array<double, 3> basisAt(unsigned int virtualSubsection) const;

	template<class TVec>
	static void addScaled(TVec &dst, const TVec &src, double scale);
	static Deriv scaled(const Deriv &src, double scale);
};

#if !defined(SOFA_COSSERAT_CPP_HighOrderAxialStrainMapping)
extern template class SOFA_COSSERAT_API HighOrderAxialStrainMapping<sofa::defaulttype::Vec6Types>;
#endif

} // namespace Cosserat::mapping
