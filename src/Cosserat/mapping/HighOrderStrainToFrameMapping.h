/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Cosserat/config.h>

#include <sofa/core/Mapping.h>
#include <sofa/defaulttype/RigidTypes.h>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/type/vector.h>

#include <memory>
#include <string>

namespace Cosserat::mapping {

/**
 * Maps the native high-order shell strain state (a0/a1/a2 per section) to
 * rod-major Rigid3d frames. Forces on those frames are mapped back to the modal
 * strain state with the same zeta columns used by the native shell backend.
 */
template<class TIn, class TOut>
class HighOrderStrainToFrameMapping : public sofa::core::Mapping<TIn, TOut> {
public:
	SOFA_CLASS(SOFA_TEMPLATE2(HighOrderStrainToFrameMapping, TIn, TOut),
			   SOFA_TEMPLATE2(sofa::core::Mapping, TIn, TOut));

	using Inherit = sofa::core::Mapping<TIn, TOut>;
	using InDataVecCoord = sofa::Data<typename TIn::VecCoord>;
	using InDataVecDeriv = sofa::Data<typename TIn::VecDeriv>;
	using InDataMatrixDeriv = sofa::Data<typename TIn::MatrixDeriv>;
	using OutDataVecCoord = sofa::Data<typename TOut::VecCoord>;
	using OutDataVecDeriv = sofa::Data<typename TOut::VecDeriv>;
	using OutDataMatrixDeriv = sofa::Data<typename TOut::MatrixDeriv>;
	using InCoord = typename TIn::Coord;
	using InDeriv = typename TIn::Deriv;
	using OutCoord = typename TOut::Coord;
	using OutDeriv = typename TOut::Deriv;

	sofa::Data<unsigned int> d_nRods;
	sofa::Data<unsigned int> d_nSections;
	sofa::Data<unsigned int> d_axialStrainOrder;
	sofa::Data<SReal> d_length;
	sofa::Data<SReal> d_radius;
	sofa::Data<std::string> d_geometryMode;
	sofa::Data<SReal> d_width;
	sofa::Data<sofa::type::vector<SReal>> d_basePositions;

	void init() override;
	void reinit() override;

	void apply(const sofa::core::MechanicalParams *mparams,
			   OutDataVecCoord &dataOutPos,
			   const InDataVecCoord &dataInPos) override;

	void applyJ(const sofa::core::MechanicalParams *mparams,
				OutDataVecDeriv &dataOutVel,
				const InDataVecDeriv &dataInVel) override;

	void applyJT(const sofa::core::MechanicalParams *mparams,
				 InDataVecDeriv &dataOutForce,
				 const OutDataVecDeriv &dataInForce) override;

	void applyJT(const sofa::core::ConstraintParams *cparams,
				 InDataMatrixDeriv &dataMatOutConst,
				 const OutDataMatrixDeriv &dataMatInConst) override;

protected:
	HighOrderStrainToFrameMapping();
	~HighOrderStrainToFrameMapping() override;

private:
	class Impl;
	std::unique_ptr<Impl> m_impl;
};

#if !defined(SOFA_COSSERAT_CPP_HighOrderStrainToFrameMapping)
extern template class SOFA_COSSERAT_API HighOrderStrainToFrameMapping<sofa::defaulttype::Vec6Types,
																		sofa::defaulttype::Rigid3Types>;
#endif

} // namespace Cosserat::mapping
