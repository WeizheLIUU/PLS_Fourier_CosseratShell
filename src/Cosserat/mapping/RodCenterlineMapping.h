/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Cosserat/config.h>

#include <sofa/core/Mapping.h>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/type/RGBAColor.h>
#include <sofa/type/vector.h>

#include <string>

namespace Cosserat::mapping {

/**
 * Maps one Cosserat rod PCS strain state to a sampled Vec3 centerline.
 *
 * The input is one rod's Vec6 PCS section strain MechanicalObject. The output is
 * a dense Vec3 line whose samples are reconstructed by the same section-wise
 * SE(3) exponential used by the shell shell model. It is intended for smooth
 * rod visualization only.
 */
template<class TIn, class TOut>
class RodCenterlineMapping : public sofa::core::Mapping<TIn, TOut> {
public:
	SOFA_CLASS(SOFA_TEMPLATE2(RodCenterlineMapping, TIn, TOut),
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
	using InMatrixDeriv = typename TIn::MatrixDeriv;
	using OutCoord = typename TOut::Coord;
	using OutDeriv = typename TOut::Deriv;
	using OutMatrixDeriv = typename TOut::MatrixDeriv;

	sofa::Data<unsigned int> d_samplesPerSection;
	sofa::Data<unsigned int> d_rodIndex;
	sofa::Data<unsigned int> d_nRods;
	sofa::Data<SReal> d_length;
	sofa::Data<SReal> d_radius;
	sofa::Data<std::string> d_geometryMode;
	sofa::Data<SReal> d_width;
	sofa::Data<sofa::type::vector<SReal>> d_basePositions;
	sofa::Data<bool> d_drawLine;
	sofa::Data<SReal> d_drawLineWidth;
	sofa::Data<sofa::type::RGBAColor> d_color;

	void init() override;
	void reinit() override;
	void draw(const sofa::core::visual::VisualParams *vparams) override;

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
	RodCenterlineMapping();
	~RodCenterlineMapping() override = default;

	struct SampleInfo {
		unsigned int axialSample = 0;
		unsigned int section = 0;
		double axialAlpha = 0.0;
	};

	unsigned int samplesPerSection() const;
	std::size_t outputPointCount(std::size_t sectionCount) const;
	SampleInfo decodeSample(std::size_t pointIndex, std::size_t sectionCount) const;
};

#if !defined(SOFA_COSSERAT_CPP_RodCenterlineMapping)
extern template class SOFA_COSSERAT_API RodCenterlineMapping<sofa::defaulttype::Vec6Types,
																   sofa::defaulttype::Vec3Types>;
#endif

} // namespace Cosserat::mapping
