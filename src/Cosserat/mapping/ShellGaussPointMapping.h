/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Cosserat/config.h>

#include <sofa/core/Mapping.h>
#include <sofa/core/State.h>
#include <sofa/defaulttype/RigidTypes.h>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/type/RGBAColor.h>
#include <sofa/type/vector.h>

#include <string>

namespace Cosserat::mapping {

/**
 * Maps the shell concatenated PCS strain state q to sampled shell points.
 *
 * This visualization mapping uses the same shell pose interpolation as
 * ShellHookeLawForceField::shellStrain: each rod point is reconstructed by
 * PCS SE(3) integration, then the shell pose g is interpolated across the strip
 * with SO(3) log/exp for rotations and affine interpolation for positions.
 */
template<class TIn, class TOut>
class ShellGaussPointMapping : public sofa::core::Mapping<TIn, TOut> {
public:
	SOFA_CLASS(SOFA_TEMPLATE2(ShellGaussPointMapping, TIn, TOut),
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
	using BaseFrameState = sofa::core::State<sofa::defaulttype::Rigid3Types>;
	using LinkBaseFrameStates = sofa::MultiLink<ShellGaussPointMapping<TIn, TOut>, BaseFrameState,
												sofa::BaseLink::FLAG_STOREPATH | sofa::BaseLink::FLAG_STRONGLINK>;

	sofa::Data<unsigned int> d_nRods;
	sofa::Data<unsigned int> d_nSections;
	sofa::Data<SReal> d_length;
	sofa::Data<sofa::type::vector<SReal>> d_rodLengths;
	sofa::Data<SReal> d_radius;
	sofa::Data<std::string> d_geometryMode;
	sofa::Data<SReal> d_width;
	sofa::Data<sofa::type::vector<SReal>> d_basePositions;
	sofa::Data<unsigned int> d_samplesPerStrip;
	sofa::Data<unsigned int> d_samplesPerSection;
	sofa::Data<bool> d_closed;
	sofa::Data<bool> d_drawPoints;
	sofa::Data<SReal> d_drawPointSize;
	sofa::Data<sofa::type::RGBAColor> d_color;
	LinkBaseFrameStates l_baseFrameStates;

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
	ShellGaussPointMapping();
	~ShellGaussPointMapping() override = default;

	struct SampleInfo {
		unsigned int strip = 0;
		unsigned int axialSample = 0;
		unsigned int transverse = 0;
		double x = 0.0;
		double lambda = 0.0;
	};

	unsigned int samplesPerStrip() const;
	unsigned int samplesPerSection() const;
	unsigned int stripCount() const;
	std::size_t axialSampleCount() const;
	std::size_t outputPointCount() const;
	SampleInfo decodeSample(std::size_t pointIndex) const;
};

#if !defined(SOFA_COSSERAT_CPP_ShellGaussPointMapping)
extern template class SOFA_COSSERAT_API ShellGaussPointMapping<sofa::defaulttype::Vec6Types,
																	 sofa::defaulttype::Vec3Types>;
#endif

} // namespace Cosserat::mapping
