/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Cosserat/config.h>

#include <sofa/core/MultiMapping.h>
#include <sofa/defaulttype/RigidTypes.h>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/type/RGBAColor.h>
#include <sofa/type/vector.h>

namespace Cosserat::mapping {

/**
 * Maps several Cosserat rod frame states to sampled points on a closed shell
 * cylindrical shell.
 *
 * Each input model is one rod's Rigid3 frame MechanicalObject, as used by the
 * Frames2StrainCosseratMapping tutorials. The output is a Vec3 point cloud that
 * samples the strips between consecutive rods. Forces applied to shell points are
 * mapped back to the adjacent rod frames by applyJT.
 */
template<class TIn, class TOut>
class CylinderShellFrameMapping : public sofa::core::MultiMapping<TIn, TOut> {
public:
	SOFA_CLASS(SOFA_TEMPLATE2(CylinderShellFrameMapping, TIn, TOut),
			   SOFA_TEMPLATE2(sofa::core::MultiMapping, TIn, TOut));

	using Inherit = sofa::core::MultiMapping<TIn, TOut>;
	using InDataVecCoord = sofa::Data<typename TIn::VecCoord>;
	using InDataVecDeriv = sofa::Data<typename TIn::VecDeriv>;
	using InDataMatrixDeriv = sofa::Data<typename TIn::MatrixDeriv>;
	using OutDataVecCoord = sofa::Data<typename TOut::VecCoord>;
	using OutDataVecDeriv = sofa::Data<typename TOut::VecDeriv>;
	using OutDataMatrixDeriv = sofa::Data<typename TOut::MatrixDeriv>;
	using InCoord = typename TIn::Coord;
	using InDeriv = typename TIn::Deriv;
	using InVecCoord = typename TIn::VecCoord;
	using InVecDeriv = typename TIn::VecDeriv;
	using InMatrixDeriv = typename TIn::MatrixDeriv;
	using OutCoord = typename TOut::Coord;
	using OutDeriv = typename TOut::Deriv;
	using OutVecCoord = typename TOut::VecCoord;
	using OutVecDeriv = typename TOut::VecDeriv;
	using OutMatrixDeriv = typename TOut::MatrixDeriv;

	sofa::Data<unsigned int> d_samplesPerStrip;
	sofa::Data<unsigned int> d_samplesPerSection;
	sofa::Data<bool> d_closed;
	sofa::Data<bool> d_drawShell;
	sofa::Data<SReal> d_drawPointSize;
	sofa::Data<sofa::type::RGBAColor> d_color;

	void init() override;
	void reinit() override;
	void draw(const sofa::core::visual::VisualParams *vparams) override;

	void apply(const sofa::core::MechanicalParams *mparams,
			   const sofa::type::vector<OutDataVecCoord *> &dataVecOutPos,
			   const sofa::type::vector<const InDataVecCoord *> &dataVecInPos) override;

	void applyJ(const sofa::core::MechanicalParams *mparams,
				const sofa::type::vector<OutDataVecDeriv *> &dataVecOutVel,
				const sofa::type::vector<const InDataVecDeriv *> &dataVecInVel) override;

	void applyJT(const sofa::core::MechanicalParams *mparams,
				 const sofa::type::vector<InDataVecDeriv *> &dataVecOutForce,
				 const sofa::type::vector<const OutDataVecDeriv *> &dataVecInForce) override;

	void applyDJT(const sofa::core::MechanicalParams * /*mparams*/,
				  sofa::core::MultiVecDerivId /*inForce*/,
				  sofa::core::ConstMultiVecDerivId /*outForce*/) override
	{
	}

	void applyJT(const sofa::core::ConstraintParams *cparams,
				 const sofa::type::vector<InDataMatrixDeriv *> &dataMatOutConst,
				 const sofa::type::vector<const OutDataMatrixDeriv *> &dataMatInConst) override;

protected:
	CylinderShellFrameMapping();
	~CylinderShellFrameMapping() override = default;

	struct SampleInfo {
		unsigned int strip = 0;
		unsigned int axialSample = 0;
		unsigned int axial0 = 0;
		unsigned int axial1 = 0;
		unsigned int transverse = 0;
		unsigned int leftRod = 0;
		unsigned int rightRod = 0;
		double axialAlpha = 0.0;
		double lambda = 0.0;
	};

	unsigned int samplesPerStrip() const;
	unsigned int samplesPerSection() const;
	std::size_t stripCount(std::size_t rodCount) const;
	std::size_t axialFrameCount(const sofa::type::vector<const InDataVecCoord *> &inputs) const;
	std::size_t axialSampleCount(std::size_t axialCount) const;
	std::size_t outputPointCount(std::size_t rodCount, std::size_t axialCount) const;
	SampleInfo decodeSample(std::size_t pointIndex, std::size_t rodCount, std::size_t axialCount) const;
	OutCoord interpolateFrameCenter(const InCoord &a, const InCoord &b, double alpha) const;
};

#if !defined(SOFA_COSSERAT_CPP_CylinderShellFrameMapping)
extern template class SOFA_COSSERAT_API CylinderShellFrameMapping<sofa::defaulttype::Rigid3Types,
																   sofa::defaulttype::Vec3Types>;
#endif

} // namespace Cosserat::mapping
