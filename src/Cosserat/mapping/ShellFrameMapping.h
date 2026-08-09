/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Cosserat/config.h>

#include <liegroups/SE3.h>

#include <sofa/core/MultiMapping.h>
#include <sofa/defaulttype/RigidTypes.h>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/type/RGBAColor.h>
#include <sofa/type/vector.h>

#include <string>

namespace Cosserat::mapping {

/**
 * Maps several Cosserat rod frame states to sampled points on an open or
 * closed shell surface.
 *
 * Each input model is one rod's Rigid3 frame MechanicalObject, as used by the
 * Frames2StrainCosseratMapping tutorials. The output is a Vec3 point cloud that
 * samples the strips between consecutive rods. Forces applied to shell points are
 * mapped back to the adjacent rod frames by applyJT.
 */
template<class TIn, class TOut>
class ShellFrameMapping : public sofa::core::MultiMapping<TIn, TOut> {
public:
	SOFA_CLASS(SOFA_TEMPLATE2(ShellFrameMapping, TIn, TOut),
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
	using InVecDeriv = typename TIn::VecDeriv;
	using InMatrixDeriv = typename TIn::MatrixDeriv;
	using OutCoord = typename TOut::Coord;
	using OutDeriv = typename TOut::Deriv;
	using OutMatrixDeriv = typename TOut::MatrixDeriv;
	using SE3Type = sofa::component::cosserat::liegroups::SE3<double>;
	using SE3Vector3 = typename SE3Type::Vector3;
	using SpatialJacobian = Eigen::Matrix<double, 3, 6>;
	using PoseJacobian = Eigen::Matrix<double, 6, 6>;
	using SpatialVector = Eigen::Matrix<double, 6, 1>;

	sofa::Data<unsigned int> d_samplesPerStrip;
	sofa::Data<unsigned int> d_samplesPerSection;
	sofa::Data<unsigned int> d_baseInputOffset;
	sofa::Data<sofa::type::vector<SReal>> d_baseLocalPoses;
	sofa::Data<bool> d_useExplicitBaseFrame;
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
	ShellFrameMapping();
	~ShellFrameMapping() override = default;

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

	struct FrameEndpoint {
		std::size_t model = 0;
		unsigned int index = 0;
	};

	struct SampleEndpoints {
		FrameEndpoint left0;
		FrameEndpoint left1;
		FrameEndpoint right0;
		FrameEndpoint right1;
	};

	struct PointJacobians {
		SpatialJacobian left0;
		SpatialJacobian left1;
		SpatialJacobian right0;
		SpatialJacobian right1;
	};

	unsigned int samplesPerStrip() const;
	unsigned int samplesPerSection() const;
	std::size_t frameRodCount(std::size_t inputCount) const;
	bool useBaseInputs(std::size_t inputCount) const;
	bool useCommonBaseInput(std::size_t inputCount) const;
	bool useSharedBaseInput(std::size_t inputCount) const;
	std::size_t stripCount(std::size_t rodCount) const;
	std::size_t axialFrameCount(const sofa::type::vector<const InDataVecCoord *> &inputs,
								std::size_t rodCount) const;
	std::size_t storedFrameIndex(unsigned int axialIndex, bool hasBaseInputs) const;
	SampleEndpoints sampleEndpoints(const SampleInfo &sample,
								 bool hasBaseInputs,
								 bool hasCommonBaseInput,
								 bool hasSharedBaseInput,
								 std::size_t baseOffset) const;
	std::size_t axialSampleCount(std::size_t axialCount) const;
	std::size_t outputPointCount(std::size_t rodCount, std::size_t axialCount) const;
	SampleInfo decodeSample(std::size_t pointIndex, std::size_t rodCount, std::size_t axialCount) const;
	SE3Type coordToSE3(const InCoord &pose) const;
	OutCoord outCoordFromSE3Vector(const SE3Vector3 &v) const;
	typename InCoord::Vec3 inVecFromSE3Vector(const SE3Vector3 &v) const;
	SpatialVector derivToSpatialVector(const InDeriv &value) const;
	InDeriv spatialVectorToDeriv(const SpatialVector &value) const;
	SE3Type interpolateFrameTransform(const SE3Type &a, const SE3Type &b, double alpha) const;
	SE3Vector3 interpolateFrameTranslation(const SE3Type &a, const SE3Type &b, double alpha) const;
	void interpolatePoseJacobians(const SE3Type &a,
								const SE3Type &b,
								double alpha,
								PoseJacobian &ja,
								PoseJacobian &jb) const;
	void pointJacobians(const InCoord &left0,
						const InCoord &left1,
						const InCoord &right0,
						const InCoord &right1,
						double axialAlpha,
						double lambda,
						PointJacobians &jacobians) const;
	InCoord commonBasePose(const InCoord &commonBase, unsigned int rod) const;
	typename InCoord::Vec3 commonBaseOffset(const InCoord &commonBase, unsigned int rod) const;
	InDeriv commonBaseVelocity(const InCoord &commonBase,
								  const InDeriv &commonVelocity,
								  unsigned int rod) const;
	void addCommonBaseForce(InDeriv &parent,
							const InDeriv &effective,
							const InCoord &commonBase,
							unsigned int rod) const;
	InDeriv commonBaseConstraint(const InDeriv &effective,
								 const InCoord &commonBase,
								 unsigned int rod) const;
	void addPointForce(InDeriv &force,
					   const SpatialJacobian &jacobian,
					   const OutDeriv &pointForce) const;
};

#if !defined(SOFA_COSSERAT_CPP_ShellFrameMapping)
extern template class SOFA_COSSERAT_API ShellFrameMapping<sofa::defaulttype::Rigid3Types,
																   sofa::defaulttype::Vec3Types>;
#endif

} // namespace Cosserat::mapping
