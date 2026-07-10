/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Cosserat/mapping/CylinderShellFrameMapping.h>

#include <sofa/core/visual/VisualParams.h>
#include <sofa/helper/logging/Message.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace Cosserat::mapping {

template<class TIn, class TOut>
CylinderShellFrameMapping<TIn, TOut>::CylinderShellFrameMapping() :
	Inherit(),
	d_samplesPerStrip(initData(&d_samplesPerStrip, static_cast<unsigned int>(1), "samplesPerStrip",
							   "Number of intervals used to sample each strip between two rods.")),
	d_samplesPerSection(initData(&d_samplesPerSection, static_cast<unsigned int>(1), "samplesPerSection",
								 "Number of visual intervals used inside each axial Cosserat section.")),
	d_baseInputOffset(initData(&d_baseInputOffset, static_cast<unsigned int>(0), "baseInputOffset",
							   "When >0, inputs [0,baseInputOffset) are rod frame states. "
							   "The remaining input can be one shared Rigid3d state containing all base frames, "
							   "one common Rigid3d base with baseLocalPoses, or one base state per rod.")),
	d_baseLocalPoses(initData(&d_baseLocalPoses, "baseLocalPoses",
							  "Optional flat local base poses [x y z qx qy qz qw] per rod when a single common base input follows the rod frame inputs.")),
	d_useExplicitBaseFrame(initData(&d_useExplicitBaseFrame, true, "useExplicitBaseFrame",
									"True when rod frame inputs contain a duplicate base frame at index 0. "
									"False when rod frame inputs start at the first physical frame after the external base input.")),
	d_closed(initData(&d_closed, true, "closed",
					  "When true, the last strip connects the last rod to the first rod.")),
	d_drawShell(initData(&d_drawShell, true, "drawShell", "Draw shell strip lines for debugging.")),
	d_drawPointSize(initData(&d_drawPointSize, static_cast<SReal>(1.0), "drawPointSize",
							 "Point size used by the debug draw path.")),
	d_color(initData(&d_color, sofa::type::RGBAColor(0.2, 0.65, 0.9, 0.7), "color",
					 "Debug draw color for shell strips."))
{
}

template<class TIn, class TOut>
void CylinderShellFrameMapping<TIn, TOut>::init()
{
	Inherit::init();

	const auto rodCount = this->getFromModels().size();
	if (rodCount < 2) {
		msg_warning("CylinderShellFrameMapping") << "At least two rod frame states are required.";
	}
	if (d_samplesPerStrip.getValue() == 0) {
		msg_warning("CylinderShellFrameMapping") << "samplesPerStrip must be >= 1; using 1.";
		d_samplesPerStrip.setValue(1);
	}
	if (d_samplesPerSection.getValue() == 0) {
		msg_warning("CylinderShellFrameMapping") << "samplesPerSection must be >= 1; using 1.";
		d_samplesPerSection.setValue(1);
	}
}

template<class TIn, class TOut>
void CylinderShellFrameMapping<TIn, TOut>::reinit()
{
	if (d_samplesPerStrip.getValue() == 0) {
		d_samplesPerStrip.setValue(1);
	}
	if (d_samplesPerSection.getValue() == 0) {
		d_samplesPerSection.setValue(1);
	}
}

template<class TIn, class TOut>
unsigned int CylinderShellFrameMapping<TIn, TOut>::samplesPerStrip() const
{
	return std::max(1u, d_samplesPerStrip.getValue());
}

template<class TIn, class TOut>
unsigned int CylinderShellFrameMapping<TIn, TOut>::samplesPerSection() const
{
	return std::max(1u, d_samplesPerSection.getValue());
}

template<class TIn, class TOut>
std::size_t CylinderShellFrameMapping<TIn, TOut>::frameRodCount(const std::size_t inputCount) const
{
	const auto offset = static_cast<std::size_t>(d_baseInputOffset.getValue());
	if (offset > 0 && inputCount == offset + 1
		&& d_baseLocalPoses.getValue().size() >= 7 * offset) {
		return offset;
	}
	if (offset > 0 && inputCount == offset + 1) {
		return offset;
	}
	if (offset > 0 && inputCount >= 2 * offset) {
		return offset;
	}
	return inputCount;
}

template<class TIn, class TOut>
bool CylinderShellFrameMapping<TIn, TOut>::useBaseInputs(const std::size_t inputCount) const
{
	const auto offset = static_cast<std::size_t>(d_baseInputOffset.getValue());
	return (offset > 0 && inputCount >= 2 * offset)
		|| useCommonBaseInput(inputCount)
		|| useSharedBaseInput(inputCount);
}

template<class TIn, class TOut>
bool CylinderShellFrameMapping<TIn, TOut>::useCommonBaseInput(const std::size_t inputCount) const
{
	const auto offset = static_cast<std::size_t>(d_baseInputOffset.getValue());
	return offset > 0 && inputCount == offset + 1
		&& d_baseLocalPoses.getValue().size() >= 7 * offset;
}

template<class TIn, class TOut>
bool CylinderShellFrameMapping<TIn, TOut>::useSharedBaseInput(const std::size_t inputCount) const
{
	const auto offset = static_cast<std::size_t>(d_baseInputOffset.getValue());
	return offset > 0 && inputCount == offset + 1 && !useCommonBaseInput(inputCount);
}

template<class TIn, class TOut>
std::size_t CylinderShellFrameMapping<TIn, TOut>::stripCount(const std::size_t rodCount) const
{
	if (rodCount < 2) {
		return 0;
	}
	return d_closed.getValue() ? rodCount : rodCount - 1;
}

template<class TIn, class TOut>
std::size_t CylinderShellFrameMapping<TIn, TOut>::axialFrameCount(
	const sofa::type::vector<const InDataVecCoord *> &inputs,
	const std::size_t rodCount) const
{
	if (inputs.empty() || rodCount == 0) {
		return 0;
	}

	std::size_t axialCount = std::numeric_limits<std::size_t>::max();
	for (std::size_t i = 0; i < rodCount; ++i) {
		const auto *data = inputs[i];
		if (!data) {
			return 0;
		}
		axialCount = std::min<std::size_t>(axialCount, data->getValue().size());
	}

	if (axialCount == std::numeric_limits<std::size_t>::max()) {
		return 0;
	}
	const bool hasBaseInputs = useBaseInputs(inputs.size());
	if (hasBaseInputs && !d_useExplicitBaseFrame.getValue()) {
		return axialCount + 1;
	}
	return axialCount;
}

template<class TIn, class TOut>
std::size_t CylinderShellFrameMapping<TIn, TOut>::storedFrameIndex(
	const unsigned int axialIndex,
	const bool hasBaseInputs) const
{
	if (hasBaseInputs && !d_useExplicitBaseFrame.getValue()) {
		if (axialIndex == 0) {
			return 0;
		}
		return static_cast<std::size_t>(axialIndex - 1);
	}
	return static_cast<std::size_t>(axialIndex);
}

template<class TIn, class TOut>
std::size_t CylinderShellFrameMapping<TIn, TOut>::axialSampleCount(const std::size_t axialCount) const
{
	if (axialCount == 0) {
		return 0;
	}
	if (axialCount == 1) {
		return 1;
	}
	return (axialCount - 1) * static_cast<std::size_t>(samplesPerSection()) + 1;
}

template<class TIn, class TOut>
std::size_t CylinderShellFrameMapping<TIn, TOut>::outputPointCount(const std::size_t rodCount,
																	const std::size_t axialCount) const
{
	return stripCount(rodCount) * axialSampleCount(axialCount) * (static_cast<std::size_t>(samplesPerStrip()) + 1);
}

template<class TIn, class TOut>
typename CylinderShellFrameMapping<TIn, TOut>::SampleInfo
CylinderShellFrameMapping<TIn, TOut>::decodeSample(const std::size_t pointIndex,
													const std::size_t rodCount,
													const std::size_t axialCount) const
{
	const auto crossCount = static_cast<std::size_t>(samplesPerStrip()) + 1;
	const auto axialSamples = axialSampleCount(axialCount);
	const auto stripBlock = axialSamples * crossCount;
	const auto strip = static_cast<unsigned int>(pointIndex / stripBlock);
	const auto inStrip = pointIndex % stripBlock;
	const auto axialSample = static_cast<unsigned int>(inStrip / crossCount);
	const auto transverse = static_cast<unsigned int>(inStrip % crossCount);

	SampleInfo info;
	info.strip = strip;
	info.axialSample = axialSample;
	info.transverse = transverse;
	info.leftRod = strip;
	info.rightRod = (strip + 1 < rodCount) ? strip + 1 : 0;
	if (axialCount <= 1) {
		info.axial0 = 0;
		info.axial1 = 0;
		info.axialAlpha = 0.0;
	} else if (static_cast<std::size_t>(axialSample) >= axialSamples - 1) {
		info.axial0 = static_cast<unsigned int>(axialCount - 2);
		info.axial1 = static_cast<unsigned int>(axialCount - 1);
		info.axialAlpha = 1.0;
	} else {
		const auto sps = samplesPerSection();
		info.axial0 = axialSample / sps;
		info.axial1 = info.axial0 + 1;
		info.axialAlpha = static_cast<double>(axialSample % sps) / static_cast<double>(sps);
	}
	info.lambda = static_cast<double>(transverse) / static_cast<double>(samplesPerStrip());
	return info;
}

template<class TIn, class TOut>
typename CylinderShellFrameMapping<TIn, TOut>::SE3Type
CylinderShellFrameMapping<TIn, TOut>::coordToSE3(const InCoord &pose) const
{
	using Vector3 = typename SE3Type::Vector3;
	using SO3Type = typename SE3Type::SO3Type;

	const auto &p = TIn::getCPos(pose);
	const auto &q = pose.getOrientation();
	Eigen::Quaternion<double> rot(q[3], q[0], q[1], q[2]);
	rot.normalize();

	return SE3Type(SO3Type(rot), Vector3(p[0], p[1], p[2]));
}

template<class TIn, class TOut>
typename CylinderShellFrameMapping<TIn, TOut>::OutCoord
CylinderShellFrameMapping<TIn, TOut>::outCoordFromSE3Vector(const SE3Vector3 &v) const
{
	OutCoord out;
	out[0] = static_cast<SReal>(v[0]);
	out[1] = static_cast<SReal>(v[1]);
	out[2] = static_cast<SReal>(v[2]);
	return out;
}

template<class TIn, class TOut>
typename CylinderShellFrameMapping<TIn, TOut>::InCoord::Vec3
CylinderShellFrameMapping<TIn, TOut>::inVecFromSE3Vector(const SE3Vector3 &v) const
{
	typename InCoord::Vec3 out;
	out[0] = static_cast<typename InCoord::Real>(v[0]);
	out[1] = static_cast<typename InCoord::Real>(v[1]);
	out[2] = static_cast<typename InCoord::Real>(v[2]);
	return out;
}

template<class TIn, class TOut>
typename CylinderShellFrameMapping<TIn, TOut>::SE3Type
CylinderShellFrameMapping<TIn, TOut>::interpolateFrameTransform(const SE3Type &a,
																const SE3Type &b,
																const double alpha) const
{
	if (alpha <= 0.0) {
		return a;
	}
	if (alpha >= 1.0) {
		return b;
	}

	const auto rel = a.inverse() * b;
	auto xi = rel.computeLog();
	xi *= alpha;
	return a * SE3Type::computeExp(xi);
}

template<class TIn, class TOut>
typename CylinderShellFrameMapping<TIn, TOut>::SE3Vector3
CylinderShellFrameMapping<TIn, TOut>::interpolateFrameTranslation(const SE3Type &a,
																  const SE3Type &b,
																  const double alpha) const
{
	return interpolateFrameTransform(a, b, alpha).translation();
}

template<class TIn, class TOut>
typename CylinderShellFrameMapping<TIn, TOut>::SE3Type
CylinderShellFrameMapping<TIn, TOut>::perturbSpatial(const SE3Type &pose,
													 const SE3Vector3 &linear,
													 const SE3Vector3 &angular,
													 const double eps) const
{
	using SO3Type = typename SE3Type::SO3Type;

	const auto deltaRotation = SO3Type::computeExp(eps * angular);
	return SE3Type(deltaRotation * pose.rotation(), pose.translation() + eps * linear);
}

template<class TIn, class TOut>
typename CylinderShellFrameMapping<TIn, TOut>::OutCoord
CylinderShellFrameMapping<TIn, TOut>::interpolateFrameCenter(const InCoord &a,
															 const InCoord &b,
															 const double alpha) const
{
	return outCoordFromSE3Vector(interpolateFrameTranslation(coordToSE3(a), coordToSE3(b), alpha));
}

template<class TIn, class TOut>
typename CylinderShellFrameMapping<TIn, TOut>::OutCoord
CylinderShellFrameMapping<TIn, TOut>::interpolateFrameVelocity(const InCoord &a,
															  const InCoord &b,
															  const InDeriv &va,
															  const InDeriv &vb,
															  const double alpha) const
{
	const auto ga = coordToSE3(a);
	const auto gb = coordToSE3(b);
	const auto &v0 = TIn::getDPos(va);
	const auto &v1 = TIn::getDPos(vb);
	const auto &w0 = TIn::getDRot(va);
	const auto &w1 = TIn::getDRot(vb);
	const SE3Vector3 linear0(v0[0], v0[1], v0[2]);
	const SE3Vector3 linear1(v1[0], v1[1], v1[2]);
	const SE3Vector3 angular0(w0[0], w0[1], w0[2]);
	const SE3Vector3 angular1(w1[0], w1[1], w1[2]);
	constexpr double eps = 1.0e-7;

	const auto pPlus = interpolateFrameTranslation(
		perturbSpatial(ga, linear0, angular0, eps),
		perturbSpatial(gb, linear1, angular1, eps),
		alpha);
	const auto pMinus = interpolateFrameTranslation(
		perturbSpatial(ga, -linear0, -angular0, eps),
		perturbSpatial(gb, -linear1, -angular1, eps),
		alpha);

	return outCoordFromSE3Vector((pPlus - pMinus) / (2.0 * eps));
}

template<class TIn, class TOut>
void CylinderShellFrameMapping<TIn, TOut>::addPCSPointForce(InDeriv &fa,
														   InDeriv &fb,
														   const InCoord &a,
														   const InCoord &b,
														   const OutDeriv &pointForce,
														   const double alpha,
														   const SReal weight) const
{
	if (weight == static_cast<SReal>(0)) {
		return;
	}

	if (alpha <= 0.0) {
		TIn::setDPos(fa, TIn::getDPos(fa) + weight * pointForce);
		return;
	}
	if (alpha >= 1.0) {
		TIn::setDPos(fb, TIn::getDPos(fb) + weight * pointForce);
		return;
	}

	const auto ga = coordToSE3(a);
	const auto gb = coordToSE3(b);
	const SE3Vector3 force(pointForce[0], pointForce[1], pointForce[2]);
	constexpr double eps = 1.0e-7;

	const auto accumulateEndpoint = [&](InDeriv &dst, const bool perturbA) {
		SE3Vector3 linear = SE3Vector3::Zero();
		SE3Vector3 angular = SE3Vector3::Zero();

		for (int axis = 0; axis < 3; ++axis) {
			SE3Vector3 unit = SE3Vector3::Zero();
			unit[axis] = 1.0;

			const auto pLinearPlus = perturbA
				? interpolateFrameTranslation(perturbSpatial(ga, unit, SE3Vector3::Zero(), eps), gb, alpha)
				: interpolateFrameTranslation(ga, perturbSpatial(gb, unit, SE3Vector3::Zero(), eps), alpha);
			const auto pLinearMinus = perturbA
				? interpolateFrameTranslation(perturbSpatial(ga, -unit, SE3Vector3::Zero(), eps), gb, alpha)
				: interpolateFrameTranslation(ga, perturbSpatial(gb, -unit, SE3Vector3::Zero(), eps), alpha);
			const auto dLinear = (pLinearPlus - pLinearMinus) / (2.0 * eps);
			linear[axis] = static_cast<double>(weight) * force.dot(dLinear);

			const auto pAngularPlus = perturbA
				? interpolateFrameTranslation(perturbSpatial(ga, SE3Vector3::Zero(), unit, eps), gb, alpha)
				: interpolateFrameTranslation(ga, perturbSpatial(gb, SE3Vector3::Zero(), unit, eps), alpha);
			const auto pAngularMinus = perturbA
				? interpolateFrameTranslation(perturbSpatial(ga, SE3Vector3::Zero(), -unit, eps), gb, alpha)
				: interpolateFrameTranslation(ga, perturbSpatial(gb, SE3Vector3::Zero(), -unit, eps), alpha);
			const auto dAngular = (pAngularPlus - pAngularMinus) / (2.0 * eps);
			angular[axis] = static_cast<double>(weight) * force.dot(dAngular);
		}

		TIn::setDPos(dst, TIn::getDPos(dst) + inVecFromSE3Vector(linear));
		TIn::setDRot(dst, TIn::getDRot(dst) + inVecFromSE3Vector(angular));
	};

	accumulateEndpoint(fa, true);
	accumulateEndpoint(fb, false);
}

template<class TIn, class TOut>
void CylinderShellFrameMapping<TIn, TOut>::apply(
	const sofa::core::MechanicalParams * /*mparams*/,
	const sofa::type::vector<OutDataVecCoord *> &dataVecOutPos,
	const sofa::type::vector<const InDataVecCoord *> &dataVecInPos)
{
	if (dataVecOutPos.empty()) {
		return;
	}

	const auto inputCount = dataVecInPos.size();
	const auto rodCount = frameRodCount(inputCount);
	const auto hasBaseInputs = useBaseInputs(inputCount);
	const auto hasCommonBaseInput = useCommonBaseInput(inputCount);
	const auto hasSharedBaseInput = useSharedBaseInput(inputCount);
	const auto baseOffset = static_cast<std::size_t>(d_baseInputOffset.getValue());
	const auto axialCount = axialFrameCount(dataVecInPos, rodCount);
	auto &out = *dataVecOutPos[0]->beginEdit();
	out.resize(outputPointCount(rodCount, axialCount));

	if (rodCount < 2 || axialCount == 0
		|| (hasSharedBaseInput && dataVecInPos[baseOffset]->getValue().size() < rodCount)) {
		dataVecOutPos[0]->endEdit();
		return;
	}

	const auto commonBasePose = [&](const unsigned int rod) {
		const auto &commonBase = dataVecInPos[baseOffset]->getValue()[0];
		InCoord local;
		using Vec3 = typename InCoord::Vec3;
		using Quat = typename InCoord::Quat;
		const auto &poses = d_baseLocalPoses.getValue();
		const std::size_t p = static_cast<std::size_t>(rod) * 7;
		local.getCenter() = Vec3(
			static_cast<typename InCoord::Real>(poses[p + 0]),
			static_cast<typename InCoord::Real>(poses[p + 1]),
			static_cast<typename InCoord::Real>(poses[p + 2]));
		local.getOrientation() = Quat(
			static_cast<typename InCoord::Real>(poses[p + 3]),
			static_cast<typename InCoord::Real>(poses[p + 4]),
			static_cast<typename InCoord::Real>(poses[p + 5]),
			static_cast<typename InCoord::Real>(poses[p + 6]));
		local.getOrientation().normalize();
		return commonBase.mult(local);
	};

	for (std::size_t i = 0; i < out.size(); ++i) {
		const auto sample = decodeSample(i, rodCount, axialCount);
		const auto left0Stored = storedFrameIndex(sample.axial0, hasBaseInputs);
		const auto left1Stored = storedFrameIndex(sample.axial1, hasBaseInputs);
		const auto right0Stored = storedFrameIndex(sample.axial0, hasBaseInputs);
		const auto right1Stored = storedFrameIndex(sample.axial1, hasBaseInputs);
		const auto left0 = (hasCommonBaseInput && sample.axial0 == 0)
						  ? commonBasePose(sample.leftRod)
						  : ((hasSharedBaseInput && sample.axial0 == 0)
							? dataVecInPos[baseOffset]->getValue()[sample.leftRod]
						  : ((hasBaseInputs && sample.axial0 == 0)
							? dataVecInPos[baseOffset + sample.leftRod]->getValue()[0]
							: dataVecInPos[sample.leftRod]->getValue()[left0Stored]));
		const auto &left1 = dataVecInPos[sample.leftRod]->getValue()[left1Stored];
		const auto right0 = (hasCommonBaseInput && sample.axial0 == 0)
						   ? commonBasePose(sample.rightRod)
						   : ((hasSharedBaseInput && sample.axial0 == 0)
							 ? dataVecInPos[baseOffset]->getValue()[sample.rightRod]
						   : ((hasBaseInputs && sample.axial0 == 0)
							 ? dataVecInPos[baseOffset + sample.rightRod]->getValue()[0]
							 : dataVecInPos[sample.rightRod]->getValue()[right0Stored]));
		const auto &right1 = dataVecInPos[sample.rightRod]->getValue()[right1Stored];
		const auto p0 = interpolateFrameCenter(left0, left1, sample.axialAlpha);
		const auto p1 = interpolateFrameCenter(right0, right1, sample.axialAlpha);
		out[i] = static_cast<SReal>(1.0 - sample.lambda) * p0 + static_cast<SReal>(sample.lambda) * p1;
	}

	dataVecOutPos[0]->endEdit();
}

template<class TIn, class TOut>
void CylinderShellFrameMapping<TIn, TOut>::applyJ(
	const sofa::core::MechanicalParams * /*mparams*/,
	const sofa::type::vector<OutDataVecDeriv *> &dataVecOutVel,
	const sofa::type::vector<const InDataVecDeriv *> &dataVecInVel)
{
	if (dataVecOutVel.empty()) {
		return;
	}

	const auto inputCount = dataVecInVel.size();
	const auto rodCount = frameRodCount(inputCount);
	const auto hasBaseInputs = useBaseInputs(inputCount);
	const auto hasCommonBaseInput = useCommonBaseInput(inputCount);
	const auto hasSharedBaseInput = useSharedBaseInput(inputCount);
	const auto baseOffset = static_cast<std::size_t>(d_baseInputOffset.getValue());
	if (rodCount < 2) {
		return;
	}

	std::size_t axialCount = std::numeric_limits<std::size_t>::max();
	for (std::size_t i = 0; i < rodCount; ++i) {
		const auto *data = dataVecInVel[i];
		if (!data) {
			return;
		}
		axialCount = std::min<std::size_t>(axialCount, data->getValue().size());
	}
	if (hasBaseInputs && !d_useExplicitBaseFrame.getValue()) {
		axialCount += 1;
	}
	if (hasSharedBaseInput
		&& (this->getFromModels()[baseOffset]->getSize() < rodCount
			|| dataVecInVel[baseOffset]->getValue().size() < rodCount)) {
		return;
	}

	auto &out = *dataVecOutVel[0]->beginEdit();
	out.resize(outputPointCount(rodCount, axialCount));

	const auto commonBasePose = [&](const unsigned int rod) {
		const auto &commonBase = this->getFromModels()[baseOffset]->read(sofa::core::vec_id::read_access::position)->getValue()[0];
		InCoord local;
		using Vec3 = typename InCoord::Vec3;
		using Quat = typename InCoord::Quat;
		const auto &poses = d_baseLocalPoses.getValue();
		const std::size_t p = static_cast<std::size_t>(rod) * 7;
		local.getCenter() = Vec3(
			static_cast<typename InCoord::Real>(poses[p + 0]),
			static_cast<typename InCoord::Real>(poses[p + 1]),
			static_cast<typename InCoord::Real>(poses[p + 2]));
		local.getOrientation() = Quat(
			static_cast<typename InCoord::Real>(poses[p + 3]),
			static_cast<typename InCoord::Real>(poses[p + 4]),
			static_cast<typename InCoord::Real>(poses[p + 5]),
			static_cast<typename InCoord::Real>(poses[p + 6]));
		local.getOrientation().normalize();
		return commonBase.mult(local);
	};
	const auto commonBaseVelocity = [&](const unsigned int rod) {
		InDeriv effective;
		effective.clear();
		const auto &commonBase = this->getFromModels()[baseOffset]->read(sofa::core::vec_id::read_access::position)->getValue()[0];
		using Vec3 = typename InCoord::Vec3;
		const auto &poses = d_baseLocalPoses.getValue();
		const std::size_t p = static_cast<std::size_t>(rod) * 7;
		const Vec3 local(
			static_cast<typename InCoord::Real>(poses[p + 0]),
			static_cast<typename InCoord::Real>(poses[p + 1]),
			static_cast<typename InCoord::Real>(poses[p + 2]));
		const Vec3 offset = commonBase.getOrientation().rotate(local);
		const auto &commonVel = dataVecInVel[baseOffset]->getValue()[0];
		const auto linear = TIn::getDPos(commonVel) + sofa::type::cross(TIn::getDRot(commonVel), offset);
		TIn::setDPos(effective, linear);
		TIn::setDRot(effective, TIn::getDRot(commonVel));
		return effective;
	};

	for (std::size_t i = 0; i < out.size(); ++i) {
		const auto sample = decodeSample(i, rodCount, axialCount);
		const auto left0Model = (hasBaseInputs && sample.axial0 == 0)
							   ? ((hasCommonBaseInput || hasSharedBaseInput) ? baseOffset : baseOffset + sample.leftRod)
							   : sample.leftRod;
		const auto right0Model = (hasBaseInputs && sample.axial0 == 0)
								? ((hasCommonBaseInput || hasSharedBaseInput) ? baseOffset : baseOffset + sample.rightRod)
								: sample.rightRod;
		const auto left0Index = (hasBaseInputs && sample.axial0 == 0)
							   ? (hasSharedBaseInput ? sample.leftRod : 0u)
							   : static_cast<unsigned int>(storedFrameIndex(sample.axial0, hasBaseInputs));
		const auto left1Index = static_cast<unsigned int>(storedFrameIndex(sample.axial1, hasBaseInputs));
		const auto right0Index = (hasBaseInputs && sample.axial0 == 0)
								? (hasSharedBaseInput ? sample.rightRod : 0u)
								: static_cast<unsigned int>(storedFrameIndex(sample.axial0, hasBaseInputs));
		const auto right1Index = static_cast<unsigned int>(storedFrameIndex(sample.axial1, hasBaseInputs));
		const auto leftPos0 = (hasCommonBaseInput && sample.axial0 == 0)
							? commonBasePose(sample.leftRod)
							: this->getFromModels()[left0Model]->read(sofa::core::vec_id::read_access::position)->getValue()[left0Index];
		const auto &leftPos1 = this->getFromModels()[sample.leftRod]->read(sofa::core::vec_id::read_access::position)->getValue()[left1Index];
		const auto rightPos0 = (hasCommonBaseInput && sample.axial0 == 0)
							 ? commonBasePose(sample.rightRod)
							 : this->getFromModels()[right0Model]->read(sofa::core::vec_id::read_access::position)->getValue()[right0Index];
		const auto &rightPos1 = this->getFromModels()[sample.rightRod]->read(sofa::core::vec_id::read_access::position)->getValue()[right1Index];
		const auto leftVel0 = (hasCommonBaseInput && sample.axial0 == 0)
							? commonBaseVelocity(sample.leftRod)
							: dataVecInVel[left0Model]->getValue()[left0Index];
		const auto &leftVel1 = dataVecInVel[sample.leftRod]->getValue()[left1Index];
		const auto rightVel0 = (hasCommonBaseInput && sample.axial0 == 0)
							 ? commonBaseVelocity(sample.rightRod)
							 : dataVecInVel[right0Model]->getValue()[right0Index];
		const auto &rightVel1 = dataVecInVel[sample.rightRod]->getValue()[right1Index];
		const auto v0 = interpolateFrameVelocity(leftPos0, leftPos1, leftVel0, leftVel1, sample.axialAlpha);
		const auto v1 = interpolateFrameVelocity(rightPos0, rightPos1, rightVel0, rightVel1, sample.axialAlpha);
		out[i] = static_cast<SReal>(1.0 - sample.lambda) * v0 + static_cast<SReal>(sample.lambda) * v1;
	}

	dataVecOutVel[0]->endEdit();
}

template<class TIn, class TOut>
void CylinderShellFrameMapping<TIn, TOut>::applyJT(
	const sofa::core::MechanicalParams * /*mparams*/,
	const sofa::type::vector<InDataVecDeriv *> &dataVecOutForce,
	const sofa::type::vector<const OutDataVecDeriv *> &dataVecInForce)
{
	if (dataVecOutForce.empty() || dataVecInForce.empty()) {
		return;
	}

	const auto inputCount = dataVecOutForce.size();
	const auto rodCount = frameRodCount(inputCount);
	const auto hasBaseInputs = useBaseInputs(inputCount);
	const auto hasCommonBaseInput = useCommonBaseInput(inputCount);
	const auto hasSharedBaseInput = useSharedBaseInput(inputCount);
	const auto baseOffset = static_cast<std::size_t>(d_baseInputOffset.getValue());
	if (rodCount < 2) {
		return;
	}

	std::size_t axialCount = std::numeric_limits<std::size_t>::max();
	std::vector<InVecDeriv *> parentForces;
	parentForces.reserve(rodCount);
	for (std::size_t r = 0; r < inputCount; ++r) {
		auto *force = dataVecOutForce[r]->beginEdit();
		parentForces.push_back(force);
		const auto modelSize = this->getFromModels()[r]->getSize();
		force->resize(modelSize);
		if (r < rodCount) {
			axialCount = std::min<std::size_t>(axialCount, modelSize);
		}
	}
	if (hasBaseInputs && !d_useExplicitBaseFrame.getValue()) {
		axialCount += 1;
	}
	if (hasSharedBaseInput && this->getFromModels()[baseOffset]->getSize() < rodCount) {
		for (std::size_t r = 0; r < inputCount; ++r) {
			dataVecOutForce[r]->endEdit();
		}
		return;
	}

	const auto &childForces = dataVecInForce[0]->getValue();
	const auto expectedCount = outputPointCount(rodCount, axialCount);
	const auto count = std::min<std::size_t>(childForces.size(), expectedCount);

	const auto commonBasePose = [&](const unsigned int rod) {
		const auto &commonBase = this->getFromModels()[baseOffset]->read(sofa::core::vec_id::read_access::position)->getValue()[0];
		InCoord local;
		using Vec3 = typename InCoord::Vec3;
		using Quat = typename InCoord::Quat;
		const auto &poses = d_baseLocalPoses.getValue();
		const std::size_t p = static_cast<std::size_t>(rod) * 7;
		local.getCenter() = Vec3(
			static_cast<typename InCoord::Real>(poses[p + 0]),
			static_cast<typename InCoord::Real>(poses[p + 1]),
			static_cast<typename InCoord::Real>(poses[p + 2]));
		local.getOrientation() = Quat(
			static_cast<typename InCoord::Real>(poses[p + 3]),
			static_cast<typename InCoord::Real>(poses[p + 4]),
			static_cast<typename InCoord::Real>(poses[p + 5]),
			static_cast<typename InCoord::Real>(poses[p + 6]));
		local.getOrientation().normalize();
		return commonBase.mult(local);
	};
	const auto commonBaseOffset = [&](const unsigned int rod) {
		const auto &commonBase = this->getFromModels()[baseOffset]->read(sofa::core::vec_id::read_access::position)->getValue()[0];
		using Vec3 = typename InCoord::Vec3;
		const auto &poses = d_baseLocalPoses.getValue();
		const std::size_t p = static_cast<std::size_t>(rod) * 7;
		const Vec3 local(
			static_cast<typename InCoord::Real>(poses[p + 0]),
			static_cast<typename InCoord::Real>(poses[p + 1]),
			static_cast<typename InCoord::Real>(poses[p + 2]));
		return commonBase.getOrientation().rotate(local);
	};
	const auto addCommonBaseForce = [&](InDeriv &parent, const InDeriv &effective, const unsigned int rod) {
		const auto offset = commonBaseOffset(rod);
		TIn::setDPos(parent, TIn::getDPos(parent) + TIn::getDPos(effective));
		TIn::setDRot(parent, TIn::getDRot(parent)
					 + TIn::getDRot(effective)
					 + sofa::type::cross(offset, TIn::getDPos(effective)));
	};

	for (std::size_t i = 0; i < count; ++i) {
		const auto sample = decodeSample(i, rodCount, axialCount);
		const auto &f = childForces[i];

		const auto left0Model = (hasBaseInputs && sample.axial0 == 0)
							   ? ((hasCommonBaseInput || hasSharedBaseInput) ? baseOffset : baseOffset + sample.leftRod)
							   : sample.leftRod;
		const auto right0Model = (hasBaseInputs && sample.axial0 == 0)
								? ((hasCommonBaseInput || hasSharedBaseInput) ? baseOffset : baseOffset + sample.rightRod)
								: sample.rightRod;
		const auto left0Index = (hasBaseInputs && sample.axial0 == 0)
							   ? (hasSharedBaseInput ? sample.leftRod : 0u)
							   : static_cast<unsigned int>(storedFrameIndex(sample.axial0, hasBaseInputs));
		const auto left1Index = static_cast<unsigned int>(storedFrameIndex(sample.axial1, hasBaseInputs));
		const auto right0Index = (hasBaseInputs && sample.axial0 == 0)
								? (hasSharedBaseInput ? sample.rightRod : 0u)
								: static_cast<unsigned int>(storedFrameIndex(sample.axial0, hasBaseInputs));
		const auto right1Index = static_cast<unsigned int>(storedFrameIndex(sample.axial1, hasBaseInputs));
		auto &left0Forces = *parentForces[left0Model];
		auto &left1Forces = *parentForces[sample.leftRod];
		auto &right0Forces = *parentForces[right0Model];
		auto &right1Forces = *parentForces[sample.rightRod];
		const auto wl = static_cast<SReal>(1.0 - sample.lambda);
		const auto wr = static_cast<SReal>(sample.lambda);
		const auto leftPos0 = (hasCommonBaseInput && sample.axial0 == 0)
							? commonBasePose(sample.leftRod)
							: this->getFromModels()[left0Model]->read(sofa::core::vec_id::read_access::position)->getValue()[left0Index];
		const auto &leftPos1 = this->getFromModels()[sample.leftRod]->read(sofa::core::vec_id::read_access::position)->getValue()[left1Index];
		const auto rightPos0 = (hasCommonBaseInput && sample.axial0 == 0)
							 ? commonBasePose(sample.rightRod)
							 : this->getFromModels()[right0Model]->read(sofa::core::vec_id::read_access::position)->getValue()[right0Index];
		const auto &rightPos1 = this->getFromModels()[sample.rightRod]->read(sofa::core::vec_id::read_access::position)->getValue()[right1Index];
		if (hasCommonBaseInput && sample.axial0 == 0) {
			InDeriv leftBaseForce;
			InDeriv rightBaseForce;
			leftBaseForce.clear();
			rightBaseForce.clear();
			addPCSPointForce(leftBaseForce, left1Forces[left1Index],
							 leftPos0, leftPos1, f, sample.axialAlpha, wl);
			addPCSPointForce(rightBaseForce, right1Forces[right1Index],
							 rightPos0, rightPos1, f, sample.axialAlpha, wr);
			addCommonBaseForce(left0Forces[left0Index], leftBaseForce, sample.leftRod);
			addCommonBaseForce(right0Forces[right0Index], rightBaseForce, sample.rightRod);
		} else {
			addPCSPointForce(left0Forces[left0Index], left1Forces[left1Index],
							 leftPos0, leftPos1, f, sample.axialAlpha, wl);
			addPCSPointForce(right0Forces[right0Index], right1Forces[right1Index],
							 rightPos0, rightPos1, f, sample.axialAlpha, wr);
		}
	}

	for (std::size_t r = 0; r < inputCount; ++r) {
		dataVecOutForce[r]->endEdit();
	}
}

template<class TIn, class TOut>
void CylinderShellFrameMapping<TIn, TOut>::applyJT(
	const sofa::core::ConstraintParams * /*cparams*/,
	const sofa::type::vector<InDataMatrixDeriv *> &dataMatOutConst,
	const sofa::type::vector<const OutDataMatrixDeriv *> &dataMatInConst)
{
	if (dataMatOutConst.empty() || dataMatInConst.empty()) {
		return;
	}

	const auto inputCount = dataMatOutConst.size();
	const auto rodCount = frameRodCount(inputCount);
	const auto hasBaseInputs = useBaseInputs(inputCount);
	const auto hasCommonBaseInput = useCommonBaseInput(inputCount);
	const auto hasSharedBaseInput = useSharedBaseInput(inputCount);
	const auto baseOffset = static_cast<std::size_t>(d_baseInputOffset.getValue());
	if (rodCount < 2) {
		return;
	}

	std::size_t axialCount = std::numeric_limits<std::size_t>::max();
	for (std::size_t r = 0; r < rodCount; ++r) {
		axialCount = std::min<std::size_t>(axialCount, this->getFromModels()[r]->getSize());
	}
	if (hasBaseInputs && !d_useExplicitBaseFrame.getValue()) {
		axialCount += 1;
	}
	if (hasSharedBaseInput && this->getFromModels()[baseOffset]->getSize() < rodCount) {
		return;
	}

	std::vector<InMatrixDeriv *> parentMatrices;
	parentMatrices.reserve(inputCount);
	for (std::size_t r = 0; r < inputCount; ++r) {
		parentMatrices.push_back(dataMatOutConst[r]->beginEdit());
	}

	const OutMatrixDeriv &in = dataMatInConst[0]->getValue();
	const auto commonBasePose = [&](const unsigned int rod) {
		const auto &commonBase = this->getFromModels()[baseOffset]->read(sofa::core::vec_id::read_access::position)->getValue()[0];
		InCoord local;
		using Vec3 = typename InCoord::Vec3;
		using Quat = typename InCoord::Quat;
		const auto &poses = d_baseLocalPoses.getValue();
		const std::size_t p = static_cast<std::size_t>(rod) * 7;
		local.getCenter() = Vec3(
			static_cast<typename InCoord::Real>(poses[p + 0]),
			static_cast<typename InCoord::Real>(poses[p + 1]),
			static_cast<typename InCoord::Real>(poses[p + 2]));
		local.getOrientation() = Quat(
			static_cast<typename InCoord::Real>(poses[p + 3]),
			static_cast<typename InCoord::Real>(poses[p + 4]),
			static_cast<typename InCoord::Real>(poses[p + 5]),
			static_cast<typename InCoord::Real>(poses[p + 6]));
		local.getOrientation().normalize();
		return commonBase.mult(local);
	};
	const auto commonBaseOffset = [&](const unsigned int rod) {
		const auto &commonBase = this->getFromModels()[baseOffset]->read(sofa::core::vec_id::read_access::position)->getValue()[0];
		using Vec3 = typename InCoord::Vec3;
		const auto &poses = d_baseLocalPoses.getValue();
		const std::size_t p = static_cast<std::size_t>(rod) * 7;
		const Vec3 local(
			static_cast<typename InCoord::Real>(poses[p + 0]),
			static_cast<typename InCoord::Real>(poses[p + 1]),
			static_cast<typename InCoord::Real>(poses[p + 2]));
		return commonBase.getOrientation().rotate(local);
	};
	const auto commonBaseConstraint = [&](const InDeriv &effective, const unsigned int rod) {
		InDeriv parent;
		parent.clear();
		const auto offset = commonBaseOffset(rod);
		TIn::setDPos(parent, TIn::getDPos(effective));
		TIn::setDRot(parent, TIn::getDRot(effective)
					 + sofa::type::cross(offset, TIn::getDPos(effective)));
		return parent;
	};

	for (auto rowIt = in.begin(); rowIt != in.end(); ++rowIt) {
		for (auto colIt = rowIt.begin(); colIt != rowIt.end(); ++colIt) {
			const auto pointIndex = static_cast<std::size_t>(colIt.index());
			if (pointIndex >= outputPointCount(rodCount, axialCount)) {
				continue;
			}

			const auto sample = decodeSample(pointIndex, rodCount, axialCount);
			const auto &constraint = colIt.val();

			const auto wl = static_cast<SReal>(1.0 - sample.lambda);
			const auto wr = static_cast<SReal>(sample.lambda);
			const auto left0Model = (hasBaseInputs && sample.axial0 == 0)
								   ? ((hasCommonBaseInput || hasSharedBaseInput) ? baseOffset : baseOffset + sample.leftRod)
								   : sample.leftRod;
			const auto right0Model = (hasBaseInputs && sample.axial0 == 0)
									? ((hasCommonBaseInput || hasSharedBaseInput) ? baseOffset : baseOffset + sample.rightRod)
									: sample.rightRod;
			const auto left0Index = (hasBaseInputs && sample.axial0 == 0)
								   ? (hasSharedBaseInput ? sample.leftRod : 0u)
								   : static_cast<unsigned int>(storedFrameIndex(sample.axial0, hasBaseInputs));
			const auto left1Index = static_cast<unsigned int>(storedFrameIndex(sample.axial1, hasBaseInputs));
			const auto right0Index = (hasBaseInputs && sample.axial0 == 0)
									? (hasSharedBaseInput ? sample.rightRod : 0u)
									: static_cast<unsigned int>(storedFrameIndex(sample.axial0, hasBaseInputs));
			const auto right1Index = static_cast<unsigned int>(storedFrameIndex(sample.axial1, hasBaseInputs));
			const auto leftPos0 = (hasCommonBaseInput && sample.axial0 == 0)
								? commonBasePose(sample.leftRod)
								: this->getFromModels()[left0Model]->read(sofa::core::vec_id::read_access::position)->getValue()[left0Index];
			const auto &leftPos1 = this->getFromModels()[sample.leftRod]->read(sofa::core::vec_id::read_access::position)->getValue()[left1Index];
			const auto rightPos0 = (hasCommonBaseInput && sample.axial0 == 0)
								 ? commonBasePose(sample.rightRod)
								 : this->getFromModels()[right0Model]->read(sofa::core::vec_id::read_access::position)->getValue()[right0Index];
			const auto &rightPos1 = this->getFromModels()[sample.rightRod]->read(sofa::core::vec_id::read_access::position)->getValue()[right1Index];

			InDeriv left0;
			InDeriv left1;
			InDeriv right0;
			InDeriv right1;
			left0.clear();
			left1.clear();
			right0.clear();
			right1.clear();
			addPCSPointForce(left0, left1, leftPos0, leftPos1, constraint, sample.axialAlpha, wl);
			addPCSPointForce(right0, right1, rightPos0, rightPos1, constraint, sample.axialAlpha, wr);
			if (hasCommonBaseInput && sample.axial0 == 0) {
				auto baseRow = parentMatrices[baseOffset]->writeLine(rowIt.index());
				baseRow.addCol(0, commonBaseConstraint(left0, sample.leftRod));
				baseRow.addCol(0, commonBaseConstraint(right0, sample.rightRod));
				auto left1Row = parentMatrices[sample.leftRod]->writeLine(rowIt.index());
				left1Row.addCol(left1Index, left1);
				auto right1Row = parentMatrices[sample.rightRod]->writeLine(rowIt.index());
				right1Row.addCol(right1Index, right1);
				continue;
			}
			if (left0Model == sample.leftRod) {
				auto leftRow = parentMatrices[sample.leftRod]->writeLine(rowIt.index());
				leftRow.addCol(left0Index, left0);
				leftRow.addCol(left1Index, left1);
			} else {
				auto left0Row = parentMatrices[left0Model]->writeLine(rowIt.index());
				left0Row.addCol(left0Index, left0);
				auto left1Row = parentMatrices[sample.leftRod]->writeLine(rowIt.index());
				left1Row.addCol(left1Index, left1);
			}

			if (right0Model == sample.rightRod) {
				auto rightRow = parentMatrices[sample.rightRod]->writeLine(rowIt.index());
				rightRow.addCol(right0Index, right0);
				rightRow.addCol(right1Index, right1);
			} else {
				auto right0Row = parentMatrices[right0Model]->writeLine(rowIt.index());
				right0Row.addCol(right0Index, right0);
				auto right1Row = parentMatrices[sample.rightRod]->writeLine(rowIt.index());
				right1Row.addCol(right1Index, right1);
			}
		}
	}

	for (std::size_t r = 0; r < inputCount; ++r) {
		dataMatOutConst[r]->endEdit();
	}
}

template<class TIn, class TOut>
void CylinderShellFrameMapping<TIn, TOut>::draw(const sofa::core::visual::VisualParams *vparams)
{
	if (!d_drawShell.getValue() || this->getToModels().empty()) {
		return;
	}

	const auto state = this->getToModels()[0];
	const auto pointsData = state->read(sofa::core::vec_id::read_access::position);
	const auto &points = pointsData->getValue();
	if (points.empty()) {
		return;
	}

	vparams->drawTool()->drawPoints(points, d_drawPointSize.getValue(), d_color.getValue());
}

} // namespace Cosserat::mapping
