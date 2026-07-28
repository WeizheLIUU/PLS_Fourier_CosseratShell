/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Cosserat/mapping/ShellFrameMapping.h>

#include <Cosserat/utils/ShellSO3Differential.h>

#include <sofa/core/visual/VisualParams.h>
#include <sofa/helper/logging/Message.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace Cosserat::mapping {

template<class TIn, class TOut>
ShellFrameMapping<TIn, TOut>::ShellFrameMapping() :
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
	d_drawShell(initData(&d_drawShell, false, "drawShell", "Draw shell strip lines for debugging.")),
	d_drawPointSize(initData(&d_drawPointSize, static_cast<SReal>(1.0), "drawPointSize",
							 "Point size used by the debug draw path.")),
	d_color(initData(&d_color, sofa::type::RGBAColor(0.2, 0.65, 0.9, 0.7), "color",
					 "Debug draw color for shell strips."))
{
}

template<class TIn, class TOut>
void ShellFrameMapping<TIn, TOut>::init()
{
	Inherit::init();

	const auto rodCount = this->getFromModels().size();
	if (rodCount < 2) {
		msg_warning("ShellFrameMapping") << "At least two rod frame states are required.";
	}
	if (d_samplesPerStrip.getValue() == 0) {
		msg_warning("ShellFrameMapping") << "samplesPerStrip must be >= 1; using 1.";
		d_samplesPerStrip.setValue(1);
	}
	if (d_samplesPerSection.getValue() == 0) {
		msg_warning("ShellFrameMapping") << "samplesPerSection must be >= 1; using 1.";
		d_samplesPerSection.setValue(1);
	}
}

template<class TIn, class TOut>
void ShellFrameMapping<TIn, TOut>::reinit()
{
	if (d_samplesPerStrip.getValue() == 0) {
		d_samplesPerStrip.setValue(1);
	}
	if (d_samplesPerSection.getValue() == 0) {
		d_samplesPerSection.setValue(1);
	}
}

template<class TIn, class TOut>
unsigned int ShellFrameMapping<TIn, TOut>::samplesPerStrip() const
{
	return std::max(1u, d_samplesPerStrip.getValue());
}

template<class TIn, class TOut>
unsigned int ShellFrameMapping<TIn, TOut>::samplesPerSection() const
{
	return std::max(1u, d_samplesPerSection.getValue());
}

template<class TIn, class TOut>
std::size_t ShellFrameMapping<TIn, TOut>::frameRodCount(const std::size_t inputCount) const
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
bool ShellFrameMapping<TIn, TOut>::useBaseInputs(const std::size_t inputCount) const
{
	const auto offset = static_cast<std::size_t>(d_baseInputOffset.getValue());
	return (offset > 0 && inputCount >= 2 * offset)
		|| useCommonBaseInput(inputCount)
		|| useSharedBaseInput(inputCount);
}

template<class TIn, class TOut>
bool ShellFrameMapping<TIn, TOut>::useCommonBaseInput(const std::size_t inputCount) const
{
	const auto offset = static_cast<std::size_t>(d_baseInputOffset.getValue());
	return offset > 0 && inputCount == offset + 1
		&& d_baseLocalPoses.getValue().size() >= 7 * offset;
}

template<class TIn, class TOut>
bool ShellFrameMapping<TIn, TOut>::useSharedBaseInput(const std::size_t inputCount) const
{
	const auto offset = static_cast<std::size_t>(d_baseInputOffset.getValue());
	return offset > 0 && inputCount == offset + 1 && !useCommonBaseInput(inputCount);
}

template<class TIn, class TOut>
std::size_t ShellFrameMapping<TIn, TOut>::stripCount(const std::size_t rodCount) const
{
	if (rodCount < 2) {
		return 0;
	}
	return d_closed.getValue() ? rodCount : rodCount - 1;
}

template<class TIn, class TOut>
std::size_t ShellFrameMapping<TIn, TOut>::axialFrameCount(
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
std::size_t ShellFrameMapping<TIn, TOut>::storedFrameIndex(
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
typename ShellFrameMapping<TIn, TOut>::SampleEndpoints
ShellFrameMapping<TIn, TOut>::sampleEndpoints(const SampleInfo &sample,
	const bool hasBaseInputs,
	const bool hasCommonBaseInput,
	const bool hasSharedBaseInput,
	const std::size_t baseOffset) const
{
	const bool usesBase = hasBaseInputs && sample.axial0 == 0;
	const auto baseModel = (hasCommonBaseInput || hasSharedBaseInput) ? baseOffset : 0;
	const auto baseIndex = hasSharedBaseInput ? sample.leftRod : 0u;
	const auto stored0 = static_cast<unsigned int>(storedFrameIndex(sample.axial0, hasBaseInputs));
	const auto stored1 = static_cast<unsigned int>(storedFrameIndex(sample.axial1, hasBaseInputs));

	SampleEndpoints endpoints;
	endpoints.left0 = {
		usesBase ? (hasCommonBaseInput || hasSharedBaseInput ? baseModel : baseOffset + sample.leftRod) : sample.leftRod,
		usesBase ? baseIndex : stored0,
	};
	endpoints.left1 = {sample.leftRod, stored1};
	endpoints.right0 = {
		usesBase ? (hasCommonBaseInput || hasSharedBaseInput ? baseModel : baseOffset + sample.rightRod) : sample.rightRod,
		usesBase ? (hasSharedBaseInput ? sample.rightRod : 0u) : stored0,
	};
	endpoints.right1 = {sample.rightRod, stored1};
	return endpoints;
}

template<class TIn, class TOut>
std::size_t ShellFrameMapping<TIn, TOut>::axialSampleCount(const std::size_t axialCount) const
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
std::size_t ShellFrameMapping<TIn, TOut>::outputPointCount(const std::size_t rodCount,
																	const std::size_t axialCount) const
{
	return stripCount(rodCount) * axialSampleCount(axialCount) * (static_cast<std::size_t>(samplesPerStrip()) + 1);
}

template<class TIn, class TOut>
typename ShellFrameMapping<TIn, TOut>::SampleInfo
ShellFrameMapping<TIn, TOut>::decodeSample(const std::size_t pointIndex,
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
typename ShellFrameMapping<TIn, TOut>::SE3Type
ShellFrameMapping<TIn, TOut>::coordToSE3(const InCoord &pose) const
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
typename ShellFrameMapping<TIn, TOut>::OutCoord
ShellFrameMapping<TIn, TOut>::outCoordFromSE3Vector(const SE3Vector3 &v) const
{
	OutCoord out;
	out[0] = static_cast<SReal>(v[0]);
	out[1] = static_cast<SReal>(v[1]);
	out[2] = static_cast<SReal>(v[2]);
	return out;
}

template<class TIn, class TOut>
typename ShellFrameMapping<TIn, TOut>::InCoord::Vec3
ShellFrameMapping<TIn, TOut>::inVecFromSE3Vector(const SE3Vector3 &v) const
{
	typename InCoord::Vec3 out;
	out[0] = static_cast<typename InCoord::Real>(v[0]);
	out[1] = static_cast<typename InCoord::Real>(v[1]);
	out[2] = static_cast<typename InCoord::Real>(v[2]);
	return out;
}

template<class TIn, class TOut>
typename ShellFrameMapping<TIn, TOut>::SE3Type
ShellFrameMapping<TIn, TOut>::interpolateFrameTransform(const SE3Type &a,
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
typename ShellFrameMapping<TIn, TOut>::SE3Vector3
ShellFrameMapping<TIn, TOut>::interpolateFrameTranslation(const SE3Type &a,
																  const SE3Type &b,
																  const double alpha) const
{
	return interpolateFrameTransform(a, b, alpha).translation();
}

template<class TIn, class TOut>
void ShellFrameMapping<TIn, TOut>::interpolateFrameJacobians(const InCoord &a,
																 const InCoord &b,
																 const double alpha,
																 SpatialJacobian &ja,
																 SpatialJacobian &jb) const
{
	ja.setZero();
	jb.setZero();
	if (alpha <= 0.0) {
		ja.template block<3, 3>(0, 0).setIdentity();
		return;
	}
	if (alpha >= 1.0) {
		jb.template block<3, 3>(0, 0).setIdentity();
		return;
	}

	const auto ga = coordToSE3(a);
	const auto gb = coordToSE3(b);
	const auto r0 = ga.rotation().matrix();
	const auto r0T = r0.transpose();
	const auto separation = gb.translation() - ga.translation();
	const auto localSeparation = r0T * separation;
	const auto rotationLog = (ga.inverse() * gb).computeLog().template head<3>();

	// p(alpha) = p0 + R0 P(alpha, phi) rho,
	// P = alpha J_l(alpha phi), rho = J_l(phi)^-1 R0^T (p1 - p0).
	// The SOFA Rigid3 rotation is a spatial rotation about its own centre, so
	// differentiating this expression directly is required; a generic SE(3)
	// left perturbation would use a different translation convention.
	const auto jlInv = Cosserat::shell::so3RightJacobianInv(-rotationLog);
	const auto p = alpha * Cosserat::shell::so3RightJacobian(-alpha * rotationLog);
	const auto rho = jlInv * localSeparation;
	const auto translationB = r0 * p * jlInv * r0T;
	ja.template block<3, 3>(0, 0) = Eigen::Matrix3d::Identity() - translationB;
	jb.template block<3, 3>(0, 0) = translationB;

	const auto logCache = Cosserat::shell::makeSO3RightJacobianDerivativeCache(-rotationLog);
	const auto interpolationCache = Cosserat::shell::makeSO3RightJacobianDerivativeCache(-alpha * rotationLog);
	for (int axis = 0; axis < 3; ++axis) {
		const auto unit = Eigen::Vector3d::Unit(axis);
		for (int endpoint = 0; endpoint < 2; ++endpoint) {
			const auto dRotationLog = (endpoint == 0 ? -1.0 : 1.0) * jlInv * r0T * unit;
			Eigen::Vector3d dLocalSeparation = Eigen::Vector3d::Zero();
			if (endpoint == 0) {
				dLocalSeparation = Cosserat::shell::hat3(localSeparation) * r0T * unit;
			}
			const auto dJInv = Cosserat::shell::dRightJacobianInvSO3Cached(logCache, -dRotationLog);
			const auto dRho = jlInv * dLocalSeparation + dJInv * localSeparation;
			const auto dP = alpha * Cosserat::shell::dRightJacobianSO3Cached(
				interpolationCache, -alpha * dRotationLog);
			Eigen::Vector3d derivative = r0 * (dP * rho + p * dRho);
			if (endpoint == 0) {
				derivative += unit.cross(r0 * p * rho);
			}
			(endpoint == 0 ? ja : jb).col(axis + 3) = derivative;
		}
	}
}

template<class TIn, class TOut>
typename ShellFrameMapping<TIn, TOut>::OutCoord
ShellFrameMapping<TIn, TOut>::interpolateFrameCenter(const InCoord &a,
															 const InCoord &b,
															 const double alpha) const
{
	return outCoordFromSE3Vector(interpolateFrameTranslation(coordToSE3(a), coordToSE3(b), alpha));
}

template<class TIn, class TOut>
typename ShellFrameMapping<TIn, TOut>::OutCoord
ShellFrameMapping<TIn, TOut>::interpolateFrameVelocity(const InCoord &a,
															  const InCoord &b,
															  const InDeriv &va,
															  const InDeriv &vb,
															  const double alpha) const
{
	const auto &v0 = TIn::getDPos(va);
	const auto &v1 = TIn::getDPos(vb);
	const auto &w0 = TIn::getDRot(va);
	const auto &w1 = TIn::getDRot(vb);
	SpatialJacobian ja;
	SpatialJacobian jb;
	interpolateFrameJacobians(a, b, alpha, ja, jb);
	Eigen::Matrix<double, 6, 1> da;
	Eigen::Matrix<double, 6, 1> db;
	da << v0[0], v0[1], v0[2], w0[0], w0[1], w0[2];
	db << v1[0], v1[1], v1[2], w1[0], w1[1], w1[2];
	return outCoordFromSE3Vector(ja * da + jb * db);
}

template<class TIn, class TOut>
typename ShellFrameMapping<TIn, TOut>::InCoord
ShellFrameMapping<TIn, TOut>::commonBasePose(const InCoord &commonBase,
													  const unsigned int rod) const
{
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
}

template<class TIn, class TOut>
typename ShellFrameMapping<TIn, TOut>::InCoord::Vec3
ShellFrameMapping<TIn, TOut>::commonBaseOffset(const InCoord &commonBase,
														  const unsigned int rod) const
{
	using Vec3 = typename InCoord::Vec3;
	const auto &poses = d_baseLocalPoses.getValue();
	const std::size_t p = static_cast<std::size_t>(rod) * 7;
	const Vec3 local(
		static_cast<typename InCoord::Real>(poses[p + 0]),
		static_cast<typename InCoord::Real>(poses[p + 1]),
		static_cast<typename InCoord::Real>(poses[p + 2]));
	return commonBase.getOrientation().rotate(local);
}

template<class TIn, class TOut>
typename ShellFrameMapping<TIn, TOut>::InDeriv
ShellFrameMapping<TIn, TOut>::commonBaseVelocity(const InCoord &commonBase,
															 const InDeriv &commonVelocity,
															 const unsigned int rod) const
{
	InDeriv effective;
	effective.clear();
	const auto offset = commonBaseOffset(commonBase, rod);
	const auto linear = TIn::getDPos(commonVelocity)
		+ sofa::type::cross(TIn::getDRot(commonVelocity), offset);
	TIn::setDPos(effective, linear);
	TIn::setDRot(effective, TIn::getDRot(commonVelocity));
	return effective;
}

template<class TIn, class TOut>
void ShellFrameMapping<TIn, TOut>::addCommonBaseForce(InDeriv &parent,
															  const InDeriv &effective,
															  const InCoord &commonBase,
															  const unsigned int rod) const
{
	const auto offset = commonBaseOffset(commonBase, rod);
	TIn::setDPos(parent, TIn::getDPos(parent) + TIn::getDPos(effective));
	TIn::setDRot(parent, TIn::getDRot(parent)
		+ TIn::getDRot(effective)
		+ sofa::type::cross(offset, TIn::getDPos(effective)));
}

template<class TIn, class TOut>
typename ShellFrameMapping<TIn, TOut>::InDeriv
ShellFrameMapping<TIn, TOut>::commonBaseConstraint(const InDeriv &effective,
																  const InCoord &commonBase,
																  const unsigned int rod) const
{
	InDeriv parent;
	parent.clear();
	const auto offset = commonBaseOffset(commonBase, rod);
	TIn::setDPos(parent, TIn::getDPos(effective));
	TIn::setDRot(parent, TIn::getDRot(effective)
		+ sofa::type::cross(offset, TIn::getDPos(effective)));
	return parent;
}

template<class TIn, class TOut>
void ShellFrameMapping<TIn, TOut>::addPCSPointForce(InDeriv &fa,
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

	const SE3Vector3 force(pointForce[0], pointForce[1], pointForce[2]);
	SpatialJacobian ja;
	SpatialJacobian jb;
	interpolateFrameJacobians(a, b, alpha, ja, jb);
	const auto generalizedA = static_cast<double>(weight) * ja.transpose() * force;
	const auto generalizedB = static_cast<double>(weight) * jb.transpose() * force;
	TIn::setDPos(fa, TIn::getDPos(fa) + inVecFromSE3Vector(generalizedA.template head<3>()));
	TIn::setDRot(fa, TIn::getDRot(fa) + inVecFromSE3Vector(generalizedA.template tail<3>()));
	TIn::setDPos(fb, TIn::getDPos(fb) + inVecFromSE3Vector(generalizedB.template head<3>()));
	TIn::setDRot(fb, TIn::getDRot(fb) + inVecFromSE3Vector(generalizedB.template tail<3>()));
}

template<class TIn, class TOut>
void ShellFrameMapping<TIn, TOut>::apply(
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

	InCoord commonBase;
	if (hasCommonBaseInput) {
		commonBase = dataVecInPos[baseOffset]->getValue()[0];
	}

	for (std::size_t i = 0; i < out.size(); ++i) {
		const auto sample = decodeSample(i, rodCount, axialCount);
		const auto endpoints = sampleEndpoints(
			sample, hasBaseInputs, hasCommonBaseInput, hasSharedBaseInput, baseOffset);
		const auto left0 = (hasCommonBaseInput && sample.axial0 == 0)
						  ? commonBasePose(commonBase, sample.leftRod)
						  : dataVecInPos[endpoints.left0.model]->getValue()[endpoints.left0.index];
		const auto &left1 = dataVecInPos[endpoints.left1.model]->getValue()[endpoints.left1.index];
		const auto right0 = (hasCommonBaseInput && sample.axial0 == 0)
						   ? commonBasePose(commonBase, sample.rightRod)
						   : dataVecInPos[endpoints.right0.model]->getValue()[endpoints.right0.index];
		const auto &right1 = dataVecInPos[endpoints.right1.model]->getValue()[endpoints.right1.index];
		const auto leftAxial = interpolateFrameTransform(
			coordToSE3(left0), coordToSE3(left1), sample.axialAlpha);
		const auto rightAxial = interpolateFrameTransform(
			coordToSE3(right0), coordToSE3(right1), sample.axialAlpha);
		out[i] = outCoordFromSE3Vector(
			interpolateFrameTransform(leftAxial, rightAxial, sample.lambda).translation());
	}

	dataVecOutPos[0]->endEdit();
}

template<class TIn, class TOut>
void ShellFrameMapping<TIn, TOut>::applyJ(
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

	InCoord commonBase;
	InDeriv commonVelocity;
	if (hasCommonBaseInput) {
		commonBase = this->getFromModels()[baseOffset]
			->read(sofa::core::vec_id::read_access::position)->getValue()[0];
		commonVelocity = dataVecInVel[baseOffset]->getValue()[0];
	}

	for (std::size_t i = 0; i < out.size(); ++i) {
		const auto sample = decodeSample(i, rodCount, axialCount);
		const auto endpoints = sampleEndpoints(
			sample, hasBaseInputs, hasCommonBaseInput, hasSharedBaseInput, baseOffset);
		const auto leftPos0 = (hasCommonBaseInput && sample.axial0 == 0)
							? commonBasePose(commonBase, sample.leftRod)
							: this->getFromModels()[endpoints.left0.model]->read(sofa::core::vec_id::read_access::position)->getValue()[endpoints.left0.index];
		const auto &leftPos1 = this->getFromModels()[endpoints.left1.model]->read(sofa::core::vec_id::read_access::position)->getValue()[endpoints.left1.index];
		const auto rightPos0 = (hasCommonBaseInput && sample.axial0 == 0)
							 ? commonBasePose(commonBase, sample.rightRod)
							 : this->getFromModels()[endpoints.right0.model]->read(sofa::core::vec_id::read_access::position)->getValue()[endpoints.right0.index];
		const auto &rightPos1 = this->getFromModels()[endpoints.right1.model]->read(sofa::core::vec_id::read_access::position)->getValue()[endpoints.right1.index];
		const auto leftVel0 = (hasCommonBaseInput && sample.axial0 == 0)
							? commonBaseVelocity(commonBase, commonVelocity, sample.leftRod)
							: dataVecInVel[endpoints.left0.model]->getValue()[endpoints.left0.index];
		const auto &leftVel1 = dataVecInVel[endpoints.left1.model]->getValue()[endpoints.left1.index];
		const auto rightVel0 = (hasCommonBaseInput && sample.axial0 == 0)
							 ? commonBaseVelocity(commonBase, commonVelocity, sample.rightRod)
							 : dataVecInVel[endpoints.right0.model]->getValue()[endpoints.right0.index];
		const auto &rightVel1 = dataVecInVel[endpoints.right1.model]->getValue()[endpoints.right1.index];
		const auto v0 = interpolateFrameVelocity(leftPos0, leftPos1, leftVel0, leftVel1, sample.axialAlpha);
		const auto v1 = interpolateFrameVelocity(rightPos0, rightPos1, rightVel0, rightVel1, sample.axialAlpha);
		out[i] = static_cast<SReal>(1.0 - sample.lambda) * v0 + static_cast<SReal>(sample.lambda) * v1;
	}

	dataVecOutVel[0]->endEdit();
}

template<class TIn, class TOut>
void ShellFrameMapping<TIn, TOut>::applyJT(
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

	InCoord commonBase;
	if (hasCommonBaseInput) {
		commonBase = this->getFromModels()[baseOffset]
			->read(sofa::core::vec_id::read_access::position)->getValue()[0];
	}

	for (std::size_t i = 0; i < count; ++i) {
		const auto sample = decodeSample(i, rodCount, axialCount);
		const auto &f = childForces[i];
		const auto endpoints = sampleEndpoints(
			sample, hasBaseInputs, hasCommonBaseInput, hasSharedBaseInput, baseOffset);
		auto &left0Forces = *parentForces[endpoints.left0.model];
		auto &left1Forces = *parentForces[endpoints.left1.model];
		auto &right0Forces = *parentForces[endpoints.right0.model];
		auto &right1Forces = *parentForces[endpoints.right1.model];
		const auto wl = static_cast<SReal>(1.0 - sample.lambda);
		const auto wr = static_cast<SReal>(sample.lambda);
		const auto leftPos0 = (hasCommonBaseInput && sample.axial0 == 0)
							? commonBasePose(commonBase, sample.leftRod)
							: this->getFromModels()[endpoints.left0.model]->read(sofa::core::vec_id::read_access::position)->getValue()[endpoints.left0.index];
		const auto &leftPos1 = this->getFromModels()[endpoints.left1.model]->read(sofa::core::vec_id::read_access::position)->getValue()[endpoints.left1.index];
		const auto rightPos0 = (hasCommonBaseInput && sample.axial0 == 0)
							 ? commonBasePose(commonBase, sample.rightRod)
							 : this->getFromModels()[endpoints.right0.model]->read(sofa::core::vec_id::read_access::position)->getValue()[endpoints.right0.index];
		const auto &rightPos1 = this->getFromModels()[endpoints.right1.model]->read(sofa::core::vec_id::read_access::position)->getValue()[endpoints.right1.index];
		if (hasCommonBaseInput && sample.axial0 == 0) {
			InDeriv leftBaseForce;
			InDeriv rightBaseForce;
			leftBaseForce.clear();
			rightBaseForce.clear();
			addPCSPointForce(leftBaseForce, left1Forces[endpoints.left1.index],
							 leftPos0, leftPos1, f, sample.axialAlpha, wl);
			addPCSPointForce(rightBaseForce, right1Forces[endpoints.right1.index],
							 rightPos0, rightPos1, f, sample.axialAlpha, wr);
			addCommonBaseForce(left0Forces[endpoints.left0.index], leftBaseForce, commonBase, sample.leftRod);
			addCommonBaseForce(right0Forces[endpoints.right0.index], rightBaseForce, commonBase, sample.rightRod);
		} else {
			addPCSPointForce(left0Forces[endpoints.left0.index], left1Forces[endpoints.left1.index],
							 leftPos0, leftPos1, f, sample.axialAlpha, wl);
			addPCSPointForce(right0Forces[endpoints.right0.index], right1Forces[endpoints.right1.index],
							 rightPos0, rightPos1, f, sample.axialAlpha, wr);
		}
	}

	for (std::size_t r = 0; r < inputCount; ++r) {
		dataVecOutForce[r]->endEdit();
	}
}

template<class TIn, class TOut>
void ShellFrameMapping<TIn, TOut>::applyJT(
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
	InCoord commonBase;
	if (hasCommonBaseInput) {
		commonBase = this->getFromModels()[baseOffset]
			->read(sofa::core::vec_id::read_access::position)->getValue()[0];
	}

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
			const auto endpoints = sampleEndpoints(
				sample, hasBaseInputs, hasCommonBaseInput, hasSharedBaseInput, baseOffset);
			const auto leftPos0 = (hasCommonBaseInput && sample.axial0 == 0)
								? commonBasePose(commonBase, sample.leftRod)
								: this->getFromModels()[endpoints.left0.model]->read(sofa::core::vec_id::read_access::position)->getValue()[endpoints.left0.index];
			const auto &leftPos1 = this->getFromModels()[endpoints.left1.model]->read(sofa::core::vec_id::read_access::position)->getValue()[endpoints.left1.index];
			const auto rightPos0 = (hasCommonBaseInput && sample.axial0 == 0)
								 ? commonBasePose(commonBase, sample.rightRod)
								 : this->getFromModels()[endpoints.right0.model]->read(sofa::core::vec_id::read_access::position)->getValue()[endpoints.right0.index];
			const auto &rightPos1 = this->getFromModels()[endpoints.right1.model]->read(sofa::core::vec_id::read_access::position)->getValue()[endpoints.right1.index];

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
				baseRow.addCol(0, commonBaseConstraint(left0, commonBase, sample.leftRod));
				baseRow.addCol(0, commonBaseConstraint(right0, commonBase, sample.rightRod));
				auto left1Row = parentMatrices[endpoints.left1.model]->writeLine(rowIt.index());
				left1Row.addCol(endpoints.left1.index, left1);
				auto right1Row = parentMatrices[endpoints.right1.model]->writeLine(rowIt.index());
				right1Row.addCol(endpoints.right1.index, right1);
				continue;
			}
			if (endpoints.left0.model == endpoints.left1.model) {
				auto leftRow = parentMatrices[endpoints.left0.model]->writeLine(rowIt.index());
				leftRow.addCol(endpoints.left0.index, left0);
				leftRow.addCol(endpoints.left1.index, left1);
			} else {
				auto left0Row = parentMatrices[endpoints.left0.model]->writeLine(rowIt.index());
				left0Row.addCol(endpoints.left0.index, left0);
				auto left1Row = parentMatrices[endpoints.left1.model]->writeLine(rowIt.index());
				left1Row.addCol(endpoints.left1.index, left1);
			}

			if (endpoints.right0.model == endpoints.right1.model) {
				auto rightRow = parentMatrices[endpoints.right0.model]->writeLine(rowIt.index());
				rightRow.addCol(endpoints.right0.index, right0);
				rightRow.addCol(endpoints.right1.index, right1);
			} else {
				auto right0Row = parentMatrices[endpoints.right0.model]->writeLine(rowIt.index());
				right0Row.addCol(endpoints.right0.index, right0);
				auto right1Row = parentMatrices[endpoints.right1.model]->writeLine(rowIt.index());
				right1Row.addCol(endpoints.right1.index, right1);
			}
		}
	}

	for (std::size_t r = 0; r < inputCount; ++r) {
		dataMatOutConst[r]->endEdit();
	}
}

template<class TIn, class TOut>
void ShellFrameMapping<TIn, TOut>::draw(const sofa::core::visual::VisualParams *vparams)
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
