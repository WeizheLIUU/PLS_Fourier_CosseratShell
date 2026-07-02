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
std::size_t CylinderShellFrameMapping<TIn, TOut>::stripCount(const std::size_t rodCount) const
{
	if (rodCount < 2) {
		return 0;
	}
	return d_closed.getValue() ? rodCount : rodCount - 1;
}

template<class TIn, class TOut>
std::size_t CylinderShellFrameMapping<TIn, TOut>::axialFrameCount(
	const sofa::type::vector<const InDataVecCoord *> &inputs) const
{
	if (inputs.empty()) {
		return 0;
	}

	std::size_t axialCount = std::numeric_limits<std::size_t>::max();
	for (const auto *data : inputs) {
		if (!data) {
			return 0;
		}
		axialCount = std::min<std::size_t>(axialCount, data->getValue().size());
	}

	return axialCount == std::numeric_limits<std::size_t>::max() ? 0 : axialCount;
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
typename CylinderShellFrameMapping<TIn, TOut>::OutCoord
CylinderShellFrameMapping<TIn, TOut>::interpolateFrameCenter(const InCoord &a,
															 const InCoord &b,
															 const double alpha) const
{
	const auto &p0 = TIn::getCPos(a);
	const auto &p1 = TIn::getCPos(b);
	if (alpha <= 0.0) {
		return p0;
	}
	if (alpha >= 1.0) {
		return p1;
	}

	const auto chord = p1 - p0;
	const double length = std::sqrt(static_cast<double>(chord * chord));
	if (length <= 1e-12) {
		return static_cast<SReal>(1.0 - alpha) * p0 + static_cast<SReal>(alpha) * p1;
	}

	using Vec3 = typename InCoord::Vec3;
	const Vec3 localAxis(static_cast<typename InCoord::Real>(1.0),
						 static_cast<typename InCoord::Real>(0.0),
						 static_cast<typename InCoord::Real>(0.0));
	const auto t0 = a.getOrientation().rotate(localAxis) * static_cast<typename InCoord::Real>(length);
	const auto t1 = b.getOrientation().rotate(localAxis) * static_cast<typename InCoord::Real>(length);

	const double t = alpha;
	const double t2 = t * t;
	const double t3 = t2 * t;
	const double h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
	const double h10 = t3 - 2.0 * t2 + t;
	const double h01 = -2.0 * t3 + 3.0 * t2;
	const double h11 = t3 - t2;
	return static_cast<SReal>(h00) * p0
		 + static_cast<SReal>(h10) * t0
		 + static_cast<SReal>(h01) * p1
		 + static_cast<SReal>(h11) * t1;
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

	const auto rodCount = dataVecInPos.size();
	const auto axialCount = axialFrameCount(dataVecInPos);
	auto &out = *dataVecOutPos[0]->beginEdit();
	out.resize(outputPointCount(rodCount, axialCount));

	if (rodCount < 2 || axialCount == 0) {
		dataVecOutPos[0]->endEdit();
		return;
	}

	for (std::size_t i = 0; i < out.size(); ++i) {
		const auto sample = decodeSample(i, rodCount, axialCount);
		const auto &left0 = dataVecInPos[sample.leftRod]->getValue()[sample.axial0];
		const auto &left1 = dataVecInPos[sample.leftRod]->getValue()[sample.axial1];
		const auto &right0 = dataVecInPos[sample.rightRod]->getValue()[sample.axial0];
		const auto &right1 = dataVecInPos[sample.rightRod]->getValue()[sample.axial1];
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

	const auto rodCount = dataVecInVel.size();
	if (rodCount < 2) {
		return;
	}

	std::size_t axialCount = std::numeric_limits<std::size_t>::max();
	for (const auto *data : dataVecInVel) {
		if (!data) {
			return;
		}
		axialCount = std::min<std::size_t>(axialCount, data->getValue().size());
	}

	auto &out = *dataVecOutVel[0]->beginEdit();
	out.resize(outputPointCount(rodCount, axialCount));

	for (std::size_t i = 0; i < out.size(); ++i) {
		const auto sample = decodeSample(i, rodCount, axialCount);
		const auto wa0 = static_cast<SReal>(1.0 - sample.axialAlpha);
		const auto wa1 = static_cast<SReal>(sample.axialAlpha);
		const auto &vl0 = TIn::getDPos(dataVecInVel[sample.leftRod]->getValue()[sample.axial0]);
		const auto &vl1 = TIn::getDPos(dataVecInVel[sample.leftRod]->getValue()[sample.axial1]);
		const auto &vr0 = TIn::getDPos(dataVecInVel[sample.rightRod]->getValue()[sample.axial0]);
		const auto &vr1 = TIn::getDPos(dataVecInVel[sample.rightRod]->getValue()[sample.axial1]);
		const auto v0 = wa0 * vl0 + wa1 * vl1;
		const auto v1 = wa0 * vr0 + wa1 * vr1;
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

	const auto rodCount = dataVecOutForce.size();
	if (rodCount < 2) {
		return;
	}

	std::size_t axialCount = std::numeric_limits<std::size_t>::max();
	std::vector<InVecDeriv *> parentForces;
	parentForces.reserve(rodCount);
	for (std::size_t r = 0; r < rodCount; ++r) {
		auto *force = dataVecOutForce[r]->beginEdit();
		parentForces.push_back(force);
		const auto modelSize = this->getFromModels()[r]->getSize();
		force->resize(modelSize);
		axialCount = std::min<std::size_t>(axialCount, modelSize);
	}

	const auto &childForces = dataVecInForce[0]->getValue();
	const auto expectedCount = outputPointCount(rodCount, axialCount);
	const auto count = std::min<std::size_t>(childForces.size(), expectedCount);

	for (std::size_t i = 0; i < count; ++i) {
		const auto sample = decodeSample(i, rodCount, axialCount);
		const auto &f = childForces[i];

		auto &leftForces = *parentForces[sample.leftRod];
		auto &rightForces = *parentForces[sample.rightRod];
		const auto wl = static_cast<SReal>(1.0 - sample.lambda);
		const auto wr = static_cast<SReal>(sample.lambda);
		const auto wa0 = static_cast<SReal>(1.0 - sample.axialAlpha);
		const auto wa1 = static_cast<SReal>(sample.axialAlpha);
		leftForces[sample.axial0].getVCenter() += wl * wa0 * f;
		leftForces[sample.axial1].getVCenter() += wl * wa1 * f;
		rightForces[sample.axial0].getVCenter() += wr * wa0 * f;
		rightForces[sample.axial1].getVCenter() += wr * wa1 * f;
	}

	for (std::size_t r = 0; r < rodCount; ++r) {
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

	const auto rodCount = dataMatOutConst.size();
	if (rodCount < 2) {
		return;
	}

	std::size_t axialCount = std::numeric_limits<std::size_t>::max();
	for (std::size_t r = 0; r < rodCount; ++r) {
		axialCount = std::min<std::size_t>(axialCount, this->getFromModels()[r]->getSize());
	}

	std::vector<InMatrixDeriv *> parentMatrices;
	parentMatrices.reserve(rodCount);
	for (std::size_t r = 0; r < rodCount; ++r) {
		parentMatrices.push_back(dataMatOutConst[r]->beginEdit());
	}

	const OutMatrixDeriv &in = dataMatInConst[0]->getValue();
	for (auto rowIt = in.begin(); rowIt != in.end(); ++rowIt) {
		for (auto colIt = rowIt.begin(); colIt != rowIt.end(); ++colIt) {
			const auto pointIndex = static_cast<std::size_t>(colIt.index());
			if (pointIndex >= outputPointCount(rodCount, axialCount)) {
				continue;
			}

			const auto sample = decodeSample(pointIndex, rodCount, axialCount);
			const auto &constraint = colIt.val();

			InDeriv left;
			InDeriv right;
			left.clear();
			right.clear();
			const auto wl = static_cast<SReal>(1.0 - sample.lambda);
			const auto wr = static_cast<SReal>(sample.lambda);
			const auto wa0 = static_cast<SReal>(1.0 - sample.axialAlpha);
			const auto wa1 = static_cast<SReal>(sample.axialAlpha);

			auto leftRow = parentMatrices[sample.leftRod]->writeLine(rowIt.index());
			TIn::setDPos(left, wl * wa0 * constraint);
			leftRow.addCol(sample.axial0, left);
			left.clear();
			TIn::setDPos(left, wl * wa1 * constraint);
			leftRow.addCol(sample.axial1, left);

			auto rightRow = parentMatrices[sample.rightRod]->writeLine(rowIt.index());
			TIn::setDPos(right, wr * wa0 * constraint);
			rightRow.addCol(sample.axial0, right);
			right.clear();
			TIn::setDPos(right, wr * wa1 * constraint);
			rightRow.addCol(sample.axial1, right);
		}
	}

	for (std::size_t r = 0; r < rodCount; ++r) {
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
