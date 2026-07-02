/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Cosserat/mapping/RodCenterlineMapping.h>
#include <Cosserat/utils/ShellKinematics.h>

#include <sofa/core/visual/VisualParams.h>
#include <sofa/helper/logging/Message.h>
#include <sofa/helper/visual/DrawTool.h>

#include <algorithm>
#include <vector>

namespace Cosserat::mapping {

template<class TIn, class TOut>
RodCenterlineMapping<TIn, TOut>::RodCenterlineMapping() :
	Inherit(),
	d_samplesPerSection(initData(&d_samplesPerSection, static_cast<unsigned int>(1), "samplesPerSection",
								 "Number of visual intervals used inside each axial Cosserat section.")),
	d_rodIndex(initData(&d_rodIndex, static_cast<unsigned int>(0), "rodIndex",
						"Index of the rod around the shell cylinder.")),
	d_nRods(initData(&d_nRods, static_cast<unsigned int>(1), "nRods",
					 "Number of rods around the shell cylinder.")),
	d_length(initData(&d_length, static_cast<SReal>(1.0), "length", "Rod length.")),
	d_radius(initData(&d_radius, static_cast<SReal>(0.05), "radius", "Cylinder radius used when geometryMode='cylinder'.")),
	d_geometryMode(initData(&d_geometryMode, std::string("cylinder"), "geometryMode",
							"Base geometry: 'cylinder', 'plate', or 'custom'. Custom uses basePositions.")),
	d_width(initData(&d_width, static_cast<SReal>(0.10), "width", "Plate width used when geometryMode='plate'.")),
	d_basePositions(initData(&d_basePositions, "basePositions",
							 "Optional flat list [x0,y0,z0,x1,y1,z1,...] overriding generated rod base positions.")),
	d_drawLine(initData(&d_drawLine, true, "drawLine", "Draw the sampled centerline in the mapping debug view.")),
	d_drawLineWidth(initData(&d_drawLineWidth, static_cast<SReal>(3.0), "drawLineWidth",
							 "Line width used by the debug draw path.")),
	d_color(initData(&d_color, sofa::type::RGBAColor(0.05, 0.85, 0.25, 1.0), "color",
					 "Debug draw color for the sampled rod centerline."))
{
}

template<class TIn, class TOut>
void RodCenterlineMapping<TIn, TOut>::init()
{
	Inherit::init();
	if (this->getFromModel() == nullptr) {
		msg_warning("RodCenterlineMapping") << "One rod PCS strain state is required.";
	}
	if (d_samplesPerSection.getValue() == 0) {
		msg_warning("RodCenterlineMapping") << "samplesPerSection must be >= 1; using 1.";
		d_samplesPerSection.setValue(1);
	}
	if (d_nRods.getValue() == 0) {
		msg_warning("RodCenterlineMapping") << "nRods must be >= 1; using 1.";
		d_nRods.setValue(1);
	}
}

template<class TIn, class TOut>
void RodCenterlineMapping<TIn, TOut>::reinit()
{
	if (d_samplesPerSection.getValue() == 0) {
		d_samplesPerSection.setValue(1);
	}
	if (d_nRods.getValue() == 0) {
		d_nRods.setValue(1);
	}
}

template<class TIn, class TOut>
unsigned int RodCenterlineMapping<TIn, TOut>::samplesPerSection() const
{
	return std::max(1u, d_samplesPerSection.getValue());
}

template<class TIn, class TOut>
std::size_t RodCenterlineMapping<TIn, TOut>::outputPointCount(const std::size_t sectionCount) const
{
	if (sectionCount == 0) {
		return 0;
	}
	return sectionCount * static_cast<std::size_t>(samplesPerSection()) + 1;
}

template<class TIn, class TOut>
typename RodCenterlineMapping<TIn, TOut>::SampleInfo
RodCenterlineMapping<TIn, TOut>::decodeSample(const std::size_t pointIndex,
													const std::size_t sectionCount) const
{
	SampleInfo info;
	info.axialSample = static_cast<unsigned int>(pointIndex);
	if (sectionCount == 0) {
		return info;
	}

	const auto pointCount = outputPointCount(sectionCount);
	if (pointIndex >= pointCount - 1) {
		info.section = static_cast<unsigned int>(sectionCount - 1);
		info.axialAlpha = 1.0;
		return info;
	}

	const auto sps = samplesPerSection();
	info.section = static_cast<unsigned int>(pointIndex / sps);
	info.axialAlpha = static_cast<double>(pointIndex % sps) / static_cast<double>(sps);
	return info;
}

template<class TIn, class TOut>
void RodCenterlineMapping<TIn, TOut>::apply(
	const sofa::core::MechanicalParams * /*mparams*/,
	OutDataVecCoord &dataOutPos,
	const InDataVecCoord &dataInPos)
{
	auto &out = *dataOutPos.beginEdit();
	const auto &sections = dataInPos.getValue();
	const std::size_t sectionCount = sections.size();
	out.resize(outputPointCount(sectionCount));
	if (sectionCount == 0) {
		dataOutPos.endEdit();
		return;
	}

	const double length = static_cast<double>(d_length.getValue());
	const double radius = static_cast<double>(d_radius.getValue());
	const double sectionLength = length / static_cast<double>(sectionCount);
	const unsigned int nRods = std::max(1u, d_nRods.getValue());
	const unsigned int rodIndex = d_rodIndex.getValue() % nRods;

	const auto basePositions = Cosserat::shell::makeRodBasePositions(
		nRods, radius, static_cast<double>(d_width.getValue()), d_basePositions.getValue(), d_geometryMode.getValue());
	std::vector<Cosserat::shell::Transform> starts(sectionCount);
	Cosserat::shell::Transform g;
	g.R = Cosserat::shell::Mat3d::Identity();
	g.r = basePositions[rodIndex];
	for (std::size_t sec = 0; sec < sectionCount; ++sec) {
		starts[sec] = g;
		g = Cosserat::shell::multiply(g, Cosserat::shell::se3Exp(Cosserat::shell::coordToVec6(sections[sec]), sectionLength));
	}

	for (std::size_t i = 0; i < out.size(); ++i) {
		const auto sample = decodeSample(i, sectionCount);
		const double s = sample.axialAlpha * sectionLength;
		const auto local = Cosserat::shell::se3Exp(Cosserat::shell::coordToVec6(sections[sample.section]), s);
		const auto pose = Cosserat::shell::multiply(starts[sample.section], local);
		out[i] = Cosserat::shell::vec3ToCoord<OutCoord>(pose.r);
	}

	dataOutPos.endEdit();
}

template<class TIn, class TOut>
void RodCenterlineMapping<TIn, TOut>::applyJ(
	const sofa::core::MechanicalParams * /*mparams*/,
	OutDataVecDeriv &dataOutVel,
	const InDataVecDeriv &dataInVel)
{
	const std::size_t sectionCount = dataInVel.getValue().size();
	auto &out = *dataOutVel.beginEdit();
	out.resize(outputPointCount(sectionCount));
	OutDeriv zero;
	zero.clear();
	for (auto &v : out) {
		v = zero;
	}
	dataOutVel.endEdit();
}

template<class TIn, class TOut>
void RodCenterlineMapping<TIn, TOut>::applyJT(
	const sofa::core::MechanicalParams * /*mparams*/,
	InDataVecDeriv & /*dataOutForce*/,
	const OutDataVecDeriv & /*dataInForce*/)
{
}

template<class TIn, class TOut>
void RodCenterlineMapping<TIn, TOut>::applyJT(
	const sofa::core::ConstraintParams * /*cparams*/,
	InDataMatrixDeriv & /*dataMatOutConst*/,
	const OutDataMatrixDeriv & /*dataMatInConst*/)
{
}

template<class TIn, class TOut>
void RodCenterlineMapping<TIn, TOut>::draw(const sofa::core::visual::VisualParams *vparams)
{
	if (!d_drawLine.getValue() || this->getToModel() == nullptr) {
		return;
	}

	const auto state = this->getToModel();
	const auto pointsData = state->read(sofa::core::vec_id::read_access::position);
	const auto &points = pointsData->getValue();
	if (points.size() < 2) {
		return;
	}

	std::vector<sofa::type::Vec3> segments;
	segments.reserve((points.size() - 1) * 2);
	for (std::size_t i = 1; i < points.size(); ++i) {
		segments.push_back(points[i - 1]);
		segments.push_back(points[i]);
	}
	vparams->drawTool()->drawLines(segments, d_drawLineWidth.getValue(), d_color.getValue());
}

} // namespace Cosserat::mapping
