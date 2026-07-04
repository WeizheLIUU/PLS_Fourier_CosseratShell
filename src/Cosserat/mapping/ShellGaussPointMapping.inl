/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Cosserat/mapping/ShellGaussPointMapping.h>
#include <Cosserat/utils/HighOrderAxialTaylor.h>
#include <Cosserat/utils/ShellKinematics.h>

#include <sofa/core/visual/VisualParams.h>
#include <sofa/helper/logging/Message.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>
#include <vector>

namespace Cosserat::mapping {

template<class TIn, class TOut>
ShellGaussPointMapping<TIn, TOut>::ShellGaussPointMapping() :
	Inherit(),
	d_nRods(initData(&d_nRods, static_cast<unsigned int>(6), "nRods",
					 "Number of Cosserat rods around the cylindrical shell.")),
	d_nSections(initData(&d_nSections, static_cast<unsigned int>(3), "nSections",
						 "Number of PCS sections per rod.")),
	d_axialStrainOrder(initData(&d_axialStrainOrder, static_cast<unsigned int>(0), "axialStrainOrder",
								"Native high-order axial strain order. 0 is constant PCS; 1/2 use modal a1/a2 DOFs for visualization.")),
	d_length(initData(&d_length, static_cast<SReal>(1.0), "length", "Cylinder length.")),
	d_radius(initData(&d_radius, static_cast<SReal>(0.05), "radius", "Cylinder radius used when geometryMode='cylinder'.")),
	d_geometryMode(initData(&d_geometryMode, std::string("cylinder"), "geometryMode",
							"Base geometry: 'cylinder', 'plate', or 'custom'. Custom uses basePositions.")),
	d_width(initData(&d_width, static_cast<SReal>(0.10), "width", "Plate width used when geometryMode='plate'.")),
	d_basePositions(initData(&d_basePositions, "basePositions",
							 "Optional flat list [x0,y0,z0,x1,y1,z1,...] overriding generated rod base positions.")),
	d_samplesPerStrip(initData(&d_samplesPerStrip, static_cast<unsigned int>(1), "samplesPerStrip",
							   "Number of intervals used to sample each strip between two rods.")),
	d_samplesPerSection(initData(&d_samplesPerSection, static_cast<unsigned int>(1), "samplesPerSection",
								 "Number of visual intervals used inside each axial Cosserat section.")),
	d_closed(initData(&d_closed, true, "closed",
					  "When true, the last strip connects the last rod to the first rod.")),
	d_drawPoints(initData(&d_drawPoints, false, "drawPoints", "Draw sampled shell points for debugging.")),
	d_drawPointSize(initData(&d_drawPointSize, static_cast<SReal>(1.0), "drawPointSize",
							 "Point size used by the debug draw path.")),
	d_color(initData(&d_color, sofa::type::RGBAColor(0.2, 0.65, 0.9, 0.7), "color",
					 "Debug draw color for shell points."))
{
}

template<class TIn, class TOut>
void ShellGaussPointMapping<TIn, TOut>::init()
{
	Inherit::init();
	if (this->getFromModel() == nullptr) {
		msg_warning("ShellGaussPointMapping") << "One concatenated shell q state is required.";
	}
	if (d_nRods.getValue() == 0) {
		msg_warning("ShellGaussPointMapping") << "nRods must be >= 1; using 1.";
		d_nRods.setValue(1);
	}
	if (d_nSections.getValue() == 0) {
		msg_warning("ShellGaussPointMapping") << "nSections must be >= 1; using 1.";
		d_nSections.setValue(1);
	}
	if (d_samplesPerStrip.getValue() == 0) {
		msg_warning("ShellGaussPointMapping") << "samplesPerStrip must be >= 1; using 1.";
		d_samplesPerStrip.setValue(1);
	}
	if (d_samplesPerSection.getValue() == 0) {
		msg_warning("ShellGaussPointMapping") << "samplesPerSection must be >= 1; using 1.";
		d_samplesPerSection.setValue(1);
	}
}

template<class TIn, class TOut>
void ShellGaussPointMapping<TIn, TOut>::reinit()
{
	if (d_nRods.getValue() == 0) {
		d_nRods.setValue(1);
	}
	if (d_nSections.getValue() == 0) {
		d_nSections.setValue(1);
	}
	if (d_samplesPerStrip.getValue() == 0) {
		d_samplesPerStrip.setValue(1);
	}
	if (d_samplesPerSection.getValue() == 0) {
		d_samplesPerSection.setValue(1);
	}
}

template<class TIn, class TOut>
unsigned int ShellGaussPointMapping<TIn, TOut>::samplesPerStrip() const
{
	return std::max(1u, d_samplesPerStrip.getValue());
}

template<class TIn, class TOut>
unsigned int ShellGaussPointMapping<TIn, TOut>::samplesPerSection() const
{
	return std::max(1u, d_samplesPerSection.getValue());
}

template<class TIn, class TOut>
unsigned int ShellGaussPointMapping<TIn, TOut>::stripCount() const
{
	const unsigned int nRods = std::max(1u, d_nRods.getValue());
	if (nRods < 2) {
		return 0;
	}
	const bool closed = d_closed.getValue() && !Cosserat::shell::isPlateGeometry(d_geometryMode.getValue());
	return closed ? nRods : nRods - 1;
}

template<class TIn, class TOut>
std::size_t ShellGaussPointMapping<TIn, TOut>::axialSampleCount() const
{
	return static_cast<std::size_t>(std::max(1u, d_nSections.getValue())) * samplesPerSection() + 1;
}

template<class TIn, class TOut>
std::size_t ShellGaussPointMapping<TIn, TOut>::outputPointCount() const
{
	return static_cast<std::size_t>(stripCount()) * axialSampleCount() * (static_cast<std::size_t>(samplesPerStrip()) + 1);
}

template<class TIn, class TOut>
typename ShellGaussPointMapping<TIn, TOut>::SampleInfo
ShellGaussPointMapping<TIn, TOut>::decodeSample(const std::size_t pointIndex) const
{
	const auto crossCount = static_cast<std::size_t>(samplesPerStrip()) + 1;
	const auto axialSamples = axialSampleCount();
	const auto stripBlock = axialSamples * crossCount;
	const auto inStrip = pointIndex % stripBlock;

	SampleInfo info;
	info.strip = static_cast<unsigned int>(pointIndex / stripBlock);
	info.axialSample = static_cast<unsigned int>(inStrip / crossCount);
	info.transverse = static_cast<unsigned int>(inStrip % crossCount);
	info.x = axialSamples <= 1
		   ? 0.0
		   : static_cast<double>(d_length.getValue()) * static_cast<double>(info.axialSample)
			 / static_cast<double>(axialSamples - 1);
	info.lambda = static_cast<double>(info.transverse) / static_cast<double>(samplesPerStrip());
	return info;
}

template<class TIn, class TOut>
void ShellGaussPointMapping<TIn, TOut>::apply(
	const sofa::core::MechanicalParams * /*mparams*/,
	OutDataVecCoord &dataOutPos,
	const InDataVecCoord &dataInPos)
{
	auto &out = *dataOutPos.beginEdit();
	const unsigned int nRods = std::max(1u, d_nRods.getValue());
	const unsigned int nSections = std::max(1u, d_nSections.getValue());
	const unsigned int axialOrder = std::min(2u, d_axialStrainOrder.getValue());
	const unsigned int coeffCount = axialOrder + 1u;
	const std::size_t expectedQ = static_cast<std::size_t>(nRods) * nSections * coeffCount;
	if (dataInPos.getValue().size() < expectedQ || stripCount() == 0) {
		out.clear();
		dataOutPos.endEdit();
		return;
	}

	const auto &flatQ = dataInPos.getValue();
	std::vector<std::vector<std::array<Cosserat::shell::Vec6d, 3>>> q(
		nRods, std::vector<std::array<Cosserat::shell::Vec6d, 3>>(nSections));
	for (unsigned int rod = 0; rod < nRods; ++rod) {
		for (unsigned int sec = 0; sec < nSections; ++sec) {
			for (auto &value : q[rod][sec])
				value.setZero();
			for (unsigned int coeff = 0; coeff < coeffCount; ++coeff) {
				const std::size_t index = (static_cast<std::size_t>(rod) * nSections + sec) * coeffCount + coeff;
				q[rod][sec][coeff] = Cosserat::shell::coordToVec6(flatQ[index]);
			}
		}
	}

	const double length = static_cast<double>(d_length.getValue());
	const double radius = static_cast<double>(d_radius.getValue());
	const double sectionLength = length / static_cast<double>(nSections);
	const auto basePositions = Cosserat::shell::makeRodBasePositions(
		nRods, radius, static_cast<double>(d_width.getValue()), d_basePositions.getValue(), d_geometryMode.getValue());
	std::vector<std::vector<Cosserat::shell::Transform>> starts(
		nRods, std::vector<Cosserat::shell::Transform>(nSections));
	for (unsigned int rod = 0; rod < nRods; ++rod) {
		Cosserat::shell::Transform g;
		g.R = Cosserat::shell::Mat3d::Identity();
		g.r = basePositions[rod];
		for (unsigned int sec = 0; sec < nSections; ++sec) {
			starts[rod][sec] = g;
			if (axialOrder == 0) {
				g = Cosserat::shell::multiply(g, Cosserat::shell::se3Exp(q[rod][sec][0], sectionLength));
			} else {
				const auto step = Cosserat::utils::highOrderTaylorStep(q[rod][sec], axialOrder, sectionLength, sectionLength);
				g = Cosserat::shell::multiply(g, Cosserat::shell::se3Exp(step.integratedXi, 1.0));
			}
		}
	}

	const auto findSection = [nSections, sectionLength, length](const double x) {
		if (x >= length) {
			return std::make_pair(nSections - 1, sectionLength);
		}
		const unsigned int sec = std::min<unsigned int>(nSections - 1, static_cast<unsigned int>(std::max(0.0, x) / sectionLength));
		return std::make_pair(sec, x - static_cast<double>(sec) * sectionLength);
	};

	const auto rodPoseAtX = [&q, &starts, &findSection, axialOrder, sectionLength](const unsigned int rod, const double x) {
		const auto [sec, s] = findSection(x);
		if (axialOrder == 0)
			return Cosserat::shell::multiply(starts[rod][sec], Cosserat::shell::se3Exp(q[rod][sec][0], s));
		const auto step = Cosserat::utils::highOrderTaylorStep(q[rod][sec], axialOrder, s, sectionLength);
		return Cosserat::shell::multiply(starts[rod][sec], Cosserat::shell::se3Exp(step.integratedXi, 1.0));
	};

	out.resize(outputPointCount());
	for (std::size_t i = 0; i < out.size(); ++i) {
		const auto sample = decodeSample(i);
		const unsigned int left = sample.strip;
		const unsigned int right = (sample.strip + 1 < nRods) ? sample.strip + 1 : 0;
		const auto g0 = rodPoseAtX(left, sample.x);
		const auto g1 = rodPoseAtX(right, sample.x);
		const Cosserat::shell::Vec3d p = (1.0 - sample.lambda) * g0.r + sample.lambda * g1.r;
		out[i] = Cosserat::shell::vec3ToCoord<OutCoord>(p);
	}

	dataOutPos.endEdit();
}

template<class TIn, class TOut>
void ShellGaussPointMapping<TIn, TOut>::applyJ(
	const sofa::core::MechanicalParams * /*mparams*/,
	OutDataVecDeriv &dataOutVel,
	const InDataVecDeriv & /*dataInVel*/)
{
	auto &out = *dataOutVel.beginEdit();
	out.resize(outputPointCount());
	OutDeriv zero;
	zero.clear();
	for (auto &v : out) {
		v = zero;
	}
	dataOutVel.endEdit();
}

template<class TIn, class TOut>
void ShellGaussPointMapping<TIn, TOut>::applyJT(
	const sofa::core::MechanicalParams * /*mparams*/,
	InDataVecDeriv & /*dataOutForce*/,
	const OutDataVecDeriv & /*dataInForce*/)
{
}

template<class TIn, class TOut>
void ShellGaussPointMapping<TIn, TOut>::applyJT(
	const sofa::core::ConstraintParams * /*cparams*/,
	InDataMatrixDeriv & /*dataMatOutConst*/,
	const OutDataMatrixDeriv & /*dataMatInConst*/)
{
}

template<class TIn, class TOut>
void ShellGaussPointMapping<TIn, TOut>::draw(const sofa::core::visual::VisualParams *vparams)
{
	if (!d_drawPoints.getValue() || this->getToModel() == nullptr) {
		return;
	}

	const auto state = this->getToModel();
	const auto pointsData = state->read(sofa::core::vec_id::read_access::position);
	const auto &points = pointsData->getValue();
	if (!points.empty()) {
		vparams->drawTool()->drawPoints(points, d_drawPointSize.getValue(), d_color.getValue());
	}
}

} // namespace Cosserat::mapping
