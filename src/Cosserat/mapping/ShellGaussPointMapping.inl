/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Cosserat/mapping/ShellGaussPointMapping.h>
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
	d_length(initData(&d_length, static_cast<SReal>(1.0), "length", "Cylinder length.")),
	d_rodLengths(initData(&d_rodLengths, "rodLengths",
						  "Optional per-rod lengths. If omitted or size != nRods, all rods use length.")),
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
						 "Debug draw color for shell points.")),
		l_baseFrameStates(initLink("baseFrameStates",
								   "Optional Rigid3d base states, one per rod. When set, shell points are reconstructed in the dynamic base frames."))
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
		   : static_cast<double>(info.axialSample) / static_cast<double>(axialSamples - 1);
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
	const std::size_t expectedQ = static_cast<std::size_t>(nRods) * nSections;
	if (dataInPos.getValue().size() < expectedQ || stripCount() == 0) {
		out.clear();
		dataOutPos.endEdit();
		return;
	}

	const auto &flatQ = dataInPos.getValue();
	std::vector<std::vector<Cosserat::shell::Vec6d>> q(
		nRods, std::vector<Cosserat::shell::Vec6d>(nSections));
	for (unsigned int rod = 0; rod < nRods; ++rod) {
		for (unsigned int sec = 0; sec < nSections; ++sec) {
			const std::size_t index = static_cast<std::size_t>(rod) * nSections + sec;
			q[rod][sec] = Cosserat::shell::coordToVec6(flatQ[index]);
		}
	}

	const double length = static_cast<double>(d_length.getValue());
	std::vector<double> rodLengths(nRods, length);
	const auto &rodLengthData = d_rodLengths.getValue();
	if (rodLengthData.size() == nRods) {
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			const double value = static_cast<double>(rodLengthData[rod]);
			rodLengths[rod] = value > 1.0e-12 ? value : length;
		}
	}
	const auto sectionLength = [&rodLengths, nSections](const unsigned int rod, const unsigned int sec) {
		(void)sec;
		return rodLengths[rod] / static_cast<double>(nSections);
	};
	const double radius = static_cast<double>(d_radius.getValue());
	const bool closed = d_closed.getValue() && !Cosserat::shell::isPlateGeometry(d_geometryMode.getValue());
	const auto basePositions = Cosserat::shell::makeRodBasePositions(
		nRods, radius, static_cast<double>(d_width.getValue()), d_basePositions.getValue(), d_geometryMode.getValue());
	const auto baseRotations = Cosserat::shell::makeRodBaseRotations(basePositions, d_geometryMode.getValue(), closed);
	bool useSharedDynamicBase = false;
	bool useCommonDynamicBase = false;
	if (l_baseFrameStates.size() == 1 && nRods > 1) {
		const auto *baseState = l_baseFrameStates[0];
		const std::size_t baseCount = baseState != nullptr
			? baseState->read(sofa::core::vec_id::read_access::position)->getValue().size()
			: 0;
		useSharedDynamicBase = baseCount >= nRods;
		useCommonDynamicBase = baseCount == 1;
	}
	const bool useDynamicBases = l_baseFrameStates.size() >= nRods || useSharedDynamicBase;
	Cosserat::shell::Transform commonBase;
	commonBase.R = Cosserat::shell::Mat3d::Identity();
	commonBase.r = Cosserat::shell::Vec3d::Zero();
	if (useCommonDynamicBase) {
		const auto *baseState = l_baseFrameStates[0];
		if (baseState != nullptr) {
			const auto &basePos = baseState->read(sofa::core::vec_id::read_access::position)->getValue();
			if (!basePos.empty()) {
				const auto &pose = basePos[0];
				const auto &p = sofa::defaulttype::Rigid3Types::getCPos(pose);
				const auto &q = sofa::defaulttype::Rigid3Types::getCRot(pose);
				commonBase.r = Cosserat::shell::Vec3d(p[0], p[1], p[2]);
				commonBase.R = Eigen::Quaternion<double>(q[3], q[0], q[1], q[2]).normalized().toRotationMatrix();
			}
		}
	}
	std::vector<std::vector<Cosserat::shell::Transform>> starts(
		nRods, std::vector<Cosserat::shell::Transform>(nSections));
	for (unsigned int rod = 0; rod < nRods; ++rod) {
		Cosserat::shell::Transform g;
		g.R = baseRotations[rod];
		g.r = basePositions[rod];
		if (useCommonDynamicBase) {
			g.r = commonBase.r + commonBase.R * basePositions[rod];
			g.R = commonBase.R * baseRotations[rod];
		}
		if (useSharedDynamicBase) {
			const auto *baseState = l_baseFrameStates[0];
			if (baseState != nullptr) {
				const auto &basePos = baseState->read(sofa::core::vec_id::read_access::position)->getValue();
				if (basePos.size() > rod) {
					const auto &pose = basePos[rod];
					const auto &p = sofa::defaulttype::Rigid3Types::getCPos(pose);
					const auto &q = sofa::defaulttype::Rigid3Types::getCRot(pose);
					g.r = Cosserat::shell::Vec3d(p[0], p[1], p[2]);
					g.R = Eigen::Quaternion<double>(q[3], q[0], q[1], q[2]).normalized().toRotationMatrix();
				}
			}
		} else if (useDynamicBases) {
			const auto *baseState = l_baseFrameStates[rod];
			if (baseState != nullptr) {
				const auto &basePos = baseState->read(sofa::core::vec_id::read_access::position)->getValue();
				if (!basePos.empty()) {
					const auto &pose = basePos[0];
					const auto &p = sofa::defaulttype::Rigid3Types::getCPos(pose);
					const auto &q = sofa::defaulttype::Rigid3Types::getCRot(pose);
					g.r = Cosserat::shell::Vec3d(p[0], p[1], p[2]);
					g.R = Eigen::Quaternion<double>(q[3], q[0], q[1], q[2]).normalized().toRotationMatrix();
				}
			}
		}
		for (unsigned int sec = 0; sec < nSections; ++sec) {
			starts[rod][sec] = g;
			g = Cosserat::shell::multiply(g, Cosserat::shell::se3Exp(q[rod][sec], sectionLength(rod, sec)));
		}
	}

	const auto findSection = [&sectionLength, nSections](const unsigned int rod, const double unitX) {
		const double scaled = std::clamp(unitX, 0.0, 1.0) * static_cast<double>(nSections);
		const unsigned int sec = std::min<unsigned int>(nSections - 1, static_cast<unsigned int>(scaled));
		const double alpha = std::clamp(scaled - static_cast<double>(sec), 0.0, 1.0);
		return std::make_pair(sec, alpha * sectionLength(rod, sec));
	};

	const auto rodPoseAtX = [&q, &starts, &findSection](const unsigned int rod, const double unitX) {
		const auto [sec, s] = findSection(rod, unitX);
		return Cosserat::shell::multiply(starts[rod][sec], Cosserat::shell::se3Exp(q[rod][sec], s));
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
