/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Cosserat/mapping/HighOrderAxialStrainMapping.h>

#include <sofa/core/ConstraintParams.h>
#include <sofa/core/MechanicalParams.h>
#include <sofa/core/Mapping.inl>

#include <algorithm>

namespace Cosserat::mapping {

template<class T>
HighOrderAxialStrainMapping<T>::HighOrderAxialStrainMapping()
	: d_nRods(initData(&d_nRods, 6u, "nRods", "Number of Cosserat rods."))
	, d_nSections(initData(&d_nSections, 8u, "nSections", "Number of high-order control sections per rod."))
	, d_order(initData(&d_order, 1u, "order", "Axial polynomial order: 0 constant, 1 linear, 2 quadratic."))
	, d_virtualSubsections(initData(&d_virtualSubsections, 3u, "virtualSubsections", "Virtual constant PCS subsections per control section."))
{
}

template<class T>
void HighOrderAxialStrainMapping<T>::init()
{
	Inherit::init();
	if (!this->getFromModel())
		msg_error("HighOrderAxialStrainMapping") << "One input high-order strain state is required.";
	if (!this->getToModel())
		msg_error("HighOrderAxialStrainMapping") << "One output virtual strain state is required.";
}

template<class T>
void HighOrderAxialStrainMapping<T>::reinit()
{
	Inherit::reinit();
}

template<class T>
unsigned int HighOrderAxialStrainMapping<T>::order() const
{
	return std::min(2u, d_order.getValue());
}

template<class T>
unsigned int HighOrderAxialStrainMapping<T>::coefficientCount() const
{
	return order() + 1u;
}

template<class T>
unsigned int HighOrderAxialStrainMapping<T>::virtualSubsections() const
{
	return std::max(1u, d_virtualSubsections.getValue());
}

template<class T>
std::size_t HighOrderAxialStrainMapping<T>::inputSize() const
{
	return static_cast<std::size_t>(d_nRods.getValue()) * d_nSections.getValue() * coefficientCount();
}

template<class T>
std::size_t HighOrderAxialStrainMapping<T>::outputSize() const
{
	return static_cast<std::size_t>(d_nRods.getValue()) * d_nSections.getValue() * virtualSubsections();
}

template<class T>
std::size_t HighOrderAxialStrainMapping<T>::inputIndex(
	const unsigned int rod,
	const unsigned int section,
	const unsigned int coefficient) const
{
	return (static_cast<std::size_t>(rod) * d_nSections.getValue() + section) * coefficientCount() + coefficient;
}

template<class T>
std::size_t HighOrderAxialStrainMapping<T>::outputIndex(
	const unsigned int rod,
	const unsigned int section,
	const unsigned int virtualSubsection) const
{
	const unsigned int virtualPerRod = d_nSections.getValue() * virtualSubsections();
	return static_cast<std::size_t>(rod) * virtualPerRod + section * virtualSubsections() + virtualSubsection;
}

template<class T>
std::array<double, 3> HighOrderAxialStrainMapping<T>::basisAt(const unsigned int virtualSubsection) const
{
	const double local = (static_cast<double>(virtualSubsection) + 0.5) / static_cast<double>(virtualSubsections());
	const double t = 2.0 * local - 1.0;
	return {1.0, t, 0.5 * (3.0 * t * t - 1.0)};
}

template<class T>
template<class TVec>
void HighOrderAxialStrainMapping<T>::addScaled(TVec &dst, const TVec &src, const double scale)
{
	for (int c = 0; c < 6; ++c)
		dst[c] += static_cast<Real>(scale * static_cast<double>(src[c]));
}

template<class T>
typename HighOrderAxialStrainMapping<T>::Deriv
HighOrderAxialStrainMapping<T>::scaled(const Deriv &src, const double scale)
{
	Deriv out{};
	for (int c = 0; c < 6; ++c)
		out[c] = static_cast<Real>(scale * static_cast<double>(src[c]));
	return out;
}

template<class T>
void HighOrderAxialStrainMapping<T>::apply(
	const sofa::core::MechanicalParams * /*mparams*/,
	DataVecCoord &dataOutPos,
	const DataVecCoord &dataInPos)
{
	const VecCoord &in = dataInPos.getValue();
	VecCoord &out = *dataOutPos.beginEdit();
	out.resize(outputSize());
	for (std::size_t i = 0; i < out.size(); ++i)
		out[i] = Coord{};

	const unsigned int nRods = d_nRods.getValue();
	const unsigned int nSections = d_nSections.getValue();
	const unsigned int coeffCount = coefficientCount();
	const unsigned int virtualCount = virtualSubsections();
	for (unsigned int rod = 0; rod < nRods; ++rod) {
		for (unsigned int section = 0; section < nSections; ++section) {
			for (unsigned int virtualSection = 0; virtualSection < virtualCount; ++virtualSection) {
				const auto basis = basisAt(virtualSection);
				Coord value{};
				for (unsigned int coefficient = 0; coefficient < coeffCount; ++coefficient) {
					const std::size_t inId = inputIndex(rod, section, coefficient);
					if (inId < in.size())
						addScaled(value, in[inId], basis[coefficient]);
				}
				out[outputIndex(rod, section, virtualSection)] = value;
			}
		}
	}
	dataOutPos.endEdit();
}

template<class T>
void HighOrderAxialStrainMapping<T>::applyJ(
	const sofa::core::MechanicalParams * /*mparams*/,
	DataVecDeriv &dataOutVel,
	const DataVecDeriv &dataInVel)
{
	const VecDeriv &in = dataInVel.getValue();
	VecDeriv &out = *dataOutVel.beginEdit();
	out.resize(outputSize());
	for (std::size_t i = 0; i < out.size(); ++i)
		out[i] = Deriv{};

	const unsigned int nRods = d_nRods.getValue();
	const unsigned int nSections = d_nSections.getValue();
	const unsigned int coeffCount = coefficientCount();
	const unsigned int virtualCount = virtualSubsections();
	for (unsigned int rod = 0; rod < nRods; ++rod) {
		for (unsigned int section = 0; section < nSections; ++section) {
			for (unsigned int virtualSection = 0; virtualSection < virtualCount; ++virtualSection) {
				const auto basis = basisAt(virtualSection);
				Deriv value{};
				for (unsigned int coefficient = 0; coefficient < coeffCount; ++coefficient) {
					const std::size_t inId = inputIndex(rod, section, coefficient);
					if (inId < in.size())
						addScaled(value, in[inId], basis[coefficient]);
				}
				out[outputIndex(rod, section, virtualSection)] = value;
			}
		}
	}
	dataOutVel.endEdit();
}

template<class T>
void HighOrderAxialStrainMapping<T>::applyJT(
	const sofa::core::MechanicalParams * /*mparams*/,
	DataVecDeriv &dataOutForce,
	const DataVecDeriv &dataInForce)
{
	const VecDeriv &child = dataInForce.getValue();
	VecDeriv &parent = *dataOutForce.beginEdit();
	parent.resize(std::max(parent.size(), inputSize()));

	const unsigned int nRods = d_nRods.getValue();
	const unsigned int nSections = d_nSections.getValue();
	const unsigned int coeffCount = coefficientCount();
	const unsigned int virtualCount = virtualSubsections();
	for (unsigned int rod = 0; rod < nRods; ++rod) {
		for (unsigned int section = 0; section < nSections; ++section) {
			for (unsigned int virtualSection = 0; virtualSection < virtualCount; ++virtualSection) {
				const std::size_t childId = outputIndex(rod, section, virtualSection);
				if (childId >= child.size())
					continue;
				const auto basis = basisAt(virtualSection);
				for (unsigned int coefficient = 0; coefficient < coeffCount; ++coefficient)
					addScaled(parent[inputIndex(rod, section, coefficient)], child[childId], basis[coefficient]);
			}
		}
	}
	dataOutForce.endEdit();
}

template<class T>
void HighOrderAxialStrainMapping<T>::applyJT(
	const sofa::core::ConstraintParams * /*cparams*/,
	DataMatrixDeriv &dataMatOutConst,
	const DataMatrixDeriv &dataMatInConst)
{
	MatrixDeriv &parent = *dataMatOutConst.beginEdit();
	const MatrixDeriv &child = dataMatInConst.getValue();

	const unsigned int nSections = d_nSections.getValue();
	const unsigned int virtualCount = virtualSubsections();
	const unsigned int coeffCount = coefficientCount();
	const unsigned int virtualPerRod = nSections * virtualCount;

	for (auto rowIt = child.begin(); rowIt != child.end(); ++rowIt) {
		auto parentRow = parent.writeLine(rowIt.index());
		for (auto colIt = rowIt.begin(); colIt != rowIt.end(); ++colIt) {
			const std::size_t childCol = static_cast<std::size_t>(colIt.index());
			const unsigned int rod = static_cast<unsigned int>(childCol / virtualPerRod);
			const unsigned int localVirtual = static_cast<unsigned int>(childCol % virtualPerRod);
			const unsigned int section = localVirtual / virtualCount;
			const unsigned int virtualSection = localVirtual % virtualCount;
			if (rod >= d_nRods.getValue() || section >= nSections)
				continue;
			const auto basis = basisAt(virtualSection);
			for (unsigned int coefficient = 0; coefficient < coeffCount; ++coefficient) {
				const std::size_t parentCol = inputIndex(rod, section, coefficient);
				parentRow.addCol(parentCol, scaled(colIt.val(), basis[coefficient]));
			}
		}
	}

	dataMatOutConst.endEdit();
}

} // namespace Cosserat::mapping
