/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#define SOFA_COSSERAT_CPP_HighOrderStrainToFrameMapping

#include <Cosserat/mapping/HighOrderStrainToFrameMapping.h>
#include <Cosserat/utils/HighOrderAxialTaylor.h>
#include <Cosserat/utils/ShellKinematics.h>

#include <sofa/core/ObjectFactory.h>
#include <sofa/core/Mapping.inl>
#include <sofa/helper/logging/Message.h>

#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <vector>

namespace Cosserat::mapping {

namespace {

using Vec3d = Eigen::Vector3d;
using Vec6d = Eigen::Matrix<double, 6, 1>;
using Mat3d = Eigen::Matrix3d;
using Mat6d = Eigen::Matrix<double, 6, 6>;
using Transform = Cosserat::shell::Transform;
using Cosserat::shell::adjointExpSE3;
using Cosserat::shell::coordToVec6;
using Cosserat::shell::makeRodBasePositions;
using Cosserat::shell::multiply;
using Cosserat::shell::se3Exp;

Mat6d adSE3(const Vec6d &xi)
{
	const Vec3d w = xi.template segment<3>(0);
	const Vec3d v = xi.template segment<3>(3);
	Mat6d A = Mat6d::Zero();
	A.template block<3, 3>(0, 0) = Cosserat::shell::hat3(w);
	A.template block<3, 3>(3, 0) = Cosserat::shell::hat3(v);
	A.template block<3, 3>(3, 3) = Cosserat::shell::hat3(w);
	return A;
}

Mat6d rightJacobianSE3(const Vec6d &xi)
{
	const Mat6d A = adSE3(xi);
	Mat6d J = Mat6d::Identity();
	Mat6d term = Mat6d::Identity();
	double sign = -1.0;
	double fact = 1.0;
	for (int n = 1; n <= 12; ++n) {
		term = term * A;
		fact *= static_cast<double>(n + 1);
		J += sign * term / fact;
		sign *= -1.0;
	}
	return J;
}

template<class Coord>
Coord transformToRigidCoord(const Transform &g)
{
	Eigen::Quaterniond quat(g.R);
	quat.normalize();
	Coord out;
	out.getCenter()[0] = static_cast<typename Coord::Real>(g.r.x());
	out.getCenter()[1] = static_cast<typename Coord::Real>(g.r.y());
	out.getCenter()[2] = static_cast<typename Coord::Real>(g.r.z());
	out.getOrientation()[0] = static_cast<typename Coord::Real>(quat.x());
	out.getOrientation()[1] = static_cast<typename Coord::Real>(quat.y());
	out.getOrientation()[2] = static_cast<typename Coord::Real>(quat.z());
	out.getOrientation()[3] = static_cast<typename Coord::Real>(quat.w());
	return out;
}

template<class Deriv>
Vec6d rigidForceToBodyWrench(const Deriv &f, const Transform &frame)
{
	const Vec3d forceWorld(static_cast<double>(f[0]), static_cast<double>(f[1]), static_cast<double>(f[2]));
	const Vec3d torqueWorld(static_cast<double>(f[3]), static_cast<double>(f[4]), static_cast<double>(f[5]));
	Vec6d out;
	// SOFA Rigid3d Deriv is [linear force, angular torque]. Shell code uses [moment, force].
	out << frame.R.transpose() * torqueWorld, frame.R.transpose() * forceWorld;
	return out;
}

template<class Deriv>
void addVec6ToDeriv(Deriv &dst, const Vec6d &src)
{
	for (int i = 0; i < 6; ++i)
		dst[i] += static_cast<SReal>(src[i]);
}

} // namespace

template<class TIn, class TOut>
class HighOrderStrainToFrameMapping<TIn, TOut>::Impl {
public:
	using InCoord = typename HighOrderStrainToFrameMapping<TIn, TOut>::InCoord;
	using InDeriv = typename HighOrderStrainToFrameMapping<TIn, TOut>::InDeriv;
	using OutCoord = typename HighOrderStrainToFrameMapping<TIn, TOut>::OutCoord;
	using OutDeriv = typename HighOrderStrainToFrameMapping<TIn, TOut>::OutDeriv;
	using ModalSectionStrains = std::vector<std::vector<std::array<Vec6d, 3>>>;

	unsigned int nRods = 1;
	unsigned int nSections = 1;
	unsigned int axialOrder = 0;
	double length = 1.0;
	double radius = 0.05;
	double width = 0.10;
	std::string geometryMode = "cylinder";
	std::vector<double> basePositions;
	std::vector<double> xNodes;
	std::vector<Transform> rodBases;

	unsigned int coeffCount() const { return std::min(2u, axialOrder) + 1u; }
	std::size_t entryCount() const { return static_cast<std::size_t>(nRods) * nSections * coeffCount(); }
	std::size_t entryIndex(const unsigned int rod, const unsigned int section, const unsigned int coeff) const
	{
		return (static_cast<std::size_t>(rod) * nSections + section) * coeffCount() + coeff;
	}
	std::size_t frameIndex(const unsigned int rod, const unsigned int node) const
	{
		return static_cast<std::size_t>(rod) * (nSections + 1u) + node;
	}

	void configure(const HighOrderStrainToFrameMapping<TIn, TOut> &owner)
	{
		nRods = std::max(1u, owner.d_nRods.getValue());
		nSections = std::max(1u, owner.d_nSections.getValue());
		axialOrder = std::min(2u, owner.d_axialStrainOrder.getValue());
		length = static_cast<double>(owner.d_length.getValue());
		radius = static_cast<double>(owner.d_radius.getValue());
		width = static_cast<double>(owner.d_width.getValue());
		geometryMode = owner.d_geometryMode.getValue();
		const auto &baseData = owner.d_basePositions.getValue();
		basePositions.assign(baseData.begin(), baseData.end());

		xNodes.resize(nSections + 1u);
		for (unsigned int i = 0; i <= nSections; ++i)
			xNodes[i] = length * static_cast<double>(i) / static_cast<double>(nSections);

		const auto generatedBases = makeRodBasePositions(nRods, radius, width, basePositions, geometryMode);
		rodBases.resize(nRods);
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			rodBases[rod].R = Mat3d::Identity();
			rodBases[rod].r = generatedBases[rod];
		}
	}

	ModalSectionStrains toModalSections(const typename TIn::VecCoord &x) const
	{
		ModalSectionStrains q(nRods, std::vector<std::array<Vec6d, 3>>(nSections));
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				for (auto &value : q[rod][sec])
					value.setZero();
				for (unsigned int coeff = 0; coeff < coeffCount(); ++coeff)
					q[rod][sec][coeff] = coordToVec6(x[entryIndex(rod, sec, coeff)]);
			}
		}
		return q;
	}

	std::vector<std::vector<Transform>> framePoses(const ModalSectionStrains &q) const
	{
		std::vector<std::vector<Transform>> frames(nRods, std::vector<Transform>(nSections + 1u));
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			Transform g = rodBases[rod];
			frames[rod][0] = g;
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				const double Lk = xNodes[sec + 1] - xNodes[sec];
				const auto step = Cosserat::utils::highOrderTaylorStep(q[rod][sec], axialOrder, Lk, Lk);
				g = multiply(g, se3Exp(step.integratedXi, 1.0));
				frames[rod][sec + 1u] = g;
			}
		}
		return frames;
	}

	void addFrameForce(typename TIn::VecDeriv &dst,
					   const ModalSectionStrains &q,
					   const std::vector<std::vector<Transform>> &frames,
					   const unsigned int rod,
					   const unsigned int node,
					   const OutDeriv &frameForce) const
	{
		if (rod >= nRods || node > nSections)
			return;
		Vec6d wrench = rigidForceToBodyWrench(frameForce, frames[rod][node]);
		if (wrench.squaredNorm() == 0.0)
			return;

		for (unsigned int sec = node; sec-- > 0;) {
			const double Lk = xNodes[sec + 1] - xNodes[sec];
			const auto step = Cosserat::utils::highOrderTaylorStep(q[rod][sec], axialOrder, Lk, Lk);
			const Mat6d P = adjointExpSE3(step.integratedXi, -1.0);
			const Mat6d Jr = rightJacobianSE3(step.integratedXi);
			for (unsigned int coeff = 0; coeff < coeffCount(); ++coeff) {
				const double Ik = Cosserat::utils::basisIntegral(coeff, Lk, Lk);
				const Vec6d fq = (Ik * Jr).transpose() * wrench;
				addVec6ToDeriv(dst[entryIndex(rod, sec, coeff)], fq);
			}
			wrench = P * wrench;
		}
	}

	template<class RowIterator>
	void addFrameConstraint(RowIterator &row,
							const ModalSectionStrains &q,
							const std::vector<std::vector<Transform>> &frames,
							const unsigned int rod,
							const unsigned int node,
							const OutDeriv &frameDirection) const
	{
		if (rod >= nRods || node > nSections)
			return;
		Vec6d wrench = rigidForceToBodyWrench(frameDirection, frames[rod][node]);
		if (wrench.squaredNorm() == 0.0)
			return;

		for (unsigned int sec = node; sec-- > 0;) {
			const double Lk = xNodes[sec + 1] - xNodes[sec];
			const auto step = Cosserat::utils::highOrderTaylorStep(q[rod][sec], axialOrder, Lk, Lk);
			const Mat6d P = adjointExpSE3(step.integratedXi, -1.0);
			const Mat6d Jr = rightJacobianSE3(step.integratedXi);
			for (unsigned int coeff = 0; coeff < coeffCount(); ++coeff) {
				const double Ik = Cosserat::utils::basisIntegral(coeff, Lk, Lk);
				const Vec6d fq = (Ik * Jr).transpose() * wrench;
				InDeriv deriv;
				deriv.clear();
				for (int i = 0; i < 6; ++i)
					deriv[i] = static_cast<SReal>(fq[i]);
				row.addCol(entryIndex(rod, sec, coeff), deriv);
			}
			wrench = P * wrench;
		}
	}
};

template<class TIn, class TOut>
HighOrderStrainToFrameMapping<TIn, TOut>::HighOrderStrainToFrameMapping()
	: Inherit()
	, d_nRods(initData(&d_nRods, 1u, "nRods", "Number of rods."))
	, d_nSections(initData(&d_nSections, 1u, "nSections", "Number of axial sections."))
	, d_axialStrainOrder(initData(&d_axialStrainOrder, 0u, "axialStrainOrder",
								   "Axial strain interpolation order: 0 constant, 1 linear, 2 quadratic."))
	, d_length(initData(&d_length, static_cast<SReal>(1.0), "length", "Rod length."))
	, d_radius(initData(&d_radius, static_cast<SReal>(0.05), "radius", "Cylinder radius."))
	, d_geometryMode(initData(&d_geometryMode, std::string("cylinder"), "geometryMode",
							   "Base geometry: cylinder, plate, or custom."))
	, d_width(initData(&d_width, static_cast<SReal>(0.10), "width", "Plate width."))
	, d_basePositions(initData(&d_basePositions, "basePositions",
								"Optional flat list [x0,y0,z0,...] overriding generated rod base positions."))
	, m_impl(std::make_unique<Impl>())
{
}

template<class TIn, class TOut>
HighOrderStrainToFrameMapping<TIn, TOut>::~HighOrderStrainToFrameMapping() = default;

template<class TIn, class TOut>
void HighOrderStrainToFrameMapping<TIn, TOut>::init()
{
	Inherit::init();
	m_impl->configure(*this);
}

template<class TIn, class TOut>
void HighOrderStrainToFrameMapping<TIn, TOut>::reinit()
{
	m_impl->configure(*this);
}

template<class TIn, class TOut>
void HighOrderStrainToFrameMapping<TIn, TOut>::apply(
	const sofa::core::MechanicalParams * /*mparams*/,
	OutDataVecCoord &dataOutPos,
	const InDataVecCoord &dataInPos)
{
	const auto &x = dataInPos.getValue();
	auto &out = *dataOutPos.beginEdit();
	out.resize(static_cast<std::size_t>(m_impl->nRods) * (m_impl->nSections + 1u));
	if (x.size() != m_impl->entryCount()) {
		dataOutPos.endEdit();
		return;
	}
	const auto q = m_impl->toModalSections(x);
	const auto frames = m_impl->framePoses(q);
	for (unsigned int rod = 0; rod < m_impl->nRods; ++rod)
		for (unsigned int node = 0; node <= m_impl->nSections; ++node)
			out[m_impl->frameIndex(rod, node)] = transformToRigidCoord<OutCoord>(frames[rod][node]);
	dataOutPos.endEdit();
}

template<class TIn, class TOut>
void HighOrderStrainToFrameMapping<TIn, TOut>::applyJ(
	const sofa::core::MechanicalParams * /*mparams*/,
	OutDataVecDeriv &dataOutVel,
	const InDataVecDeriv & /*dataInVel*/)
{
	auto &out = *dataOutVel.beginEdit();
	out.resize(static_cast<std::size_t>(m_impl->nRods) * (m_impl->nSections + 1u));
	for (auto &v : out)
		v.clear();
	dataOutVel.endEdit();
}

template<class TIn, class TOut>
void HighOrderStrainToFrameMapping<TIn, TOut>::applyJT(
	const sofa::core::MechanicalParams * /*mparams*/,
	InDataVecDeriv &dataOutForce,
	const OutDataVecDeriv &dataInForce)
{
	const auto *from = this->getFromModel();
	if (!from)
		return;
	const auto xData = from->read(sofa::core::vec_id::read_access::position);
	const auto &x = xData->getValue();
	if (x.size() != m_impl->entryCount())
		return;
	const auto q = m_impl->toModalSections(x);
	const auto frames = m_impl->framePoses(q);
	const auto &frameForces = dataInForce.getValue();
	auto &out = *dataOutForce.beginEdit();
	out.resize(x.size());
	for (std::size_t i = 0; i < frameForces.size(); ++i) {
		const unsigned int rod = static_cast<unsigned int>(i / (m_impl->nSections + 1u));
		const unsigned int node = static_cast<unsigned int>(i % (m_impl->nSections + 1u));
		m_impl->addFrameForce(out, q, frames, rod, node, frameForces[i]);
	}
	dataOutForce.endEdit();
}

template<class TIn, class TOut>
void HighOrderStrainToFrameMapping<TIn, TOut>::applyJT(
	const sofa::core::ConstraintParams * /*cparams*/,
	InDataMatrixDeriv &dataMatOutConst,
	const OutDataMatrixDeriv &dataMatInConst)
{
	const auto *from = this->getFromModel();
	if (!from)
		return;
	const auto xData = from->read(sofa::core::vec_id::read_access::position);
	const auto &x = xData->getValue();
	if (x.size() != m_impl->entryCount())
		return;

	const auto q = m_impl->toModalSections(x);
	const auto frames = m_impl->framePoses(q);
	const auto &in = dataMatInConst.getValue();
	auto &out = *dataMatOutConst.beginEdit();

	for (auto rowIt = in.begin(); rowIt != in.end(); ++rowIt) {
		auto outRow = out.writeLine(rowIt.index());
		for (auto colIt = rowIt.begin(); colIt != rowIt.end(); ++colIt) {
			const std::size_t frame = static_cast<std::size_t>(colIt.index());
			const unsigned int rod = static_cast<unsigned int>(frame / (m_impl->nSections + 1u));
			const unsigned int node = static_cast<unsigned int>(frame % (m_impl->nSections + 1u));
			m_impl->addFrameConstraint(outRow, q, frames, rod, node, colIt.val());
		}
	}
	dataMatOutConst.endEdit();
}

template class SOFA_COSSERAT_API HighOrderStrainToFrameMapping<sofa::defaulttype::Vec6Types,
																 sofa::defaulttype::Rigid3Types>;

} // namespace Cosserat::mapping

namespace Cosserat {

void registerHighOrderStrainToFrameMapping(sofa::core::ObjectFactory *factory)
{
	factory->registerObjects(
		sofa::core::ObjectRegistrationData(
			"Maps native high-order Cosserat shell strain coefficients to Rigid3d frames and maps frame forces back.")
			.add< Cosserat::mapping::HighOrderStrainToFrameMapping<
				sofa::defaulttype::Vec6Types,
				sofa::defaulttype::Rigid3Types> >(true));
}

} // namespace Cosserat
