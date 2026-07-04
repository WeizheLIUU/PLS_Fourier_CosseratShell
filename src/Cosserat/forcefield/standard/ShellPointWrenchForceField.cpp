/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 *                                                                             *
 * This library is free software; you can redistribute it and/or modify it     *
 * under the terms of the GNU Lesser General Public License as published by    *
 * the Free Software Foundation; either version 2.1 of the License, or         *
 * (at your option) any later version.                                         *
 ******************************************************************************/
#define SOFA_COSSERAT_CPP_ShellPointWrenchForceField

#include <Cosserat/forcefield/standard/ShellPointWrenchForceField.h>
#include <Cosserat/utils/HighOrderAxialTaylor.h>
#include <Cosserat/utils/ShellKinematics.h>

#include <sofa/core/MechanicalParams.h>
#include <sofa/core/behavior/MultiMatrixAccessor.h>
#include <sofa/core/ObjectFactory.h>
#include <sofa/linearalgebra/BaseMatrix.h>

#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

namespace sofa::component::forcefield {

namespace {

using Vec3d = Eigen::Vector3d;
using Vec6d = Eigen::Matrix<double, 6, 1>;
using Mat3d = Eigen::Matrix3d;
using Mat6d = Eigen::Matrix<double, 6, 6>;
using MatX6d = Eigen::Matrix<double, Eigen::Dynamic, 6>;
using MatXd = Eigen::MatrixXd;
using Transform = Cosserat::shell::Transform;
using Cosserat::shell::adjointExpSE3;
using Cosserat::shell::coordToVec6;
using Cosserat::shell::hat3;
using Cosserat::shell::multiply;
using Cosserat::shell::se3Exp;
using Cosserat::shell::so3Exp;

struct RodState {
	unsigned int rod = 0;
	unsigned int section = 0;
	double s = 0.0;
	Transform g;
	Vec6d xi = Vec6d::Zero();
};

struct Tensor6 {
	std::array<MatXd, 6> a;

	explicit Tensor6(const Eigen::Index n = 0)
	{
		for (auto &m : a)
			m = MatXd::Zero(n, n);
	}
};

struct ZetaFirst {
	MatX6d zeta;
	MatX6d zetaStart;
};

struct ZetaSecond {
	MatX6d zeta;
	Tensor6 Z;
	MatX6d zetaStart;
};

struct AssemblyResult {
	Eigen::VectorXd force;
	MatXd tangent;
};

enum class WrenchFrame {
	World,
	Body,
	Base
};

enum class LoadMode {
	Follower,
	Constant
};

struct LoadSpec {
	unsigned int rod = 0;
	unsigned int section = 0;
	double xi = 1.0;
	Vec3d force = Vec3d::Zero();
	Vec3d moment = Vec3d::Zero();
	WrenchFrame frame = WrenchFrame::Base;
};

struct WrenchDerivative {
	Vec6d wrench = Vec6d::Zero();
	MatX6d dWRows;
};

Mat6d adSE3(const Vec6d &xi)
{
	const Vec3d w = xi.template segment<3>(0);
	const Vec3d v = xi.template segment<3>(3);
	Mat6d A = Mat6d::Zero();
	A.template block<3, 3>(0, 0) = hat3(w);
	A.template block<3, 3>(3, 0) = hat3(v);
	A.template block<3, 3>(3, 3) = hat3(w);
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

Mat6d adjointSE3FromPose(const Mat3d &R, const Vec3d &r)
{
	Mat6d Ad = Mat6d::Zero();
	Ad.template block<3, 3>(0, 0) = R;
	Ad.template block<3, 3>(3, 0) = hat3(r) * R;
	Ad.template block<3, 3>(3, 3) = R;
	return Ad;
}

Tensor6 matmulLast6(const Tensor6 &input, const Mat6d &M)
{
	const Eigen::Index n = input.a[0].rows();
	Tensor6 out(n);
	for (int b = 0; b < 6; ++b)
		for (int a = 0; a < 6; ++a)
			out.a[b].noalias() += input.a[a] * M(a, b);
	return out;
}

void addMatrixToTensorColumn(Tensor6 &tensor, const Eigen::Index column, const MatX6d &values)
{
	for (int a = 0; a < 6; ++a)
		tensor.a[a].col(column) += values.col(a);
}

template<typename SofaVec3>
Vec3d sofaVec3ToEigen(const SofaVec3 &v)
{
	return Vec3d(static_cast<double>(v[0]), static_cast<double>(v[1]), static_cast<double>(v[2]));
}

void vec6ToDerivAdd(sofa::defaulttype::Vec6Types::Deriv &dst, const Vec6d &src, const double scale)
{
	for (int i = 0; i < 6; ++i)
		dst[i] += static_cast<SReal>(scale * src[i]);
}

template<typename Real>
void writeVectorData(sofa::Data<sofa::type::vector<Real>> &data, const Eigen::VectorXd &values, const double scale = 1.0)
{
	auto &out = *data.beginEdit();
	out.resize(static_cast<std::size_t>(values.size()));
	for (Eigen::Index i = 0; i < values.size(); ++i)
		out[static_cast<std::size_t>(i)] = static_cast<Real>(scale * values[i]);
	data.endEdit();
}

template<typename Real>
void writeMatrixData(sofa::Data<sofa::type::vector<Real>> &data, const MatXd &values, const double scale = 1.0)
{
	auto &out = *data.beginEdit();
	out.resize(static_cast<std::size_t>(values.rows() * values.cols()));
	for (Eigen::Index r = 0; r < values.rows(); ++r)
		for (Eigen::Index c = 0; c < values.cols(); ++c)
			out[static_cast<std::size_t>(r * values.cols() + c)] = static_cast<Real>(scale * values(r, c));
	data.endEdit();
}

std::string normalizedLower(std::string text)
{
	std::transform(text.begin(), text.end(), text.begin(), [](const unsigned char c) {
		return static_cast<char>(std::tolower(c));
	});
	return text;
}

} // namespace

template<typename DataTypes>
class ShellPointWrenchForceField<DataTypes>::Impl {
public:
	using VecCoord = typename ShellPointWrenchForceField<DataTypes>::VecCoord;
	using VecDeriv = typename ShellPointWrenchForceField<DataTypes>::VecDeriv;
	using ModalSectionStrains = std::vector<std::vector<std::array<Vec6d, 3>>>;

	unsigned int nRods = 0;
	unsigned int nSections = 0;
	unsigned int axialStrainOrder = 0;
	bool closed = true;
	double length = 1.0;
	double radius = 0.05;
	double width = 0.10;
	std::string geometryMode = "cylinder";
	std::vector<double> basePositions;
	LoadMode mode = LoadMode::Follower;
	bool useFollowerTangent = true;
	std::vector<double> xNodes;
	std::vector<Transform> rodBases;
	std::vector<LoadSpec> loads;
	bool useCentralForceCouple = false;
	Eigen::VectorXd deadForce;
	bool assemblyCacheValid = false;
	bool assemblyCacheHasTangent = false;
	VecCoord assemblyCacheX;
	AssemblyResult assemblyCache;

	unsigned int coeffCount() const { return std::min(2u, axialStrainOrder) + 1u; }
	std::size_t stateEntryCount() const
	{
		return static_cast<std::size_t>(nRods) * nSections * coeffCount();
	}
	std::size_t qSize() const { return stateEntryCount() * 6; }
	std::size_t entryIndex(const unsigned int rod,
						   const unsigned int section,
						   const unsigned int coefficient) const
	{
		return (static_cast<std::size_t>(rod) * nSections + section) * coeffCount() + coefficient;
	}

	void configure(const ShellPointWrenchForceField<DataTypes> &owner)
	{
		nRods = std::max(1u, owner.d_nRods.getValue());
		nSections = std::max(1u, owner.d_nSections.getValue());
		axialStrainOrder = std::min(2u, owner.d_axialStrainOrder.getValue());
		geometryMode = owner.d_geometryMode.getValue();
		closed = owner.d_closed.getValue() && !Cosserat::shell::isPlateGeometry(geometryMode);
		length = static_cast<double>(owner.d_length.getValue());
		radius = static_cast<double>(owner.d_radius.getValue());
		width = static_cast<double>(owner.d_width.getValue());
		const auto &basePosData = owner.d_basePositions.getValue();
		basePositions.assign(basePosData.begin(), basePosData.end());
		useFollowerTangent = owner.d_useFollowerTangent.getValue();

		const std::string frameText = normalizedLower(owner.d_frame.getValue());
		WrenchFrame frame = WrenchFrame::Base;
		if (frameText == "world")
			frame = WrenchFrame::World;
		else if (frameText == "body" || frameText == "local")
			frame = WrenchFrame::Body;
		else
			frame = WrenchFrame::Base;

		const std::string modeText = normalizedLower(owner.d_mode.getValue());
		mode = (modeText == "constant" || modeText == "dead" || modeText == "dead_load")
				   ? LoadMode::Constant
				   : LoadMode::Follower;
		const std::string momentApplication = normalizedLower(owner.d_momentApplication.getValue());
		useCentralForceCouple = momentApplication == "force_couple"
							  || momentApplication == "force-couple"
							  || momentApplication == "central_force_couple"
							  || momentApplication == "central-force-couple";

		xNodes.resize(static_cast<std::size_t>(nSections) + 1);
		for (unsigned int i = 0; i <= nSections; ++i)
			xNodes[i] = length * static_cast<double>(i) / static_cast<double>(nSections);

		const auto generatedBases = Cosserat::shell::makeRodBasePositions(nRods, radius, width, basePositions, geometryMode);
		rodBases.resize(nRods);
		for (unsigned int a = 0; a < nRods; ++a) {
			rodBases[a].R = Mat3d::Identity();
			rodBases[a].r = generatedBases[a];
		}

		std::vector<unsigned int> selected;
		const auto &requested = owner.d_rods.getValue();
		if (requested.empty()) {
			selected.reserve(nRods);
			for (unsigned int rod = 0; rod < nRods; ++rod)
				selected.push_back(rod);
		} else {
			for (const unsigned int rod : requested)
				if (rod < nRods)
					selected.push_back(rod);
		}

		const double divisor = owner.d_wrenchIsTotal.getValue() && !selected.empty()
								   ? static_cast<double>(selected.size())
								   : 1.0;
		const Vec3d force = sofaVec3ToEigen(owner.d_force.getValue()) / divisor;
		const Vec3d moment = sofaVec3ToEigen(owner.d_moment.getValue()) / divisor;
		const unsigned int section = std::min(owner.d_section.getValue(), nSections - 1);
		const double xi = std::clamp(static_cast<double>(owner.d_xi.getValue()), 0.0, 1.0);

		loads.clear();
		loads.reserve(selected.size());
		for (const unsigned int rod : selected) {
			LoadSpec load;
			load.rod = rod;
			load.section = section;
			load.xi = xi;
			load.force = force;
			load.moment = moment;
			load.frame = frame;
			loads.push_back(load);
		}

		deadForce = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		invalidateCache();
	}

	void buildDeadForce(const VecCoord &x)
	{
		invalidateCache();
		if (x.size() != stateEntryCount()) {
			deadForce = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
			return;
		}
		deadForce = assemble(x, false).force;
	}

	void invalidateCache()
	{
		assemblyCacheValid = false;
		assemblyCacheHasTangent = false;
		assemblyCacheX.clear();
		assemblyCache = AssemblyResult();
	}

	bool sameCoords(const VecCoord &a, const VecCoord &b) const
	{
		if (a.size() != b.size())
			return false;
		for (std::size_t i = 0; i < a.size(); ++i)
			for (int c = 0; c < 6; ++c)
				if (a[i][c] != b[i][c])
					return false;
		return true;
	}

	const AssemblyResult &assembleCached(const VecCoord &x, const bool needTangent)
	{
		const bool cacheUsable = assemblyCacheValid
							  && sameCoords(assemblyCacheX, x)
							  && (!needTangent || assemblyCacheHasTangent);
		if (!cacheUsable) {
			assemblyCache = assemble(x, needTangent);
			assemblyCacheX = x;
			assemblyCacheValid = true;
			assemblyCacheHasTangent = needTangent;
		}
		return assemblyCache;
	}

	ModalSectionStrains toModalSections(const VecCoord &x) const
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

	std::vector<std::vector<Transform>> rodStartPoses(const ModalSectionStrains &q) const
	{
		std::vector<std::vector<Transform>> starts(nRods, std::vector<Transform>(nSections));
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			Transform g = rodBases[rod];
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				starts[rod][sec] = g;
				const double Lk = xNodes[sec + 1] - xNodes[sec];
				const auto step = Cosserat::utils::highOrderTaylorStep(q[rod][sec], axialStrainOrder, Lk, Lk);
				g = multiply(g, se3Exp(step.integratedXi, 1.0));
			}
		}
		return starts;
	}

	AssemblyResult assemble(const VecCoord &x, const bool needTangent) const
	{
		AssemblyResult result;
		result.force = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		if (needTangent)
			result.tangent = MatXd::Zero(static_cast<Eigen::Index>(qSize()), static_cast<Eigen::Index>(qSize()));

		if (useCentralForceCouple) {
			if (x.size() != stateEntryCount())
				return result;
			const auto q = toModalSections(x);
			const auto starts = rodStartPoses(q);
			addCentralForceCoupleContributions(result, q, starts, needTangent);
			return result;
		}

		const auto q = toModalSections(x);
		const auto starts = rodStartPoses(q);
		for (const auto &load : loads)
			addLoadContribution(result, q, starts, load, needTangent);
		return result;
	}

private:
	struct SecondTrace {
		std::vector<MatX6d> zetaStarts;
		std::vector<Tensor6> ZStarts;
	};

	struct ExactSectionStep {
		Mat6d P = Mat6d::Identity();
		Mat6d Jloc = Mat6d::Identity();
	};

	std::pair<unsigned int, double> findSection(const double x) const
	{
		if (x >= xNodes.back())
			return {nSections - 1, xNodes.back() - xNodes[nSections - 1]};
		for (unsigned int sec = 0; sec < nSections; ++sec) {
			if (x < xNodes[sec + 1] || sec + 1 == nSections)
				return {sec, x - xNodes[sec]};
		}
		return {nSections - 1, xNodes.back() - xNodes[nSections - 1]};
	}

	double loadX(const LoadSpec &load) const
	{
		const unsigned int sec = std::min(load.section, nSections - 1);
		return xNodes[sec] + load.xi * (xNodes[sec + 1] - xNodes[sec]);
	}

	RodState rodStateAtX(const ModalSectionStrains &q,
						 const std::vector<std::vector<Transform>> &starts,
						 const unsigned int rod,
						 const double x) const
	{
		const auto [sec, s] = findSection(x);
		const double Lk = xNodes[sec + 1] - xNodes[sec];
		const auto step = Cosserat::utils::highOrderTaylorStep(q[rod][sec], axialStrainOrder, s, Lk);
		RodState st;
		st.rod = rod;
		st.section = sec;
		st.s = s;
		st.xi = step.xi;
		st.g = multiply(starts[rod][sec], se3Exp(step.integratedXi, 1.0));
		return st;
	}

	std::vector<int> activeDofs(const unsigned int rod) const
	{
		std::vector<int> active;
		active.reserve(nSections * coeffCount() * 6);
		const int start = static_cast<int>(static_cast<std::size_t>(rod) * nSections * coeffCount() * 6);
		for (unsigned int i = 0; i < nSections * coeffCount() * 6; ++i)
			active.push_back(start + static_cast<int>(i));
		return active;
	}

	std::vector<int> activePositions(const std::vector<int> &active) const
	{
		std::vector<int> pos(qSize(), -1);
		for (std::size_t i = 0; i < active.size(); ++i)
			pos[static_cast<std::size_t>(active[i])] = static_cast<int>(i);
		return pos;
	}

	std::array<int, 6> sectionLocalIndices(const unsigned int rod,
										   const unsigned int section,
										   const std::vector<int> &activePos) const
	{
		return sectionCoefficientLocalIndices(rod, section, 0, activePos);
	}

	std::array<int, 6> sectionCoefficientLocalIndices(const unsigned int rod,
													  const unsigned int section,
													  const unsigned int coefficient,
													  const std::vector<int> &activePos) const
	{
		std::array<int, 6> out{};
		const int base = static_cast<int>(entryIndex(rod, section, coefficient) * 6);
		for (int c = 0; c < 6; ++c)
			out[static_cast<std::size_t>(c)] = activePos[static_cast<std::size_t>(base + c)];
		return out;
	}

	MatX6d localDxiRows(const std::array<int, 6> &local, const Eigen::Index m) const
	{
		MatX6d out = MatX6d::Zero(m, 6);
		for (int c = 0; c < 6; ++c)
			if (local[static_cast<std::size_t>(c)] >= 0)
				out(local[static_cast<std::size_t>(c)], c) = 1.0;
		return out;
	}

	void addLocalDxiNT(MatX6d &target, const std::array<int, 6> &local, const Mat6d &N) const
	{
		for (int c = 0; c < 6; ++c) {
			const int row = local[static_cast<std::size_t>(c)];
			if (row >= 0)
				target.row(row).noalias() += N.col(c).transpose();
		}
	}

	void addLocalModalDxiNT(MatX6d &target,
							const unsigned int rod,
							const unsigned int section,
							const unsigned int coefficient,
							const std::vector<int> &activePos,
							const Mat6d &N) const
	{
		const auto local = sectionCoefficientLocalIndices(rod, section, coefficient, activePos);
		addLocalDxiNT(target, local, N);
	}

	std::vector<Mat6d> adBasis() const
	{
		std::vector<Mat6d> basis(6);
		for (int c = 0; c < 6; ++c) {
			Vec6d e = Vec6d::Zero();
			e[c] = 1.0;
			basis[static_cast<std::size_t>(c)] = adSE3(e);
		}
		return basis;
	}

	std::pair<std::vector<MatX6d>, std::vector<MatX6d>>
	zetaTraceTaylor1Local(const ModalSectionStrains &q,
						  const unsigned int rod,
						  const std::vector<int> &activePos,
						  const Eigen::Index m) const
	{
		MatX6d zetaStart = MatX6d::Zero(m, 6);
		std::vector<MatX6d> starts;
		std::vector<MatX6d> ends;
		starts.reserve(nSections);
		ends.reserve(nSections);
		for (unsigned int sec = 0; sec < nSections; ++sec) {
			starts.push_back(zetaStart);
			const double Lk = xNodes[sec + 1] - xNodes[sec];
			const auto step = Cosserat::utils::highOrderTaylorStep(q[rod][sec], axialStrainOrder, Lk, Lk);
			MatX6d zetaEnd = zetaStart * step.M.transpose();
			for (unsigned int coeff = 0; coeff < coeffCount(); ++coeff)
				addLocalModalDxiNT(zetaEnd, rod, sec, coeff, activePos, step.N[coeff]);
			ends.push_back(zetaEnd);
			zetaStart = zetaEnd;
		}
		return {starts, ends};
	}

	ZetaFirst zetaTaylor1LocalAtX(const ModalSectionStrains &q,
								  const unsigned int rod,
								  const double x,
								  const std::vector<int> &activePos,
								  const Eigen::Index m,
								  const std::vector<MatX6d> &traceStarts) const
	{
		SOFA_UNUSED(m);
		const auto [sec, s] = findSection(x);
		const double Lk = xNodes[sec + 1] - xNodes[sec];
		const auto step = Cosserat::utils::highOrderTaylorStep(q[rod][sec], axialStrainOrder, s, Lk);
		ZetaFirst out;
		out.zetaStart = traceStarts[sec];
		out.zeta = out.zetaStart * step.M.transpose();
		for (unsigned int coeff = 0; coeff < coeffCount(); ++coeff)
			addLocalModalDxiNT(out.zeta, rod, sec, coeff, activePos, step.N[coeff]);
		return out;
	}

	SecondTrace zetaTraceTaylor1SecondLocal(const ModalSectionStrains &q,
											const unsigned int rod,
											const std::vector<int> &activePos,
											const Eigen::Index m) const
	{
		const auto basis = adBasis();
		MatX6d zetaStart = MatX6d::Zero(m, 6);
		Tensor6 ZStart(m);
		SecondTrace trace;
		trace.zetaStarts.reserve(nSections);
		trace.ZStarts.reserve(nSections);

		for (unsigned int sec = 0; sec < nSections; ++sec) {
			trace.zetaStarts.push_back(zetaStart);
			trace.ZStarts.push_back(ZStart);
			const double Lk = xNodes[sec + 1] - xNodes[sec];
			const auto step = Cosserat::utils::highOrderTaylorStep(q[rod][sec], axialStrainOrder, Lk, Lk);
			MatX6d zetaEnd = zetaStart * step.M.transpose();
			for (unsigned int coeff = 0; coeff < coeffCount(); ++coeff)
				addLocalModalDxiNT(zetaEnd, rod, sec, coeff, activePos, step.N[coeff]);

			Tensor6 ZEnd = matmulLast6(ZStart, step.M.transpose());
			for (unsigned int coeff = 0; coeff < coeffCount(); ++coeff) {
				const double Ik = Cosserat::utils::basisIntegral(coeff, Lk, Lk);
				const auto coeffLocal = sectionCoefficientLocalIndices(rod, sec, coeff, activePos);
				for (int c = 0; c < 6; ++c) {
					const int loc = coeffLocal[static_cast<std::size_t>(c)];
					if (loc < 0)
						continue;
					const Mat6d dM = -Ik * basis[static_cast<std::size_t>(c)];
					MatX6d add = zetaStart * dM.transpose();
					for (unsigned int k = 0; k < coeffCount(); ++k) {
						const double Ckj = Cosserat::utils::basisPairIntegral(k, coeff, Lk, Lk);
						const Mat6d dNk = -Ckj * basis[static_cast<std::size_t>(c)];
						addLocalModalDxiNT(add, rod, sec, k, activePos, dNk);
					}
					addMatrixToTensorColumn(ZEnd, loc, add);
				}
			}
			zetaStart = zetaEnd;
			ZStart = ZEnd;
		}
		return trace;
	}

	ZetaSecond zetaTaylor1SecondLocalAtX(const ModalSectionStrains &q,
										 const unsigned int rod,
										 const double x,
										 const std::vector<int> &activePos,
										 const Eigen::Index m,
										 const SecondTrace &trace) const
	{
		const auto basis = adBasis();
		SOFA_UNUSED(m);
		const auto [sec, s] = findSection(x);
		const double Lk = xNodes[sec + 1] - xNodes[sec];
		const auto step = Cosserat::utils::highOrderTaylorStep(q[rod][sec], axialStrainOrder, s, Lk);

		ZetaSecond out;
		out.zetaStart = trace.zetaStarts[sec];
		out.zeta = out.zetaStart * step.M.transpose();
		for (unsigned int coeff = 0; coeff < coeffCount(); ++coeff)
			addLocalModalDxiNT(out.zeta, rod, sec, coeff, activePos, step.N[coeff]);
		out.Z = matmulLast6(trace.ZStarts[sec], step.M.transpose());

		for (unsigned int coeff = 0; coeff < coeffCount(); ++coeff) {
			const double Ik = Cosserat::utils::basisIntegral(coeff, s, Lk);
			const auto coeffLocal = sectionCoefficientLocalIndices(rod, sec, coeff, activePos);
			for (int c = 0; c < 6; ++c) {
				const int loc = coeffLocal[static_cast<std::size_t>(c)];
				if (loc < 0)
					continue;
				const Mat6d dAj = basis[static_cast<std::size_t>(c)];
				const Mat6d dM = -Ik * dAj;
				MatX6d addZ = out.zetaStart * dM.transpose();
				for (unsigned int k = 0; k < coeffCount(); ++k) {
					const double Ckj = Cosserat::utils::basisPairIntegral(k, coeff, s, Lk);
					const Mat6d dNk = -Ckj * dAj;
					addLocalModalDxiNT(addZ, rod, sec, k, activePos, dNk);
				}
				addMatrixToTensorColumn(out.Z, loc, addZ);
			}
		}
		return out;
	}

	std::pair<std::vector<MatX6d>, std::vector<MatX6d>>
	zetaTraceExactLocal(const ModalSectionStrains &q,
						const unsigned int rod,
						const std::vector<int> &activePos,
						const Eigen::Index m,
						const std::vector<ExactSectionStep> &exactSteps) const
	{
		SOFA_UNUSED(exactSteps);
		MatX6d zetaStart = MatX6d::Zero(m, 6);
		std::vector<MatX6d> starts;
		std::vector<MatX6d> ends;
		starts.reserve(nSections);
		ends.reserve(nSections);

		for (unsigned int sec = 0; sec < nSections; ++sec) {
			starts.push_back(zetaStart);
			const double Lk = xNodes[sec + 1] - xNodes[sec];
			const auto step = Cosserat::utils::highOrderTaylorStep(q[rod][sec], axialStrainOrder, Lk, Lk);
			const Mat6d P = adjointExpSE3(step.integratedXi, -1.0);
			const Mat6d Jr = rightJacobianSE3(step.integratedXi);
			MatX6d zetaEnd = zetaStart * P.transpose();
			for (unsigned int coeff = 0; coeff < coeffCount(); ++coeff) {
				const double Ik = Cosserat::utils::basisIntegral(coeff, Lk, Lk);
				addLocalModalDxiNT(zetaEnd, rod, sec, coeff, activePos, Ik * Jr);
			}
			ends.push_back(zetaEnd);
			zetaStart = zetaEnd;
		}
		return {starts, ends};
	}

	std::vector<ExactSectionStep> buildExactStepCache(const ModalSectionStrains &q,
													  const unsigned int rod) const
	{
		std::vector<ExactSectionStep> cache(nSections);
		for (unsigned int sec = 0; sec < nSections; ++sec) {
			const double Lk = xNodes[sec + 1] - xNodes[sec];
			const auto step = Cosserat::utils::highOrderTaylorStep(q[rod][sec], axialStrainOrder, Lk, Lk);
			cache[sec].P = adjointExpSE3(step.integratedXi, -1.0);
			cache[sec].Jloc = rightJacobianSE3(step.integratedXi);
		}
		return cache;
	}

	ZetaFirst zetaExactLocalAtX(const ModalSectionStrains &q,
								const unsigned int rod,
								const double x,
								const std::vector<int> &activePos,
								const Eigen::Index m,
								const std::vector<MatX6d> &traceStarts) const
	{
		SOFA_UNUSED(m);
		const auto [sec, s] = findSection(x);
		const double Lk = xNodes[sec + 1] - xNodes[sec];
		const auto step = Cosserat::utils::highOrderTaylorStep(q[rod][sec], axialStrainOrder, s, Lk);
		const Mat6d P = adjointExpSE3(step.integratedXi, -1.0);
		const Mat6d Jr = rightJacobianSE3(step.integratedXi);

		ZetaFirst out;
		out.zetaStart = traceStarts[sec];
		out.zeta = out.zetaStart * P.transpose();
		for (unsigned int coeff = 0; coeff < coeffCount(); ++coeff) {
			const double Ik = Cosserat::utils::basisIntegral(coeff, s, Lk);
			addLocalModalDxiNT(out.zeta, rod, sec, coeff, activePos, Ik * Jr);
		}
		return out;
	}

	Vec6d wrenchInRodBase(const ModalSectionStrains &q,
						  const std::vector<std::vector<Transform>> &starts,
						  const LoadSpec &load) const
	{
		Vec6d baseWrench;
		baseWrench << load.moment, load.force;
		if (load.frame == WrenchFrame::Base)
			return baseWrench;

		const Transform &base = rodBases[load.rod];
		const RodState state = rodStateAtX(q, starts, load.rod, loadX(load));
		Vec3d forceWorld = load.force;
		Vec3d momentWorld = load.moment;
		if (load.frame == WrenchFrame::Body) {
			forceWorld = state.g.R * load.force;
			momentWorld = state.g.R * load.moment;
		}

		const Vec3d leverWorld = state.g.r - base.r;
		const Vec3d forceBase = base.R.transpose() * forceWorld;
		const Vec3d momentBase = base.R.transpose() * (momentWorld + leverWorld.cross(forceWorld));
		Vec6d out;
		out << momentBase, forceBase;
		return out;
	}

	Vec6d endpointBodyWrenchViaRodBase(const ModalSectionStrains &q,
									   const std::vector<std::vector<Transform>> &starts,
									   const LoadSpec &load) const
	{
		const Vec6d wrenchBase = wrenchInRodBase(q, starts, load);
		const Transform &base = rodBases[load.rod];
		const RodState state = rodStateAtX(q, starts, load.rod, loadX(load));
		const Mat3d Rrel = base.R.transpose() * state.g.R;
		const Vec3d rrel = base.R.transpose() * (state.g.r - base.r);
		return adjointSE3FromPose(Rrel, rrel).transpose() * wrenchBase;
	}

	std::vector<LoadSpec> centralForceCoupleLoads(const ModalSectionStrains &q,
												  const std::vector<std::vector<Transform>> &starts) const
	{
		std::vector<LoadSpec> out;
		if (loads.empty())
			return out;

		Vec3d center = Vec3d::Zero();
		std::vector<Vec3d> points;
		points.reserve(loads.size());
		Vec3d totalForce = Vec3d::Zero();
		Vec3d totalMoment = Vec3d::Zero();
		for (const auto &load : loads) {
			const RodState state = rodStateAtX(q, starts, load.rod, loadX(load));
			points.push_back(state.g.r);
			center += state.g.r;
			totalForce += load.force;
			totalMoment += load.moment;
		}
		center /= static_cast<double>(loads.size());

		Mat3d B = Mat3d::Zero();
		for (const Vec3d &point : points) {
			const Vec3d r = point - center;
			B += r.squaredNorm() * Mat3d::Identity() - r * r.transpose();
		}

		Vec3d lambda = Vec3d::Zero();
		const Eigen::LDLT<Mat3d> ldlt(B);
		if (ldlt.info() == Eigen::Success)
			lambda = ldlt.solve(totalMoment);

		out.reserve(loads.size());
		const Vec3d forceShare = totalForce / static_cast<double>(loads.size());
		for (std::size_t i = 0; i < loads.size(); ++i) {
			LoadSpec dynamicLoad = loads[i];
			const Vec3d r = points[i] - center;
			dynamicLoad.force = lambda.cross(r) + forceShare;
			dynamicLoad.moment.setZero();
			dynamicLoad.frame = WrenchFrame::World;
			out.push_back(dynamicLoad);
		}
		return out;
	}

	WrenchDerivative endpointBodyWrenchAndDerivativeRows(
			const ModalSectionStrains &q,
			const std::vector<std::vector<Transform>> &starts,
			const LoadSpec &load,
			const MatX6d &poseZetaRows) const
	{
		WrenchDerivative out;
		const Eigen::Index m = poseZetaRows.rows();
		out.dWRows = MatX6d::Zero(m, 6);

		if (load.frame == WrenchFrame::Body) {
			out.wrench << load.moment, load.force;
			return out;
		}

		if (load.frame == WrenchFrame::Base) {
			out.wrench = endpointBodyWrenchViaRodBase(q, starts, load);
			for (Eigen::Index j = 0; j < m; ++j) {
				const Vec6d poseZeta = poseZetaRows.row(j).transpose();
				out.dWRows.row(j) = (adSE3(poseZeta).transpose() * out.wrench).transpose();
			}
			return out;
		}

		const RodState state = rodStateAtX(q, starts, load.rod, loadX(load));
		const Vec3d momentBody = state.g.R.transpose() * load.moment;
		const Vec3d forceBody = state.g.R.transpose() * load.force;
		out.wrench << momentBody, forceBody;
		for (Eigen::Index j = 0; j < m; ++j) {
			const Vec6d poseZeta = poseZetaRows.row(j).transpose();
			const Vec3d omega = poseZeta.template segment<3>(0);
			out.dWRows.row(j).template segment<3>(0) = omega.transpose() * hat3(momentBody).transpose();
			out.dWRows.row(j).template segment<3>(3) = omega.transpose() * hat3(forceBody).transpose();
		}
		return out;
	}

	void addLoadContribution(AssemblyResult &result,
							 const ModalSectionStrains &q,
							 const std::vector<std::vector<Transform>> &starts,
							 const LoadSpec &load,
							 const bool needTangent) const
	{
		const std::vector<int> active = activeDofs(load.rod);
		const Eigen::Index m = static_cast<Eigen::Index>(active.size());
		const std::vector<int> activePos = activePositions(active);
		const double xLoad = loadX(load);

		if (needTangent) {
			const SecondTrace trace = zetaTraceTaylor1SecondLocal(q, load.rod, activePos, m);
			const ZetaSecond data = zetaTaylor1SecondLocalAtX(q, load.rod, xLoad, activePos, m, trace);
			const auto exactSteps = buildExactStepCache(q, load.rod);
			const auto exactTrace = zetaTraceExactLocal(q, load.rod, activePos, m, exactSteps);
			const ZetaFirst poseData = zetaExactLocalAtX(q, load.rod, xLoad, activePos, m, exactTrace.first);
			const WrenchDerivative wd = endpointBodyWrenchAndDerivativeRows(q, starts, load, poseData.zeta);

			const Eigen::VectorXd fLocal = data.zeta * wd.wrench;
			for (Eigen::Index i = 0; i < fLocal.size(); ++i)
				result.force[active[static_cast<std::size_t>(i)]] += fLocal[i];

			MatXd Klocal = MatXd::Zero(m, m);
			for (int c = 0; c < 6; ++c)
				Klocal.noalias() += wd.wrench[c] * data.Z.a[static_cast<std::size_t>(c)];
			Klocal.noalias() += data.zeta * wd.dWRows.transpose();
			for (Eigen::Index i = 0; i < Klocal.rows(); ++i)
				for (Eigen::Index j = 0; j < Klocal.cols(); ++j)
					result.tangent(active[static_cast<std::size_t>(i)], active[static_cast<std::size_t>(j)]) += Klocal(i, j);
		} else {
			const auto trace = zetaTraceTaylor1Local(q, load.rod, activePos, m);
			const ZetaFirst data = zetaTaylor1LocalAtX(q, load.rod, xLoad, activePos, m, trace.first);
			const Vec6d wrench = endpointBodyWrenchViaRodBase(q, starts, load);
			const Eigen::VectorXd fLocal = data.zeta * wrench;
			for (Eigen::Index i = 0; i < fLocal.size(); ++i)
				result.force[active[static_cast<std::size_t>(i)]] += fLocal[i];
		}
	}

	void addCentralForceCoupleContributions(AssemblyResult &result,
											const ModalSectionStrains &q,
											const std::vector<std::vector<Transform>> &starts,
											const bool needTangent) const
	{
		const auto dynamicLoads = centralForceCoupleLoads(q, starts);
		for (const auto &load : dynamicLoads)
			addLoadContribution(result, q, starts, load, needTangent);
	}

};

template<typename DataTypes>
ShellPointWrenchForceField<DataTypes>::ShellPointWrenchForceField()
	: d_nRods(initData(&d_nRods, 6u, "nRods", "Number of Cosserat rods around the cylindrical shell."))
	, d_nSections(initData(&d_nSections, 3u, "nSections", "Number of PCS sections per rod."))
	, d_axialStrainOrder(initData(&d_axialStrainOrder, 0u, "axialStrainOrder",
								   "Axial strain interpolation order per section: 0 constant, 1 linear, 2 quadratic."))
	, d_length(initData(&d_length, Real(1.0), "length", "Cylinder length."))
	, d_radius(initData(&d_radius, Real(0.05), "radius", "Cylinder radius used when geometryMode='cylinder'."))
	, d_geometryMode(initData(&d_geometryMode, std::string("cylinder"), "geometryMode",
							  "Base geometry: 'cylinder', 'plate', or 'custom'. Custom uses basePositions."))
	, d_width(initData(&d_width, Real(0.10), "width", "Plate width used when geometryMode='plate'."))
	, d_basePositions(initData(&d_basePositions, "basePositions",
							   "Optional flat list [x0,y0,z0,x1,y1,z1,...] overriding generated rod base positions."))
	, d_closed(initData(&d_closed, true, "closed", "Reserved for parity with the shell shell model."))
	, d_rods(initData(&d_rods, sofa::type::vector<unsigned int>(), "rods",
					  "Loaded rod indices. Empty means all rods."))
	, d_section(initData(&d_section, 2u, "section", "Loaded PCS section index."))
	, d_xi(initData(&d_xi, Real(1.0), "xi", "Local coordinate in the loaded section, clamped to [0, 1]."))
	, d_force(initData(&d_force, Vec3(0.0, 0.0, 0.0), "force", "Endpoint force vector in the selected frame."))
	, d_moment(initData(&d_moment, Vec3(0.0, 0.0, 0.0), "moment", "Endpoint free couple vector in the selected frame."))
	, d_momentApplication(initData(&d_momentApplication, std::string("frame_moment"), "momentApplication",
								   "How to apply moment: frame_moment/free couple, or force_couple/current central-axis force couple."))
	, d_frame(initData(&d_frame, std::string("base"), "frame", "Wrench frame: base, body/local, or world."))
	, d_mode(initData(&d_mode, std::string("follower"), "mode", "Load mode: follower or constant/dead."))
	, d_scale(initData(&d_scale, Real(1.0), "scale", "Scalar load multiplier, equivalent to the Python load scale."))
	, d_wrenchIsTotal(initData(&d_wrenchIsTotal, true, "wrenchIsTotal",
							   "Divide force and moment across selected rods."))
	, d_useFollowerTangent(initData(&d_useFollowerTangent, true, "useFollowerTangent",
									"Assemble the analytic follower-load tangent in addDForce."))
	, d_cacheTangentOnForce(initData(&d_cacheTangentOnForce, false, "cacheTangentOnForce",
									 "In addForce, also assemble and cache the exact follower tangent for reuse by implicit solvers."))
	, d_enableDiagnostics(initData(&d_enableDiagnostics, false, "enableDiagnostics",
									"Store the last assembled endpoint force/tangent for Python validation."))
	, d_lastDofCount(initData(&d_lastDofCount, 0u, "lastDofCount",
							   "Number of scalar generalized coordinates in the last shell point-wrench diagnostic assembly."))
	, d_lastExternalForce(initData(&d_lastExternalForce, "lastExternalForce",
								   "Last positive Python-sign endpoint generalized force, including scale."))
	, d_lastExternalTangent(initData(&d_lastExternalTangent, "lastExternalTangent",
									 "Last positive Python-sign endpoint tangent flattened row-major, including scale."))
	, m_impl(std::make_unique<Impl>())
{
}

template<typename DataTypes>
ShellPointWrenchForceField<DataTypes>::~ShellPointWrenchForceField() = default;

template<typename DataTypes>
void ShellPointWrenchForceField<DataTypes>::init()
{
	Inherit::init();
	m_impl->configure(*this);
	const auto *state = this->getMState();
	if (!state) {
		msg_error() << "No Vec6d MechanicalObject found.";
		return;
	}
	const auto &rest = state->read(sofa::core::vec_id::read_access::restPosition)->getValue();
	const auto &pos = state->read(sofa::core::vec_id::read_access::position)->getValue();
	const std::size_t expected = m_impl->stateEntryCount();
	m_impl->buildDeadForce(rest.size() == expected ? rest : pos);
	if (d_enableDiagnostics.getValue() && pos.size() == expected) {
		const double scale = static_cast<double>(d_scale.getValue());
		if (m_impl->mode == LoadMode::Follower) {
			const AssemblyResult &assembled = m_impl->assembleCached(pos, true);
			d_lastDofCount.setValue(static_cast<unsigned int>(assembled.force.size()));
			writeVectorData(d_lastExternalForce, assembled.force, scale);
			writeMatrixData(d_lastExternalTangent, assembled.tangent, scale);
		}
		else {
			d_lastDofCount.setValue(static_cast<unsigned int>(m_impl->deadForce.size()));
			writeVectorData(d_lastExternalForce, m_impl->deadForce, scale);
			writeMatrixData(d_lastExternalTangent, MatXd::Zero(m_impl->deadForce.size(), m_impl->deadForce.size()));
		}
	}
}

template<typename DataTypes>
void ShellPointWrenchForceField<DataTypes>::reinit()
{
	m_impl->configure(*this);
	const auto *state = this->getMState();
	if (!state)
		return;
	const auto &rest = state->read(sofa::core::vec_id::read_access::restPosition)->getValue();
	const auto &pos = state->read(sofa::core::vec_id::read_access::position)->getValue();
	const std::size_t expected = m_impl->stateEntryCount();
	m_impl->buildDeadForce(rest.size() == expected ? rest : pos);
	if (d_enableDiagnostics.getValue() && pos.size() == expected) {
		const double scale = static_cast<double>(d_scale.getValue());
		if (m_impl->mode == LoadMode::Follower) {
			const AssemblyResult &assembled = m_impl->assembleCached(pos, true);
			d_lastDofCount.setValue(static_cast<unsigned int>(assembled.force.size()));
			writeVectorData(d_lastExternalForce, assembled.force, scale);
			writeMatrixData(d_lastExternalTangent, assembled.tangent, scale);
		}
		else {
			d_lastDofCount.setValue(static_cast<unsigned int>(m_impl->deadForce.size()));
			writeVectorData(d_lastExternalForce, m_impl->deadForce, scale);
			writeMatrixData(d_lastExternalTangent, MatXd::Zero(m_impl->deadForce.size(), m_impl->deadForce.size()));
		}
	}
}

template<typename DataTypes>
void ShellPointWrenchForceField<DataTypes>::addForce(const sofa::core::MechanicalParams *mparams,
													  DataVecDeriv &d_f,
													  const DataVecCoord &d_x,
													  const DataVecDeriv &d_v)
{
	SOFA_UNUSED(mparams);
	SOFA_UNUSED(d_v);
	const VecCoord &x = d_x.getValue();
	const std::size_t expected = m_impl->stateEntryCount();
	if (x.size() != expected) {
		msg_error() << "shell point wrench state size must be nRods*nSections*(axialStrainOrder+1) Vec6 entries. Got "
					<< x.size() << ", expected " << expected << ".";
		return;
	}

	const bool precomputeTangent = d_cacheTangentOnForce.getValue() && m_impl->useFollowerTangent;
	const Eigen::VectorXd fext = m_impl->mode == LoadMode::Follower
									 ? m_impl->assembleCached(x, precomputeTangent).force
									 : m_impl->deadForce;
	const double scale = static_cast<double>(d_scale.getValue());
	if (d_enableDiagnostics.getValue()) {
		d_lastDofCount.setValue(static_cast<unsigned int>(fext.size()));
		writeVectorData(d_lastExternalForce, fext, scale);
	}

	VecDeriv &f = *d_f.beginEdit();
	f.resize(x.size());
	for (std::size_t i = 0; i < x.size(); ++i) {
		const Vec6d fi = fext.template segment<6>(static_cast<Eigen::Index>(6 * i));
		vec6ToDerivAdd(f[i], fi, scale);
	}
	d_f.endEdit();
}

template<typename DataTypes>
void ShellPointWrenchForceField<DataTypes>::addDForce(const sofa::core::MechanicalParams *mparams,
													   DataVecDeriv &d_df,
													   const DataVecDeriv &d_dx)
{
	if (m_impl->mode != LoadMode::Follower || !m_impl->useFollowerTangent)
		return;

	const auto *state = this->getMState();
	if (!state)
		return;
	const auto &x = state->read(sofa::core::vec_id::read_access::position)->getValue();
	if (x.size() != m_impl->stateEntryCount())
		return;

	const AssemblyResult &assembled = m_impl->assembleCached(x, true);
	const double scale = static_cast<double>(d_scale.getValue());
	if (d_enableDiagnostics.getValue()) {
		d_lastDofCount.setValue(static_cast<unsigned int>(assembled.force.size()));
		writeVectorData(d_lastExternalForce, assembled.force, scale);
		writeMatrixData(d_lastExternalTangent, assembled.tangent, scale);
	}
	Eigen::VectorXd dx = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(6 * x.size()));
	const VecDeriv &sofaDx = d_dx.getValue();
	for (std::size_t i = 0; i < sofaDx.size() && i < x.size(); ++i)
		for (int c = 0; c < 6; ++c)
			dx[static_cast<Eigen::Index>(6 * i + c)] = sofaDx[i][c];

	const double kFactor = mparams ? mparams->kFactorIncludingRayleighDamping(this->rayleighStiffness.getValue()) : 1.0;
	const Eigen::VectorXd dfLocal = assembled.tangent * dx;

	VecDeriv &df = *d_df.beginEdit();
	df.resize(x.size());
	for (std::size_t i = 0; i < x.size(); ++i) {
		const Vec6d dfi = dfLocal.template segment<6>(static_cast<Eigen::Index>(6 * i));
		vec6ToDerivAdd(df[i], dfi, scale * kFactor);
	}
	d_df.endEdit();
}

template<typename DataTypes>
void ShellPointWrenchForceField<DataTypes>::addKToMatrix(
		const sofa::core::MechanicalParams *mparams,
		const sofa::core::behavior::MultiMatrixAccessor *matrix)
{
	if (m_impl->mode != LoadMode::Follower || !m_impl->useFollowerTangent)
		return;
	if (!this->mstate || !matrix)
		return;
	const auto &x = this->mstate->read(sofa::core::vec_id::read_access::position)->getValue();
	if (x.size() != m_impl->stateEntryCount())
		return;

	const AssemblyResult &assembled = m_impl->assembleCached(x, true);
	const double scale = static_cast<double>(d_scale.getValue());
	if (d_enableDiagnostics.getValue()) {
		d_lastDofCount.setValue(static_cast<unsigned int>(assembled.force.size()));
		writeVectorData(d_lastExternalForce, assembled.force, scale);
		writeMatrixData(d_lastExternalTangent, assembled.tangent, scale);
	}

	const auto mref = matrix->getMatrix(this->mstate);
	sofa::linearalgebra::BaseMatrix *mat = mref.matrix;
	if (!mat)
		return;
	const unsigned int offset = mref.offset;
	const double kFactor = mparams
								 ? mparams->kFactorIncludingRayleighDamping(this->rayleighStiffness.getValue())
								 : 1.0;
	for (Eigen::Index i = 0; i < assembled.tangent.rows(); ++i)
		for (Eigen::Index j = 0; j < assembled.tangent.cols(); ++j) {
			const double kij = assembled.tangent(i, j);
			if (kij != 0.0)
				mat->add(offset + static_cast<unsigned int>(i),
						 offset + static_cast<unsigned int>(j),
						 static_cast<SReal>(scale * kFactor * kij));
		}
}

template<typename DataTypes>
double ShellPointWrenchForceField<DataTypes>::getPotentialEnergy(const sofa::core::MechanicalParams *mparams,
																  const DataVecCoord &d_x) const
{
	SOFA_UNUSED(mparams);
	SOFA_UNUSED(d_x);
	return 0.0;
}

template class SOFA_COSSERAT_API ShellPointWrenchForceField<sofa::defaulttype::Vec6Types>;

} // namespace sofa::component::forcefield

namespace Cosserat {

void registerShellPointWrenchForceField(sofa::core::ObjectFactory *factory)
{
	factory->registerObjects(
			sofa::core::ObjectRegistrationData(
					"Endpoint point wrench force field using Taylor1 zeta, exact pose zeta and follower-load tangent.")
					.addAlias("RouteCPointWrenchForceField")
					.add<sofa::component::forcefield::ShellPointWrenchForceField<
							sofa::defaulttype::Vec6Types>>(true));
}

} // namespace Cosserat
