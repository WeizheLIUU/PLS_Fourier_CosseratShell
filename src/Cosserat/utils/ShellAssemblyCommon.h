/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Cosserat/utils/ShellKinematics.h>

#include <sofa/defaulttype/VecTypes.h>
#include <sofa/type/vector.h>

#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <cctype>
#include <string>
#include <vector>

namespace Cosserat::shell {

using MatX6d = Eigen::Matrix<double, Eigen::Dynamic, 6>;
using MatXd = Eigen::MatrixXd;
using SectionStrains = std::vector<std::vector<Vec6d>>;
using StartPoses = std::vector<std::vector<Transform>>;

struct RodState {
	unsigned int rod = 0;
	unsigned int section = 0;
	double s = 0.0;
	Transform g;
	Vec6d xi = Vec6d::Zero();
};

struct Tensor6 {
	std::array<MatXd, 6> a;

	Tensor6() = default;

	explicit Tensor6(const Eigen::Index n)
	{
		for (auto &m : a)
			m = MatXd::Zero(n, n);
	}

	static Tensor6 zero(const Eigen::Index n)
	{
		return Tensor6(n);
	}
};

inline std::size_t shellStateEntryCount(const unsigned int nRods,
										const unsigned int nSections)
{
	return static_cast<std::size_t>(nRods) * nSections;
}

inline std::size_t sectionEntryIndex(const unsigned int nSections,
									 const unsigned int rod,
									 const unsigned int section)
{
	return static_cast<std::size_t>(rod) * nSections + section;
}

template<class VecCoord>
SectionStrains toSectionStrains(const VecCoord &x,
								const unsigned int nRods,
								const unsigned int nSections)
{
	SectionStrains q(nRods, std::vector<Vec6d>(nSections, Vec6d::Zero()));
	for (unsigned int rod = 0; rod < nRods; ++rod)
		for (unsigned int sec = 0; sec < nSections; ++sec)
			q[rod][sec] = coordToVec6(x[sectionEntryIndex(nSections, rod, sec)]);
	return q;
}

inline StartPoses rodStartPoses(const SectionStrains &q,
								const std::vector<Transform> &rodBases,
								const std::vector<double> &xNodes)
{
	const unsigned int nRods = static_cast<unsigned int>(q.size());
	const unsigned int nSections = nRods == 0 ? 0u : static_cast<unsigned int>(q.front().size());
	StartPoses starts(nRods, std::vector<Transform>(nSections));
	for (unsigned int rod = 0; rod < nRods; ++rod) {
		Transform g = rodBases[rod];
		for (unsigned int sec = 0; sec < nSections; ++sec) {
			starts[rod][sec] = g;
			const double Lk = xNodes[sec + 1] - xNodes[sec];
			g = multiply(g, se3Exp(q[rod][sec], Lk));
		}
	}
	return starts;
}

inline StartPoses rodStartPoses(const SectionStrains &q,
								const std::vector<Transform> &rodBases,
								const std::vector<std::vector<double>> &rodXNodes)
{
	const unsigned int nRods = static_cast<unsigned int>(q.size());
	const unsigned int nSections = nRods == 0 ? 0u : static_cast<unsigned int>(q.front().size());
	StartPoses starts(nRods, std::vector<Transform>(nSections));
	for (unsigned int rod = 0; rod < nRods; ++rod) {
		const auto &nodes = rod < rodXNodes.size() ? rodXNodes[rod] : rodXNodes.front();
		Transform g = rodBases[rod];
		for (unsigned int sec = 0; sec < nSections; ++sec) {
			starts[rod][sec] = g;
			const double Lk = nodes[sec + 1] - nodes[sec];
			g = multiply(g, se3Exp(q[rod][sec], Lk));
		}
	}
	return starts;
}

inline std::pair<unsigned int, double> findSection(const std::vector<double> &xNodes, const double x)
{
	const unsigned int nSections = static_cast<unsigned int>(xNodes.size() - 1);
	if (x >= xNodes.back())
		return {nSections - 1, xNodes.back() - xNodes[nSections - 1]};
	for (unsigned int sec = 0; sec < nSections; ++sec)
		if (x < xNodes[sec + 1] || sec + 1 == nSections)
			return {sec, x - xNodes[sec]};
	return {nSections - 1, xNodes.back() - xNodes[nSections - 1]};
}

inline RodState rodStateAtX(const SectionStrains &q,
							const StartPoses &starts,
							const std::vector<double> &xNodes,
							const unsigned int rod,
							const double x)
{
	const auto [sec, s] = findSection(xNodes, x);
	RodState st;
	st.rod = rod;
	st.section = sec;
	st.s = s;
	st.xi = q[rod][sec];
	st.g = multiply(starts[rod][sec], se3Exp(st.xi, s));
	return st;
}

inline RodState rodStateAtSectionS(const SectionStrains &q,
								   const StartPoses &starts,
								   const unsigned int rod,
								   const unsigned int sec,
								   const double s)
{
	RodState st;
	st.rod = rod;
	st.section = sec;
	st.s = s;
	st.xi = q[rod][sec];
	st.g = multiply(starts[rod][sec], se3Exp(st.xi, s));
	return st;
}

inline Mat6d adSE3(const Vec6d &xi)
{
	const Vec3d w = xi.template segment<3>(0);
	const Vec3d v = xi.template segment<3>(3);
	Mat6d A = Mat6d::Zero();
	A.template block<3, 3>(0, 0) = hat3(w);
	A.template block<3, 3>(3, 0) = hat3(v);
	A.template block<3, 3>(3, 3) = hat3(w);
	return A;
}

inline Mat6d rightJacobianSE3(const Vec6d &xi)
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

inline Mat6d adjointSE3FromPose(const Mat3d &R, const Vec3d &r)
{
	Mat6d Ad = Mat6d::Zero();
	Ad.template block<3, 3>(0, 0) = R;
	Ad.template block<3, 3>(3, 0) = hat3(r) * R;
	Ad.template block<3, 3>(3, 3) = R;
	return Ad;
}

inline Tensor6 matmulLast6(const Tensor6 &input, const Mat6d &M)
{
	const Eigen::Index n = input.a[0].rows();
	Tensor6 out = Tensor6::zero(n);
	for (int b = 0; b < 6; ++b)
		for (int a = 0; a < 6; ++a)
			out.a[b].noalias() += input.a[a] * M(a, b);
	return out;
}

inline void addMatrixToTensorColumn(Tensor6 &tensor, const Eigen::Index column, const MatX6d &values)
{
	for (int a = 0; a < 6; ++a)
		tensor.a[a].col(column) += values.col(a);
}

inline std::vector<int> activeDofs(const unsigned int nSections, const unsigned int rod)
{
	std::vector<int> active;
	active.reserve(nSections * 6);
	const int start = static_cast<int>(static_cast<std::size_t>(rod) * nSections * 6);
	for (unsigned int i = 0; i < nSections * 6; ++i)
		active.push_back(start + static_cast<int>(i));
	return active;
}

inline std::vector<int> activeDofs(const unsigned int nSections,
								   const unsigned int rod0,
								   const unsigned int rod1)
{
	std::vector<int> active;
	active.reserve(2 * nSections * 6);
	for (const unsigned int rod : {rod0, rod1}) {
		const int start = static_cast<int>(rod * nSections * 6);
		for (unsigned int i = 0; i < nSections * 6; ++i)
			active.push_back(start + static_cast<int>(i));
	}
	return active;
}

inline std::vector<int> activePositions(const std::size_t qSize, const std::vector<int> &active)
{
	std::vector<int> pos(qSize, -1);
	for (std::size_t i = 0; i < active.size(); ++i)
		pos[static_cast<std::size_t>(active[i])] = static_cast<int>(i);
	return pos;
}

inline std::array<int, 6> sectionLocalIndices(const unsigned int nSections,
											  const unsigned int rod,
											  const unsigned int section,
											  const std::vector<int> &activePos)
{
	std::array<int, 6> out{};
	const int base = static_cast<int>(sectionEntryIndex(nSections, rod, section) * 6);
	for (int c = 0; c < 6; ++c)
		out[static_cast<std::size_t>(c)] = activePos[static_cast<std::size_t>(base + c)];
	return out;
}

inline MatX6d localDxiRows(const std::array<int, 6> &local, const Eigen::Index m)
{
	MatX6d out = MatX6d::Zero(m, 6);
	for (int c = 0; c < 6; ++c)
		if (local[static_cast<std::size_t>(c)] >= 0)
			out(local[static_cast<std::size_t>(c)], c) = 1.0;
	return out;
}

inline void addLocalDxiNT(MatX6d &target, const std::array<int, 6> &local, const Mat6d &N)
{
	for (int c = 0; c < 6; ++c) {
		const int row = local[static_cast<std::size_t>(c)];
		if (row >= 0)
			target.row(row).noalias() += N.col(c).transpose();
	}
}

inline void addSectionDxiNT(MatX6d &target,
							const unsigned int section,
							const Mat6d &N,
							const Eigen::Index rowCount)
{
	const Eigen::Index base = static_cast<Eigen::Index>(section * 6);
	for (int c = 0; c < 6; ++c) {
		const Eigen::Index row = base + c;
		if (row >= 0 && row < rowCount)
			target.row(row).noalias() += N.col(c).transpose();
	}
}

inline Vec6d localDirection(const std::array<int, 6> &local, const Eigen::VectorXd &qdotActive)
{
	Vec6d out = Vec6d::Zero();
	for (int c = 0; c < 6; ++c) {
		const int row = local[static_cast<std::size_t>(c)];
		if (row >= 0 && row < qdotActive.size())
			out[c] = qdotActive[row];
	}
	return out;
}

inline Vec6d derivToVec6(const sofa::defaulttype::Vec6Types::Deriv &d)
{
	Vec6d out;
	for (int i = 0; i < 6; ++i)
		out[i] = static_cast<double>(d[i]);
	return out;
}

inline void vec6ToDerivAdd(sofa::defaulttype::Vec6Types::Deriv &dst,
						   const Vec6d &src,
						   const double scale)
{
	for (int i = 0; i < 6; ++i)
		dst[i] += static_cast<SReal>(scale * src[i]);
}

inline void vec6ToDerivSubtract(sofa::defaulttype::Vec6Types::Deriv &dst,
								const Vec6d &src,
								const double scale)
{
	for (int i = 0; i < 6; ++i)
		dst[i] -= static_cast<SReal>(scale * src[i]);
}

template<typename SofaVec3>
Vec3d sofaVec3ToEigen(const SofaVec3 &v)
{
	return Vec3d(static_cast<double>(v[0]), static_cast<double>(v[1]), static_cast<double>(v[2]));
}

template<typename Real>
void writeVectorData(sofa::Data<sofa::type::vector<Real>> &data,
					 const Eigen::VectorXd &values,
					 const double scale = 1.0)
{
	auto &out = *data.beginEdit();
	out.resize(static_cast<std::size_t>(values.size()));
	for (Eigen::Index i = 0; i < values.size(); ++i)
		out[static_cast<std::size_t>(i)] = static_cast<Real>(scale * values[i]);
	data.endEdit();
}

template<typename Real>
void writeMatrixData(sofa::Data<sofa::type::vector<Real>> &data,
					 const MatXd &values,
					 const double scale = 1.0)
{
	auto &out = *data.beginEdit();
	out.resize(static_cast<std::size_t>(values.rows() * values.cols()));
	for (Eigen::Index r = 0; r < values.rows(); ++r)
		for (Eigen::Index c = 0; c < values.cols(); ++c)
			out[static_cast<std::size_t>(r * values.cols() + c)] = static_cast<Real>(scale * values(r, c));
	data.endEdit();
}

inline std::string normalizedLower(std::string text)
{
	std::transform(text.begin(), text.end(), text.begin(), [](const unsigned char c) {
		return static_cast<char>(std::tolower(c));
	});
	return text;
}

} // namespace Cosserat::shell
