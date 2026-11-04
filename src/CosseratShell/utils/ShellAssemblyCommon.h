/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <CosseratShell/utils/ShellKinematics.h>

#include <sofa/defaulttype/VecTypes.h>
#include <sofa/defaulttype/RigidTypes.h>
#include <sofa/core/MechanicalParams.h>
#include <sofa/linearalgebra/BaseMatrix.h>
#include <sofa/type/vector.h>

#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <cctype>
#include <string>
#include <utility>
#include <vector>

namespace CosseratShell::shell {

using MatX6d = Eigen::Matrix<double, Eigen::Dynamic, 6>;
using MatXd = Eigen::MatrixXd;
using Mat12d = Eigen::Matrix<double, 12, 12>;
using SectionStrains = std::vector<std::vector<Vec6d>>;
using StartPoses = std::vector<std::vector<Transform>>;
using AdCache = std::vector<std::vector<Mat6d>>;
using FirstTrace = std::pair<std::vector<MatX6d>, std::vector<MatX6d>>;
using ShellStripPair = std::pair<unsigned int, unsigned int>;

template<class IndexContainer>
inline std::vector<ShellStripPair> makeShellStripPairs(const unsigned int nRods,
													const bool closed,
													const IndexContainer &explicitPairs)
{
	std::vector<ShellStripPair> pairs;
	if (!explicitPairs.empty()) {
		if (explicitPairs.size() % 2 != 0)
			return pairs;
		pairs.reserve(explicitPairs.size() / 2);
		for (std::size_t i = 0; i < explicitPairs.size(); i += 2) {
			const unsigned int left = static_cast<unsigned int>(explicitPairs[i]);
			const unsigned int right = static_cast<unsigned int>(explicitPairs[i + 1]);
			if (left >= nRods || right >= nRods || left == right) {
				pairs.clear();
				return pairs;
			}
			pairs.emplace_back(left, right);
		}
		return pairs;
	}

	if (nRods < 2)
		return pairs;
	const unsigned int count = closed ? nRods : nRods - 1;
	pairs.reserve(count);
	for (unsigned int left = 0; left < count; ++left)
		pairs.emplace_back(left, (left + 1) % nRods);
	return pairs;
}

template<class VecCoord>
inline bool sameVec6Coordinates(const VecCoord &a, const VecCoord &b)
{
	if (a.size() != b.size())
		return false;
	for (std::size_t i = 0; i < a.size(); ++i)
		for (int c = 0; c < 6; ++c)
			if (a[i][c] != b[i][c])
				return false;
	return true;
}

struct RodState {
	unsigned int rod = 0;
	unsigned int section = 0;
	double s = 0.0;
	Transform g;
	Vec6d xi = Vec6d::Zero();
};

struct ShellReferenceMetric {
	Mat12d parameterToMaterial = Mat12d::Identity();
	double areaJacobian = 0.0;
	bool valid = false;
};

// Build the reference-surface metric from the analytical SE(3) interpolation.
// parametricStrain stores the body derivatives with respect to (u, lambda).
inline ShellReferenceMetric shellReferenceMetric(const Transform &g,
											  const Vec6d &xiU,
											  const Vec6d &xiLambda,
											  const bool alignBodyToMaterialDirectors = false)
{
	ShellReferenceMetric metric;
	const Vec3d aU = g.R * xiU.template tail<3>();
	const Vec3d aLambda = g.R * xiLambda.template tail<3>();
	const Vec3d areaVector = aU.cross(aLambda);
	metric.areaJacobian = areaVector.norm();
	const double uNorm = aU.norm();
	if (uNorm <= 1.0e-12 || metric.areaJacobian <= 1.0e-12)
		return metric;

	const Vec3d e1 = aU / uNorm;
	const Vec3d normal = areaVector / metric.areaJacobian;
	const Vec3d e2 = normal.cross(e1);
	Eigen::Matrix2d coordinates;
	coordinates << aU.dot(e1), aLambda.dot(e1),
					 aU.dot(e2), aLambda.dot(e2);
	if (std::abs(coordinates.determinant()) <= 1.0e-12)
		return metric;

	const Eigen::Matrix2d inverseCoordinates = coordinates.inverse();
	Mat6d twistToMaterial = Mat6d::Identity();
	if (alignBodyToMaterialDirectors) {
		Mat3d materialBasis;
		materialBasis.col(0) = e1;
		materialBasis.col(1) = e2;
		materialBasis.col(2) = normal;
		const Mat3d bodyToMaterial = materialBasis.transpose() * g.R;
		twistToMaterial.setZero();
		twistToMaterial.template block<3, 3>(0, 0) = bodyToMaterial;
		twistToMaterial.template block<3, 3>(3, 3) = bodyToMaterial;
	}
	metric.parameterToMaterial.setZero();
	metric.parameterToMaterial.template block<6, 6>(0, 0)
		= inverseCoordinates(0, 0) * twistToMaterial;
	metric.parameterToMaterial.template block<6, 6>(0, 6)
		= inverseCoordinates(1, 0) * twistToMaterial;
	metric.parameterToMaterial.template block<6, 6>(6, 0)
		= inverseCoordinates(0, 1) * twistToMaterial;
	metric.parameterToMaterial.template block<6, 6>(6, 6)
		= inverseCoordinates(1, 1) * twistToMaterial;
	metric.valid = true;
	return metric;
}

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

struct PcsSecondTrace {
	std::vector<MatX6d> zetaStarts;
	std::vector<Tensor6> ZStarts;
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

inline Vec6d adSE3Action(const Vec6d &xi, const Vec6d &vector)
{
	const Vec3d w = xi.template segment<3>(0);
	const Vec3d u = xi.template segment<3>(3);
	const Vec3d vectorW = vector.template segment<3>(0);
	const Vec3d vectorU = vector.template segment<3>(3);
	Vec6d result;
	result.template segment<3>(0) = w.cross(vectorW);
	result.template segment<3>(3) = u.cross(vectorW) + w.cross(vectorU);
	return result;
}

inline const std::array<Mat6d, 6> &adSE3Basis()
{
	static const std::array<Mat6d, 6> basis = [] {
		std::array<Mat6d, 6> result{};
		for (int c = 0; c < 6; ++c) {
			Vec6d direction = Vec6d::Zero();
			direction[c] = 1.0;
			result[static_cast<std::size_t>(c)] = adSE3(direction);
		}
		return result;
	}();
	return basis;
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

// Directional derivatives are usually needed only after multiplying by a
// vector.  Keeping the same 12-term series but propagating vectors avoids
// constructing the full 6x6 derivative matrices.
inline Vec6d rightJacobianDirectionalActionSE3(const Vec6d &xi,
												 const Vec6d &direction,
												 const Vec6d &vector)
{
	Vec6d powerVector = vector;
	Vec6d dPowerVector = Vec6d::Zero();
	Vec6d result = Vec6d::Zero();
	double sign = -1.0;
	double fact = 1.0;
	for (int n = 1; n <= 12; ++n) {
		const Vec6d nextPowerVector = adSE3Action(xi, powerVector);
		const Vec6d nextDPowerVector = adSE3Action(direction, powerVector)
			+ adSE3Action(xi, dPowerVector);
		fact *= static_cast<double>(n + 1);
		result.noalias() += (sign / fact) * nextDPowerVector;
		powerVector = nextPowerVector;
		dPowerVector = nextDPowerVector;
		sign *= -1.0;
	}
	return result;
}

inline Mat6d rightJacobianDirectionalMapSE3(const Vec6d &xi,
											 const Vec6d &vector)
{
	Vec6d powerVector = vector;
	Mat6d dPowerVector = Mat6d::Zero();
	Mat6d result = Mat6d::Zero();
	double sign = -1.0;
	double fact = 1.0;
	for (int n = 1; n <= 12; ++n) {
		const Vec6d nextPowerVector = adSE3Action(xi, powerVector);
		Mat6d nextDPowerVector = -adSE3(powerVector);
		for (int column = 0; column < 6; ++column)
			nextDPowerVector.col(column) += adSE3Action(xi, dPowerVector.col(column));
		fact *= static_cast<double>(n + 1);
		result.noalias() += (sign / fact) * nextDPowerVector;
		powerVector = nextPowerVector;
		dPowerVector = nextDPowerVector;
		sign *= -1.0;
	}
	return result;
}

inline Mat6d rightJacobianDirectionalSE3(const Vec6d &xi,
										 const Vec6d &direction)
{
	Mat6d result = Mat6d::Zero();
	for (int column = 0; column < 6; ++column) {
		Vec6d basis = Vec6d::Zero();
		basis[column] = 1.0;
		result.col(column) = rightJacobianDirectionalActionSE3(
			xi, direction, basis);
	}
	return result;
}

inline Vec6d adjointExpDirectionalActionSE3(const Vec6d &xi,
												const double scale,
												const Vec6d &direction,
												const Vec6d &vector)
{
	Vec6d powerVector = vector;
	Vec6d dPowerVector = Vec6d::Zero();
	Vec6d result = Vec6d::Zero();
	double fact = 1.0;
	for (int n = 1; n <= 12; ++n) {
		const Vec6d nextPowerVector = scale * adSE3Action(xi, powerVector);
		const Vec6d nextDPowerVector = scale * (adSE3Action(direction, powerVector)
			+ adSE3Action(xi, dPowerVector));
		fact *= static_cast<double>(n);
		result.noalias() += nextDPowerVector / fact;
		powerVector = nextPowerVector;
		dPowerVector = nextDPowerVector;
	}
	return result;
}

inline Mat6d adjointExpDirectionalMapSE3(const Vec6d &xi,
											 const double scale,
											 const Vec6d &vector)
{
	Vec6d powerVector = vector;
	Mat6d dPowerVector = Mat6d::Zero();
	Mat6d result = Mat6d::Zero();
	double fact = 1.0;
	for (int n = 1; n <= 12; ++n) {
		const Vec6d nextPowerVector = scale * adSE3Action(xi, powerVector);
		Mat6d nextDPowerVector = -adSE3(powerVector);
		for (int column = 0; column < 6; ++column)
			nextDPowerVector.col(column) += adSE3Action(xi, dPowerVector.col(column));
		nextDPowerVector *= scale;
		fact *= static_cast<double>(n);
		result.noalias() += nextDPowerVector / fact;
		powerVector = nextPowerVector;
		dPowerVector = nextDPowerVector;
	}
	return result;
}

inline Mat6d adjointExpDirectionalSE3(const Vec6d &xi,
									 const double scale,
									 const Vec6d &direction)
{
	Mat6d result = Mat6d::Zero();
	for (int column = 0; column < 6; ++column) {
		Vec6d basis = Vec6d::Zero();
		basis[column] = 1.0;
		result.col(column) = adjointExpDirectionalActionSE3(xi, scale, direction, basis);
	}
	return result;
}

// A compact second-order directional container for 6x6 Lie-group operators.
// It represents F, D_a F, D_b F and D_{ab} F for the mass configuration
// derivative. The structured SE(3) series implementation lives in ShellSE3Jet.h.
struct MatrixJet2 {
	Mat6d value = Mat6d::Zero();
	Mat6d a = Mat6d::Zero();
	Mat6d b = Mat6d::Zero();
	Mat6d ab = Mat6d::Zero();
};

inline MatrixJet2 matrixJetProduct(const MatrixJet2 &left, const MatrixJet2 &right)
{
	MatrixJet2 out;
	out.value.noalias() = left.value * right.value;
	out.a.noalias() = left.a * right.value + left.value * right.a;
	out.b.noalias() = left.b * right.value + left.value * right.b;
	out.ab.noalias() = left.ab * right.value + left.a * right.b
		+ left.b * right.a + left.value * right.ab;
	return out;
}

inline MatrixJet2 matrixJetInverse(const MatrixJet2 &input)
{
	MatrixJet2 out;
	out.value = input.value.inverse();
	out.a.noalias() = -out.value * input.a * out.value;
	out.b.noalias() = -out.value * input.b * out.value;
	out.ab.noalias() = out.value * input.b * out.value * input.a * out.value
		+ out.value * input.a * out.value * input.b * out.value
		- out.value * input.ab * out.value;
	return out;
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

inline AdCache buildAdCache(const SectionStrains &q)
{
	const unsigned int nRods = static_cast<unsigned int>(q.size());
	const unsigned int nSections = nRods == 0 ? 0u : static_cast<unsigned int>(q.front().size());
	AdCache cache(nRods, std::vector<Mat6d>(nSections));
	for (unsigned int rod = 0; rod < nRods; ++rod)
		for (unsigned int section = 0; section < nSections; ++section)
			cache[rod][section] = adSE3(q[rod][section]);
	return cache;
}

template<class SectionLength, class SectionIndices>
inline FirstTrace buildTaylor1LocalTrace(const SectionStrains &q,
											 const unsigned int rod,
											 const Eigen::Index rowCount,
											 const AdCache &adCache,
											 SectionLength sectionLength,
											 SectionIndices sectionIndices)
{
	SOFA_UNUSED(q);
	MatX6d zetaStart = MatX6d::Zero(rowCount, 6);
	std::vector<MatX6d> starts;
	std::vector<MatX6d> ends;
	const unsigned int nSections = static_cast<unsigned int>(adCache[rod].size());
	starts.reserve(nSections);
	ends.reserve(nSections);
	for (unsigned int section = 0; section < nSections; ++section) {
		starts.push_back(zetaStart);
		const double length = sectionLength(rod, section);
		const Mat6d &A = adCache[rod][section];
		const Mat6d M = Mat6d::Identity() - length * A;
		const Mat6d N = length * Mat6d::Identity() - 0.5 * length * length * A;
		MatX6d zetaEnd = zetaStart * M.transpose();
		addLocalDxiNT(zetaEnd, sectionIndices(section), N);
		ends.push_back(zetaEnd);
		zetaStart = std::move(zetaEnd);
	}
	return {std::move(starts), std::move(ends)};
}

inline MatX6d evaluateTaylor1Local(const MatX6d &zetaStart,
										const Mat6d &A,
										const double s,
										const std::array<int, 6> &sectionIndices)
{
	const Mat6d M = Mat6d::Identity() - s * A;
	const Mat6d N = s * Mat6d::Identity() - 0.5 * s * s * A;
	MatX6d zeta = zetaStart * M.transpose();
	addLocalDxiNT(zeta, sectionIndices, N);
	return zeta;
}

template<class SectionLength, class SectionIndices, class AdBasis>
inline PcsSecondTrace buildTaylor1SecondLocalTrace(const unsigned int rod,
														 const Eigen::Index rowCount,
														 const AdCache &adCache,
														 SectionLength sectionLength,
														 SectionIndices sectionIndices,
														 AdBasis adBasis)
{
	MatX6d zetaStart = MatX6d::Zero(rowCount, 6);
	Tensor6 ZStart = Tensor6::zero(rowCount);
	PcsSecondTrace trace;
	const unsigned int nSections = static_cast<unsigned int>(adCache[rod].size());
	trace.zetaStarts.reserve(nSections);
	trace.ZStarts.reserve(nSections);
	for (unsigned int section = 0; section < nSections; ++section) {
		trace.zetaStarts.push_back(zetaStart);
		trace.ZStarts.push_back(ZStart);
		const double length = sectionLength(rod, section);
		const Mat6d &A = adCache[rod][section];
		const auto local = sectionIndices(section);
		const Mat6d M = Mat6d::Identity() - length * A;
		const Mat6d N = length * Mat6d::Identity() - 0.5 * length * length * A;
		MatX6d zetaEnd = zetaStart * M.transpose();
		addLocalDxiNT(zetaEnd, local, N);
		Tensor6 ZEnd = matmulLast6(ZStart, M.transpose());
		for (int c = 0; c < 6; ++c) {
			const int localRow = local[static_cast<std::size_t>(c)];
			if (localRow < 0)
				continue;
			const Mat6d dM = -length * adBasis(c);
			const Mat6d dN = -0.5 * length * length * adBasis(c);
			MatX6d add = zetaStart * dM.transpose();
			addLocalDxiNT(add, local, dN);
			addMatrixToTensorColumn(ZEnd, localRow, add);
		}
		zetaStart = std::move(zetaEnd);
		ZStart = std::move(ZEnd);
	}
	return trace;
}

template<class Derived>
inline void addDenseBlock(sofa::linearalgebra::BaseMatrix *matrix,
						  const unsigned int rowOffset,
						  const unsigned int columnOffset,
						  const double factor,
						  const Eigen::MatrixBase<Derived> &block)
{
	if (matrix == nullptr)
		return;
	for (Eigen::Index row = 0; row < block.rows(); ++row)
		for (Eigen::Index column = 0; column < block.cols(); ++column)
			if (block(row, column) != 0.0)
				matrix->add(rowOffset + static_cast<unsigned int>(row),
							columnOffset + static_cast<unsigned int>(column),
							static_cast<SReal>(factor * block(row, column)));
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

inline void addRigidBaseDeriv(sofa::defaulttype::Rigid3Types::Deriv &dst,
							  const Eigen::Ref<const Eigen::VectorXd> values,
							  const double factor)
{
	if (values.size() < 6)
		return;
	auto &linear = sofa::defaulttype::getVCenter(dst);
	auto &angular = sofa::defaulttype::getVOrientation(dst);
	for (int c = 0; c < 3; ++c) {
		linear[c] += static_cast<SReal>(factor * values[c]);
		angular[c] += static_cast<SReal>(factor * values[3 + c]);
	}
}

template<class BaseStates>
inline std::vector<Transform> readLinkedRodBases(const BaseStates &baseStates,
										  const std::vector<Transform> &referenceBases,
										  const unsigned int nRods,
										  const bool enabled)
{
	std::vector<Transform> bases = referenceBases;
	if (!enabled || baseStates.empty())
		return bases;

	const auto readPose = [](const auto &pose, Transform &base) {
		const auto &center = pose.getCenter();
		const auto &orientation = pose.getOrientation();
		base.r = Vec3d(center[0], center[1], center[2]);
		base.R = Eigen::Quaternion<double>(orientation[3], orientation[0], orientation[1], orientation[2])
					 .normalized().toRotationMatrix();
	};

	if (baseStates.size() == 1 && nRods > 1) {
		const auto *state = baseStates[0];
		if (state == nullptr)
			return bases;
		const auto &positions = state->read(sofa::core::vec_id::read_access::position)->getValue();
		if (positions.empty())
			return bases;
		if (positions.size() >= nRods) {
			for (unsigned int rod = 0; rod < nRods; ++rod)
				readPose(positions[rod], bases[rod]);
			return bases;
		}
		Transform common;
		readPose(positions[0], common);
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			bases[rod].r = common.r + common.R * referenceBases[rod].r;
			bases[rod].R = common.R * referenceBases[rod].R;
		}
		return bases;
	}

	for (unsigned int rod = 0; rod < nRods && rod < baseStates.size(); ++rod) {
		const auto *state = baseStates[rod];
		if (state == nullptr)
			continue;
		const auto &positions = state->read(sofa::core::vec_id::read_access::position)->getValue();
		if (!positions.empty())
			readPose(positions[0], bases[rod]);
	}
	return bases;
}

template<class BaseStates>
inline bool hasIndependentRodBaseStates(const BaseStates &baseStates, const unsigned int nRods)
{
	if (nRods == 0 || baseStates.empty())
		return false;
	if (baseStates.size() == 1) {
		const auto *state = baseStates[0];
		return state != nullptr
			&& state->read(sofa::core::vec_id::read_access::position)->getValue().size() >= nRods;
	}
	if (baseStates.size() < nRods)
		return false;
	for (unsigned int rod = 0; rod < nRods; ++rod) {
		const auto *state = baseStates[rod];
		if (state == nullptr || state->read(sofa::core::vec_id::read_access::position)->getValue().empty())
			return false;
	}
	return true;
}

template<class BaseStates, class DataGetter>
inline Eigen::VectorXd readLinkedBaseValues(const BaseStates &baseStates,
											const unsigned int nRods,
											DataGetter getData)
{
	Eigen::VectorXd values = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(6 * nRods));
	const auto readOne = [&](const sofa::defaulttype::Rigid3Types::Deriv &value, const unsigned int rod) {
		const Eigen::Index offset = static_cast<Eigen::Index>(6 * rod);
		const auto &linear = sofa::defaulttype::getVCenter(value);
		const auto &angular = sofa::defaulttype::getVOrientation(value);
		for (int c = 0; c < 3; ++c) {
			values[offset + c] = static_cast<double>(linear[c]);
			values[offset + 3 + c] = static_cast<double>(angular[c]);
		}
	};
	if (baseStates.size() == 1) {
		const auto *state = baseStates[0];
		const auto *data = state == nullptr ? nullptr : getData(state);
		if (data == nullptr)
			return values;
		const auto &source = data->getValue();
		for (unsigned int rod = 0; rod < nRods && rod < source.size(); ++rod)
			readOne(source[rod], rod);
		return values;
	}
	for (unsigned int rod = 0; rod < nRods && rod < baseStates.size(); ++rod) {
		const auto *state = baseStates[rod];
		const auto *data = state == nullptr ? nullptr : getData(state);
		if (data != nullptr && !data->getValue().empty())
			readOne(data->getValue()[0], rod);
	}
	return values;
}

template<class BaseStates>
inline void addLinkedBaseValues(const BaseStates &baseStates,
									 const unsigned int nRods,
									 sofa::core::MultiVecDerivId id,
									 const Eigen::VectorXd &values,
									 const double factor)
{
	if (values.size() != static_cast<Eigen::Index>(6 * nRods))
		return;
	if (baseStates.size() == 1) {
		auto *state = baseStates[0];
		if (state == nullptr)
			return;
		auto &data = *id[state].write();
		auto &out = *data.beginEdit();
		if (out.size() < nRods)
			out.resize(nRods);
		for (unsigned int rod = 0; rod < nRods; ++rod)
			addRigidBaseDeriv(out[rod], values.segment(static_cast<Eigen::Index>(6 * rod), 6), factor);
		data.endEdit();
		return;
	}
	for (unsigned int rod = 0; rod < nRods && rod < baseStates.size(); ++rod) {
		auto *state = baseStates[rod];
		if (state == nullptr)
			continue;
		auto &data = *id[state].write();
		auto &out = *data.beginEdit();
		if (out.empty())
			out.resize(1);
		addRigidBaseDeriv(out[0], values.segment(static_cast<Eigen::Index>(6 * rod), 6), factor);
		data.endEdit();
	}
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

inline std::string normalizedLower(std::string text)
{
	std::transform(text.begin(), text.end(), text.begin(), [](const unsigned char c) {
		return static_cast<char>(std::tolower(c));
	});
	return text;
}

} // namespace CosseratShell::shell
