/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 *                                                                             *
 * This library is free software; you can redistribute it and/or modify it     *
 * under the terms of the GNU Lesser General Public License as published by    *
 * the Free Software Foundation; either version 2.1 of the License, or (at     *
 * your option) any later version.                                             *
 ******************************************************************************/
#define SOFA_COSSERAT_CPP_ShellHookeLawForceField

#include <Cosserat/forcefield/standard/ShellHookeLawForceField.h>
#include <Cosserat/utils/HighOrderAxialTaylor.h>
#include <Cosserat/utils/ShellKinematics.h>

#include <sofa/core/MechanicalParams.h>
#include <sofa/core/behavior/MultiMatrixAccessor.h>
#include <sofa/core/ObjectFactory.h>
#include <sofa/helper/accessor.h>
#include <sofa/linearalgebra/BaseMatrix.h>

#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <cmath>
#include <future>
#include <limits>
#include <memory>
#include <numeric>
#include <thread>
#include <unordered_map>
#include <vector>

namespace sofa::component::forcefield {

namespace {

using Vec3d = Eigen::Vector3d;
using Vec6d = Eigen::Matrix<double, 6, 1>;
using Vec12d = Eigen::Matrix<double, 12, 1>;
using Mat3d = Eigen::Matrix3d;
using Mat6d = Eigen::Matrix<double, 6, 6>;
using Mat12d = Eigen::Matrix<double, 12, 12>;
using Mat12x = Eigen::Matrix<double, 12, Eigen::Dynamic>;
using MatX6d = Eigen::Matrix<double, Eigen::Dynamic, 6>;
using MatXd = Eigen::MatrixXd;
using Transform = Cosserat::shell::Transform;
using Cosserat::shell::adjointExpSE3;
using Cosserat::shell::coordToVec6;
using Cosserat::shell::hat3;
using Cosserat::shell::multiply;
using Cosserat::shell::se3Exp;
using Cosserat::shell::so3Exp;
using Cosserat::shell::so3Log;

struct GaussPoint {
	unsigned int strip = 0;
	unsigned int section = 0;
	unsigned int axialPoint = 0;
	double x = 0.0;
	double s = 0.0;
	double y = 0.0;
	double h = 0.0;
	double lambda = 0.0;
	double weight = 0.0;
};

struct RodState {
	unsigned int rod = 0;
	unsigned int section = 0;
	double s = 0.0;
	Transform g;
	Vec6d xi = Vec6d::Zero();
};

struct ShellState {
	unsigned int strip = 0;
	unsigned int leftRod = 0;
	unsigned int rightRod = 0;
	unsigned int section = 0;
	double s = 0.0;
	double lambda = 0.0;
	double h = 0.0;
	Transform g;
	RodState left;
	RodState right;
	Vec6d xi1 = Vec6d::Zero();
	Vec6d xi2 = Vec6d::Zero();
	Vec12d Xi = Vec12d::Zero();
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

struct ZetaSecond {
	MatX6d zeta;
	MatX6d dzetaDs;
	Tensor6 Z;
	Tensor6 dZDs;
	MatX6d zetaStart;
};

struct ZetaFirst {
	MatX6d zeta;
	MatX6d dzetaDs;
	MatX6d zetaStart;
};

struct TangentBlocks {
	std::vector<MatXd> self;
	std::vector<MatXd> crossLR;
	std::vector<MatXd> crossRL;
};

struct AssemblyResult {
	Eigen::VectorXd force;
	MatXd tangent;
	const MatXd *tangentAlias = nullptr;
	std::shared_ptr<TangentBlocks> tangentBlocks;
	double energy = 0.0;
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

Mat3d so3RightJacobian(const Vec3d &w)
{
	const double th = w.norm();
	const Mat3d W = hat3(w);
	if (th < 1e-10)
		return Mat3d::Identity() - 0.5 * W + (1.0 / 6.0) * W * W;

	const double A = (1.0 - std::cos(th)) / (th * th);
	const double B = (th - std::sin(th)) / (th * th * th);
	return Mat3d::Identity() - A * W + B * W * W;
}

Mat3d so3RightJacobianInv(const Vec3d &w)
{
	const double th = w.norm();
	const Mat3d W = hat3(w);
	if (th < 1e-10)
		return Mat3d::Identity() + 0.5 * W + (1.0 / 12.0) * W * W;

	const double c = std::cos(th);
	const double s = std::sin(th);
	const double coef = 1.0 / (th * th) - (1.0 + c) / (2.0 * th * s);
	return Mat3d::Identity() + 0.5 * W + coef * W * W;
}

struct SO3RightJacobianDerivativeCache {
	Mat3d W = Mat3d::Zero();
	Mat3d W2 = Mat3d::Zero();
	Vec3d unit = Vec3d::Zero();
	double th = 0.0;
	double A = 0.0;
	double B = 0.0;
	double dAOverDth = 0.0;
	double dBOverDth = 0.0;
	double invCoef = 0.0;
	double invDCoefOverDth = 0.0;
	bool small = true;
};

SO3RightJacobianDerivativeCache makeSO3RightJacobianDerivativeCache(const Vec3d &w)
{
	SO3RightJacobianDerivativeCache cache;
	cache.W = hat3(w);
	cache.W2 = cache.W * cache.W;
	cache.th = w.norm();
	cache.small = cache.th < 1e-8;
	if (cache.small)
		return cache;

	const double th = cache.th;
	const double th2 = th * th;
	const double th3 = th2 * th;
	const double th4 = th2 * th2;
	const double c = std::cos(th);
	const double s = std::sin(th);
	cache.unit = w / th;
	cache.A = (1.0 - c) / th2;
	cache.B = (th - s) / th3;
	cache.dAOverDth = (th * s - 2.0 * (1.0 - c)) / th3;
	cache.dBOverDth = (th * (1.0 - c) - 3.0 * (th - s)) / th4;

	cache.invCoef = 1.0 / th2 - (1.0 + c) / (2.0 * th * s);
	const double num = 1.0 + c;
	const double den = 2.0 * th * s;
	const double dnum = -s;
	const double dden = 2.0 * (s + th * c);
	const double dg = (dnum * den - num * dden) / (den * den);
	cache.invDCoefOverDth = -2.0 / th3 - dg;
	return cache;
}

bool isExactlyZero(const Vec3d &v)
{
	return v[0] == 0.0 && v[1] == 0.0 && v[2] == 0.0;
}

Mat3d dRightJacobianSO3Cached(const SO3RightJacobianDerivativeCache &cache, const Vec3d &dw)
{
	if (isExactlyZero(dw))
		return Mat3d::Zero();
	const Mat3d dW = hat3(dw);
	if (cache.small)
		return -0.5 * dW + (1.0 / 6.0) * (cache.W * dW + dW * cache.W);

	const double dth = cache.unit.dot(dw);
	const double dA = cache.dAOverDth * dth;
	const double dB = cache.dBOverDth * dth;
	return -dA * cache.W - cache.A * dW
		 + dB * cache.W2 + cache.B * (cache.W * dW + dW * cache.W);
}

Mat3d dRightJacobianInvSO3Cached(const SO3RightJacobianDerivativeCache &cache, const Vec3d &dw)
{
	if (isExactlyZero(dw))
		return Mat3d::Zero();
	const Mat3d dW = hat3(dw);
	if (cache.small)
		return 0.5 * dW + (1.0 / 12.0) * (cache.W * dW + dW * cache.W);

	const double dth = cache.unit.dot(dw);
	const double dcoef = cache.invDCoefOverDth * dth;
	return 0.5 * dW + dcoef * cache.W2 + cache.invCoef * (cache.W * dW + dW * cache.W);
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

Transform inverseTransform(const Transform &g)
{
	Transform out;
	out.R = g.R.transpose();
	out.r = -(out.R * g.r);
	return out;
}

Mat12d makeH(const double E, const double nu, const double t, const double alphaS, const double alphaT)
{
	const double G = E / (2.0 * (1.0 + nu));
	const double C = E * t / (1.0 - nu * nu);
	const double D = E * t * t * t / (12.0 * (1.0 - nu * nu));

	Eigen::Matrix<double, 4, 4> Km = Eigen::Matrix<double, 4, 4>::Zero();
	Km.diagonal() << 1.0, 1.0, 0.5 * (1.0 - nu), alphaT * 0.5 * (1.0 - nu);
	Km *= C;
	Km(0, 1) = Km(1, 0) = C * nu;

	Eigen::Matrix<double, 4, 4> Kb = Eigen::Matrix<double, 4, 4>::Zero();
	Kb.diagonal() << 1.0, 1.0, 0.5 * (1.0 - nu), alphaT * 0.5 * (1.0 - nu);
	Kb *= D;
	Kb(0, 1) = Kb(1, 0) = D * nu;

	const Eigen::Matrix2d Ks = alphaS * G * t * Eigen::Matrix2d::Identity();
	const Eigen::Matrix2d Kd = alphaT * D * (1.0 - nu) * Eigen::Matrix2d::Identity();

	Eigen::Matrix<double, 4, 12> Mm = Eigen::Matrix<double, 4, 12>::Zero();
	Mm(0, 3) = 1.0;
	Mm(1, 10) = 1.0;
	Mm(2, 4) = 1.0;
	Mm(2, 9) = 1.0;
	Mm(3, 4) = 1.0;
	Mm(3, 9) = -1.0;

	Eigen::Matrix<double, 4, 12> Mb = Eigen::Matrix<double, 4, 12>::Zero();
	Mb(0, 1) = -1.0;
	Mb(1, 6) = 1.0;
	Mb(2, 0) = 1.0;
	Mb(2, 7) = -1.0;
	Mb(3, 0) = 1.0;
	Mb(3, 7) = 1.0;

	Eigen::Matrix<double, 2, 12> Ms = Eigen::Matrix<double, 2, 12>::Zero();
	Ms(0, 5) = 1.0;
	Ms(1, 11) = 1.0;

	Eigen::Matrix<double, 2, 12> Md = Eigen::Matrix<double, 2, 12>::Zero();
	Md(0, 2) = 1.0;
	Md(1, 8) = 1.0;

	const Mat12d H = Mm.transpose() * Km * Mm
				  + Mb.transpose() * Kb * Mb
				  + Ms.transpose() * Ks * Ms
				  + Md.transpose() * Kd * Md;
	return 0.5 * (H + H.transpose());
}

Tensor6 matmulLast6(const Tensor6 &input, const Mat6d &M)
{
	const Eigen::Index n = input.a[0].rows();
	Tensor6 out = Tensor6::zero(n);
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

Vec6d adTVector(const Vec6d &xi, const Vec6d &S)
{
	const Vec3d w = xi.template segment<3>(0);
	const Vec3d v = xi.template segment<3>(3);
	const Vec3d a = S.template segment<3>(0);
	const Vec3d b = S.template segment<3>(3);
	Vec6d out;
	out.template segment<3>(0) = a.cross(w) + b.cross(v);
	out.template segment<3>(3) = b.cross(w);
	return out;
}

void vec6ToDerivSubtract(sofa::defaulttype::Vec6Types::Deriv &dst, const Vec6d &src, const double scale)
{
	for (int i = 0; i < 6; ++i)
		dst[i] -= static_cast<SReal>(scale * src[i]);
}

template<typename Real>
void writeVectorData(sofa::Data<sofa::type::vector<Real>> &data, const Eigen::VectorXd &values)
{
	auto &out = *data.beginEdit();
	out.resize(static_cast<std::size_t>(values.size()));
	for (Eigen::Index i = 0; i < values.size(); ++i)
		out[static_cast<std::size_t>(i)] = static_cast<Real>(values[i]);
	data.endEdit();
}

template<typename Real>
void writeMatrixData(sofa::Data<sofa::type::vector<Real>> &data, const MatXd &values)
{
	auto &out = *data.beginEdit();
	out.resize(static_cast<std::size_t>(values.rows() * values.cols()));
	for (Eigen::Index r = 0; r < values.rows(); ++r)
		for (Eigen::Index c = 0; c < values.cols(); ++c)
			out[static_cast<std::size_t>(r * values.cols() + c)] = static_cast<Real>(values(r, c));
	data.endEdit();
}

} // namespace

template<typename DataTypes>
class ShellHookeLawForceField<DataTypes>::Impl {
public:
	unsigned int nRods = 0;
	unsigned int nSections = 0;
	unsigned int axialStrainOrder = 0;
	bool closed = true;
	double length = 1.0;
	double radius = 0.05;
	double width = 0.10;
	std::string geometryMode = "cylinder";
	std::vector<double> basePositions;
	Mat12d H = Mat12d::Zero();
	std::vector<Mat12d> stripMaterialH;
	bool useLinearizedStiffness = false;
	std::array<Mat6d, 6> adBasisMatrices;
	std::vector<double> xNodes;
	std::vector<Transform> rodBases;
	std::vector<GaussPoint> gaussPoints;
	std::vector<Vec12d> referenceXi;
		VecCoord linearRestX;
		MatXd linearTangent;
		bool linearTangentValid = false;
		bool useUpdatedLinearization = false;
		unsigned int updatedLinearizationRefreshSteps = 1;
	double updatedLinearizationRefreshThreshold = 0.0;
	bool updatedLinearizationValid = false;
	bool updatedLinearizationGeometric = false;
	bool updatedLinearizationLastQueryValid = false;
	unsigned int updatedLinearizationAge = 0;
	VecCoord updatedLinearizationX;
	VecCoord updatedLinearizationLastQueryX;
	AssemblyResult updatedLinearizationCenter;
	bool parallelAssembly = false;
	unsigned int parallelAssemblyThreads = 0;
	unsigned int parallelAssemblyMinGaussPoints = 64;
	bool assemblyCacheValid = false;
	bool assemblyCacheHasTangent = false;
	bool assemblyCacheGeometric = false;
	VecCoord assemblyCacheX;
	AssemblyResult assemblyCache;

	unsigned int coeffCount() const { return std::min(2u, axialStrainOrder) + 1u; }
	std::size_t stateEntryCount() const { return static_cast<std::size_t>(nRods) * nSections * coeffCount(); }
	std::size_t qSize() const { return stateEntryCount() * 6; }
	Eigen::Index rodDofCount() const { return static_cast<Eigen::Index>(nSections * coeffCount() * 6); }
	std::size_t entryIndex(const unsigned int rod, const unsigned int section, const unsigned int coefficient = 0) const
	{
		return (static_cast<std::size_t>(rod) * nSections + section) * coeffCount() + coefficient;
	}
	unsigned int stripCount() const { return closed ? nRods : (nRods > 0 ? nRods - 1 : 0); }

	const MatXd &tangentOf(const AssemblyResult &result) const
	{
		return result.tangentAlias ? *result.tangentAlias : result.tangent;
	}

	TangentBlocks makeEmptyTangentBlocks() const
	{
		const Eigen::Index r = rodDofCount();
		TangentBlocks blocks;
		blocks.self.reserve(nRods);
		for (unsigned int rod = 0; rod < nRods; ++rod)
			blocks.self.emplace_back(MatXd::Zero(r, r));
		blocks.crossLR.reserve(stripCount());
		blocks.crossRL.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			blocks.crossLR.emplace_back(MatXd::Zero(r, r));
			blocks.crossRL.emplace_back(MatXd::Zero(r, r));
		}
		return blocks;
	}

	bool hasUsableTangent(const AssemblyResult &result, const Eigen::Index n) const
	{
		if (result.tangentAlias)
			return result.tangentAlias->rows() == n && result.tangentAlias->cols() == n;
		if (result.tangent.rows() == n && result.tangent.cols() == n)
			return true;
		return static_cast<bool>(result.tangentBlocks);
	}

	void mergeTangentBlocks(TangentBlocks &dst, const TangentBlocks &src) const
	{
		for (unsigned int rod = 0; rod < nRods && rod < dst.self.size() && rod < src.self.size(); ++rod)
			dst.self[rod].noalias() += src.self[rod];
		for (unsigned int strip = 0; strip < stripCount()
			 && strip < dst.crossLR.size() && strip < src.crossLR.size()
			 && strip < dst.crossRL.size() && strip < src.crossRL.size(); ++strip) {
			dst.crossLR[strip].noalias() += src.crossLR[strip];
			dst.crossRL[strip].noalias() += src.crossRL[strip];
		}
	}

	MatXd denseTangentFromBlocks(const TangentBlocks &blocks) const
	{
		const Eigen::Index r = rodDofCount();
		MatXd K = MatXd::Zero(static_cast<Eigen::Index>(qSize()), static_cast<Eigen::Index>(qSize()));
		for (unsigned int rod = 0; rod < nRods && rod < blocks.self.size(); ++rod) {
			const Eigen::Index base = static_cast<Eigen::Index>(rod) * r;
			K.block(base, base, r, r).noalias() += blocks.self[rod];
		}
		for (unsigned int strip = 0; strip < stripCount()
			 && strip < blocks.crossLR.size() && strip < blocks.crossRL.size(); ++strip) {
			const auto [left, right] = stripPair(strip);
			const Eigen::Index leftBase = static_cast<Eigen::Index>(left) * r;
			const Eigen::Index rightBase = static_cast<Eigen::Index>(right) * r;
			if (left == right) {
				K.block(leftBase, leftBase, r, r).noalias() += blocks.crossLR[strip];
				K.block(leftBase, leftBase, r, r).noalias() += blocks.crossRL[strip];
			} else {
				K.block(leftBase, rightBase, r, r).noalias() += blocks.crossLR[strip];
				K.block(rightBase, leftBase, r, r).noalias() += blocks.crossRL[strip];
			}
		}
		return K;
	}

	MatXd denseTangentOf(const AssemblyResult &result) const
	{
		if (result.tangentBlocks)
			return denseTangentFromBlocks(*result.tangentBlocks);
		if (result.tangentAlias)
			return *result.tangentAlias;
		return result.tangent;
	}

	Eigen::VectorXd multiplyTangentBlocks(const TangentBlocks &blocks, const Eigen::VectorXd &dx) const
	{
		const Eigen::Index r = rodDofCount();
		Eigen::VectorXd out = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		for (unsigned int rod = 0; rod < nRods && rod < blocks.self.size(); ++rod) {
			const Eigen::Index base = static_cast<Eigen::Index>(rod) * r;
			out.segment(base, r).noalias() += blocks.self[rod] * dx.segment(base, r);
		}
		for (unsigned int strip = 0; strip < stripCount()
			 && strip < blocks.crossLR.size() && strip < blocks.crossRL.size(); ++strip) {
			const auto [left, right] = stripPair(strip);
			const Eigen::Index leftBase = static_cast<Eigen::Index>(left) * r;
			const Eigen::Index rightBase = static_cast<Eigen::Index>(right) * r;
			if (left == right) {
				out.segment(leftBase, r).noalias() += blocks.crossLR[strip] * dx.segment(leftBase, r);
				out.segment(leftBase, r).noalias() += blocks.crossRL[strip] * dx.segment(leftBase, r);
			} else {
				out.segment(leftBase, r).noalias() += blocks.crossLR[strip] * dx.segment(rightBase, r);
				out.segment(rightBase, r).noalias() += blocks.crossRL[strip] * dx.segment(leftBase, r);
			}
		}
		return out;
	}

	Eigen::VectorXd multiplyTangent(const AssemblyResult &result, const Eigen::VectorXd &dx) const
	{
		if (result.tangentBlocks)
			return multiplyTangentBlocks(*result.tangentBlocks, dx);
		return multiplyTangentByRodBlocks(tangentOf(result), dx);
	}

	Eigen::VectorXd multiplyTangentByRodBlocks(const MatXd &K, const Eigen::VectorXd &dx) const
	{
		const Eigen::Index r = rodDofCount();
		Eigen::VectorXd out = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		if (K.rows() != out.size() || K.cols() != dx.size())
			return K * dx;
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			const Eigen::Index base = static_cast<Eigen::Index>(rod) * r;
			out.segment(base, r).noalias() += K.block(base, base, r, r) * dx.segment(base, r);
		}
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			if (closed && nRods == 2 && strip == 1)
				continue;
			const auto [left, right] = stripPair(strip);
			const Eigen::Index leftBase = static_cast<Eigen::Index>(left) * r;
			const Eigen::Index rightBase = static_cast<Eigen::Index>(right) * r;
			if (left == right)
				continue;
			out.segment(leftBase, r).noalias() += K.block(leftBase, rightBase, r, r) * dx.segment(rightBase, r);
			out.segment(rightBase, r).noalias() += K.block(rightBase, leftBase, r, r) * dx.segment(leftBase, r);
		}
		return out;
	}

	template<typename Derived>
	void addDenseBlockToMatrix(sofa::linearalgebra::BaseMatrix *matrix,
							   const unsigned int rowBase,
							   const unsigned int colBase,
							   const double factor,
							   const Eigen::MatrixBase<Derived> &block) const
	{
		for (Eigen::Index i = 0; i < block.rows(); ++i)
			for (Eigen::Index j = 0; j < block.cols(); ++j) {
				const double value = block(i, j);
				if (value != 0.0)
					matrix->add(rowBase + static_cast<unsigned int>(i),
								colBase + static_cast<unsigned int>(j),
								static_cast<SReal>(factor * value));
			}
	}

	void addTangentRodBlocksToMatrix(sofa::linearalgebra::BaseMatrix *matrix,
									 const unsigned int offset,
									 const double factor,
									 const MatXd &K) const
	{
		const Eigen::Index r = rodDofCount();
		const Eigen::Index expected = static_cast<Eigen::Index>(qSize());
		if (K.rows() != expected || K.cols() != expected) {
			for (Eigen::Index i = 0; i < K.rows(); ++i)
				for (Eigen::Index j = 0; j < K.cols(); ++j) {
					const double kij = K(i, j);
					if (kij != 0.0)
						matrix->add(offset + static_cast<unsigned int>(i),
									offset + static_cast<unsigned int>(j),
									static_cast<SReal>(factor * kij));
				}
			return;
		}

		const unsigned int ur = static_cast<unsigned int>(r);
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			const unsigned int base = offset + rod * ur;
			addDenseBlockToMatrix(matrix, base, base, factor,
								  K.block(static_cast<Eigen::Index>(rod) * r,
										  static_cast<Eigen::Index>(rod) * r, r, r));
		}
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			if (closed && nRods == 2 && strip == 1)
				continue;
			const auto [left, right] = stripPair(strip);
			if (left == right)
				continue;
			const Eigen::Index leftBaseEigen = static_cast<Eigen::Index>(left) * r;
			const Eigen::Index rightBaseEigen = static_cast<Eigen::Index>(right) * r;
			const unsigned int leftBase = offset + left * ur;
			const unsigned int rightBase = offset + right * ur;
			addDenseBlockToMatrix(matrix, leftBase, rightBase, factor,
								  K.block(leftBaseEigen, rightBaseEigen, r, r));
			addDenseBlockToMatrix(matrix, rightBase, leftBase, factor,
								  K.block(rightBaseEigen, leftBaseEigen, r, r));
		}
	}

	void addTangentBlocksToMatrix(sofa::linearalgebra::BaseMatrix *matrix,
								  const unsigned int offset,
								  const double factor,
								  const TangentBlocks &blocks) const
	{
		const Eigen::Index r = rodDofCount();
		const unsigned int ur = static_cast<unsigned int>(r);
		for (unsigned int rod = 0; rod < nRods && rod < blocks.self.size(); ++rod) {
			const unsigned int base = offset + rod * ur;
			addDenseBlockToMatrix(matrix, base, base, factor, blocks.self[rod]);
		}
		for (unsigned int strip = 0; strip < stripCount()
			 && strip < blocks.crossLR.size() && strip < blocks.crossRL.size(); ++strip) {
			const auto [left, right] = stripPair(strip);
			const unsigned int leftBase = offset + left * ur;
			const unsigned int rightBase = offset + right * ur;
			if (left == right) {
				addDenseBlockToMatrix(matrix, leftBase, leftBase, factor, blocks.crossLR[strip]);
				addDenseBlockToMatrix(matrix, leftBase, leftBase, factor, blocks.crossRL[strip]);
			} else {
				addDenseBlockToMatrix(matrix, leftBase, rightBase, factor, blocks.crossLR[strip]);
				addDenseBlockToMatrix(matrix, rightBase, leftBase, factor, blocks.crossRL[strip]);
			}
		}
	}

	void addTangentToMatrix(sofa::linearalgebra::BaseMatrix *matrix,
							const unsigned int offset,
							const double factor,
							const AssemblyResult &result) const
	{
		if (result.tangentBlocks)
			addTangentBlocksToMatrix(matrix, offset, factor, *result.tangentBlocks);
		else
			addTangentRodBlocksToMatrix(matrix, offset, factor, tangentOf(result));
	}

	void configure(const ShellHookeLawForceField<DataTypes> &owner)
	{
		nRods = owner.d_nRods.getValue();
		nSections = owner.d_nSections.getValue();
		axialStrainOrder = std::min(2u, owner.d_axialStrainOrder.getValue());
		length = owner.d_length.getValue();
		radius = owner.d_radius.getValue();
		width = owner.d_width.getValue();
		geometryMode = owner.d_geometryMode.getValue();
		closed = owner.d_closed.getValue() && !Cosserat::shell::isPlateGeometry(geometryMode);
		const auto &basePosData = owner.d_basePositions.getValue();
			basePositions.assign(basePosData.begin(), basePosData.end());
			useLinearizedStiffness = owner.d_useLinearizedStiffness.getValue();
			useUpdatedLinearization = owner.d_useUpdatedLinearization.getValue();
			updatedLinearizationRefreshSteps = owner.d_updatedLinearizationRefreshSteps.getValue();
		updatedLinearizationRefreshThreshold = static_cast<double>(owner.d_updatedLinearizationRefreshThreshold.getValue());
		parallelAssembly = owner.d_parallelAssembly.getValue();
		parallelAssemblyThreads = owner.d_parallelAssemblyThreads.getValue();
		parallelAssemblyMinGaussPoints = owner.d_parallelAssemblyMinGaussPoints.getValue();
		H = makeH(owner.d_youngModulus.getValue(),
				  owner.d_poissonRatio.getValue(),
				  owner.d_shellThickness.getValue(),
				  owner.d_shearCorrection.getValue(),
				  owner.d_drillingCorrection.getValue());
		for (int c = 0; c < 6; ++c) {
			Vec6d e = Vec6d::Zero();
			e[c] = 1.0;
			adBasisMatrices[static_cast<std::size_t>(c)] = adSE3(e);
		}

		xNodes.resize(static_cast<std::size_t>(nSections) + 1);
		for (unsigned int i = 0; i <= nSections; ++i)
			xNodes[i] = length * static_cast<double>(i) / static_cast<double>(nSections);

		const auto generatedBases = Cosserat::shell::makeRodBasePositions(nRods, radius, width, basePositions, geometryMode);
		rodBases.resize(nRods);
		for (unsigned int a = 0; a < nRods; ++a) {
			rodBases[a].R = Mat3d::Identity();
			rodBases[a].r = generatedBases[a];
		}

		buildStripMaterialMatrices();
		buildGaussPoints();
		invalidateCache();
	}

	void buildStripMaterialMatrices()
	{
		stripMaterialH.clear();
		stripMaterialH.reserve(stripCount());
		const Vec3d e1 = Vec3d::UnitX();
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			const auto [left, right] = stripPair(strip);
			Vec3d e2 = rodBases[right].r - rodBases[left].r;
			e2 -= e1 * e1.dot(e2);
			const double e2Norm = e2.norm();
			if (e2Norm < 1.0e-14) {
				stripMaterialH.push_back(H);
				continue;
			}
			e2 /= e2Norm;
			Vec3d e3 = e1.cross(e2);
			const double e3Norm = e3.norm();
			if (e3Norm < 1.0e-14) {
				stripMaterialH.push_back(H);
				continue;
			}
			e3 /= e3Norm;
			e2 = e3.cross(e1).normalized();

			Mat3d R;
			R.col(0) = e1;
			R.col(1) = e2;
			R.col(2) = e3;
			const Mat3d Qt = R.transpose();
			Mat12d Q = Mat12d::Zero();
			for (int block = 0; block < 4; ++block)
				Q.template block<3, 3>(3 * block, 3 * block) = Qt;
			stripMaterialH.push_back(Q.transpose() * H * Q);
		}
	}

	const Mat12d &materialMatrixForStrip(const unsigned int strip) const
	{
		if (strip < stripMaterialH.size())
			return stripMaterialH[strip];
		return H;
	}

	void buildReference(const VecCoord &rest)
	{
		referenceXi.clear();
		linearRestX.clear();
		linearTangent.resize(0, 0);
		linearTangentValid = false;
		invalidateCache();
		if (rest.size() != stateEntryCount())
			return;
		linearRestX = rest;
		referenceXi.reserve(gaussPoints.size());
		if (axialStrainOrder > 0) {
			const auto q = toModalSections(rest);
			const auto starts = rodStartPoses(q);
			const auto rodPointStates = buildRodPointCache(q, starts);
			for (const auto &gp : gaussPoints)
				referenceXi.push_back(shellStrain(SectionStrains{}, starts, rodPointStates, gp).Xi);
		} else {
			const auto q = toSections(rest);
			const auto starts = rodStartPoses(q);
			const auto rodPointStates = buildRodPointCache(q, starts);
			for (const auto &gp : gaussPoints)
				referenceXi.push_back(shellStrain(q, starts, rodPointStates, gp).Xi);
		}
		if (useLinearizedStiffness) {
			const AssemblyResult referenceAssembly = assemble(rest, true, false);
			linearTangent = denseTangentOf(referenceAssembly);
			linearTangentValid = linearTangent.rows() == static_cast<Eigen::Index>(qSize());
		}
	}

	void invalidateCache()
	{
		assemblyCacheValid = false;
		assemblyCacheHasTangent = false;
		assemblyCacheGeometric = false;
		assemblyCacheX.clear();
		assemblyCache = AssemblyResult();
		linearTangentValid = false;
		linearTangent.resize(0, 0);
		updatedLinearizationValid = false;
		updatedLinearizationGeometric = false;
		updatedLinearizationLastQueryValid = false;
		updatedLinearizationAge = 0;
		updatedLinearizationX.clear();
		updatedLinearizationLastQueryX.clear();
		updatedLinearizationCenter = AssemblyResult();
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

	double maxCoordDelta(const VecCoord &a, const VecCoord &b) const
	{
		if (a.size() != b.size())
			return std::numeric_limits<double>::infinity();
		double out = 0.0;
		for (std::size_t i = 0; i < a.size(); ++i)
			for (int c = 0; c < 6; ++c)
				out = std::max(out, std::abs(static_cast<double>(a[i][c] - b[i][c])));
		return out;
	}

	Eigen::VectorXd coordDifference(const VecCoord &x, const VecCoord &center) const
	{
		Eigen::VectorXd dq = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		for (std::size_t i = 0; i < x.size() && i < center.size(); ++i) {
			const Vec6d xi = coordToVec6(x[i]);
			const Vec6d x0 = coordToVec6(center[i]);
			dq.template segment<6>(static_cast<Eigen::Index>(6 * i)) = xi - x0;
		}
		return dq;
	}

	void refreshUpdatedLinearizationIfNeeded(const VecCoord &x, const bool needGeometric)
	{
		const Eigen::Index n = static_cast<Eigen::Index>(qSize());
		if (!updatedLinearizationLastQueryValid || !sameCoords(updatedLinearizationLastQueryX, x)) {
			if (updatedLinearizationValid)
				++updatedLinearizationAge;
			updatedLinearizationLastQueryX = x;
			updatedLinearizationLastQueryValid = true;
		}

		const bool intervalExpired = updatedLinearizationRefreshSteps > 0
								  && updatedLinearizationAge >= updatedLinearizationRefreshSteps;
		const bool thresholdExceeded = updatedLinearizationRefreshThreshold > 0.0
									&& maxCoordDelta(updatedLinearizationX, x) >= updatedLinearizationRefreshThreshold;
		const bool refresh = !updatedLinearizationValid
						  || !hasUsableTangent(updatedLinearizationCenter, n)
						  || updatedLinearizationGeometric != needGeometric
						  || intervalExpired
						  || thresholdExceeded;
		if (refresh) {
			updatedLinearizationCenter = assemble(x, true, needGeometric);
			updatedLinearizationX = x;
			updatedLinearizationGeometric = needGeometric;
			updatedLinearizationAge = 0;
			updatedLinearizationValid = true;
		}
	}

		const AssemblyResult &assembleCached(const VecCoord &x,
											 const bool needTangent,
											 const bool needGeometric)
		{
			if (useLinearizedStiffness || useUpdatedLinearization) {
				const bool cacheUsable = assemblyCacheValid
									  && sameCoords(assemblyCacheX, x)
									  && (!needTangent || assemblyCacheHasTangent)
									  && (!useUpdatedLinearization || assemblyCacheGeometric == needGeometric);
				if (!cacheUsable) {
					assemblyCache = useUpdatedLinearization
										? assembleUpdatedLinearized(x, needTangent, needGeometric)
										: assembleLinearized(x, needTangent);
					assemblyCacheX = x;
					assemblyCacheValid = true;
					assemblyCacheHasTangent = needTangent;
					assemblyCacheGeometric = useUpdatedLinearization && needGeometric;
				}
				return assemblyCache;
			}

		const bool cacheUsable = assemblyCacheValid
							  && sameCoords(assemblyCacheX, x)
							  && (!needTangent || (assemblyCacheHasTangent && assemblyCacheGeometric == needGeometric));
		if (!cacheUsable) {
			assemblyCache = assemble(x, needTangent, needGeometric);
			assemblyCacheX = x;
			assemblyCacheValid = true;
			assemblyCacheHasTangent = needTangent;
			assemblyCacheGeometric = needGeometric;
		}
		return assemblyCache;
	}

	std::vector<std::vector<Vec6d>> toSections(const VecCoord &x) const
	{
		std::vector<std::vector<Vec6d>> q(nRods, std::vector<Vec6d>(nSections, Vec6d::Zero()));
		for (unsigned int rod = 0; rod < nRods; ++rod)
			for (unsigned int sec = 0; sec < nSections; ++sec)
				q[rod][sec] = coordToVec6(x[entryIndex(rod, sec, 0)]);
		return q;
	}

	std::vector<std::vector<std::array<Vec6d, 3>>> toModalSections(const VecCoord &x) const
	{
		std::vector<std::vector<std::array<Vec6d, 3>>> q(
			nRods,
			std::vector<std::array<Vec6d, 3>>(nSections));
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

	std::vector<std::vector<Transform>> rodStartPoses(const std::vector<std::vector<Vec6d>> &q) const
	{
		std::vector<std::vector<Transform>> starts(nRods, std::vector<Transform>(nSections));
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

	std::vector<std::vector<Transform>> rodStartPoses(
		const std::vector<std::vector<std::array<Vec6d, 3>>> &q) const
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

	AssemblyResult assembleLinearized(const VecCoord &x, const bool needTangent) const
	{
		AssemblyResult result;
		result.force = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		if (!linearTangentValid || x.size() != stateEntryCount() || linearRestX.size() != x.size())
		{
			if (needTangent)
				result.tangent = MatXd::Zero(static_cast<Eigen::Index>(qSize()), static_cast<Eigen::Index>(qSize()));
			return result;
		}

		Eigen::VectorXd dq = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		for (std::size_t i = 0; i < x.size(); ++i) {
			const Vec6d xi = coordToVec6(x[i]);
			const Vec6d x0 = coordToVec6(linearRestX[i]);
			dq.template segment<6>(static_cast<Eigen::Index>(6 * i)) = xi - x0;
		}
		result.force = linearTangent * dq;
		result.energy = 0.5 * dq.dot(result.force);
		if (needTangent)
			result.tangentAlias = &linearTangent;
		return result;
	}

		AssemblyResult assembleUpdatedLinearized(const VecCoord &x,
												 const bool needTangent,
												 const bool needGeometric)
		{
		AssemblyResult result;
		const Eigen::Index n = static_cast<Eigen::Index>(qSize());
		result.force = Eigen::VectorXd::Zero(n);
		if (x.size() != stateEntryCount()) {
			if (needTangent)
				result.tangent = MatXd::Zero(n, n);
			return result;
		}

		refreshUpdatedLinearizationIfNeeded(x, needGeometric);
		if (!updatedLinearizationValid || updatedLinearizationX.size() != x.size())
			return result;

		const Eigen::VectorXd dq = coordDifference(x, updatedLinearizationX);
		const Eigen::VectorXd Kdq = multiplyTangent(updatedLinearizationCenter, dq);
		result.force = updatedLinearizationCenter.force + Kdq;
		result.energy = updatedLinearizationCenter.energy
					  + updatedLinearizationCenter.force.dot(dq)
					  + 0.5 * dq.dot(Kdq);
		if (needTangent) {
			if (updatedLinearizationCenter.tangentBlocks)
				result.tangentBlocks = updatedLinearizationCenter.tangentBlocks;
			else
				result.tangentAlias = &tangentOf(updatedLinearizationCenter);
		}
			return result;
		}

		struct SecondTrace {
		std::vector<MatX6d> zetaStarts;
		std::vector<Tensor6> ZStarts;
	};

	using FirstTrace = std::pair<std::vector<MatX6d>, std::vector<MatX6d>>;

	struct ExactSectionStep {
		Mat6d P = Mat6d::Identity();
		Mat6d Jloc = Mat6d::Identity();
	};

	using ExactStepCache = std::vector<std::vector<ExactSectionStep>>;

	struct ExactPointStep {
		Mat6d P = Mat6d::Identity();
		Mat6d Jloc = Mat6d::Identity();
		RodState state;
	};

	using ExactPointCache = std::vector<std::vector<ExactPointStep>>;
	using RodPointCache = std::vector<std::vector<RodState>>;

	struct RodCompactTrace {
		std::vector<MatX6d> exactStarts;
		SecondTrace second;
	};

	using RodCompactTraceCache = std::vector<RodCompactTrace>;

	struct StripAssemblyContext {
		unsigned int strip = 0;
		unsigned int leftRod = 0;
		unsigned int rightRod = 0;
		std::vector<int> active;
		std::vector<int> activePos;
		Eigen::Index m = 0;
		FirstTrace exactLeft;
		FirstTrace exactRight;
		FirstTrace taylorLeft;
		FirstTrace taylorRight;
		std::vector<MatX6d> exactCompactLeftStarts;
		std::vector<MatX6d> exactCompactRightStarts;
		SecondTrace secondLeft;
		SecondTrace secondRight;
		SecondTrace secondCompactLeft;
		SecondTrace secondCompactRight;
		const RodCompactTrace *leftCompact = nullptr;
		const RodCompactTrace *rightCompact = nullptr;
	};

		AssemblyResult assemble(const VecCoord &x, const bool needTangent, const bool needGeometric) const
		{
		if (axialStrainOrder > 0)
			return assembleModal(x, needTangent, needGeometric);

		const bool useTangentBlocks = needTangent;
		AssemblyResult result = makeEmptyAssembly(needTangent, useTangentBlocks);

		const auto q = toSections(x);
		const auto starts = rodStartPoses(q);
			const ExactStepCache exactSteps = needTangent ? buildExactStepCache(q) : ExactStepCache{};
			const ExactPointCache exactPointSteps = needTangent ? buildExactPointStepCache(q, starts) : ExactPointCache{};
			const RodPointCache rodPointStates = needTangent
													? rodPointCacheFromExactPointSteps(exactPointSteps)
													: buildRodPointCache(q, starts);
			const RodCompactTraceCache compactTraceCache =
					needTangent ? buildRodCompactTraceCache(q, exactSteps) : RodCompactTraceCache{};
			std::vector<StripAssemblyContext> stripContexts;
			stripContexts.reserve(stripCount());
			for (unsigned int strip = 0; strip < stripCount(); ++strip)
				stripContexts.push_back(buildStripContext(q, strip, needTangent, exactSteps, compactTraceCache));

		if (shouldUseParallelAssembly(needTangent))
			return assembleParallel(q, starts, rodPointStates, exactPointSteps, stripContexts,
									needTangent, needGeometric, useTangentBlocks);

		addGaussRange(result, q, starts, rodPointStates, exactPointSteps, stripContexts,
					  needTangent, needGeometric, 0, gaussPoints.size());
		return result;
	}

private:
	using SectionStrains = std::vector<std::vector<Vec6d>>;
	using ModalSectionStrains = std::vector<std::vector<std::array<Vec6d, 3>>>;
	using StartPoses = std::vector<std::vector<Transform>>;

	struct Cache {
		Vec12d S = Vec12d::Zero();
		Mat12d materialH = Mat12d::Zero();
		Mat12x Bpcs;
		Mat12x Bzeta;
		MatX6d zeta;
		MatX6d compactZetaLeft;
		MatX6d compactZetaRight;
		MatX6d compactBzeta1Left;
		MatX6d compactBzeta1Right;
		MatX6d compactBzeta2Left;
		MatX6d compactBzeta2Right;
		Tensor6 Z;
		Tensor6 dZdx1;
		Tensor6 dZdx2;
		Tensor6 compactZLeft;
		Tensor6 compactZRight;
		Tensor6 compactDZdx1Left;
		Tensor6 compactDZdx1Right;
		Tensor6 compactDZdx2Left;
		Tensor6 compactDZdx2Right;
		Mat6d Axi1 = Mat6d::Zero();
		Mat6d Axi2 = Mat6d::Zero();
		Eigen::Index compactRows = 0;
		double compactLeftScale = 1.0;
		double compactRightScale = 0.0;
		double compactInvH = 1.0;
	};

	AssemblyResult makeEmptyAssembly(const bool needTangent, const bool useTangentBlocks = false) const
	{
		AssemblyResult result;
		const Eigen::Index n = static_cast<Eigen::Index>(qSize());
		result.force = Eigen::VectorXd::Zero(n);
		if (needTangent && useTangentBlocks)
			result.tangentBlocks = std::make_shared<TangentBlocks>(makeEmptyTangentBlocks());
		else if (needTangent)
			result.tangent = MatXd::Zero(n, n);
		return result;
	}

	bool shouldUseParallelAssembly(const bool needTangent) const
	{
		return needTangent
			&& parallelAssembly
			&& gaussPoints.size() >= static_cast<std::size_t>(parallelAssemblyMinGaussPoints)
			&& assemblyThreadCount() > 1;
	}

	unsigned int assemblyThreadCount() const
	{
		const unsigned int hardware = std::max(1u, std::thread::hardware_concurrency());
		const unsigned int autoThreads = std::min(8u, hardware);
		const unsigned int requested = parallelAssemblyThreads == 0
										   ? autoThreads
										   : parallelAssemblyThreads;
		return std::max(1u, std::min<unsigned int>(requested, static_cast<unsigned int>(gaussPoints.size())));
	}

	void addGaussContribution(AssemblyResult &result,
							  const SectionStrains &q,
							  const StartPoses &starts,
							  const RodPointCache &rodPointStates,
							  const ExactPointCache &exactPointSteps,
							  const std::vector<StripAssemblyContext> &stripContexts,
							  const bool needTangent,
							  const bool needGeometric,
							  const std::size_t gpIndex) const
	{
		const auto &gp = gaussPoints[gpIndex];
		const ShellState state = shellStrain(q, starts, rodPointStates, gp);
		const Vec12d xiRef = gpIndex < referenceXi.size() ? referenceXi[gpIndex] : Vec12d::Zero();
		const Vec12d delta = state.Xi - xiRef;
		const Mat12d &Hg = materialMatrixForStrip(gp.strip);
		const Vec12d S = Hg * delta;
		result.energy += 0.5 * gp.weight * delta.dot(S);

		const auto &context = stripContexts[gp.strip];
		if (needTangent) {
			Cache cache = buildCacheSecond(q, starts, exactPointSteps, gp, state, context, S);
			cache.materialH = Hg;
			addForceAndTangent(result, gp.weight, context, cache, needGeometric);
		} else {
			Cache cache = buildCacheFirst(q, starts, gp, state, context, S);
			cache.materialH = Hg;
			addForceOnly(result, gp.weight, context.active, cache);
		}
	}

	void addGaussRange(AssemblyResult &result,
					   const SectionStrains &q,
					   const StartPoses &starts,
					   const RodPointCache &rodPointStates,
					   const ExactPointCache &exactPointSteps,
					   const std::vector<StripAssemblyContext> &stripContexts,
					   const bool needTangent,
					   const bool needGeometric,
					   const std::size_t begin,
					   const std::size_t end) const
	{
		for (std::size_t gpIndex = begin; gpIndex < end; ++gpIndex)
			addGaussContribution(result, q, starts, rodPointStates, exactPointSteps, stripContexts,
								 needTangent, needGeometric, gpIndex);
	}

	void addGaussContribution(AssemblyResult &result,
							  const ModalSectionStrains &q,
							  const StartPoses &starts,
							  const RodPointCache &rodPointStates,
							  const std::vector<StripAssemblyContext> &stripContexts,
							  const bool needTangent,
							  const bool needGeometric,
							  const std::size_t gpIndex) const
	{
		const auto &gp = gaussPoints[gpIndex];
		const ShellState state = shellStrain(SectionStrains{}, starts, rodPointStates, gp);
		const Vec12d xiRef = gpIndex < referenceXi.size() ? referenceXi[gpIndex] : Vec12d::Zero();
		const Vec12d delta = state.Xi - xiRef;
		const Mat12d &Hg = materialMatrixForStrip(gp.strip);
		const Vec12d S = Hg * delta;
		result.energy += 0.5 * gp.weight * delta.dot(S);
		const auto &context = stripContexts[gp.strip];
		if (needTangent) {
			Cache cache = buildCacheSecond(q, starts, gp, state, context, S);
			cache.materialH = Hg;
			addForceAndTangent(result, gp.weight, context, cache, needGeometric);
		} else {
			Cache cache = buildCacheFirst(q, starts, gp, state, context, S);
			cache.materialH = Hg;
			addForceOnly(result, gp.weight, context.active, cache);
		}
	}

	void addGaussRange(AssemblyResult &result,
					   const ModalSectionStrains &q,
					   const StartPoses &starts,
					   const RodPointCache &rodPointStates,
					   const std::vector<StripAssemblyContext> &stripContexts,
					   const bool needTangent,
					   const bool needGeometric,
					   const std::size_t begin,
					   const std::size_t end) const
	{
		for (std::size_t gpIndex = begin; gpIndex < end; ++gpIndex)
			addGaussContribution(result, q, starts, rodPointStates, stripContexts,
								 needTangent, needGeometric, gpIndex);
	}

	AssemblyResult assembleModalForceOnly(const VecCoord &x) const
	{
		return assembleModal(x, false, false);
	}

	AssemblyResult assembleModal(const VecCoord &x, const bool needTangent, const bool needGeometric) const
	{
		AssemblyResult result = makeEmptyAssembly(needTangent, needTangent);
		const ModalSectionStrains q = toModalSections(x);
		const StartPoses starts = rodStartPoses(q);
		const RodPointCache rodPointStates = buildRodPointCache(q, starts);
		std::vector<StripAssemblyContext> stripContexts;
		stripContexts.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip)
			stripContexts.push_back(buildStripContext(q, strip, needTangent));

		if (shouldUseParallelAssembly(needTangent))
			return assembleModalParallel(q, starts, rodPointStates, stripContexts, needTangent, needGeometric);

		addGaussRange(result, q, starts, rodPointStates, stripContexts,
					  needTangent, needGeometric, 0, gaussPoints.size());
		return result;
	}

	AssemblyResult assembleModalParallel(const ModalSectionStrains &q,
										 const StartPoses &starts,
										 const RodPointCache &rodPointStates,
										 const std::vector<StripAssemblyContext> &stripContexts,
										 const bool needTangent,
										 const bool needGeometric) const
	{
		const unsigned int threadCount = assemblyThreadCount();
		const std::size_t n = gaussPoints.size();
		const std::size_t chunkSize = (n + threadCount - 1) / threadCount;
		std::vector<std::future<AssemblyResult>> futures;
		futures.reserve(threadCount);

		for (std::size_t begin = 0; begin < n; begin += chunkSize) {
			const std::size_t end = std::min(n, begin + chunkSize);
			futures.emplace_back(std::async(std::launch::async,
											[this, &q, &starts, &rodPointStates, &stripContexts, needTangent, needGeometric, begin, end]() {
												AssemblyResult local = makeEmptyAssembly(needTangent, needTangent);
												addGaussRange(local, q, starts, rodPointStates, stripContexts,
															  needTangent, needGeometric, begin, end);
												return local;
											}));
		}

		AssemblyResult result = makeEmptyAssembly(needTangent, needTangent);
		for (auto &future : futures) {
			AssemblyResult local = future.get();
			result.force.noalias() += local.force;
			if (needTangent && result.tangentBlocks && local.tangentBlocks)
				mergeTangentBlocks(*result.tangentBlocks, *local.tangentBlocks);
			else if (needTangent)
				result.tangent.noalias() += local.tangent;
			result.energy += local.energy;
		}
		return result;
	}

	AssemblyResult assembleParallel(const SectionStrains &q,
									const StartPoses &starts,
									const RodPointCache &rodPointStates,
									const ExactPointCache &exactPointSteps,
									const std::vector<StripAssemblyContext> &stripContexts,
									const bool needTangent,
									const bool needGeometric,
									const bool useTangentBlocks) const
	{
		const unsigned int threadCount = assemblyThreadCount();
		const std::size_t n = gaussPoints.size();
		const std::size_t chunkSize = (n + threadCount - 1) / threadCount;
		std::vector<std::future<AssemblyResult>> futures;
		futures.reserve(threadCount);

		for (std::size_t begin = 0; begin < n; begin += chunkSize) {
			const std::size_t end = std::min(n, begin + chunkSize);
			futures.emplace_back(std::async(std::launch::async,
											[this, &q, &starts, &rodPointStates, &exactPointSteps, &stripContexts, needTangent, needGeometric, useTangentBlocks, begin, end]() {
												AssemblyResult local = makeEmptyAssembly(needTangent, useTangentBlocks);
												addGaussRange(local, q, starts, rodPointStates, exactPointSteps, stripContexts,
															  needTangent, needGeometric, begin, end);
												return local;
											}));
		}

		AssemblyResult result = makeEmptyAssembly(needTangent, useTangentBlocks);
		for (auto &future : futures) {
			AssemblyResult local = future.get();
			result.force.noalias() += local.force;
			if (needTangent && result.tangentBlocks && local.tangentBlocks)
				mergeTangentBlocks(*result.tangentBlocks, *local.tangentBlocks);
			else if (needTangent)
				result.tangent.noalias() += local.tangent;
			result.energy += local.energy;
		}
		return result;
	}

	void buildGaussPoints()
	{
		gaussPoints.clear();
		constexpr double a = 0.57735026918962576451;
		const std::array<double, 2> abscissae{-a, a};
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			const double h = stripWidth(strip);
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				const double Lk = xNodes[sec + 1] - xNodes[sec];
				for (std::size_t shIndex = 0; shIndex < abscissae.size(); ++shIndex) {
					const double sh = abscissae[shIndex];
					for (const double th : abscissae) {
						const double s = 0.5 * Lk * (1.0 + sh);
						const double y = 0.5 * h * (1.0 + th);
						GaussPoint gp;
						gp.strip = strip;
						gp.section = sec;
						gp.axialPoint = 2u * sec + static_cast<unsigned int>(shIndex);
						gp.x = xNodes[sec] + s;
						gp.s = s;
						gp.y = y;
						gp.h = h;
						gp.lambda = y / h;
						gp.weight = Lk * h / 4.0;
						gaussPoints.push_back(gp);
					}
				}
			}
		}
	}

	double stripWidth(const unsigned int strip) const
	{
		const auto [left, right] = stripPair(strip);
		return (rodBases[right].r - rodBases[left].r).norm();
	}

	std::pair<unsigned int, unsigned int> stripPair(const unsigned int strip) const
	{
		const unsigned int left = strip;
		const unsigned int right = closed ? ((strip + 1) % nRods) : (strip + 1);
		return {left, right};
	}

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

	RodState rodStateAtX(const std::vector<std::vector<Vec6d>> &q,
						 const std::vector<std::vector<Transform>> &starts,
						 const unsigned int rod,
						 const double x) const
	{
		const auto [sec, s] = findSection(x);
		RodState st;
		st.rod = rod;
		st.section = sec;
		st.s = s;
		st.xi = q[rod][sec];
		st.g = multiply(starts[rod][sec], se3Exp(st.xi, s));
		return st;
	}

	ShellState shellStrain(const std::vector<std::vector<Vec6d>> &q,
						   const std::vector<std::vector<Transform>> &starts,
						   const RodPointCache &rodPointStates,
						   const GaussPoint &gp) const
	{
		SOFA_UNUSED(q);
		SOFA_UNUSED(starts);
		ShellState state;
		state.strip = gp.strip;
		const auto [left, right] = stripPair(gp.strip);
		state.leftRod = left;
		state.rightRod = right;
		state.left = rodPointStates[left][gp.axialPoint];
		state.right = rodPointStates[right][gp.axialPoint];
		state.section = gp.section;
		state.s = gp.s;
		state.h = gp.h;
		state.lambda = gp.lambda;

		const Mat3d R0 = state.left.g.R;
		const Mat3d R1 = state.right.g.R;
		const Vec3d r0 = state.left.g.r;
		const Vec3d r1 = state.right.g.r;
		const Vec6d xi0 = state.left.xi;
		const Vec6d xi1 = state.right.xi;
		const Vec3d k0 = xi0.template segment<3>(0);
		const Vec3d G0 = xi0.template segment<3>(3);
		const Vec3d k1 = xi1.template segment<3>(0);
		const Vec3d G1 = xi1.template segment<3>(3);

		const Mat3d A = R0.transpose() * R1;
		const Vec3d theta = so3Log(A);
		const Mat3d Srot = so3Exp(state.lambda * theta);
		state.g.R = R0 * Srot;
		state.g.r = (1.0 - state.lambda) * r0 + state.lambda * r1;

		const Vec3d thetaS = so3RightJacobianInv(theta) * (k1 - A.transpose() * k0);
		const Vec3d kappa1 = Srot.transpose() * k0
							+ so3RightJacobian(state.lambda * theta) * (state.lambda * thetaS);
		const Vec3d Gamma1 = state.g.R.transpose()
							* ((1.0 - state.lambda) * (R0 * G0) + state.lambda * (R1 * G1));
		const Vec3d kappa2 = theta / state.h;
		const Vec3d Gamma2 = state.g.R.transpose() * (r1 - r0) / state.h;

		state.xi1 << kappa1, Gamma1;
		state.xi2 << kappa2, Gamma2;
		state.Xi << state.xi1, state.xi2;
		return state;
	}

	std::vector<int> activeDofs(const unsigned int rod0, const unsigned int rod1) const
	{
		std::vector<int> active;
		active.reserve(2 * nSections * coeffCount() * 6);
		for (const unsigned int rod : {rod0, rod1}) {
			const int start = static_cast<int>(rod * nSections * coeffCount() * 6);
			for (unsigned int i = 0; i < nSections * coeffCount() * 6; ++i)
				active.push_back(start + static_cast<int>(i));
		}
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

	void addSectionDxiNT(MatX6d &target,
						 const unsigned int section,
						 const Mat6d &N,
						 const Eigen::Index rowCount) const
	{
		addModalDxiNT(target, section, 0, N, rowCount);
	}

	void addModalDxiNT(MatX6d &target,
					   const unsigned int section,
					   const unsigned int coefficient,
					   const Mat6d &N,
					   const Eigen::Index rowCount) const
	{
		const Eigen::Index modalBase = static_cast<Eigen::Index>((section * coeffCount() + coefficient) * 6);
		for (int c = 0; c < 6; ++c) {
			const Eigen::Index row = modalBase + c;
			if (row >= 0 && row < rowCount)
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

	Vec6d localDxiRow(const std::array<int, 6> &local, const Eigen::Index row) const
	{
		Vec6d out = Vec6d::Zero();
		for (int c = 0; c < 6; ++c)
			if (local[static_cast<std::size_t>(c)] == row)
				out[c] = 1.0;
		return out;
	}

	ExactStepCache buildExactStepCache(const std::vector<std::vector<Vec6d>> &q) const
	{
		ExactStepCache cache(nRods, std::vector<ExactSectionStep>(nSections));
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				const double Lk = xNodes[sec + 1] - xNodes[sec];
				cache[rod][sec].P = adjointExpSE3(q[rod][sec], -Lk);
				cache[rod][sec].Jloc = Lk * rightJacobianSE3(Lk * q[rod][sec]);
			}
		}
		return cache;
	}

	ExactPointCache buildExactPointStepCache(const std::vector<std::vector<Vec6d>> &q,
											 const std::vector<std::vector<Transform>> &starts) const
	{
		constexpr double a = 0.57735026918962576451;
		const std::array<double, 2> abscissae{-a, a};
		ExactPointCache cache(nRods, std::vector<ExactPointStep>(static_cast<std::size_t>(2 * nSections)));
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				const double Lk = xNodes[sec + 1] - xNodes[sec];
				for (std::size_t shIndex = 0; shIndex < abscissae.size(); ++shIndex) {
					const double s = 0.5 * Lk * (1.0 + abscissae[shIndex]);
					const std::size_t point = static_cast<std::size_t>(2 * sec) + shIndex;
					const Transform local = se3Exp(q[rod][sec], s);
					cache[rod][point].P = adjointSE3(inverseTransform(local));
					cache[rod][point].Jloc = s * rightJacobianSE3(s * q[rod][sec]);
					cache[rod][point].state.rod = rod;
					cache[rod][point].state.section = sec;
					cache[rod][point].state.s = s;
					cache[rod][point].state.xi = q[rod][sec];
					cache[rod][point].state.g = multiply(starts[rod][sec], local);
				}
			}
		}
		return cache;
	}

	RodPointCache rodPointCacheFromExactPointSteps(const ExactPointCache &exactPointSteps) const
	{
		RodPointCache cache(nRods, std::vector<RodState>(static_cast<std::size_t>(2 * nSections)));
		for (unsigned int rod = 0; rod < nRods && rod < exactPointSteps.size(); ++rod) {
			const std::size_t count = std::min(cache[rod].size(), exactPointSteps[rod].size());
			for (std::size_t point = 0; point < count; ++point)
				cache[rod][point] = exactPointSteps[rod][point].state;
		}
		return cache;
	}

	RodPointCache buildRodPointCache(const std::vector<std::vector<Vec6d>> &q,
									 const std::vector<std::vector<Transform>> &starts) const
	{
		constexpr double a = 0.57735026918962576451;
		const std::array<double, 2> abscissae{-a, a};
		RodPointCache cache(nRods, std::vector<RodState>(static_cast<std::size_t>(2 * nSections)));
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				const double Lk = xNodes[sec + 1] - xNodes[sec];
				for (std::size_t shIndex = 0; shIndex < abscissae.size(); ++shIndex) {
					const double s = 0.5 * Lk * (1.0 + abscissae[shIndex]);
					const std::size_t point = static_cast<std::size_t>(2 * sec) + shIndex;
					RodState state;
					state.rod = rod;
					state.section = sec;
					state.s = s;
					state.xi = q[rod][sec];
					state.g = multiply(starts[rod][sec], se3Exp(state.xi, s));
					cache[rod][point] = state;
				}
			}
		}
		return cache;
	}

	RodPointCache buildRodPointCache(const ModalSectionStrains &q,
									 const std::vector<std::vector<Transform>> &starts) const
	{
		constexpr double a = 0.57735026918962576451;
		const std::array<double, 2> abscissae{-a, a};
		RodPointCache cache(nRods, std::vector<RodState>(static_cast<std::size_t>(2 * nSections)));
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				const double Lk = xNodes[sec + 1] - xNodes[sec];
				for (std::size_t shIndex = 0; shIndex < abscissae.size(); ++shIndex) {
					const double s = 0.5 * Lk * (1.0 + abscissae[shIndex]);
					const std::size_t point = static_cast<std::size_t>(2 * sec) + shIndex;
					const auto step = Cosserat::utils::highOrderTaylorStep(q[rod][sec], axialStrainOrder, s, Lk);
					RodState state;
					state.rod = rod;
					state.section = sec;
					state.s = s;
					state.xi = step.xi;
					state.g = multiply(starts[rod][sec], se3Exp(step.integratedXi, 1.0));
					cache[rod][point] = state;
				}
			}
		}
		return cache;
	}

	std::pair<std::vector<MatX6d>, std::vector<MatX6d>>
	zetaTraceExactLocal(const std::vector<std::vector<Vec6d>> &q,
						const unsigned int rod,
						const std::vector<int> &active,
						const std::vector<int> &activePos,
						const ExactStepCache &exactSteps) const
	{
		SOFA_UNUSED(q);
		const Eigen::Index m = static_cast<Eigen::Index>(active.size());
		MatX6d zetaStart = MatX6d::Zero(m, 6);
		std::vector<MatX6d> starts;
		std::vector<MatX6d> ends;
		starts.reserve(nSections);
		ends.reserve(nSections);

		for (unsigned int sec = 0; sec < nSections; ++sec) {
			starts.push_back(zetaStart);
			const auto secLocal = sectionLocalIndices(rod, sec, activePos);
			const Mat6d &P = exactSteps[rod][sec].P;
			const Mat6d &Jloc = exactSteps[rod][sec].Jloc;
			MatX6d zetaEnd = zetaStart * P.transpose();
			addLocalDxiNT(zetaEnd, secLocal, Jloc);
			ends.push_back(zetaEnd);
			zetaStart = zetaEnd;
		}
		return {starts, ends};
	}

	std::pair<std::vector<MatX6d>, std::vector<MatX6d>>
	zetaTraceExactLocal(const ModalSectionStrains &q,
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
			const Transform local = se3Exp(step.integratedXi, 1.0);
			const Mat6d P = adjointSE3(inverseTransform(local));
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

	std::vector<MatX6d> zetaTraceExactCompactRod(const std::vector<std::vector<Vec6d>> &q,
												 const unsigned int rod,
												 const ExactStepCache &exactSteps) const
	{
		SOFA_UNUSED(q);
		const Eigen::Index r = rodDofCount();
		MatX6d zetaStart = MatX6d::Zero(r, 6);
		std::vector<MatX6d> starts;
		starts.reserve(nSections);

		for (unsigned int sec = 0; sec < nSections; ++sec) {
			const Eigen::Index prefixRows = static_cast<Eigen::Index>(6 * (sec + 1));
			starts.push_back(zetaStart.topRows(prefixRows));
			const Mat6d &P = exactSteps[rod][sec].P;
			const Mat6d &Jloc = exactSteps[rod][sec].Jloc;
			MatX6d zetaEnd = zetaStart * P.transpose();
			addSectionDxiNT(zetaEnd, sec, Jloc, r);
			zetaStart = zetaEnd;
		}
		return starts;
	}

	SecondTrace zetaTraceTaylor1SecondCompactRod(const std::vector<std::vector<Vec6d>> &q,
												 const unsigned int rod) const
	{
		const Eigen::Index r = rodDofCount();
		MatX6d zetaStart = MatX6d::Zero(r, 6);
		Tensor6 ZStart = Tensor6::zero(r);
		SecondTrace trace;
		trace.zetaStarts.reserve(nSections);
		trace.ZStarts.reserve(nSections);

		for (unsigned int sec = 0; sec < nSections; ++sec) {
			const Eigen::Index prefixRows = static_cast<Eigen::Index>(6 * (sec + 1));
			trace.zetaStarts.push_back(zetaStart.topRows(prefixRows));
			Tensor6 ZPrefix(prefixRows);
			for (int i = 0; i < 6; ++i)
				ZPrefix.a[i] = ZStart.a[i].topLeftCorner(prefixRows, prefixRows);
			trace.ZStarts.push_back(std::move(ZPrefix));

			const double Lk = xNodes[sec + 1] - xNodes[sec];
			const Mat6d A = adSE3(q[rod][sec]);
			const Mat6d M = Mat6d::Identity() - Lk * A;
			const Mat6d N = Lk * Mat6d::Identity() - 0.5 * Lk * Lk * A;
			MatX6d zetaEnd = zetaStart * M.transpose();
			addSectionDxiNT(zetaEnd, sec, N, r);
			Tensor6 ZEnd = matmulLast6(ZStart, M.transpose());
			for (int c = 0; c < 6; ++c) {
				const Eigen::Index loc = static_cast<Eigen::Index>(sec * 6 + c);
				const Mat6d dM = -Lk * adBasisMatrices[static_cast<std::size_t>(c)];
				const Mat6d dN = -0.5 * Lk * Lk * adBasisMatrices[static_cast<std::size_t>(c)];
				MatX6d add = zetaStart * dM.transpose();
				addSectionDxiNT(add, sec, dN, r);
				addMatrixToTensorColumn(ZEnd, loc, add);
			}
			zetaStart = zetaEnd;
			ZStart = ZEnd;
		}
		return trace;
	}

	RodCompactTraceCache buildRodCompactTraceCache(const std::vector<std::vector<Vec6d>> &q,
												   const ExactStepCache &exactSteps) const
	{
		RodCompactTraceCache cache(nRods);
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			cache[rod].exactStarts = zetaTraceExactCompactRod(q, rod, exactSteps);
			cache[rod].second = zetaTraceTaylor1SecondCompactRod(q, rod);
		}
		return cache;
	}

	std::vector<MatX6d> compactTraceStarts(const std::vector<MatX6d> &starts,
										   const Eigen::Index rowOffset) const
	{
		std::vector<MatX6d> out;
		out.reserve(nSections);
		for (unsigned int sec = 0; sec < nSections; ++sec) {
			const Eigen::Index prefixRows = static_cast<Eigen::Index>(6 * (sec + 1));
			out.push_back(starts[sec].middleRows(rowOffset, prefixRows));
		}
		return out;
	}

	SecondTrace compactSecondTrace(const SecondTrace &trace, const Eigen::Index rowOffset) const
	{
		SecondTrace out;
		out.zetaStarts.reserve(nSections);
		out.ZStarts.reserve(nSections);
		for (unsigned int sec = 0; sec < nSections; ++sec) {
			const Eigen::Index prefixRows = static_cast<Eigen::Index>(6 * (sec + 1));
			out.zetaStarts.push_back(trace.zetaStarts[sec].middleRows(rowOffset, prefixRows));
			Tensor6 Z(prefixRows);
			for (int i = 0; i < 6; ++i)
				Z.a[i] = trace.ZStarts[sec].a[i].block(rowOffset, rowOffset, prefixRows, prefixRows);
			out.ZStarts.push_back(std::move(Z));
		}
		return out;
	}

	ZetaFirst zetaExactLocalAtGauss(const std::vector<std::vector<Vec6d>> &q,
									const unsigned int rod,
									const GaussPoint &gp,
									const std::vector<int> &active,
									const std::vector<int> &activePos,
									const std::vector<MatX6d> &traceStarts,
									const ExactPointCache &exactPointSteps) const
	{
		SOFA_UNUSED(active);
		const Mat6d A = adSE3(q[rod][gp.section]);
		const auto secLocal = sectionLocalIndices(rod, gp.section, activePos);
		const ExactPointStep &step = exactPointSteps[rod][gp.axialPoint];

		ZetaFirst out;
		out.zetaStart = traceStarts[gp.section];
		out.zeta = out.zetaStart * step.P.transpose();
		addLocalDxiNT(out.zeta, secLocal, step.Jloc);
		out.dzetaDs = -out.zeta * A.transpose();
		addLocalDxiNT(out.dzetaDs, secLocal, Mat6d::Identity());
		return out;
	}

	ZetaFirst zetaExactLocalAtGauss(const ModalSectionStrains &q,
									const unsigned int rod,
									const GaussPoint &gp,
									const std::vector<int> &activePos,
									const std::vector<MatX6d> &traceStarts) const
	{
		const double Lk = xNodes[gp.section + 1] - xNodes[gp.section];
		const auto step = Cosserat::utils::highOrderTaylorStep(q[rod][gp.section], axialStrainOrder, gp.s, Lk);
		const Transform local = se3Exp(step.integratedXi, 1.0);
		const Mat6d P = adjointSE3(inverseTransform(local));
		const Mat6d Jr = rightJacobianSE3(step.integratedXi);

		ZetaFirst out;
		out.zetaStart = traceStarts[gp.section];
		out.zeta = out.zetaStart * P.transpose();
		for (unsigned int coeff = 0; coeff < coeffCount(); ++coeff) {
			const double Ik = Cosserat::utils::basisIntegral(coeff, gp.s, Lk);
			addLocalModalDxiNT(out.zeta, rod, gp.section, coeff, activePos, Ik * Jr);
		}
		return out;
	}

	ZetaFirst zetaExactCompactAtGauss(const std::vector<std::vector<Vec6d>> &q,
									  const unsigned int rod,
									  const GaussPoint &gp,
									  const Eigen::Index prefixRows,
									  const std::vector<MatX6d> &traceStarts,
									  const ExactPointCache &exactPointSteps) const
	{
		const Mat6d A = adSE3(q[rod][gp.section]);
		const ExactPointStep &step = exactPointSteps[rod][gp.axialPoint];

		ZetaFirst out;
		out.zetaStart = traceStarts[gp.section];
		out.zeta = out.zetaStart * step.P.transpose();
		addSectionDxiNT(out.zeta, gp.section, step.Jloc, prefixRows);
		out.dzetaDs = -out.zeta * A.transpose();
		addSectionDxiNT(out.dzetaDs, gp.section, Mat6d::Identity(), prefixRows);
		return out;
	}

	std::pair<std::vector<MatX6d>, std::vector<MatX6d>>
	zetaTraceTaylor1Local(const std::vector<std::vector<Vec6d>> &q,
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
			const Mat6d A = adSE3(q[rod][sec]);
			const auto secLocal = sectionLocalIndices(rod, sec, activePos);
			const Mat6d M = Mat6d::Identity() - Lk * A;
			const Mat6d N = Lk * Mat6d::Identity() - 0.5 * Lk * Lk * A;
			MatX6d zetaEnd = zetaStart * M.transpose();
			addLocalDxiNT(zetaEnd, secLocal, N);
			ends.push_back(zetaEnd);
			zetaStart = zetaEnd;
		}
		return {starts, ends};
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

	ZetaFirst zetaTaylor1LocalAtGauss(const std::vector<std::vector<Vec6d>> &q,
									  const unsigned int rod,
									  const GaussPoint &gp,
									  const std::vector<int> &activePos,
									  const Eigen::Index,
									  const std::vector<MatX6d> &traceStarts) const
	{
		const Mat6d A = adSE3(q[rod][gp.section]);
		const auto secLocal = sectionLocalIndices(rod, gp.section, activePos);
		const Mat6d M = Mat6d::Identity() - gp.s * A;
		const Mat6d N = gp.s * Mat6d::Identity() - 0.5 * gp.s * gp.s * A;
		ZetaFirst out;
		out.zetaStart = traceStarts[gp.section];
		out.zeta = out.zetaStart * M.transpose();
		addLocalDxiNT(out.zeta, secLocal, N);
		out.dzetaDs = -out.zetaStart * A.transpose();
		addLocalDxiNT(out.dzetaDs, secLocal, Mat6d::Identity() - gp.s * A);
		return out;
	}

	ZetaFirst zetaTaylor1LocalAtGauss(const ModalSectionStrains &q,
									  const unsigned int rod,
									  const GaussPoint &gp,
									  const std::vector<int> &activePos,
									  const Eigen::Index,
									  const std::vector<MatX6d> &traceStarts) const
	{
		const double Lk = xNodes[gp.section + 1] - xNodes[gp.section];
		const auto step = Cosserat::utils::highOrderTaylorStep(q[rod][gp.section], axialStrainOrder, gp.s, Lk);
		ZetaFirst out;
		out.zetaStart = traceStarts[gp.section];
		out.zeta = out.zetaStart * step.M.transpose();
		for (unsigned int coeff = 0; coeff < coeffCount(); ++coeff)
			addLocalModalDxiNT(out.zeta, rod, gp.section, coeff, activePos, step.N[coeff]);

		out.dzetaDs = -out.zetaStart * adSE3(step.xi).transpose();
		const double t = Cosserat::utils::localT(gp.s, Lk);
		for (unsigned int coeff = 0; coeff < coeffCount(); ++coeff) {
			const double b = Cosserat::utils::axialBasis(coeff, t);
			const double Ik = Cosserat::utils::basisIntegral(coeff, gp.s, Lk);
			const Mat6d dNds = b * Mat6d::Identity() - adSE3(Ik * step.xi);
			addLocalModalDxiNT(out.dzetaDs, rod, gp.section, coeff, activePos, dNds);
		}
		return out;
	}

	SecondTrace zetaTraceTaylor1SecondLocal(const std::vector<std::vector<Vec6d>> &q,
											const unsigned int rod,
											const std::vector<int> &activePos,
											const Eigen::Index m) const
	{
		MatX6d zetaStart = MatX6d::Zero(m, 6);
		Tensor6 ZStart = Tensor6::zero(m);
		SecondTrace trace;
		trace.zetaStarts.reserve(nSections);
		trace.ZStarts.reserve(nSections);

		for (unsigned int sec = 0; sec < nSections; ++sec) {
			trace.zetaStarts.push_back(zetaStart);
			trace.ZStarts.push_back(ZStart);
			const double Lk = xNodes[sec + 1] - xNodes[sec];
			const Mat6d A = adSE3(q[rod][sec]);
			const auto secLocal = sectionLocalIndices(rod, sec, activePos);
			const Mat6d M = Mat6d::Identity() - Lk * A;
			const Mat6d N = Lk * Mat6d::Identity() - 0.5 * Lk * Lk * A;
			MatX6d zetaEnd = zetaStart * M.transpose();
			addLocalDxiNT(zetaEnd, secLocal, N);
			Tensor6 ZEnd = matmulLast6(ZStart, M.transpose());
			for (int c = 0; c < 6; ++c) {
				const int loc = secLocal[static_cast<std::size_t>(c)];
				if (loc < 0)
					continue;
				const Mat6d dM = -Lk * adBasisMatrices[static_cast<std::size_t>(c)];
				const Mat6d dN = -0.5 * Lk * Lk * adBasisMatrices[static_cast<std::size_t>(c)];
				MatX6d add = zetaStart * dM.transpose();
				addLocalDxiNT(add, secLocal, dN);
				addMatrixToTensorColumn(ZEnd, loc, add);
			}
			zetaStart = zetaEnd;
			ZStart = ZEnd;
		}
		return trace;
	}

	SecondTrace zetaTraceTaylor1SecondLocal(const ModalSectionStrains &q,
											const unsigned int rod,
											const std::vector<int> &activePos,
											const Eigen::Index m) const
	{
		MatX6d zetaStart = MatX6d::Zero(m, 6);
		Tensor6 ZStart = Tensor6::zero(m);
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
				for (int c = 0; c < 6; ++c) {
					const int loc = sectionCoefficientLocalIndices(rod, sec, coeff, activePos)[static_cast<std::size_t>(c)];
					if (loc < 0)
						continue;
					const Mat6d dM = -Ik * adBasisMatrices[static_cast<std::size_t>(c)];
					MatX6d add = zetaStart * dM.transpose();
					for (unsigned int k = 0; k < coeffCount(); ++k) {
						const double Ckj = Cosserat::utils::basisPairIntegral(k, coeff, Lk, Lk);
						const Mat6d dNk = -Ckj * adBasisMatrices[static_cast<std::size_t>(c)];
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

	StripAssemblyContext buildStripContext(const std::vector<std::vector<Vec6d>> &q,
										   const unsigned int strip,
										   const bool needTangent,
										   const ExactStepCache &exactSteps,
										   const RodCompactTraceCache &compactTraceCache) const
	{
		const auto [left, right] = stripPair(strip);
		StripAssemblyContext context;
		context.strip = strip;
		context.leftRod = left;
		context.rightRod = right;
		context.active = activeDofs(left, right);
		context.activePos = activePositions(context.active);
		context.m = static_cast<Eigen::Index>(context.active.size());
		if (needTangent) {
			if (compactTraceCache.size() == nRods) {
				context.leftCompact = &compactTraceCache[left];
				context.rightCompact = &compactTraceCache[right];
			} else {
				context.exactLeft = zetaTraceExactLocal(q, left, context.active, context.activePos, exactSteps);
				context.exactRight = zetaTraceExactLocal(q, right, context.active, context.activePos, exactSteps);
				context.secondLeft = zetaTraceTaylor1SecondLocal(q, left, context.activePos, context.m);
				context.secondRight = zetaTraceTaylor1SecondLocal(q, right, context.activePos, context.m);
				const Eigen::Index r = rodDofCount();
				context.exactCompactLeftStarts = compactTraceStarts(context.exactLeft.first, 0);
				context.exactCompactRightStarts = compactTraceStarts(context.exactRight.first, r);
				context.secondCompactLeft = compactSecondTrace(context.secondLeft, 0);
				context.secondCompactRight = compactSecondTrace(context.secondRight, r);
			}
		} else {
			context.taylorLeft = zetaTraceTaylor1Local(q, left, context.activePos, context.m);
			context.taylorRight = zetaTraceTaylor1Local(q, right, context.activePos, context.m);
		}
		return context;
	}

	StripAssemblyContext buildStripContext(const ModalSectionStrains &q,
										   const unsigned int strip) const
	{
		return buildStripContext(q, strip, false);
	}

	StripAssemblyContext buildStripContext(const ModalSectionStrains &q,
										   const unsigned int strip,
										   const bool needTangent) const
	{
		const auto [left, right] = stripPair(strip);
		StripAssemblyContext context;
		context.strip = strip;
		context.leftRod = left;
		context.rightRod = right;
		context.active = activeDofs(left, right);
		context.activePos = activePositions(context.active);
		context.m = static_cast<Eigen::Index>(context.active.size());
		if (needTangent) {
			context.exactLeft = zetaTraceExactLocal(q, left, context.activePos, context.m);
			context.exactRight = zetaTraceExactLocal(q, right, context.activePos, context.m);
			context.secondLeft = zetaTraceTaylor1SecondLocal(q, left, context.activePos, context.m);
			context.secondRight = zetaTraceTaylor1SecondLocal(q, right, context.activePos, context.m);
		} else {
			context.taylorLeft = zetaTraceTaylor1Local(q, left, context.activePos, context.m);
			context.taylorRight = zetaTraceTaylor1Local(q, right, context.activePos, context.m);
		}
		return context;
	}

	ZetaSecond zetaTaylor1SecondLocalAtGauss(const std::vector<std::vector<Vec6d>> &q,
											 const unsigned int rod,
											 const GaussPoint &gp,
											 const std::vector<int> &activePos,
											 const Eigen::Index,
											 const SecondTrace &trace) const
	{
		const Mat6d A = adSE3(q[rod][gp.section]);
		const auto secLocal = sectionLocalIndices(rod, gp.section, activePos);
		const Mat6d M = Mat6d::Identity() - gp.s * A;
		const Mat6d N = gp.s * Mat6d::Identity() - 0.5 * gp.s * gp.s * A;

		ZetaSecond out;
		out.zetaStart = trace.zetaStarts[gp.section];
		out.zeta = out.zetaStart * M.transpose();
		addLocalDxiNT(out.zeta, secLocal, N);
		out.dzetaDs = -out.zetaStart * A.transpose();
		addLocalDxiNT(out.dzetaDs, secLocal, Mat6d::Identity() - gp.s * A);
		out.Z = matmulLast6(trace.ZStarts[gp.section], M.transpose());
		out.dZDs = matmulLast6(trace.ZStarts[gp.section], -A.transpose());

		for (int c = 0; c < 6; ++c) {
			const int loc = secLocal[static_cast<std::size_t>(c)];
			if (loc < 0)
				continue;
			const Mat6d dAj = adBasisMatrices[static_cast<std::size_t>(c)];
			const Mat6d dM = -gp.s * dAj;
			const Mat6d dN = -0.5 * gp.s * gp.s * dAj;
			MatX6d addZ = out.zetaStart * dM.transpose();
			addLocalDxiNT(addZ, secLocal, dN);
			MatX6d addDZ = -out.zetaStart * dAj.transpose();
			addLocalDxiNT(addDZ, secLocal, -gp.s * dAj);
			addMatrixToTensorColumn(out.Z, loc, addZ);
			addMatrixToTensorColumn(out.dZDs, loc, addDZ);
		}
		return out;
	}

	ZetaSecond zetaTaylor1SecondLocalAtGauss(const ModalSectionStrains &q,
											 const unsigned int rod,
											 const GaussPoint &gp,
											 const std::vector<int> &activePos,
											 const Eigen::Index,
											 const SecondTrace &trace) const
	{
		const double Lk = xNodes[gp.section + 1] - xNodes[gp.section];
		const auto step = Cosserat::utils::highOrderTaylorStep(q[rod][gp.section], axialStrainOrder, gp.s, Lk);
		const double t = Cosserat::utils::localT(gp.s, Lk);

		ZetaSecond out;
		out.zetaStart = trace.zetaStarts[gp.section];
		out.zeta = out.zetaStart * step.M.transpose();
		for (unsigned int coeff = 0; coeff < coeffCount(); ++coeff)
			addLocalModalDxiNT(out.zeta, rod, gp.section, coeff, activePos, step.N[coeff]);

		out.dzetaDs = -out.zetaStart * adSE3(step.xi).transpose();
		for (unsigned int coeff = 0; coeff < coeffCount(); ++coeff) {
			const double b = Cosserat::utils::axialBasis(coeff, t);
			const double Ik = Cosserat::utils::basisIntegral(coeff, gp.s, Lk);
			const Mat6d dNds = b * Mat6d::Identity() - adSE3(Ik * step.xi);
			addLocalModalDxiNT(out.dzetaDs, rod, gp.section, coeff, activePos, dNds);
		}

		out.Z = matmulLast6(trace.ZStarts[gp.section], step.M.transpose());
		out.dZDs = matmulLast6(trace.ZStarts[gp.section], -adSE3(step.xi).transpose());
		for (unsigned int coeff = 0; coeff < coeffCount(); ++coeff) {
			const double Ik = Cosserat::utils::basisIntegral(coeff, gp.s, Lk);
			const double bj = Cosserat::utils::axialBasis(coeff, t);
			for (int c = 0; c < 6; ++c) {
				const int loc = sectionCoefficientLocalIndices(rod, gp.section, coeff, activePos)[static_cast<std::size_t>(c)];
				if (loc < 0)
					continue;
				const Mat6d E = adBasisMatrices[static_cast<std::size_t>(c)];
				const Mat6d dM = -Ik * E;
				MatX6d addZ = out.zetaStart * dM.transpose();
				MatX6d addDZ = -bj * out.zetaStart * E.transpose();
				for (unsigned int k = 0; k < coeffCount(); ++k) {
					const double Ckj = Cosserat::utils::basisPairIntegral(k, coeff, gp.s, Lk);
					const Mat6d dNk = -Ckj * E;
					addLocalModalDxiNT(addZ, rod, gp.section, k, activePos, dNk);

					const double IkCurrent = Cosserat::utils::basisIntegral(k, gp.s, Lk);
					const Mat6d dNds = -(IkCurrent * bj) * E;
					addLocalModalDxiNT(addDZ, rod, gp.section, k, activePos, dNds);
				}
				addMatrixToTensorColumn(out.Z, loc, addZ);
				addMatrixToTensorColumn(out.dZDs, loc, addDZ);
			}
		}
		return out;
	}

	ZetaSecond zetaTaylor1SecondCompactAtGauss(const std::vector<std::vector<Vec6d>> &q,
											   const unsigned int rod,
											   const GaussPoint &gp,
											   const Eigen::Index prefixRows,
											   const SecondTrace &trace) const
	{
		const Mat6d A = adSE3(q[rod][gp.section]);
		const Mat6d M = Mat6d::Identity() - gp.s * A;
		const Mat6d N = gp.s * Mat6d::Identity() - 0.5 * gp.s * gp.s * A;

		ZetaSecond out;
		out.zetaStart = trace.zetaStarts[gp.section];
		out.zeta = out.zetaStart * M.transpose();
		addSectionDxiNT(out.zeta, gp.section, N, prefixRows);
		out.dzetaDs = -out.zetaStart * A.transpose();
		addSectionDxiNT(out.dzetaDs, gp.section, Mat6d::Identity() - gp.s * A, prefixRows);

		const Tensor6 &ZStart = trace.ZStarts[gp.section];
		out.Z = matmulLast6(ZStart, M.transpose());
		out.dZDs = matmulLast6(ZStart, -A.transpose());

		const Eigen::Index sectionBase = static_cast<Eigen::Index>(gp.section * 6);
		for (int c = 0; c < 6; ++c) {
			const Eigen::Index loc = sectionBase + c;
			if (loc < 0 || loc >= prefixRows)
				continue;
			const Mat6d dAj = adBasisMatrices[static_cast<std::size_t>(c)];
			const Mat6d dM = -gp.s * dAj;
			const Mat6d dN = -0.5 * gp.s * gp.s * dAj;
			MatX6d addZ = out.zetaStart * dM.transpose();
			addSectionDxiNT(addZ, gp.section, dN, prefixRows);
			MatX6d addDZ = -out.zetaStart * dAj.transpose();
			addSectionDxiNT(addDZ, gp.section, -gp.s * dAj, prefixRows);
			addMatrixToTensorColumn(out.Z, loc, addZ);
			addMatrixToTensorColumn(out.dZDs, loc, addDZ);
		}
		return out;
	}

	Mat12x jacobianXiAnalyticLocal(const std::vector<std::vector<Vec6d>> &q,
								   const std::vector<std::vector<Transform>> &starts,
								   const ExactPointCache &exactPointSteps,
								   const GaussPoint &gp,
								   const ShellState &state,
								   const StripAssemblyContext &context) const
	{
		const Eigen::Index m = context.m;
		const ZetaFirst z0 = zetaExactLocalAtGauss(
				q, state.leftRod, gp, context.active, context.activePos, context.exactLeft.first, exactPointSteps);
		const ZetaFirst z1 = zetaExactLocalAtGauss(
				q, state.rightRod, gp, context.active, context.activePos, context.exactRight.first, exactPointSteps);
		const auto sec0 = sectionLocalIndices(state.leftRod, state.section, context.activePos);
		const auto sec1 = sectionLocalIndices(state.rightRod, state.section, context.activePos);

		const Mat3d R0 = state.left.g.R;
		const Mat3d R1 = state.right.g.R;
		const Vec3d r0 = state.left.g.r;
		const Vec3d r1 = state.right.g.r;
		const Vec6d xi0 = state.left.xi;
		const Vec6d xi1 = state.right.xi;
		const Vec3d k0 = xi0.template segment<3>(0);
		const Vec3d G0 = xi0.template segment<3>(3);
		const Vec3d k1 = xi1.template segment<3>(0);
		const Vec3d G1 = xi1.template segment<3>(3);

		const Mat3d C = R0.transpose() * R1;
		const Vec3d theta = so3Log(C);
		const Vec3d lambdaTheta = state.lambda * theta;
		const Mat3d Arot = so3Exp(lambdaTheta);
		const Mat3d At = Arot.transpose();
		const Mat3d P = so3RightJacobianInv(theta);
		const Mat3d Jlam = so3RightJacobian(lambdaTheta);
		const SO3RightJacobianDerivativeCache dPCache = makeSO3RightJacobianDerivativeCache(theta);
		const SO3RightJacobianDerivativeCache dJlamCache = makeSO3RightJacobianDerivativeCache(lambdaTheta);
		const Vec3d relKappa = k1 - C.transpose() * k0;
		const Vec3d relKappaTheta = P * relKappa;
		const Vec3d mvec = (1.0 - state.lambda) * G0 + state.lambda * (C * G1);
		const Vec3d nvec = R0.transpose() * (r1 - r0) / state.h;
		const Vec3d R0tDr = R0.transpose() * (r1 - r0);

		Mat12x B = Mat12x::Zero(12, m);
		for (Eigen::Index j = 0; j < m; ++j) {
			const Vec3d omega0 = z0.zeta.row(j).transpose().template segment<3>(0);
			const Vec3d rho0 = z0.zeta.row(j).transpose().template segment<3>(3);
			const Vec3d omega1 = z1.zeta.row(j).transpose().template segment<3>(0);
			const Vec3d rho1 = z1.zeta.row(j).transpose().template segment<3>(3);
			const Vec6d dxi0 = localDxiRow(sec0, j);
			const Vec6d dxi1 = localDxiRow(sec1, j);
			const Vec3d dk0 = dxi0.template segment<3>(0);
			const Vec3d dG0 = dxi0.template segment<3>(3);
			const Vec3d dk1 = dxi1.template segment<3>(0);
			const Vec3d dG1 = dxi1.template segment<3>(3);

			const Vec3d c = omega1 - C.transpose() * omega0;
			const Vec3d dtheta = P * c;
			const Vec3d lambdaDtheta = state.lambda * dtheta;
			Vec3d eta = Vec3d::Zero();
			if (!isExactlyZero(lambdaDtheta))
				eta.noalias() = Jlam * lambdaDtheta;
			const Mat3d dP = dRightJacobianInvSO3Cached(dPCache, dtheta);
			const Mat3d dJlam = dRightJacobianSO3Cached(dJlamCache, lambdaDtheta);
			const Vec3d dRelKappa = dk1 + c.cross(C.transpose() * k0) - C.transpose() * dk0;

			const Vec3d deltaKappa1 = -eta.cross(At * k0)
									+ At * dk0
									+ state.lambda
									* (dJlam * relKappaTheta
									   + Jlam * (dP * relKappa + P * dRelKappa));
			const Vec3d dm = (1.0 - state.lambda) * dG0
							+ state.lambda * (C * c.cross(G1) + C * dG1);
			const Vec3d deltaGamma1 = -eta.cross(At * mvec) + At * dm;
			const Vec3d deltaKappa2 = dtheta / state.h;
			const Vec3d dn = (-omega0.cross(R0tDr) + C * rho1 - rho0) / state.h;
			const Vec3d deltaGamma2 = -eta.cross(At * nvec) + At * dn;

			B.col(j) << deltaKappa1, deltaGamma1, deltaKappa2, deltaGamma2;
		}
		(void)starts;
		return B;
	}

	Mat12x jacobianXiAnalyticLocal(const ModalSectionStrains &q,
								   const std::vector<std::vector<Transform>> &starts,
								   const GaussPoint &gp,
								   const ShellState &state,
								   const StripAssemblyContext &context) const
	{
		const Eigen::Index m = context.m;
		const ZetaFirst z0 = zetaExactLocalAtGauss(
				q, state.leftRod, gp, context.activePos, context.exactLeft.first);
		const ZetaFirst z1 = zetaExactLocalAtGauss(
				q, state.rightRod, gp, context.activePos, context.exactRight.first);
		const double Lk = xNodes[gp.section + 1] - xNodes[gp.section];
		const double t = Cosserat::utils::localT(gp.s, Lk);

		const auto modalDxiRow = [&](const unsigned int rod, const Eigen::Index j) {
			Vec6d out = Vec6d::Zero();
			for (unsigned int coeff = 0; coeff < coeffCount(); ++coeff) {
				const double b = Cosserat::utils::axialBasis(coeff, t);
				const auto local = sectionCoefficientLocalIndices(rod, gp.section, coeff, context.activePos);
				for (int c = 0; c < 6; ++c) {
					if (local[static_cast<std::size_t>(c)] == j) {
						out[c] = b;
						return out;
					}
				}
			}
			return out;
		};

		const Mat3d R0 = state.left.g.R;
		const Mat3d R1 = state.right.g.R;
		const Vec3d r0 = state.left.g.r;
		const Vec3d r1 = state.right.g.r;
		const Vec6d xi0 = state.left.xi;
		const Vec6d xi1 = state.right.xi;
		const Vec3d k0 = xi0.template segment<3>(0);
		const Vec3d G0 = xi0.template segment<3>(3);
		const Vec3d k1 = xi1.template segment<3>(0);
		const Vec3d G1 = xi1.template segment<3>(3);

		const Mat3d C = R0.transpose() * R1;
		const Vec3d theta = so3Log(C);
		const Vec3d lambdaTheta = state.lambda * theta;
		const Mat3d Arot = so3Exp(lambdaTheta);
		const Mat3d At = Arot.transpose();
		const Mat3d P = so3RightJacobianInv(theta);
		const Mat3d Jlam = so3RightJacobian(lambdaTheta);
		const SO3RightJacobianDerivativeCache dPCache = makeSO3RightJacobianDerivativeCache(theta);
		const SO3RightJacobianDerivativeCache dJlamCache = makeSO3RightJacobianDerivativeCache(lambdaTheta);
		const Vec3d relKappa = k1 - C.transpose() * k0;
		const Vec3d relKappaTheta = P * relKappa;
		const Vec3d mvec = (1.0 - state.lambda) * G0 + state.lambda * (C * G1);
		const Vec3d nvec = R0.transpose() * (r1 - r0) / state.h;
		const Vec3d R0tDr = R0.transpose() * (r1 - r0);

		Mat12x B = Mat12x::Zero(12, m);
		for (Eigen::Index j = 0; j < m; ++j) {
			const Vec3d omega0 = z0.zeta.row(j).transpose().template segment<3>(0);
			const Vec3d rho0 = z0.zeta.row(j).transpose().template segment<3>(3);
			const Vec3d omega1 = z1.zeta.row(j).transpose().template segment<3>(0);
			const Vec3d rho1 = z1.zeta.row(j).transpose().template segment<3>(3);
			const Vec6d dxi0 = modalDxiRow(state.leftRod, j);
			const Vec6d dxi1 = modalDxiRow(state.rightRod, j);
			const Vec3d dk0 = dxi0.template segment<3>(0);
			const Vec3d dG0 = dxi0.template segment<3>(3);
			const Vec3d dk1 = dxi1.template segment<3>(0);
			const Vec3d dG1 = dxi1.template segment<3>(3);

			const Vec3d c = omega1 - C.transpose() * omega0;
			const Vec3d dtheta = P * c;
			const Vec3d lambdaDtheta = state.lambda * dtheta;
			Vec3d eta = Vec3d::Zero();
			if (!isExactlyZero(lambdaDtheta))
				eta.noalias() = Jlam * lambdaDtheta;
			const Mat3d dP = dRightJacobianInvSO3Cached(dPCache, dtheta);
			const Mat3d dJlam = dRightJacobianSO3Cached(dJlamCache, lambdaDtheta);
			const Vec3d dRelKappa = dk1 + c.cross(C.transpose() * k0) - C.transpose() * dk0;

			const Vec3d deltaKappa1 = -eta.cross(At * k0)
									+ At * dk0
									+ state.lambda
									* (dJlam * relKappaTheta
									   + Jlam * (dP * relKappa + P * dRelKappa));
			const Vec3d dm = (1.0 - state.lambda) * dG0
							+ state.lambda * (C * c.cross(G1) + C * dG1);
			const Vec3d deltaGamma1 = -eta.cross(At * mvec) + At * dm;
			const Vec3d deltaKappa2 = dtheta / state.h;
			const Vec3d dn = (-omega0.cross(R0tDr) + C * rho1 - rho0) / state.h;
			const Vec3d deltaGamma2 = -eta.cross(At * nvec) + At * dn;

			B.col(j) << deltaKappa1, deltaGamma1, deltaKappa2, deltaGamma2;
		}
		(void)starts;
		return B;
	}

	Mat12x jacobianXiAnalyticCompact(const std::vector<std::vector<Vec6d>> &q,
									 const std::vector<std::vector<Transform>> &starts,
									 const ExactPointCache &exactPointSteps,
									 const GaussPoint &gp,
									 const ShellState &state,
									 const StripAssemblyContext &context,
									 const Eigen::Index prefixRows) const
	{
		const auto &leftExactStarts = context.leftCompact
										  ? context.leftCompact->exactStarts
										  : context.exactCompactLeftStarts;
		const auto &rightExactStarts = context.rightCompact
										   ? context.rightCompact->exactStarts
										   : context.exactCompactRightStarts;
		const ZetaFirst z0 = zetaExactCompactAtGauss(
				q, state.leftRod, gp, prefixRows, leftExactStarts, exactPointSteps);
		const ZetaFirst z1 = zetaExactCompactAtGauss(
				q, state.rightRod, gp, prefixRows, rightExactStarts, exactPointSteps);

		const Mat3d R0 = state.left.g.R;
		const Mat3d R1 = state.right.g.R;
		const Vec3d r0 = state.left.g.r;
		const Vec3d r1 = state.right.g.r;
		const Vec6d xi0 = state.left.xi;
		const Vec6d xi1 = state.right.xi;
		const Vec3d k0 = xi0.template segment<3>(0);
		const Vec3d G0 = xi0.template segment<3>(3);
		const Vec3d k1 = xi1.template segment<3>(0);
		const Vec3d G1 = xi1.template segment<3>(3);

		const Mat3d C = R0.transpose() * R1;
		const Vec3d theta = so3Log(C);
		const Vec3d lambdaTheta = state.lambda * theta;
		const Mat3d Arot = so3Exp(lambdaTheta);
		const Mat3d At = Arot.transpose();
		const Mat3d P = so3RightJacobianInv(theta);
		const Mat3d Jlam = so3RightJacobian(lambdaTheta);
		const SO3RightJacobianDerivativeCache dPCache = makeSO3RightJacobianDerivativeCache(theta);
		const SO3RightJacobianDerivativeCache dJlamCache = makeSO3RightJacobianDerivativeCache(lambdaTheta);
		const Mat3d Ct = C.transpose();
		const Vec3d relKappa = k1 - Ct * k0;
		const Vec3d relKappaTheta = P * relKappa;
		const Vec3d mvec = (1.0 - state.lambda) * G0 + state.lambda * (C * G1);
		const Vec3d nvec = R0.transpose() * (r1 - r0) / state.h;
		const Vec3d R0tDr = R0.transpose() * (r1 - r0);
		const Vec3d Ctk0 = Ct * k0;
		const Vec3d Atk0 = At * k0;
		const Vec3d Atmvec = At * mvec;
		const Vec3d Atnvec = At * nvec;
		const double invH = 1.0 / state.h;
		const Eigen::Index sectionBase = static_cast<Eigen::Index>(state.section * 6);
		const Vec3d zero = Vec3d::Zero();
		Mat12x B = Mat12x::Zero(12, 2 * prefixRows);

		const auto setCurrentSectionDirection = [&](const Eigen::Index local, Vec3d &dk, Vec3d &dG) {
			dk.setZero();
			dG.setZero();
			const Eigen::Index offset = local - sectionBase;
			if (offset >= 0 && offset < 3)
				dk[static_cast<int>(offset)] = 1.0;
			else if (offset >= 3 && offset < 6)
				dG[static_cast<int>(offset - 3)] = 1.0;
		};

		const auto fillColumn = [&](const Eigen::Index col,
									const Vec3d &omega0,
									const Vec3d &rho0,
									const Vec3d &omega1,
									const Vec3d &rho1,
									const Vec3d &dk0,
									const Vec3d &dG0,
									const Vec3d &dk1,
									const Vec3d &dG1) {
			const Vec3d c = omega1 - Ct * omega0;
			const Vec3d dtheta = P * c;
				const Vec3d lambdaDtheta = state.lambda * dtheta;
				Vec3d eta = Vec3d::Zero();
				if (!isExactlyZero(lambdaDtheta))
					eta.noalias() = Jlam * lambdaDtheta;
				const Mat3d dP = dRightJacobianInvSO3Cached(dPCache, dtheta);
				const Mat3d dJlam = dRightJacobianSO3Cached(dJlamCache, lambdaDtheta);
				const Vec3d dRelKappa = dk1 + c.cross(Ctk0) - Ct * dk0;

				const Vec3d deltaKappa1 = -eta.cross(Atk0)
										+ At * dk0
										+ state.lambda
										* (dJlam * relKappaTheta
										   + Jlam * (dP * relKappa + P * dRelKappa));
			const Vec3d dm = (1.0 - state.lambda) * dG0
							+ state.lambda * (C * c.cross(G1) + C * dG1);
			const Vec3d deltaGamma1 = -eta.cross(Atmvec) + At * dm;
			const Vec3d deltaKappa2 = invH * dtheta;
			const Vec3d dn = invH * (-omega0.cross(R0tDr) + C * rho1 - rho0);
			const Vec3d deltaGamma2 = -eta.cross(Atnvec) + At * dn;

			B.col(col) << deltaKappa1, deltaGamma1, deltaKappa2, deltaGamma2;
		};

		for (Eigen::Index j = 0; j < prefixRows; ++j) {
			const Vec3d omega0 = z0.zeta.template block<1, 3>(j, 0).transpose();
			const Vec3d rho0 = z0.zeta.template block<1, 3>(j, 3).transpose();
			Vec3d dk0;
			Vec3d dG0;
			setCurrentSectionDirection(j, dk0, dG0);
			fillColumn(j, omega0, rho0, zero, zero, dk0, dG0, zero, zero);
		}

		for (Eigen::Index j = 0; j < prefixRows; ++j) {
			const Vec3d omega1 = z1.zeta.template block<1, 3>(j, 0).transpose();
			const Vec3d rho1 = z1.zeta.template block<1, 3>(j, 3).transpose();
			Vec3d dk1;
			Vec3d dG1;
			setCurrentSectionDirection(j, dk1, dG1);
			fillColumn(prefixRows + j, zero, zero, omega1, rho1, zero, zero, dk1, dG1);
		}
		(void)starts;
		return B;
	}

	Cache buildCacheFirst(const std::vector<std::vector<Vec6d>> &q,
						  const std::vector<std::vector<Transform>> &starts,
						  const GaussPoint &gp,
						  const ShellState &state,
						  const StripAssemblyContext &context,
						  const Vec12d &S) const
	{
		const Eigen::Index m = context.m;
		const ZetaFirst d0 = zetaTaylor1LocalAtGauss(
				q, state.leftRod, gp, context.activePos, m, context.taylorLeft.first);
		const ZetaFirst d1 = zetaTaylor1LocalAtGauss(
				q, state.rightRod, gp, context.activePos, m, context.taylorRight.first);

		Cache cache;
		cache.S = S;
		cache.zeta = (1.0 - state.lambda) * d0.zeta + state.lambda * d1.zeta;
		const MatX6d dzetaDx1 = (1.0 - state.lambda) * d0.dzetaDs + state.lambda * d1.dzetaDs;
		const MatX6d dzetaDx2 = (d1.zeta - d0.zeta) / state.h;
		cache.Axi1 = adSE3(state.xi1);
		cache.Axi2 = adSE3(state.xi2);
		cache.Bzeta = Mat12x::Zero(12, m);
		cache.Bzeta.topRows(6) = (dzetaDx1 + cache.zeta * cache.Axi1.transpose()).transpose();
		cache.Bzeta.bottomRows(6) = (dzetaDx2 + cache.zeta * cache.Axi2.transpose()).transpose();
		(void)starts;
		return cache;
	}

	Cache buildCacheFirst(const ModalSectionStrains &q,
						  const std::vector<std::vector<Transform>> &starts,
						  const GaussPoint &gp,
						  const ShellState &state,
						  const StripAssemblyContext &context,
						  const Vec12d &S) const
	{
		const Eigen::Index m = context.m;
		const ZetaFirst d0 = zetaTaylor1LocalAtGauss(
				q, state.leftRod, gp, context.activePos, m, context.taylorLeft.first);
		const ZetaFirst d1 = zetaTaylor1LocalAtGauss(
				q, state.rightRod, gp, context.activePos, m, context.taylorRight.first);

		Cache cache;
		cache.S = S;
		cache.zeta = (1.0 - state.lambda) * d0.zeta + state.lambda * d1.zeta;
		const MatX6d dzetaDx1 = (1.0 - state.lambda) * d0.dzetaDs + state.lambda * d1.dzetaDs;
		const MatX6d dzetaDx2 = (d1.zeta - d0.zeta) / state.h;
		cache.Axi1 = adSE3(state.xi1);
		cache.Axi2 = adSE3(state.xi2);
		cache.Bzeta = Mat12x::Zero(12, m);
		cache.Bzeta.topRows(6) = (dzetaDx1 + cache.zeta * cache.Axi1.transpose()).transpose();
		cache.Bzeta.bottomRows(6) = (dzetaDx2 + cache.zeta * cache.Axi2.transpose()).transpose();
		(void)starts;
		return cache;
	}

	Cache buildCacheSecond(const std::vector<std::vector<Vec6d>> &q,
						   const std::vector<std::vector<Transform>> &starts,
						   const ExactPointCache &exactPointSteps,
						   const GaussPoint &gp,
						   const ShellState &state,
						   const StripAssemblyContext &context,
						   const Vec12d &S) const
	{
		Cache cache;
		cache.S = S;
		const Eigen::Index prefixRows = static_cast<Eigen::Index>(6 * (gp.section + 1));
		const SecondTrace &leftSecond = context.leftCompact
											? context.leftCompact->second
											: context.secondCompactLeft;
		const SecondTrace &rightSecond = context.rightCompact
											 ? context.rightCompact->second
											 : context.secondCompactRight;
		ZetaSecond d0 = zetaTaylor1SecondCompactAtGauss(
				q, state.leftRod, gp, prefixRows, leftSecond);
		ZetaSecond d1 = zetaTaylor1SecondCompactAtGauss(
				q, state.rightRod, gp, prefixRows, rightSecond);
		cache.compactRows = prefixRows;
		cache.Bpcs = jacobianXiAnalyticCompact(q, starts, exactPointSteps, gp, state, context, prefixRows);
		cache.Axi1 = adSE3(state.xi1);
		cache.Axi2 = adSE3(state.xi2);
		const double leftScale = 1.0 - state.lambda;
		const double rightScale = state.lambda;
		const double invH = 1.0 / state.h;
		cache.compactLeftScale = leftScale;
		cache.compactRightScale = rightScale;
		cache.compactInvH = invH;
		const Mat6d Axi1T = cache.Axi1.transpose();
		const Mat6d Axi2T = cache.Axi2.transpose();
		cache.compactZetaLeft = leftScale * d0.zeta;
		cache.compactZetaRight = rightScale * d1.zeta;
		cache.compactBzeta1Left = leftScale * d0.dzetaDs;
		cache.compactBzeta1Left.noalias() += cache.compactZetaLeft * Axi1T;
		cache.compactBzeta1Right = rightScale * d1.dzetaDs;
		cache.compactBzeta1Right.noalias() += cache.compactZetaRight * Axi1T;
		cache.compactBzeta2Left = -invH * d0.zeta;
		cache.compactBzeta2Left.noalias() += cache.compactZetaLeft * Axi2T;
		cache.compactBzeta2Right = invH * d1.zeta;
		cache.compactBzeta2Right.noalias() += cache.compactZetaRight * Axi2T;

		cache.compactZLeft = std::move(d0.Z);
		cache.compactZRight = std::move(d1.Z);
		cache.compactDZdx1Left = std::move(d0.dZDs);
		cache.compactDZdx1Right = std::move(d1.dZDs);
		return cache;
	}

	Cache buildCacheSecond(const ModalSectionStrains &q,
						   const std::vector<std::vector<Transform>> &starts,
						   const GaussPoint &gp,
						   const ShellState &state,
						   const StripAssemblyContext &context,
						   const Vec12d &S) const
	{
		SOFA_UNUSED(starts);
		const Eigen::Index m = context.m;
		const ZetaSecond d0 = zetaTaylor1SecondLocalAtGauss(
				q, state.leftRod, gp, context.activePos, m, context.secondLeft);
		const ZetaSecond d1 = zetaTaylor1SecondLocalAtGauss(
				q, state.rightRod, gp, context.activePos, m, context.secondRight);

		Cache cache;
		cache.S = S;
		cache.zeta = (1.0 - state.lambda) * d0.zeta + state.lambda * d1.zeta;
		const MatX6d dzetaDx1 = (1.0 - state.lambda) * d0.dzetaDs + state.lambda * d1.dzetaDs;
		const MatX6d dzetaDx2 = (d1.zeta - d0.zeta) / state.h;
		cache.Axi1 = adSE3(state.xi1);
		cache.Axi2 = adSE3(state.xi2);
		cache.Bzeta = Mat12x::Zero(12, m);
		cache.Bzeta.topRows(6) = (dzetaDx1 + cache.zeta * cache.Axi1.transpose()).transpose();
		cache.Bzeta.bottomRows(6) = (dzetaDx2 + cache.zeta * cache.Axi2.transpose()).transpose();
		cache.Bpcs = jacobianXiAnalyticLocal(q, starts, gp, state, context);
		cache.Z = tensorAffine(d0.Z, d1.Z, state.lambda, state.h, false);
		cache.dZdx1 = tensorAffine(d0.dZDs, d1.dZDs, state.lambda, state.h, false);
		cache.dZdx2 = tensorAffine(d0.Z, d1.Z, state.lambda, state.h, true);
		return cache;
	}

	Tensor6 tensorAffine(const Tensor6 &a, const Tensor6 &b, const double lambda, const double h, const bool derivativeY) const
	{
		const Eigen::Index n = a.a[0].rows();
		Tensor6 out = Tensor6::zero(n);
		for (int i = 0; i < 6; ++i) {
			if (derivativeY)
				out.a[i] = (b.a[i] - a.a[i]) / h;
			else
				out.a[i] = (1.0 - lambda) * a.a[i] + lambda * b.a[i];
		}
		return out;
	}

	Tensor6 tensorAffineCompact(const Tensor6 &leftTensor,
								const Tensor6 &rightTensor,
								const double lambda,
								const double h,
								const bool derivativeY,
								const Eigen::Index prefixRows) const
	{
		const Eigen::Index r = rodDofCount();
		Tensor6 out = Tensor6::zero(2 * prefixRows);
		for (int i = 0; i < 6; ++i) {
			if (derivativeY) {
				out.a[i].topLeftCorner(prefixRows, prefixRows).noalias() =
						-leftTensor.a[i].block(0, 0, prefixRows, prefixRows) / h;
				out.a[i].bottomRightCorner(prefixRows, prefixRows).noalias() =
						rightTensor.a[i].block(r, r, prefixRows, prefixRows) / h;
			} else {
				out.a[i].topLeftCorner(prefixRows, prefixRows).noalias() =
						(1.0 - lambda) * leftTensor.a[i].block(0, 0, prefixRows, prefixRows);
				out.a[i].bottomRightCorner(prefixRows, prefixRows).noalias() =
						lambda * rightTensor.a[i].block(r, r, prefixRows, prefixRows);
			}
		}
		return out;
	}

	Vec6d compactSectionDirection(const Eigen::Index row,
								  const unsigned int section,
								  const Eigen::Index prefixRows) const
	{
		Vec6d out = Vec6d::Zero();
		const Eigen::Index base = static_cast<Eigen::Index>(section * coeffCount() * 6);
		const Eigen::Index local = row >= prefixRows ? row - prefixRows : row;
		if (local >= base && local < base + 6)
			out[static_cast<int>(local - base)] = 1.0;
		return out;
	}

	Vec6d compactModalDirection(const Eigen::Index row,
								const unsigned int section,
								const unsigned int coefficient,
								const Eigen::Index prefixRows) const
	{
		Vec6d out = Vec6d::Zero();
		const Eigen::Index base = static_cast<Eigen::Index>((section * coeffCount() + coefficient) * 6);
		const Eigen::Index local = row >= prefixRows ? row - prefixRows : row;
		if (local >= base && local < base + 6)
			out[static_cast<int>(local - base)] = 1.0;
		return out;
	}

	void addForceOnly(AssemblyResult &result, const double weight, const std::vector<int> &active, const Cache &cache) const
	{
		const Eigen::VectorXd fLocal = weight * cache.Bzeta.transpose() * cache.S;
		for (Eigen::Index i = 0; i < fLocal.size(); ++i)
			result.force[active[static_cast<std::size_t>(i)]] += fLocal[i];
	}

	void addLocalTangentToBlocks(TangentBlocks &blocks,
								 const StripAssemblyContext &context,
								 const MatXd &Klocal) const
	{
		if (Klocal.rows() != context.m || Klocal.cols() != context.m)
			return;
		const Eigen::Index p = context.m / 2;
		if (p <= 0 || 2 * p != context.m)
			return;
		blocks.self[context.leftRod].topLeftCorner(p, p).noalias() += Klocal.block(0, 0, p, p);
		blocks.self[context.rightRod].topLeftCorner(p, p).noalias() += Klocal.block(p, p, p, p);
		blocks.crossLR[context.strip].topLeftCorner(p, p).noalias() += Klocal.block(0, p, p, p);
		blocks.crossRL[context.strip].topLeftCorner(p, p).noalias() += Klocal.block(p, 0, p, p);
	}

	void addCompactForce(AssemblyResult &result,
						 const double weight,
						 const StripAssemblyContext &context,
						 const Cache &cache) const
	{
		const Eigen::Index p = cache.compactRows;
		const Eigen::Index r = rodDofCount();
		const Vec6d S1 = cache.S.template segment<6>(0);
		const Vec6d S2 = cache.S.template segment<6>(6);
		Eigen::VectorXd fLeft(p);
		Eigen::VectorXd fRight(p);
		fLeft.noalias() = cache.compactBzeta1Left * S1;
		fLeft.noalias() += cache.compactBzeta2Left * S2;
		fRight.noalias() = cache.compactBzeta1Right * S1;
		fRight.noalias() += cache.compactBzeta2Right * S2;
		fLeft *= weight;
		fRight *= weight;
		const Eigen::Index leftBase = static_cast<Eigen::Index>(context.leftRod) * r;
		const Eigen::Index rightBase = static_cast<Eigen::Index>(context.rightRod) * r;
		for (Eigen::Index i = 0; i < p; ++i) {
			result.force[leftBase + i] += fLeft[i];
			result.force[rightBase + i] += fRight[i];
		}
	}

	void addCompactTangentToBlocks(TangentBlocks &blocks,
								   const StripAssemblyContext &context,
								   const MatXd &Klocal,
								   const Eigen::Index prefixRows) const
	{
		if (Klocal.rows() != 2 * prefixRows || Klocal.cols() != 2 * prefixRows)
			return;
		blocks.self[context.leftRod].topLeftCorner(prefixRows, prefixRows).noalias() +=
				Klocal.block(0, 0, prefixRows, prefixRows);
		blocks.self[context.rightRod].topLeftCorner(prefixRows, prefixRows).noalias() +=
				Klocal.block(prefixRows, prefixRows, prefixRows, prefixRows);
		blocks.crossLR[context.strip].topLeftCorner(prefixRows, prefixRows).noalias() +=
				Klocal.block(0, prefixRows, prefixRows, prefixRows);
		blocks.crossRL[context.strip].topLeftCorner(prefixRows, prefixRows).noalias() +=
				Klocal.block(prefixRows, 0, prefixRows, prefixRows);
	}

	void addCompactTangentToDense(MatXd &K,
								  const StripAssemblyContext &context,
								  const MatXd &Klocal,
								  const Eigen::Index prefixRows) const
	{
		const Eigen::Index r = rodDofCount();
		const Eigen::Index leftBase = static_cast<Eigen::Index>(context.leftRod) * r;
		const Eigen::Index rightBase = static_cast<Eigen::Index>(context.rightRod) * r;
		K.block(leftBase, leftBase, prefixRows, prefixRows).noalias() +=
				Klocal.block(0, 0, prefixRows, prefixRows);
		K.block(rightBase, rightBase, prefixRows, prefixRows).noalias() +=
				Klocal.block(prefixRows, prefixRows, prefixRows, prefixRows);
		K.block(leftBase, rightBase, prefixRows, prefixRows).noalias() +=
				Klocal.block(0, prefixRows, prefixRows, prefixRows);
		K.block(rightBase, leftBase, prefixRows, prefixRows).noalias() +=
				Klocal.block(prefixRows, 0, prefixRows, prefixRows);
	}

	void addCompactMaterialTangentToBlocks(TangentBlocks &blocks,
										   const StripAssemblyContext &context,
										   const Cache &cache,
										   const double weight) const
	{
		const Eigen::Index p = cache.compactRows;
		const Mat12x HBpcs = cache.materialH * cache.Bpcs;
		auto H1L = HBpcs.topRows(6).leftCols(p);
		auto H2L = HBpcs.bottomRows(6).leftCols(p);
		auto H1R = HBpcs.topRows(6).rightCols(p);
		auto H2R = HBpcs.bottomRows(6).rightCols(p);
		auto LL = blocks.self[context.leftRod].topLeftCorner(p, p);
		auto RR = blocks.self[context.rightRod].topLeftCorner(p, p);
		auto LR = blocks.crossLR[context.strip].topLeftCorner(p, p);
		auto RL = blocks.crossRL[context.strip].topLeftCorner(p, p);

		LL.noalias() += weight * cache.compactBzeta1Left * H1L;
		LL.noalias() += weight * cache.compactBzeta2Left * H2L;
		LR.noalias() += weight * cache.compactBzeta1Left * H1R;
		LR.noalias() += weight * cache.compactBzeta2Left * H2R;
		RL.noalias() += weight * cache.compactBzeta1Right * H1L;
		RL.noalias() += weight * cache.compactBzeta2Right * H2L;
		RR.noalias() += weight * cache.compactBzeta1Right * H1R;
		RR.noalias() += weight * cache.compactBzeta2Right * H2R;
	}

	void addCompactGeometricTangentToBlocks(TangentBlocks &blocks,
											const StripAssemblyContext &context,
											const Cache &cache,
											const double weight) const
	{
		const Eigen::Index p = cache.compactRows;
		auto LL = blocks.self[context.leftRod].topLeftCorner(p, p);
		auto RR = blocks.self[context.rightRod].topLeftCorner(p, p);
		auto LR = blocks.crossLR[context.strip].topLeftCorner(p, p);
		auto RL = blocks.crossRL[context.strip].topLeftCorner(p, p);
		const Vec6d S1 = cache.S.template segment<6>(0);
		const Vec6d S2 = cache.S.template segment<6>(6);
		const Vec6d A1tS1 = cache.Axi1.transpose() * S1;
		const Vec6d A2tS2 = cache.Axi2.transpose() * S2;

		for (int a = 0; a < 6; ++a) {
			const double zScale = A1tS1[a] + A2tS2[a];
			const double leftDScale = cache.compactLeftScale * S1[a];
			const double leftZScale = cache.compactLeftScale * zScale - cache.compactInvH * S2[a];
			const double rightDScale = cache.compactRightScale * S1[a];
			const double rightZScale = cache.compactRightScale * zScale + cache.compactInvH * S2[a];
				LL.noalias() += (weight * leftDScale) * cache.compactDZdx1Left.a[a];
				LL.noalias() += (weight * leftZScale) * cache.compactZLeft.a[a];
				RR.noalias() += (weight * rightDScale) * cache.compactDZdx1Right.a[a];
				RR.noalias() += (weight * rightZScale) * cache.compactZRight.a[a];
			}

		const Vec3d S1a = S1.template segment<3>(0);
		const Vec3d S1b = S1.template segment<3>(3);
		const Vec3d S2a = S2.template segment<3>(0);
		const Vec3d S2b = S2.template segment<3>(3);
		MatX6d adjLeft(p, 6);
		MatX6d adjRight(p, 6);
		const auto fillAdj = [&](MatX6d &adj, const Eigen::Index colOffset) {
			for (Eigen::Index j = 0; j < p; ++j) {
				const Eigen::Index col = colOffset + j;
				const Vec3d w1 = cache.Bpcs.template block<3, 1>(0, col);
				const Vec3d v1 = cache.Bpcs.template block<3, 1>(3, col);
				const Vec3d w2 = cache.Bpcs.template block<3, 1>(6, col);
				const Vec3d v2 = cache.Bpcs.template block<3, 1>(9, col);
				adj.template block<1, 3>(j, 0) =
						(S1a.cross(w1) + S1b.cross(v1) + S2a.cross(w2) + S2b.cross(v2)).transpose();
				adj.template block<1, 3>(j, 3) =
						(S1b.cross(w1) + S2b.cross(w2)).transpose();
			}
		};
		fillAdj(adjLeft, 0);
		fillAdj(adjRight, p);
		LL.noalias() += weight * cache.compactZetaLeft * adjLeft.transpose();
		LR.noalias() += weight * cache.compactZetaLeft * adjRight.transpose();
		RL.noalias() += weight * cache.compactZetaRight * adjLeft.transpose();
		RR.noalias() += weight * cache.compactZetaRight * adjRight.transpose();
	}

	void addCompactForceAndTangentToBlocks(AssemblyResult &result,
										   const double weight,
										   const StripAssemblyContext &context,
										   const Cache &cache,
										   const bool needGeometric) const
	{
		addCompactForce(result, weight, context, cache);
		addCompactMaterialTangentToBlocks(*result.tangentBlocks, context, cache, weight);
		if (needGeometric)
			addCompactGeometricTangentToBlocks(*result.tangentBlocks, context, cache, weight);
	}

	MatXd compactMaterialTangentDense(const Cache &cache, const double weight) const
	{
		const Eigen::Index p = cache.compactRows;
		const Mat12x HBpcs = cache.materialH * cache.Bpcs;
		MatXd out = MatXd::Zero(2 * p, 2 * p);
		auto H1L = HBpcs.topRows(6).leftCols(p);
		auto H2L = HBpcs.bottomRows(6).leftCols(p);
		auto H1R = HBpcs.topRows(6).rightCols(p);
		auto H2R = HBpcs.bottomRows(6).rightCols(p);
		auto LL = out.topLeftCorner(p, p);
		auto LR = out.topRightCorner(p, p);
		auto RL = out.bottomLeftCorner(p, p);
		auto RR = out.bottomRightCorner(p, p);
		LL.noalias() += weight * cache.compactBzeta1Left * H1L;
		LL.noalias() += weight * cache.compactBzeta2Left * H2L;
		LR.noalias() += weight * cache.compactBzeta1Left * H1R;
		LR.noalias() += weight * cache.compactBzeta2Left * H2R;
		RL.noalias() += weight * cache.compactBzeta1Right * H1L;
		RL.noalias() += weight * cache.compactBzeta2Right * H2L;
		RR.noalias() += weight * cache.compactBzeta1Right * H1R;
		RR.noalias() += weight * cache.compactBzeta2Right * H2R;
		return out;
	}

	void addForceAndTangent(AssemblyResult &result,
							const double weight,
							const StripAssemblyContext &context,
							const Cache &cache,
							const bool needGeometric) const
	{
		if (cache.compactRows > 0 && result.tangentBlocks) {
			addCompactForceAndTangentToBlocks(result, weight, context, cache, needGeometric);
			return;
		}
		if (cache.compactRows > 0)
			addCompactForce(result, weight, context, cache);
		else
			addForceOnly(result, weight, context.active, cache);
		if (cache.compactRows > 0) {
			MatXd Klocal = compactMaterialTangentDense(cache, weight);
			if (needGeometric)
				Klocal += weight * kgeoFromCompactCache(cache);
			addCompactTangentToDense(result.tangent, context, Klocal, cache.compactRows);
			return;
		}
		const Mat12x HBpcs = cache.materialH * cache.Bpcs;
		MatXd Klocal(cache.Bzeta.cols(), cache.Bpcs.cols());
		Klocal.noalias() = cache.Bzeta.transpose() * HBpcs;
		Klocal *= weight;
		if (needGeometric)
			Klocal += weight * kgeoFromCache(cache);
		if (cache.compactRows > 0) {
			if (result.tangentBlocks)
				addCompactTangentToBlocks(*result.tangentBlocks, context, Klocal, cache.compactRows);
			else
				addCompactTangentToDense(result.tangent, context, Klocal, cache.compactRows);
			return;
		}
		if (result.tangentBlocks) {
			addLocalTangentToBlocks(*result.tangentBlocks, context, Klocal);
			return;
		}
		for (Eigen::Index i = 0; i < Klocal.rows(); ++i)
			for (Eigen::Index j = 0; j < Klocal.cols(); ++j)
				result.tangent(context.active[static_cast<std::size_t>(i)], context.active[static_cast<std::size_t>(j)]) += Klocal(i, j);
	}

	MatXd kgeoFromCompactCache(const Cache &cache) const
	{
		const Eigen::Index p = cache.compactRows;
		MatXd out = MatXd::Zero(2 * p, 2 * p);
		const Vec6d S1 = cache.S.template segment<6>(0);
		const Vec6d S2 = cache.S.template segment<6>(6);
		const Vec6d A1tS1 = cache.Axi1.transpose() * S1;
		const Vec6d A2tS2 = cache.Axi2.transpose() * S2;
		auto outLL = out.topLeftCorner(p, p);
		auto outRR = out.bottomRightCorner(p, p);

		for (int a = 0; a < 6; ++a) {
			const double zScale = A1tS1[a] + A2tS2[a];
			const double leftDScale = cache.compactLeftScale * S1[a];
			const double leftZScale = cache.compactLeftScale * zScale - cache.compactInvH * S2[a];
			const double rightDScale = cache.compactRightScale * S1[a];
			const double rightZScale = cache.compactRightScale * zScale + cache.compactInvH * S2[a];
			outLL.noalias() += leftDScale * cache.compactDZdx1Left.a[a]
							  + leftZScale * cache.compactZLeft.a[a];
			outRR.noalias() += rightDScale * cache.compactDZdx1Right.a[a]
							  + rightZScale * cache.compactZRight.a[a];
		}

		const Vec3d S1a = S1.template segment<3>(0);
		const Vec3d S1b = S1.template segment<3>(3);
		const Vec3d S2a = S2.template segment<3>(0);
		const Vec3d S2b = S2.template segment<3>(3);
		MatX6d adjLeft(p, 6);
		MatX6d adjRight(p, 6);
		const auto fillAdj = [&](MatX6d &adj, const Eigen::Index colOffset) {
			for (Eigen::Index j = 0; j < p; ++j) {
				const Eigen::Index col = colOffset + j;
				const Vec3d w1 = cache.Bpcs.template block<3, 1>(0, col);
				const Vec3d v1 = cache.Bpcs.template block<3, 1>(3, col);
				const Vec3d w2 = cache.Bpcs.template block<3, 1>(6, col);
				const Vec3d v2 = cache.Bpcs.template block<3, 1>(9, col);
				adj.template block<1, 3>(j, 0) =
						(S1a.cross(w1) + S1b.cross(v1) + S2a.cross(w2) + S2b.cross(v2)).transpose();
				adj.template block<1, 3>(j, 3) =
						(S1b.cross(w1) + S2b.cross(w2)).transpose();
			}
		};
		fillAdj(adjLeft, 0);
		fillAdj(adjRight, p);
		out.topLeftCorner(p, p).noalias() += cache.compactZetaLeft * adjLeft.transpose();
		out.topRightCorner(p, p).noalias() += cache.compactZetaLeft * adjRight.transpose();
		out.bottomLeftCorner(p, p).noalias() += cache.compactZetaRight * adjLeft.transpose();
		out.bottomRightCorner(p, p).noalias() += cache.compactZetaRight * adjRight.transpose();
		return out;
	}

	MatXd kgeoFromCache(const Cache &cache) const
	{
		if (cache.compactRows > 0)
			return kgeoFromCompactCache(cache);

		const Eigen::Index m = cache.zeta.rows();
		MatXd out = MatXd::Zero(m, m);
		const Vec6d S1 = cache.S.template segment<6>(0);
		const Vec6d S2 = cache.S.template segment<6>(6);
		const Vec6d A1tS1 = cache.Axi1.transpose() * S1;
		const Vec6d A2tS2 = cache.Axi2.transpose() * S2;

		for (int a = 0; a < 6; ++a) {
			out.noalias() += S1[a] * cache.dZdx1.a[a];
			out.noalias() += S2[a] * cache.dZdx2.a[a];
			out.noalias() += (A1tS1[a] + A2tS2[a]) * cache.Z.a[a];
		}

		MatX6d adjB(m, 6);
		for (Eigen::Index j = 0; j < m; ++j) {
			const Vec6d b1 = cache.Bpcs.template block<6, 1>(0, j);
			const Vec6d b2 = cache.Bpcs.template block<6, 1>(6, j);
			adjB.row(j) = (adTVector(b1, S1) + adTVector(b2, S2)).transpose();
		}
		out.noalias() += cache.zeta * adjB.transpose();
		return out;
	}
};

template<typename DataTypes>
ShellHookeLawForceField<DataTypes>::ShellHookeLawForceField()
	: d_nRods(initData(&d_nRods, 6u, "nRods", "Number of Cosserat rods around the cylindrical shell."))
	, d_nSections(initData(&d_nSections, 3u, "nSections", "Number of PCS sections per rod."))
	, d_axialStrainOrder(initData(&d_axialStrainOrder, 0u, "axialStrainOrder",
								  "Native high-order axial strain order. 0 is current constant PCS; 1/2 reserve modal a1/a2 DOFs."))
	, d_length(initData(&d_length, Real(1.0), "length", "Cylinder length."))
	, d_radius(initData(&d_radius, Real(0.05), "radius", "Cylinder radius used when geometryMode='cylinder'."))
	, d_geometryMode(initData(&d_geometryMode, std::string("cylinder"), "geometryMode",
							  "Base geometry: 'cylinder', 'plate', or 'custom'. Custom uses basePositions."))
	, d_width(initData(&d_width, Real(0.10), "width", "Plate width used when geometryMode='plate'."))
	, d_basePositions(initData(&d_basePositions, "basePositions",
							   "Optional flat list [x0,y0,z0,x1,y1,z1,...] overriding generated rod base positions."))
	, d_closed(initData(&d_closed, true, "closed", "Use periodic closing strip between last and first rod."))
	, d_youngModulus(initData(&d_youngModulus, Real(2.0e4), "youngModulus", "Shell Young modulus."))
	, d_poissonRatio(initData(&d_poissonRatio, Real(0.30), "poissonRatio", "Shell Poisson ratio."))
	, d_shellThickness(initData(&d_shellThickness, Real(0.01), "shellThickness", "Shell thickness."))
	, d_shearCorrection(initData(&d_shearCorrection, Real(5.0 / 6.0), "shearCorrection", "Transverse shear correction alpha_s."))
	, d_drillingCorrection(initData(&d_drillingCorrection, Real(0.70), "drillingCorrection", "Drilling correction alpha_t."))
	, d_useGeometricStiffness(initData(&d_useGeometricStiffness, true, "useGeometricStiffness",
									   "Assemble the Python Kgeo terms in addDForce."))
	, d_cacheTangentOnForce(initData(&d_cacheTangentOnForce, false, "cacheTangentOnForce",
									 "In addForce, also assemble and cache the exact tangent for reuse by implicit solvers."))
	, d_parallelAssembly(initData(&d_parallelAssembly, false, "parallelAssembly",
								  "Parallelize exact nonlinear Gauss-point assembly with per-task local reductions."))
	, d_parallelAssemblyThreads(initData(&d_parallelAssemblyThreads, 0u, "parallelAssemblyThreads",
										 "Number of worker tasks for parallelAssembly. 0 uses hardware threads capped at 8."))
		, d_parallelAssemblyMinGaussPoints(initData(&d_parallelAssemblyMinGaussPoints, 64u, "parallelAssemblyMinGaussPoints",
													"Minimum number of Gauss points before parallelAssembly is used."))
			, d_useLinearizedStiffness(initData(&d_useLinearizedStiffness, false, "useLinearizedStiffness",
												"Use the first-order shell stiffness linearized at the reference q."))
			, d_useUpdatedLinearization(initData(&d_useUpdatedLinearization, false, "useUpdatedLinearization",
												 "Use a first-order Taylor expansion around a refreshed current q center instead of the reference q."))
			, d_updatedLinearizationRefreshSteps(initData(&d_updatedLinearizationRefreshSteps, 1u, "updatedLinearizationRefreshSteps",
														  "Number of distinct position updates before refreshing the updated Taylor expansion center."))
		, d_updatedLinearizationRefreshThreshold(initData(&d_updatedLinearizationRefreshThreshold, Real(0.0), "updatedLinearizationRefreshThreshold",
														  "Refresh updated Taylor expansion center when max abs q change exceeds this value. 0 disables the threshold."))
		, d_enableDiagnostics(initData(&d_enableDiagnostics, false, "enableDiagnostics",
										"Store the last assembled residual/tangent/energy for Python validation."))
	, d_lastDofCount(initData(&d_lastDofCount, 0u, "lastDofCount",
							   "Number of scalar generalized coordinates in the last shell shell diagnostic assembly."))
	, d_lastEnergy(initData(&d_lastEnergy, Real(0.0), "lastEnergy",
							 "Last assembled shell shell strain energy."))
	, d_lastInternalResidual(initData(&d_lastInternalResidual, "lastInternalResidual",
									  "Last positive Python-sign internal residual f_int before SOFA force sign conversion."))
	, d_lastTangentMatrix(initData(&d_lastTangentMatrix, "lastTangentMatrix",
								   "Last positive Python-sign internal tangent flattened row-major."))
	, m_impl(std::make_unique<Impl>())
{
}

template<typename DataTypes>
ShellHookeLawForceField<DataTypes>::~ShellHookeLawForceField() = default;

template<typename DataTypes>
void ShellHookeLawForceField<DataTypes>::init()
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
	const std::size_t expectedEntries = static_cast<std::size_t>(d_nRods.getValue())
									  * d_nSections.getValue()
									  * (std::min(2u, d_axialStrainOrder.getValue()) + 1u);
	m_impl->buildReference(rest.size() == expectedEntries ? rest : pos);
	if (d_enableDiagnostics.getValue() && pos.size() == expectedEntries) {
		const bool diagnosticTangent = true;
		const AssemblyResult &assembled = m_impl->assembleCached(pos, diagnosticTangent, diagnosticTangent && d_useGeometricStiffness.getValue());
		d_lastDofCount.setValue(static_cast<unsigned int>(assembled.force.size()));
		d_lastEnergy.setValue(static_cast<Real>(assembled.energy));
		writeVectorData(d_lastInternalResidual, assembled.force);
		if (diagnosticTangent) {
			const MatXd K = m_impl->denseTangentOf(assembled);
			writeMatrixData(d_lastTangentMatrix, K);
		}
	}
}

template<typename DataTypes>
void ShellHookeLawForceField<DataTypes>::reinit()
{
	m_impl->configure(*this);
	const auto *state = this->getMState();
	if (!state)
		return;
	const auto &rest = state->read(sofa::core::vec_id::read_access::restPosition)->getValue();
	const auto &pos = state->read(sofa::core::vec_id::read_access::position)->getValue();
	const std::size_t expectedEntries = static_cast<std::size_t>(d_nRods.getValue())
									  * d_nSections.getValue()
									  * (std::min(2u, d_axialStrainOrder.getValue()) + 1u);
	m_impl->buildReference(rest.size() == expectedEntries ? rest : pos);
	if (d_enableDiagnostics.getValue() && pos.size() == expectedEntries) {
		const bool diagnosticTangent = true;
		const AssemblyResult &assembled = m_impl->assembleCached(pos, diagnosticTangent, diagnosticTangent && d_useGeometricStiffness.getValue());
		d_lastDofCount.setValue(static_cast<unsigned int>(assembled.force.size()));
		d_lastEnergy.setValue(static_cast<Real>(assembled.energy));
		writeVectorData(d_lastInternalResidual, assembled.force);
		if (diagnosticTangent) {
			const MatXd K = m_impl->denseTangentOf(assembled);
			writeMatrixData(d_lastTangentMatrix, K);
		}
	}
}

template<typename DataTypes>
void ShellHookeLawForceField<DataTypes>::addForce(const sofa::core::MechanicalParams *mparams,
														DataVecDeriv &d_f,
														const DataVecCoord &d_x,
														const DataVecDeriv &d_v)
{
	SOFA_UNUSED(mparams);
	SOFA_UNUSED(d_v);
	const VecCoord &x = d_x.getValue();
	const std::size_t expectedEntries = static_cast<std::size_t>(d_nRods.getValue())
									  * d_nSections.getValue()
									  * (std::min(2u, d_axialStrainOrder.getValue()) + 1u);
	if (x.size() != expectedEntries) {
		msg_error() << "shell shell state size must be nRods*nSections*(axialStrainOrder+1) Vec6 entries. Got "
					<< x.size() << ", expected " << expectedEntries << ".";
		return;
	}

	const bool precomputeTangent = d_cacheTangentOnForce.getValue();
	const AssemblyResult &assembled = m_impl->assembleCached(
			x, precomputeTangent, precomputeTangent && d_useGeometricStiffness.getValue());
	if (d_enableDiagnostics.getValue()) {
		d_lastDofCount.setValue(static_cast<unsigned int>(assembled.force.size()));
		d_lastEnergy.setValue(static_cast<Real>(assembled.energy));
		writeVectorData(d_lastInternalResidual, assembled.force);
	}
	VecDeriv &f = *d_f.beginEdit();
	f.resize(x.size());
	for (std::size_t i = 0; i < x.size(); ++i) {
		const Vec6d fi = assembled.force.template segment<6>(static_cast<Eigen::Index>(6 * i));
		vec6ToDerivSubtract(f[i], fi, 1.0);
	}
	d_f.endEdit();
}

template<typename DataTypes>
void ShellHookeLawForceField<DataTypes>::addDForce(const sofa::core::MechanicalParams *mparams,
														 DataVecDeriv &d_df,
														 const DataVecDeriv &d_dx)
{
	const auto *state = this->getMState();
	if (!state)
		return;
	const auto &x = state->read(sofa::core::vec_id::read_access::position)->getValue();
	const std::size_t expectedEntries = static_cast<std::size_t>(d_nRods.getValue())
									  * d_nSections.getValue()
									  * (std::min(2u, d_axialStrainOrder.getValue()) + 1u);
	if (x.size() != expectedEntries)
		return;

	const AssemblyResult &assembled = m_impl->assembleCached(x, true, d_useGeometricStiffness.getValue());
	if (d_enableDiagnostics.getValue()) {
		d_lastDofCount.setValue(static_cast<unsigned int>(assembled.force.size()));
		d_lastEnergy.setValue(static_cast<Real>(assembled.energy));
		writeVectorData(d_lastInternalResidual, assembled.force);
		const MatXd K = m_impl->denseTangentOf(assembled);
		writeMatrixData(d_lastTangentMatrix, K);
	}
	Eigen::VectorXd dx = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(6 * x.size()));
	const VecDeriv &sofaDx = d_dx.getValue();
	for (std::size_t i = 0; i < sofaDx.size() && i < x.size(); ++i)
		for (int c = 0; c < 6; ++c)
			dx[static_cast<Eigen::Index>(6 * i + c)] = sofaDx[i][c];

	const double kFactor = mparams ? mparams->kFactorIncludingRayleighDamping(this->rayleighStiffness.getValue()) : 1.0;
	const Eigen::VectorXd dfLocal = m_impl->multiplyTangent(assembled, dx);

	VecDeriv &df = *d_df.beginEdit();
	df.resize(x.size());
	for (std::size_t i = 0; i < x.size(); ++i) {
		const Vec6d dfi = dfLocal.template segment<6>(static_cast<Eigen::Index>(6 * i));
		vec6ToDerivSubtract(df[i], dfi, kFactor);
	}
	d_df.endEdit();
}

template<typename DataTypes>
void ShellHookeLawForceField<DataTypes>::addKToMatrix(
		const sofa::core::MechanicalParams *mparams,
		const sofa::core::behavior::MultiMatrixAccessor *matrix)
{
	if (!this->mstate || !matrix)
		return;
	const auto &x = this->mstate->read(sofa::core::vec_id::read_access::position)->getValue();
	const std::size_t expectedEntries = static_cast<std::size_t>(d_nRods.getValue())
									  * d_nSections.getValue()
									  * (std::min(2u, d_axialStrainOrder.getValue()) + 1u);
	if (x.size() != expectedEntries)
		return;

	const AssemblyResult &assembled = m_impl->assembleCached(x, true, d_useGeometricStiffness.getValue());
	if (d_enableDiagnostics.getValue()) {
		d_lastDofCount.setValue(static_cast<unsigned int>(assembled.force.size()));
		d_lastEnergy.setValue(static_cast<Real>(assembled.energy));
		writeVectorData(d_lastInternalResidual, assembled.force);
		const MatXd K = m_impl->denseTangentOf(assembled);
		writeMatrixData(d_lastTangentMatrix, K);
	}

	const auto mref = matrix->getMatrix(this->mstate);
	sofa::linearalgebra::BaseMatrix *mat = mref.matrix;
	if (!mat)
		return;
	const unsigned int offset = mref.offset;
	const double kFactor = mparams
								 ? mparams->kFactorIncludingRayleighDamping(-this->rayleighStiffness.getValue())
								 : 1.0;
	m_impl->addTangentToMatrix(mat, offset, -kFactor, assembled);
}

template<typename DataTypes>
double ShellHookeLawForceField<DataTypes>::getPotentialEnergy(const sofa::core::MechanicalParams *mparams,
																	const DataVecCoord &d_x) const
{
	SOFA_UNUSED(mparams);
	const VecCoord &x = d_x.getValue();
	const std::size_t expectedEntries = static_cast<std::size_t>(d_nRods.getValue())
									  * d_nSections.getValue()
									  * (std::min(2u, d_axialStrainOrder.getValue()) + 1u);
	if (x.size() != expectedEntries)
		return 0.0;
	return m_impl->assembleCached(x, false, false).energy;
}

template class SOFA_COSSERAT_API ShellHookeLawForceField<sofa::defaulttype::Vec6Types>;

} // namespace sofa::component::forcefield

namespace Cosserat {

void registerShellHookeLawForceField(sofa::core::ObjectFactory *factory)
{
	factory->registerObjects(
			sofa::core::ObjectRegistrationData(
					"Cosserat shell Hooke force field with Gauss Xi reference, Taylor1 zeta, Bpcs, Kmat and Kgeo.")
					.addAlias("RouteCShellHookeLawForceField")
					.add<sofa::component::forcefield::ShellHookeLawForceField<
							sofa::defaulttype::Vec6Types>>(true));
}

} // namespace Cosserat
