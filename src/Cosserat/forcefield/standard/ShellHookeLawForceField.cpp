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
#include <Cosserat/utils/ShellAssemblyCommon.h>
#include <Cosserat/utils/ShellKinematics.h>

#include <sofa/core/MechanicalParams.h>
#include <sofa/core/behavior/MultiMatrixAccessor.h>
#include <sofa/core/visual/VisualParams.h>
#include <sofa/core/ObjectFactory.h>
#include <sofa/helper/accessor.h>
#include <sofa/helper/visual/DrawTool.h>
#include <sofa/linearalgebra/BaseMatrix.h>
#include <sofa/type/RGBAColor.h>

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
using AdCache = std::vector<std::vector<Mat6d>>;
using RodState = Cosserat::shell::RodState;
using SectionStrains = Cosserat::shell::SectionStrains;
using StartPoses = Cosserat::shell::StartPoses;
using Tensor6 = Cosserat::shell::Tensor6;
using Transform = Cosserat::shell::Transform;
using Cosserat::shell::adjointExpSE3;
using Cosserat::shell::adSE3;
using Cosserat::shell::activeDofs;
using Cosserat::shell::activePositions;
using Cosserat::shell::addLocalDxiNT;
using Cosserat::shell::addMatrixToTensorColumn;
using Cosserat::shell::addSectionDxiNT;
using Cosserat::shell::coordToVec6;
using Cosserat::shell::findSection;
using Cosserat::shell::hat3;
using Cosserat::shell::localDxiRows;
using Cosserat::shell::matmulLast6;
using Cosserat::shell::multiply;
using Cosserat::shell::rightJacobianSE3;
using Cosserat::shell::rodStateAtSectionS;
using Cosserat::shell::se3Exp;
using Cosserat::shell::sectionLocalIndices;
using Cosserat::shell::so3Exp;
using Cosserat::shell::so3Log;
using Cosserat::shell::toSectionStrains;
using Cosserat::shell::vec6ToDerivSubtract;
using Cosserat::shell::writeMatrixData;
using Cosserat::shell::writeVectorData;

struct GaussPoint {
	unsigned int strip = 0;
	unsigned int section = 0;
	unsigned int axialPoint = 0;
	double x = 0.0;
	double s = 0.0;
	double alpha = 0.0;
	double y = 0.0;
	double h = 0.0;
	double lambda = 0.0;
	double weight = 0.0;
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

struct StripTopologyContext {
	unsigned int strip = 0;
	unsigned int leftRod = 0;
	unsigned int rightRod = 0;
	std::vector<int> active;
	std::vector<int> activePos;
	Eigen::Index m = 0;
	std::vector<std::array<int, 6>> leftSectionLocals;
	std::vector<std::array<int, 6>> rightSectionLocals;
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
	Eigen::VectorXd baseForce;
	MatXd qBaseTangent;
	MatXd baseQTangent;
	MatXd baseTangent;
	bool hasBaseTerms = false;
	double energy = 0.0;
	std::vector<double> cellEnergyDensity;
	std::vector<double> cellStrainNorm;
	std::vector<double> cellMeasure;
};

template<typename Real>
void writeWeightedAverageData(sofa::Data<sofa::type::vector<Real>> &data,
							  const std::vector<double> &weightedValues,
							  const std::vector<double> &measures)
{
	sofa::type::vector<Real> values;
	values.resize(weightedValues.size());
	for (std::size_t i = 0; i < weightedValues.size(); ++i) {
		const double measure = i < measures.size() ? measures[i] : 0.0;
		values[i] = static_cast<Real>(measure > 0.0 ? weightedValues[i] / measure : 0.0);
	}
	data.setValue(values);
}

sofa::type::RGBAColor energyColor(const double value, const double minValue, const double maxValue, const double alpha)
{
	const double denom = std::max(1e-12, maxValue - minValue);
	const double t = std::clamp((value - minValue) / denom, 0.0, 1.0);
	const double x = 4.0 * t;
	const double r = std::clamp(std::min(x - 1.5, -x + 4.5), 0.0, 1.0);
	const double g = std::clamp(std::min(x - 0.5, -x + 3.5), 0.0, 1.0);
	const double b = std::clamp(std::min(x + 0.5, -x + 2.5), 0.0, 1.0);
	return sofa::type::RGBAColor(static_cast<float>(r),
								 static_cast<float>(g),
								 static_cast<float>(b),
								 static_cast<float>(std::clamp(alpha, 0.0, 1.0)));
}

sofa::type::Vec3 toSofaVec3(const Vec3d &v)
{
	return sofa::type::Vec3(static_cast<SReal>(v[0]),
							static_cast<SReal>(v[1]),
							static_cast<SReal>(v[2]));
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

} // namespace

template<typename DataTypes>
class ShellHookeLawForceField<DataTypes>::Impl {
	friend class ShellHookeLawForceField<DataTypes>;
public:
	unsigned int nRods = 0;
	unsigned int nSections = 0;
	bool closed = true;
	double length = 1.0;
	double radius = 0.05;
	double width = 0.10;
	std::string geometryMode = "cylinder";
	std::vector<double> basePositions;
	Mat12d H = Mat12d::Zero();
	std::vector<Mat12d> stripMaterialH;
	std::array<Mat6d, 6> adBasisMatrices;
	std::vector<double> xNodes;
	std::vector<double> rodLengths;
	std::vector<std::vector<double>> rodXNodes;
	std::vector<Transform> rodBases;
	std::vector<GaussPoint> gaussPoints;
	std::vector<Vec12d> referenceXi;
	VecCoord referenceRest;
	std::vector<StripTopologyContext> stripTopologyCache;
	bool drawStrainEnergy = true;
	std::string drawColorQuantity = "energyDensity";
	bool drawAutoRange = false;
	double drawEnergyMin = 0.0;
	double drawEnergyMax = 1.0;
	double drawOverlayAlpha = 0.65;
	unsigned int drawSamplesPerSection = 6;
	unsigned int drawSamplesPerStrip = 4;
	bool useEnergyGradientResidual = true;
	bool parallelAssembly = true;
	unsigned int parallelAssemblyThreads = 8;
	unsigned int parallelAssemblyMinGaussPoints = 64;
	bool assemblyCacheValid = false;
	bool assemblyCacheHasTangent = false;
	bool assemblyCacheGeometric = false;
	bool assemblyCacheBaseTerms = false;
	bool assemblyCacheBaseTangent = false;
	VecCoord assemblyCacheX;
	std::vector<Transform> assemblyCacheBases;
	AssemblyResult assemblyCache;

	std::size_t stateEntryCount() const { return static_cast<std::size_t>(nRods) * nSections; }
	std::size_t qSize() const { return stateEntryCount() * 6; }
	std::size_t baseDofCount() const { return static_cast<std::size_t>(nRods) * 6; }
	Eigen::Index rodDofCount() const { return static_cast<Eigen::Index>(nSections * 6); }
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

	void addBaseForceToDeriv(sofa::defaulttype::Rigid3Types::Deriv &dst,
							 const Eigen::Ref<const Eigen::VectorXd> src,
							 const double factor) const
	{
		if (src.size() < 6)
			return;
		auto &linear = sofa::defaulttype::getVCenter(dst);
		auto &angular = sofa::defaulttype::getVOrientation(dst);
		for (int c = 0; c < 3; ++c) {
			linear[c] += static_cast<SReal>(factor * src[c]);
			angular[c] += static_cast<SReal>(factor * src[3 + c]);
		}
	}

	void addBaseForceToMultiVec(const ShellHookeLawForceField<DataTypes> &owner,
								sofa::core::MultiVecDerivId fId,
								const AssemblyResult &result,
								const double factor) const
	{
		if (!result.hasBaseTerms || result.baseForce.size() != static_cast<Eigen::Index>(baseDofCount()))
			return;
		if (owner.l_baseFrameStates.size() == 1) {
			auto *baseState = owner.l_baseFrameStates[0];
			if (baseState == nullptr)
				return;
			auto &data = *fId[baseState].write();
			auto &forces = *data.beginEdit();
			if (forces.size() < nRods)
				forces.resize(nRods);
			for (unsigned int rod = 0; rod < nRods; ++rod)
				addBaseForceToDeriv(forces[rod], result.baseForce.segment(static_cast<Eigen::Index>(6 * rod), 6), factor);
			data.endEdit();
			return;
		}
		if (owner.l_baseFrameStates.size() < nRods)
			return;
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			auto *baseState = owner.l_baseFrameStates[rod];
			if (baseState == nullptr)
				continue;
			auto &data = *fId[baseState].write();
			auto &forces = *data.beginEdit();
			if (forces.empty())
				forces.resize(1);
			addBaseForceToDeriv(forces[0], result.baseForce.segment(static_cast<Eigen::Index>(6 * rod), 6), factor);
			data.endEdit();
		}
	}

	Eigen::VectorXd readBaseDx(const ShellHookeLawForceField<DataTypes> &owner,
							   const sofa::core::MechanicalParams *mparams) const
	{
		Eigen::VectorXd out = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(baseDofCount()));
		if (!mparams)
			return out;
		const auto readOne = [&](const sofa::defaulttype::Rigid3Types::Deriv &dx, const unsigned int rod) {
			const Eigen::Index base = static_cast<Eigen::Index>(6 * rod);
			const auto &linear = sofa::defaulttype::getVCenter(dx);
			const auto &angular = sofa::defaulttype::getVOrientation(dx);
			for (int c = 0; c < 3; ++c) {
				out[base + c] = static_cast<double>(linear[c]);
				out[base + 3 + c] = static_cast<double>(angular[c]);
			}
		};
		if (owner.l_baseFrameStates.size() == 1) {
			const auto *baseState = owner.l_baseFrameStates[0];
			if (baseState == nullptr)
				return out;
			const auto &dx = mparams->readDx(baseState)->getValue();
			for (unsigned int rod = 0; rod < nRods && rod < dx.size(); ++rod)
				readOne(dx[rod], rod);
			return out;
		}
		for (unsigned int rod = 0; rod < nRods && rod < owner.l_baseFrameStates.size(); ++rod) {
			const auto *baseState = owner.l_baseFrameStates[rod];
			if (baseState == nullptr)
				continue;
			const auto &dx = mparams->readDx(baseState)->getValue();
			if (!dx.empty())
				readOne(dx[0], rod);
		}
		return out;
	}

	void addBaseDerivativeToMultiVec(const ShellHookeLawForceField<DataTypes> &owner,
									 sofa::core::MultiVecDerivId dfId,
									 const Eigen::VectorXd &dfBase,
									 const double factor) const
	{
		if (dfBase.size() != static_cast<Eigen::Index>(baseDofCount()))
			return;
		if (owner.l_baseFrameStates.size() == 1) {
			auto *baseState = owner.l_baseFrameStates[0];
			if (baseState == nullptr)
				return;
			auto &data = *dfId[baseState].write();
			auto &df = *data.beginEdit();
			if (df.size() < nRods)
				df.resize(nRods);
			for (unsigned int rod = 0; rod < nRods; ++rod)
				addBaseForceToDeriv(df[rod], dfBase.segment(static_cast<Eigen::Index>(6 * rod), 6), factor);
			data.endEdit();
			return;
		}
		for (unsigned int rod = 0; rod < nRods && rod < owner.l_baseFrameStates.size(); ++rod) {
			auto *baseState = owner.l_baseFrameStates[rod];
			if (baseState == nullptr)
				continue;
			auto &data = *dfId[baseState].write();
			auto &df = *data.beginEdit();
			if (df.empty())
				df.resize(1);
			addBaseForceToDeriv(df[0], dfBase.segment(static_cast<Eigen::Index>(6 * rod), 6), factor);
			data.endEdit();
		}
	}

	void addBaseTermsToMatrix(const ShellHookeLawForceField<DataTypes> &owner,
							  const sofa::core::behavior::MultiMatrixAccessor *matrix,
							  const double factor,
							  const AssemblyResult &result) const
	{
		if (!matrix || !result.hasBaseTerms
			|| result.qBaseTangent.size() == 0
			|| result.baseQTangent.size() == 0
			|| result.baseTangent.size() == 0)
			return;
		const auto *qState = owner.mstate.get();
		if (!qState)
			return;
		if (owner.l_baseFrameStates.size() == 1) {
			const auto *baseState = owner.l_baseFrameStates[0];
			if (baseState == nullptr)
				return;
			const auto qb = matrix->getMatrix(qState, baseState);
			const auto bq = matrix->getMatrix(baseState, qState);
			const auto bb = matrix->getMatrix(baseState);
			if (qb)
				addDenseBlockToMatrix(qb.matrix, qb.offRow, qb.offCol, factor, result.qBaseTangent);
			if (bq)
				addDenseBlockToMatrix(bq.matrix, bq.offRow, bq.offCol, factor, result.baseQTangent);
			if (bb)
				addDenseBlockToMatrix(bb.matrix, bb.offset, bb.offset, factor, result.baseTangent);
			return;
		}
		for (unsigned int rod = 0; rod < nRods && rod < owner.l_baseFrameStates.size(); ++rod) {
			const auto *baseState = owner.l_baseFrameStates[rod];
			if (baseState == nullptr)
				continue;
			const Eigen::Index b = static_cast<Eigen::Index>(6 * rod);
			const auto qb = matrix->getMatrix(qState, baseState);
			const auto bq = matrix->getMatrix(baseState, qState);
			if (qb)
				addDenseBlockToMatrix(qb.matrix, qb.offRow, qb.offCol,
									  factor, result.qBaseTangent.middleCols(b, 6));
			if (bq)
				addDenseBlockToMatrix(bq.matrix, bq.offRow, bq.offCol,
									  factor, result.baseQTangent.middleRows(b, 6));
		}
		for (unsigned int rowRod = 0; rowRod < nRods && rowRod < owner.l_baseFrameStates.size(); ++rowRod) {
			const auto *rowState = owner.l_baseFrameStates[rowRod];
			if (rowState == nullptr)
				continue;
			const Eigen::Index rowB = static_cast<Eigen::Index>(6 * rowRod);
			for (unsigned int colRod = 0; colRod < nRods && colRod < owner.l_baseFrameStates.size(); ++colRod) {
				const auto *colState = owner.l_baseFrameStates[colRod];
				if (colState == nullptr)
					continue;
				const Eigen::Index colB = static_cast<Eigen::Index>(6 * colRod);
				const auto bb = matrix->getMatrix(rowState, colState);
				if (bb)
					addDenseBlockToMatrix(bb.matrix, bb.offRow, bb.offCol,
										  factor, result.baseTangent.block(rowB, colB, 6, 6));
			}
		}
	}

	void configure(const ShellHookeLawForceField<DataTypes> &owner)
		{
			nRods = owner.d_nRods.getValue();
			nSections = owner.d_nSections.getValue();
			length = owner.d_length.getValue();
		radius = owner.d_radius.getValue();
		width = owner.d_width.getValue();
		geometryMode = owner.d_geometryMode.getValue();
		closed = owner.d_closed.getValue() && !Cosserat::shell::isPlateGeometry(geometryMode);
		const auto &basePosData = owner.d_basePositions.getValue();
		basePositions.assign(basePosData.begin(), basePosData.end());
		parallelAssembly = owner.d_parallelAssembly.getValue();
		parallelAssemblyThreads = owner.d_parallelAssemblyThreads.getValue();
		parallelAssemblyMinGaussPoints = owner.d_parallelAssemblyMinGaussPoints.getValue();
		drawStrainEnergy = owner.d_drawStrainEnergy.getValue();
		drawColorQuantity = owner.d_drawColorQuantity.getValue();
		drawAutoRange = owner.d_drawAutoRange.getValue();
		drawEnergyMin = owner.d_drawEnergyMin.getValue();
		drawEnergyMax = owner.d_drawEnergyMax.getValue();
		drawOverlayAlpha = owner.d_drawOverlayAlpha.getValue();
		drawSamplesPerSection = std::max(1u, owner.d_drawSamplesPerSection.getValue());
		drawSamplesPerStrip = std::max(1u, owner.d_drawSamplesPerStrip.getValue());
		H = makeH(owner.d_youngModulus.getValue(),
				  owner.d_poissonRatio.getValue(),
				  owner.d_shellThickness.getValue(),
				  owner.d_shearCorrection.getValue(),
				  owner.d_drillingCorrection.getValue());
		useEnergyGradientResidual = owner.d_useEnergyGradientResidual.getValue();
		for (int c = 0; c < 6; ++c) {
			Vec6d e = Vec6d::Zero();
			e[c] = 1.0;
			adBasisMatrices[static_cast<std::size_t>(c)] = adSE3(e);
		}

		xNodes.resize(static_cast<std::size_t>(nSections) + 1);
		for (unsigned int i = 0; i <= nSections; ++i)
			xNodes[i] = length * static_cast<double>(i) / static_cast<double>(nSections);

		rodLengths.assign(nRods, length);
		const auto &rodLengthData = owner.d_rodLengths.getValue();
		if (rodLengthData.size() == nRods) {
			for (unsigned int rod = 0; rod < nRods; ++rod) {
				const double value = static_cast<double>(rodLengthData[rod]);
				rodLengths[rod] = value > 1.0e-12 ? value : length;
			}
		}
		rodXNodes.assign(nRods, std::vector<double>(static_cast<std::size_t>(nSections) + 1, 0.0));
		for (unsigned int rod = 0; rod < nRods; ++rod)
			for (unsigned int i = 0; i <= nSections; ++i)
				rodXNodes[rod][i] = rodLengths[rod] * static_cast<double>(i) / static_cast<double>(nSections);

		const auto generatedBases = Cosserat::shell::makeRodBasePositions(nRods, radius, width, basePositions, geometryMode);
		const auto generatedRotations = Cosserat::shell::makeRodBaseRotations(generatedBases, geometryMode, closed);
		rodBases.resize(nRods);
		for (unsigned int a = 0; a < nRods; ++a) {
			rodBases[a].R = generatedRotations[a];
			rodBases[a].r = generatedBases[a];
		}

		buildStripMaterialMatrices();
		buildStripTopologyCache();
		buildGaussPoints();
		invalidateCache();
	}

	double sectionLength(const unsigned int rod, const unsigned int sec) const
	{
		const auto &nodes = rodXNodes.empty() ? xNodes : rodXNodes[std::min<unsigned int>(rod, nRods - 1)];
		return nodes[sec + 1] - nodes[sec];
	}

	double localS(const GaussPoint &gp, const unsigned int rod) const
	{
		return gp.alpha * sectionLength(rod, gp.section);
	}

	RodState rodStateAtGauss(const SectionStrains &q,
							 const StartPoses &starts,
							 const unsigned int rod,
							 const GaussPoint &gp) const
	{
		return rodStateAtSectionS(q, starts, rod, gp.section, localS(gp, rod));
	}

	void buildStripMaterialMatrices()
	{
		stripMaterialH.clear();
		stripMaterialH.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip)
			stripMaterialH.push_back(H);
	}

	void buildStripTopologyCache()
	{
		stripTopologyCache.clear();
		stripTopologyCache.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			const auto [left, right] = stripPair(strip);
			StripTopologyContext topo;
			topo.strip = strip;
			topo.leftRod = left;
			topo.rightRod = right;
			topo.active = activeDofs(nSections, left, right);
			topo.activePos = activePositions(qSize(), topo.active);
			topo.m = static_cast<Eigen::Index>(topo.active.size());
			topo.leftSectionLocals.reserve(nSections);
			topo.rightSectionLocals.reserve(nSections);
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				topo.leftSectionLocals.push_back(sectionLocalIndices(nSections, left, sec, topo.activePos));
				topo.rightSectionLocals.push_back(sectionLocalIndices(nSections, right, sec, topo.activePos));
			}
			stripTopologyCache.push_back(std::move(topo));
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
			referenceRest = rest;
			invalidateCache();
			if (rest.size() != stateEntryCount())
				return;
			referenceXi.reserve(gaussPoints.size());
			const auto q = toSectionStrains(rest, nRods, nSections);
			const auto starts = Cosserat::shell::rodStartPoses(q, rodBases, rodXNodes);
			const auto rodPointStates = buildRodPointCache(q, starts);
			for (const auto &gp : gaussPoints)
				referenceXi.push_back(shellStrain(q, starts, rodPointStates, gp).Xi);
	}

		void invalidateCache()
		{
			assemblyCacheValid = false;
			assemblyCacheHasTangent = false;
			assemblyCacheGeometric = false;
			assemblyCacheBaseTerms = false;
			assemblyCacheBaseTangent = false;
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

		bool sameBases(const std::vector<Transform> &a, const std::vector<Transform> &b) const
		{
			if (a.size() != b.size())
				return false;
			for (std::size_t i = 0; i < a.size(); ++i) {
				if (!a[i].R.isApprox(b[i].R, 0.0) || !a[i].r.isApprox(b[i].r, 0.0))
					return false;
			}
			return true;
		}

		std::vector<Transform> currentRodBases(const ShellHookeLawForceField<DataTypes> &owner,
											   const bool useLinkedBaseStates) const
		{
			std::vector<Transform> bases = rodBases;
			if (!useLinkedBaseStates)
				return bases;
			if (owner.l_baseFrameStates.size() == 1 && nRods > 1) {
				const auto *baseState = owner.l_baseFrameStates[0];
				if (baseState == nullptr)
					return bases;
				const auto &positions = baseState->read(sofa::core::vec_id::read_access::position)->getValue();
				if (positions.empty())
					return bases;
				if (positions.size() >= nRods) {
					for (unsigned int rod = 0; rod < nRods; ++rod) {
						const auto &pose = positions[rod];
						const auto &center = pose.getCenter();
						const auto &orientation = pose.getOrientation();
						bases[rod].r = Vec3d(center[0], center[1], center[2]);
						bases[rod].R = Eigen::Quaternion<double>(
							orientation[3], orientation[0], orientation[1], orientation[2]).normalized().toRotationMatrix();
					}
					return bases;
				}
				const auto &pose = positions[0];
				const auto &center = pose.getCenter();
				const auto &orientation = pose.getOrientation();
				const Vec3d commonR0(center[0], center[1], center[2]);
				const Mat3d commonR = Eigen::Quaternion<double>(
					orientation[3], orientation[0], orientation[1], orientation[2]).normalized().toRotationMatrix();
				for (unsigned int rod = 0; rod < nRods; ++rod) {
					bases[rod].r = commonR0 + commonR * rodBases[rod].r;
					bases[rod].R = commonR * rodBases[rod].R;
				}
				return bases;
			}
			if (owner.l_baseFrameStates.size() < nRods)
				return bases;
			for (unsigned int rod = 0; rod < nRods; ++rod) {
				const auto *baseState = owner.l_baseFrameStates[rod];
				if (baseState == nullptr)
					continue;
				const auto &positions = baseState->read(sofa::core::vec_id::read_access::position)->getValue();
				if (positions.empty())
					continue;
				const auto &pose = positions[0];
				const auto &center = pose.getCenter();
				const auto &orientation = pose.getOrientation();
				bases[rod].r = Vec3d(center[0], center[1], center[2]);
				bases[rod].R = Eigen::Quaternion<double>(
					orientation[3], orientation[0], orientation[1], orientation[2]).normalized().toRotationMatrix();
			}
			return bases;
		}

	bool hasPerRodBaseForceState(const ShellHookeLawForceField<DataTypes> &owner) const
	{
		if (nRods == 0)
			return false;
		if (owner.l_baseFrameStates.size() == 1) {
			const auto *baseState = owner.l_baseFrameStates[0];
			if (baseState == nullptr)
				return false;
			const auto &positions = baseState->read(sofa::core::vec_id::read_access::position)->getValue();
			return positions.size() >= nRods;
		}
		if (owner.l_baseFrameStates.size() < nRods)
			return false;
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			const auto *baseState = owner.l_baseFrameStates[rod];
			if (baseState == nullptr)
				return false;
			const auto &positions = baseState->read(sofa::core::vec_id::read_access::position)->getValue();
			if (positions.empty())
				return false;
		}
		return true;
	}

	bool shouldAssembleBaseTerms(const ShellHookeLawForceField<DataTypes> &owner) const
	{
		return owner.d_assembleBaseFrameForces.getValue()
			&& owner.d_useBaseFrameStatesInAssembly.getValue()
			&& owner.d_baseFrameStatesAreIndependent.getValue()
			&& hasPerRodBaseForceState(owner);
	}

	bool shouldAssembleBaseTangent(const ShellHookeLawForceField<DataTypes> &owner) const
	{
		return shouldAssembleBaseTerms(owner)
			&& owner.d_assembleBaseFrameTangent.getValue();
	}

			const AssemblyResult &assembleCached(const VecCoord &x,
											 const bool needTangent,
											 const bool needGeometric,
											 const ShellHookeLawForceField<DataTypes> &owner)
			{
				const std::vector<Transform> bases = currentRodBases(
						owner, owner.d_useBaseFrameStatesInAssembly.getValue());
				const bool needBaseTerms = shouldAssembleBaseTerms(owner);
				const bool needBaseTangent = needTangent && shouldAssembleBaseTangent(owner);
				const bool cacheUsable = assemblyCacheValid
								  && sameCoords(assemblyCacheX, x)
								  && sameBases(assemblyCacheBases, bases)
								  && assemblyCacheBaseTerms == needBaseTerms
								  && assemblyCacheBaseTangent == needBaseTangent
								  && (!needTangent || (assemblyCacheHasTangent && assemblyCacheGeometric == needGeometric));
				if (!cacheUsable) {
					assemblyCache = assemble(x, bases, needTangent, needGeometric, needBaseTerms, needBaseTangent);
					assemblyCacheX = x;
					assemblyCacheBases = bases;
					assemblyCacheValid = true;
					assemblyCacheHasTangent = needTangent;
					assemblyCacheGeometric = needGeometric;
					assemblyCacheBaseTerms = needBaseTerms;
					assemblyCacheBaseTangent = needBaseTangent;
			}
			return assemblyCache;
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
	std::vector<std::array<int, 6>> leftSectionLocals;
	std::vector<std::array<int, 6>> rightSectionLocals;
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

		AssemblyResult assemble(const VecCoord &x,
								const std::vector<Transform> &bases,
								const bool needTangent,
								const bool needGeometric,
								const bool needBaseTerms,
								const bool needBaseTangent) const
		{
		const bool useTangentBlocks = needTangent;
		AssemblyResult result = makeEmptyAssembly(needTangent, useTangentBlocks, needBaseTerms, needBaseTangent);

			const auto q = toSectionStrains(x, nRods, nSections);
			const auto starts = Cosserat::shell::rodStartPoses(q, bases, rodXNodes);
		const AdCache adCache = buildAdCache(q);
		const ExactStepCache exactSteps = needTangent ? buildExactStepCache(q) : ExactStepCache{};
		const ExactPointCache exactPointSteps = needTangent ? buildExactPointStepCache(q, starts) : ExactPointCache{};
		const RodPointCache rodPointStates = needTangent
												? rodPointCacheFromExactPointSteps(exactPointSteps)
												: buildRodPointCache(q, starts);
		const RodCompactTraceCache compactTraceCache =
				needTangent ? buildRodCompactTraceCache(q, adCache, exactSteps) : RodCompactTraceCache{};
		std::vector<StripAssemblyContext> stripContexts;
		stripContexts.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			stripContexts.push_back(buildStripContext(q, adCache, strip, needTangent, exactSteps, compactTraceCache));
		}

			if (shouldUseParallelAssembly(needTangent)) {
				result = assembleParallel(q, starts, adCache, rodPointStates, exactPointSteps, stripContexts,
										  needTangent, needGeometric, useTangentBlocks, needBaseTerms, needBaseTangent, bases);
			} else {
				addGaussRange(result, q, starts, adCache, rodPointStates, exactPointSteps, stripContexts,
							  needTangent, needGeometric, needBaseTerms, needBaseTangent, bases, 0, gaussPoints.size());
			}
			return result;
			}

private:
	using SectionStrains = std::vector<std::vector<Vec6d>>;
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

	AssemblyResult makeEmptyAssembly(const bool needTangent,
									 const bool useTangentBlocks = false,
									 const bool needBaseTerms = false,
									 const bool needBaseTangent = false) const
	{
		AssemblyResult result;
		const Eigen::Index n = static_cast<Eigen::Index>(qSize());
		result.force = Eigen::VectorXd::Zero(n);
		result.hasBaseTerms = needBaseTerms;
		if (needBaseTerms) {
			const Eigen::Index b = static_cast<Eigen::Index>(baseDofCount());
			result.baseForce = Eigen::VectorXd::Zero(b);
			if (needTangent && needBaseTangent) {
				result.qBaseTangent = MatXd::Zero(n, b);
				result.baseQTangent = MatXd::Zero(b, n);
				result.baseTangent = MatXd::Zero(b, b);
			}
		}
		const std::size_t cellCount = static_cast<std::size_t>(stripCount()) * nSections;
		result.cellEnergyDensity.assign(cellCount, 0.0);
		result.cellStrainNorm.assign(cellCount, 0.0);
		result.cellMeasure.assign(cellCount, 0.0);
		if (needTangent && useTangentBlocks)
			result.tangentBlocks = std::make_shared<TangentBlocks>(makeEmptyTangentBlocks());
		else if (needTangent)
			result.tangent = MatXd::Zero(n, n);
		return result;
	}

		bool shouldUseParallelAssembly(const bool needTangent) const
		{
			SOFA_UNUSED(needTangent);
			return parallelAssembly
				&& gaussPoints.size() >= static_cast<std::size_t>(parallelAssemblyMinGaussPoints)
				&& assemblyThreadCount() > 1;
		}

		unsigned int assemblyThreadCount() const
		{
			const unsigned int hardware = std::max(1u, std::thread::hardware_concurrency());
			const unsigned int autoThreads = hardware;
			const unsigned int requested = parallelAssemblyThreads == 0
										   ? autoThreads
										   : parallelAssemblyThreads;
			return std::max(1u, std::min<unsigned int>(requested, static_cast<unsigned int>(gaussPoints.size())));
		}

	void addGaussContribution(AssemblyResult &result,
							  const SectionStrains &q,
							  const StartPoses &starts,
							  const AdCache &adCache,
							  const RodPointCache &rodPointStates,
							  const ExactPointCache &exactPointSteps,
							  const std::vector<StripAssemblyContext> &stripContexts,
							  const bool needTangent,
							  const bool needGeometric,
								  const bool needBaseTerms,
								  const bool needBaseTangent,
								  const std::vector<Transform> &bases,
								  const std::size_t gpIndex) const
		{
			const auto &gp = gaussPoints[gpIndex];
		const ShellState state = shellStrain(q, starts, rodPointStates, gp);
		const Vec12d xiRef = gpIndex < referenceXi.size() ? referenceXi[gpIndex] : Vec12d::Zero();
		const Vec12d delta = state.Xi - xiRef;
		const Mat12d &Hg = materialMatrixForStrip(gp.strip);
		const Vec12d S = Hg * delta;
		const double energyDensity = 0.5 * delta.dot(S);
		result.energy += gp.weight * energyDensity;
		const std::size_t cellIndex = static_cast<std::size_t>(gp.strip) * nSections + gp.section;
		if (cellIndex < result.cellEnergyDensity.size()) {
			result.cellEnergyDensity[cellIndex] += gp.weight * energyDensity;
			result.cellStrainNorm[cellIndex] += gp.weight * delta.norm();
			result.cellMeasure[cellIndex] += gp.weight;
		}

		const auto &context = stripContexts[gp.strip];
		if (needTangent) {
			Cache cache = buildCacheSecond(q, starts, adCache, exactPointSteps, gp, state, context, S);
			cache.materialH = Hg;
			addForceAndTangent(result, gp.weight, context, cache, needGeometric);
				if (needBaseTerms && needBaseTangent)
					addBaseForceAndTangent(result, gp.weight, context, cache, state, bases, Hg, q, gp);
				else if (needBaseTerms)
					addBaseForceOnly(result, gp.weight, context, state, bases, S, q, gp);
		} else {
			Cache cache = buildCacheFirst(q, starts, adCache, gp, state, context, S);
			cache.materialH = Hg;
			addForceOnly(result, gp.weight, context.active, cache);
			if (needBaseTerms)
				addBaseForceOnly(result, gp.weight, context, state, bases, S, q, gp);
		}
	}

	void addGaussRange(AssemblyResult &result,
					   const SectionStrains &q,
					   const StartPoses &starts,
					   const AdCache &adCache,
					   const RodPointCache &rodPointStates,
					   const ExactPointCache &exactPointSteps,
					   const std::vector<StripAssemblyContext> &stripContexts,
					   const bool needTangent,
					   const bool needGeometric,
					   const bool needBaseTerms,
					   const bool needBaseTangent,
					   const std::vector<Transform> &bases,
					   const std::size_t begin,
					   const std::size_t end) const
	{
		for (std::size_t gpIndex = begin; gpIndex < end; ++gpIndex)
			addGaussContribution(result, q, starts, adCache, rodPointStates, exactPointSteps, stripContexts,
								 needTangent, needGeometric, needBaseTerms, needBaseTangent, bases, gpIndex);
	}

		AssemblyResult assembleParallel(const SectionStrains &q,
										const StartPoses &starts,
										const AdCache &adCache,
										const RodPointCache &rodPointStates,
										const ExactPointCache &exactPointSteps,
										const std::vector<StripAssemblyContext> &stripContexts,
										const bool needTangent,
										const bool needGeometric,
										const bool useTangentBlocks,
										const bool needBaseTerms,
										const bool needBaseTangent,
										const std::vector<Transform> &bases) const
		{
			const unsigned int threadCount = assemblyThreadCount();
			const std::size_t n = gaussPoints.size();
			const std::size_t chunkSize = (n + threadCount - 1) / threadCount;
			std::vector<std::future<AssemblyResult>> futures;
			futures.reserve(threadCount);

			for (std::size_t begin = 0; begin < n; begin += chunkSize) {
				const std::size_t end = std::min(n, begin + chunkSize);
												futures.emplace_back(std::async(std::launch::async,
												[this, &q, &starts, &adCache, &rodPointStates, &exactPointSteps, &stripContexts, &bases, needTangent, needGeometric, useTangentBlocks, needBaseTerms, needBaseTangent, begin, end]() {
													AssemblyResult local = makeEmptyAssembly(needTangent, useTangentBlocks, needBaseTerms, needBaseTangent);
													addGaussRange(local, q, starts, adCache, rodPointStates, exactPointSteps, stripContexts,
																  needTangent, needGeometric, needBaseTerms, needBaseTangent, bases, begin, end);
													return local;
												}));
			}

			AssemblyResult result = makeEmptyAssembly(needTangent, useTangentBlocks, needBaseTerms, needBaseTangent);
			for (auto &future : futures) {
				AssemblyResult local = future.get();
				result.force.noalias() += local.force;
				if (result.hasBaseTerms && local.hasBaseTerms) {
					result.baseForce.noalias() += local.baseForce;
					if (needTangent && needBaseTangent) {
						result.qBaseTangent.noalias() += local.qBaseTangent;
						result.baseQTangent.noalias() += local.baseQTangent;
						result.baseTangent.noalias() += local.baseTangent;
					}
				}
				if (needTangent && result.tangentBlocks && local.tangentBlocks)
					mergeTangentBlocks(*result.tangentBlocks, *local.tangentBlocks);
				else if (needTangent)
					result.tangent.noalias() += local.tangent;
				result.energy += local.energy;
				for (std::size_t i = 0; i < result.cellEnergyDensity.size()
					 && i < local.cellEnergyDensity.size()
					 && i < result.cellStrainNorm.size()
					 && i < local.cellStrainNorm.size()
					 && i < result.cellMeasure.size()
					 && i < local.cellMeasure.size(); ++i) {
					result.cellEnergyDensity[i] += local.cellEnergyDensity[i];
					result.cellStrainNorm[i] += local.cellStrainNorm[i];
					result.cellMeasure[i] += local.cellMeasure[i];
				}
			}
			return result;
		}

	void buildGaussPoints()
	{
		gaussPoints.clear();
		constexpr double a = 0.57735026918962576451;
		const std::array<double, 2> abscissae{-a, a};
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			const auto [left, right] = stripPair(strip);
			const double h = stripWidth(strip);
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				const double Lk = 0.5 * (sectionLength(left, sec) + sectionLength(right, sec));
				for (std::size_t shIndex = 0; shIndex < abscissae.size(); ++shIndex) {
					const double sh = abscissae[shIndex];
					for (const double th : abscissae) {
						const double alpha = 0.5 * (1.0 + sh);
						const double s = alpha * Lk;
						const double y = 0.5 * h * (1.0 + th);
						GaussPoint gp;
						gp.strip = strip;
						gp.section = sec;
						gp.axialPoint = 2u * sec + static_cast<unsigned int>(shIndex);
						gp.x = (static_cast<double>(sec) + alpha) / static_cast<double>(nSections);
						gp.s = s;
						gp.alpha = alpha;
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

	AdCache buildAdCache(const SectionStrains &q) const
	{
		AdCache cache(nRods, std::vector<Mat6d>(nSections));
		for (unsigned int rod = 0; rod < nRods; ++rod)
			for (unsigned int sec = 0; sec < nSections; ++sec)
				cache[rod][sec] = adSE3(q[rod][sec]);
		return cache;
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

	ShellState shellStrain(const std::vector<std::vector<Vec6d>> &q,
						   const std::vector<std::vector<Transform>> &starts,
						   const RodPointCache &rodPointStates,
						   const GaussPoint &gp) const
	{
		SOFA_UNUSED(q);
		SOFA_UNUSED(starts);
		ShellState state;
		state.strip = gp.strip;
		const StripTopologyContext &topo = stripTopologyCache[gp.strip];
		const unsigned int left = topo.leftRod;
		const unsigned int right = topo.rightRod;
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

	ShellState shellStrainAt(const SectionStrains &q,
							 const StartPoses &starts,
							 const unsigned int strip,
							 const double u,
							 const double lambda) const
	{
		GaussPoint gp;
		gp.strip = strip;
		const double scaled = std::clamp(u, 0.0, 1.0) * static_cast<double>(nSections);
		const unsigned int section = std::min<unsigned int>(nSections - 1, static_cast<unsigned int>(scaled));
		const double alpha = std::min(1.0, std::max(0.0, scaled - static_cast<double>(section)));
		gp.section = section;
		gp.x = u;
		gp.alpha = alpha;
		gp.s = alpha * 0.5 * (sectionLength(stripTopologyCache[strip].leftRod, section)
							   + sectionLength(stripTopologyCache[strip].rightRod, section));
		gp.h = stripWidth(strip);
		gp.lambda = lambda;

		ShellState state;
		state.strip = strip;
		const StripTopologyContext &topo = stripTopologyCache[strip];
		state.leftRod = topo.leftRod;
		state.rightRod = topo.rightRod;
		state.left = rodStateAtSectionS(q, starts, state.leftRod, section, alpha * sectionLength(state.leftRod, section));
		state.right = rodStateAtSectionS(q, starts, state.rightRod, section, alpha * sectionLength(state.rightRod, section));
		state.section = gp.section;
		state.s = gp.s;
		state.h = gp.h;
		state.lambda = lambda;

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
		const Mat3d Srot = so3Exp(lambda * theta);
		state.g.R = R0 * Srot;
		state.g.r = (1.0 - lambda) * r0 + lambda * r1;

		const Vec3d thetaS = so3RightJacobianInv(theta) * (k1 - A.transpose() * k0);
		const Vec3d kappa1 = Srot.transpose() * k0
							+ so3RightJacobian(lambda * theta) * (lambda * thetaS);
		const Vec3d Gamma1 = state.g.R.transpose()
							* ((1.0 - lambda) * (R0 * G0) + lambda * (R1 * G1));
		const Vec3d kappa2 = theta / state.h;
		const Vec3d Gamma2 = state.g.R.transpose() * (r1 - r0) / state.h;

		state.xi1 << kappa1, Gamma1;
		state.xi2 << kappa2, Gamma2;
		state.Xi << state.xi1, state.xi2;
		return state;
	}

	double strainEnergyDensityAt(const SectionStrains &q,
								 const StartPoses &starts,
								 const SectionStrains &qRef,
								 const StartPoses &startsRef,
								 const unsigned int strip,
								 const double x,
								 const double lambda) const
	{
		const ShellState state = shellStrainAt(q, starts, strip, x, lambda);
		const ShellState ref = shellStrainAt(qRef, startsRef, strip, x, lambda);
		const Vec12d delta = state.Xi - ref.Xi;
		return 0.5 * delta.dot(materialMatrixForStrip(strip) * delta);
	}

	double drawScalarAt(const SectionStrains &q,
						const StartPoses &starts,
						const SectionStrains &qRef,
						const StartPoses &startsRef,
						const unsigned int strip,
						const double x,
						const double lambda) const
	{
		const ShellState state = shellStrainAt(q, starts, strip, x, lambda);
		const ShellState ref = shellStrainAt(qRef, startsRef, strip, x, lambda);
		const Vec12d delta = state.Xi - ref.Xi;
		if (drawColorQuantity == "strainNorm")
			return delta.norm();
		return 0.5 * delta.dot(materialMatrixForStrip(strip) * delta);
	}

		void drawStrainEnergyOverlay(
				const sofa::core::visual::VisualParams *vparams,
				const VecCoord &x,
				const ShellHookeLawForceField<DataTypes> &owner) const
		{
			if (!drawStrainEnergy || !vparams || !vparams->drawTool())
				return;
			if (!vparams->displayFlags().getShowForceFields())
				return;
			if (x.size() != stateEntryCount() || referenceRest.size() != stateEntryCount())
				return;

			const SectionStrains q = toSectionStrains(x, nRods, nSections);
			const std::vector<Transform> bases = currentRodBases(owner, true);
			const StartPoses starts = Cosserat::shell::rodStartPoses(q, bases, rodXNodes);
			const SectionStrains qRef = toSectionStrains(referenceRest, nRods, nSections);
			const StartPoses startsRef = Cosserat::shell::rodStartPoses(qRef, rodBases, rodXNodes);

		std::vector<sofa::type::Vec3> points;
		std::vector<double> scalars;
		const std::size_t quadCount = static_cast<std::size_t>(stripCount())
									* nSections
									* drawSamplesPerSection
									* drawSamplesPerStrip;
		points.reserve(4 * quadCount);
		scalars.reserve(4 * quadCount);

		const auto addVertex = [&](const SectionStrains &qNow,
								   const StartPoses &startsNow,
								   const unsigned int strip,
								   const double xSample,
								   const double lambda) {
			const ShellState state = shellStrainAt(qNow, startsNow, strip, xSample, lambda);
			const double e = drawScalarAt(qNow, startsNow, qRef, startsRef, strip, xSample, lambda);
			points.push_back(toSofaVec3(state.g.r));
			scalars.push_back(e);
		};

		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				const double x0 = static_cast<double>(sec) / static_cast<double>(nSections);
				const double x1 = static_cast<double>(sec + 1) / static_cast<double>(nSections);
				for (unsigned int ia = 0; ia < drawSamplesPerSection; ++ia) {
					const double a0 = static_cast<double>(ia) / drawSamplesPerSection;
					const double a1 = static_cast<double>(ia + 1) / drawSamplesPerSection;
					const double xa = (1.0 - a0) * x0 + a0 * x1;
					const double xb = (1.0 - a1) * x0 + a1 * x1;
					for (unsigned int il = 0; il < drawSamplesPerStrip; ++il) {
						const double l0 = static_cast<double>(il) / drawSamplesPerStrip;
						const double l1 = static_cast<double>(il + 1) / drawSamplesPerStrip;
						addVertex(q, starts, strip, xa, l0);
						addVertex(q, starts, strip, xa, l1);
						addVertex(q, starts, strip, xb, l1);
						addVertex(q, starts, strip, xb, l0);
					}
				}
			}
			}

			if (!points.empty()) {
				double minValue = drawEnergyMin;
			double maxValue = drawEnergyMax;
			if (drawAutoRange) {
				minValue = 0.0;
				maxValue = 0.0;
				for (const double value : scalars)
					if (std::isfinite(value))
						maxValue = std::max(maxValue, value);
				maxValue *= 1.05;
			}
			if (!(maxValue > minValue)) {
				minValue = 0.0;
				maxValue = 1.0;
			}
			std::vector<sofa::type::RGBAColor> colors;
			colors.reserve(scalars.size());
			for (const double value : scalars)
				colors.push_back(energyColor(value, minValue, maxValue, drawOverlayAlpha));

			auto *drawTool = vparams->drawTool();
			const auto stateLifeCycle = drawTool->makeStateLifeCycle();
			drawTool->setLightingEnabled(false);
			drawTool->drawQuads(points, colors);
			drawTool->setLightingEnabled(true);
		}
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
				const double Lk = sectionLength(rod, sec);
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
				const double Lk = sectionLength(rod, sec);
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
				const double Lk = sectionLength(rod, sec);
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

	std::pair<std::vector<MatX6d>, std::vector<MatX6d>>
	zetaTraceExactLocal(const std::vector<std::vector<Vec6d>> &q,
						const unsigned int rod,
						const std::vector<int> &active,
						const std::vector<std::array<int, 6>> &sectionLocals,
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
			const auto &secLocal = sectionLocals[sec];
			const Mat6d &P = exactSteps[rod][sec].P;
			const Mat6d &Jloc = exactSteps[rod][sec].Jloc;
			MatX6d zetaEnd = zetaStart * P.transpose();
			addLocalDxiNT(zetaEnd, secLocal, Jloc);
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
												 const unsigned int rod,
												 const AdCache &adCache) const
	{
		SOFA_UNUSED(q);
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

			const double Lk = sectionLength(rod, sec);
			const Mat6d &A = adCache[rod][sec];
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
												   const AdCache &adCache,
												   const ExactStepCache &exactSteps) const
	{
		RodCompactTraceCache cache(nRods);
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			cache[rod].exactStarts = zetaTraceExactCompactRod(q, rod, exactSteps);
			if (!useEnergyGradientResidual)
				cache[rod].second = zetaTraceTaylor1SecondCompactRod(q, rod, adCache);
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
									const std::vector<std::array<int, 6>> &sectionLocals,
									const std::vector<MatX6d> &traceStarts,
									const ExactPointCache &exactPointSteps) const
	{
		SOFA_UNUSED(q);
		const auto &secLocal = sectionLocals[gp.section];
		const ExactPointStep &step = exactPointSteps[rod][gp.axialPoint];

		ZetaFirst out;
		out.zetaStart = traceStarts[gp.section];
		out.zeta = out.zetaStart * step.P.transpose();
		addLocalDxiNT(out.zeta, secLocal, step.Jloc);
		return out;
	}

	ZetaFirst zetaExactCompactAtGauss(const std::vector<std::vector<Vec6d>> &q,
									  const unsigned int rod,
									  const GaussPoint &gp,
									  const Eigen::Index prefixRows,
									  const std::vector<MatX6d> &traceStarts,
									  const ExactPointCache &exactPointSteps) const
	{
		SOFA_UNUSED(q);
		const ExactPointStep &step = exactPointSteps[rod][gp.axialPoint];

		ZetaFirst out;
		out.zetaStart = traceStarts[gp.section];
		out.zeta = out.zetaStart * step.P.transpose();
		addSectionDxiNT(out.zeta, gp.section, step.Jloc, prefixRows);
		return out;
	}

	std::pair<std::vector<MatX6d>, std::vector<MatX6d>>
	zetaTraceTaylor1Local(const std::vector<std::vector<Vec6d>> &q,
						  const unsigned int rod,
						  const std::vector<std::array<int, 6>> &sectionLocals,
						  const Eigen::Index m,
						  const AdCache &adCache) const
	{
		SOFA_UNUSED(q);
		MatX6d zetaStart = MatX6d::Zero(m, 6);
		std::vector<MatX6d> starts;
		std::vector<MatX6d> ends;
		starts.reserve(nSections);
		ends.reserve(nSections);
		for (unsigned int sec = 0; sec < nSections; ++sec) {
			starts.push_back(zetaStart);
			const double Lk = sectionLength(rod, sec);
			const Mat6d &A = adCache[rod][sec];
			const auto &secLocal = sectionLocals[sec];
			const Mat6d M = Mat6d::Identity() - Lk * A;
			const Mat6d N = Lk * Mat6d::Identity() - 0.5 * Lk * Lk * A;
			MatX6d zetaEnd = zetaStart * M.transpose();
			addLocalDxiNT(zetaEnd, secLocal, N);
			ends.push_back(zetaEnd);
			zetaStart = zetaEnd;
		}
		return {starts, ends};
	}

	ZetaFirst zetaTaylor1LocalAtGauss(const std::vector<std::vector<Vec6d>> &q,
									  const unsigned int rod,
									  const GaussPoint &gp,
									  const std::vector<std::array<int, 6>> &sectionLocals,
									  const Eigen::Index,
									  const std::vector<MatX6d> &traceStarts,
									  const AdCache &adCache) const
	{
		SOFA_UNUSED(q);
		const Mat6d &A = adCache[rod][gp.section];
		const auto &secLocal = sectionLocals[gp.section];
		const double s = localS(gp, rod);
		const Mat6d M = Mat6d::Identity() - s * A;
		const Mat6d N = s * Mat6d::Identity() - 0.5 * s * s * A;
		ZetaFirst out;
		out.zetaStart = traceStarts[gp.section];
		out.zeta = out.zetaStart * M.transpose();
		addLocalDxiNT(out.zeta, secLocal, N);
		out.dzetaDs = -out.zetaStart * A.transpose();
		addLocalDxiNT(out.dzetaDs, secLocal, Mat6d::Identity() - s * A);
		return out;
	}

	SecondTrace zetaTraceTaylor1SecondLocal(const std::vector<std::vector<Vec6d>> &q,
											const unsigned int rod,
											const std::vector<std::array<int, 6>> &sectionLocals,
											const Eigen::Index m,
											const AdCache &adCache) const
	{
		SOFA_UNUSED(q);
		MatX6d zetaStart = MatX6d::Zero(m, 6);
		Tensor6 ZStart = Tensor6::zero(m);
		SecondTrace trace;
		trace.zetaStarts.reserve(nSections);
		trace.ZStarts.reserve(nSections);

		for (unsigned int sec = 0; sec < nSections; ++sec) {
			trace.zetaStarts.push_back(zetaStart);
			trace.ZStarts.push_back(ZStart);
			const double Lk = sectionLength(rod, sec);
			const Mat6d &A = adCache[rod][sec];
			const auto &secLocal = sectionLocals[sec];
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

	StripAssemblyContext buildStripContext(const std::vector<std::vector<Vec6d>> &q,
										   const AdCache &adCache,
										   const unsigned int strip,
										   const bool needTangent,
										   const ExactStepCache &exactSteps,
										   const RodCompactTraceCache &compactTraceCache) const
	{
		const StripTopologyContext &topo = stripTopologyCache[strip];
		const auto [left, right] = std::pair<unsigned int, unsigned int>{topo.leftRod, topo.rightRod};
		StripAssemblyContext context;
		context.strip = strip;
		context.leftRod = left;
		context.rightRod = right;
		context.active = topo.active;
		context.activePos = topo.activePos;
		context.m = topo.m;
		context.leftSectionLocals = topo.leftSectionLocals;
		context.rightSectionLocals = topo.rightSectionLocals;
		if (needTangent) {
			if (compactTraceCache.size() == nRods) {
				context.leftCompact = &compactTraceCache[left];
				context.rightCompact = &compactTraceCache[right];
			} else {
				context.exactLeft = zetaTraceExactLocal(q, left, context.active, topo.leftSectionLocals, exactSteps);
				context.exactRight = zetaTraceExactLocal(q, right, context.active, topo.rightSectionLocals, exactSteps);
				context.secondLeft = zetaTraceTaylor1SecondLocal(q, left, topo.leftSectionLocals, context.m, adCache);
				context.secondRight = zetaTraceTaylor1SecondLocal(q, right, topo.rightSectionLocals, context.m, adCache);
				const Eigen::Index r = rodDofCount();
				context.exactCompactLeftStarts = compactTraceStarts(context.exactLeft.first, 0);
				context.exactCompactRightStarts = compactTraceStarts(context.exactRight.first, r);
				context.secondCompactLeft = compactSecondTrace(context.secondLeft, 0);
				context.secondCompactRight = compactSecondTrace(context.secondRight, r);
			}
		} else {
			context.taylorLeft = zetaTraceTaylor1Local(q, left, topo.leftSectionLocals, context.m, adCache);
			context.taylorRight = zetaTraceTaylor1Local(q, right, topo.rightSectionLocals, context.m, adCache);
		}
		return context;
	}

	ZetaSecond zetaTaylor1SecondLocalAtGauss(const std::vector<std::vector<Vec6d>> &q,
											 const unsigned int rod,
											 const GaussPoint &gp,
											 const std::vector<std::array<int, 6>> &sectionLocals,
											 const Eigen::Index,
											 const SecondTrace &trace,
											 const AdCache &adCache) const
	{
		SOFA_UNUSED(q);
		const Mat6d &A = adCache[rod][gp.section];
		const auto &secLocal = sectionLocals[gp.section];
		const double s = localS(gp, rod);
		const Mat6d M = Mat6d::Identity() - s * A;
		const Mat6d N = s * Mat6d::Identity() - 0.5 * s * s * A;

		ZetaSecond out;
		out.zetaStart = trace.zetaStarts[gp.section];
		out.zeta = out.zetaStart * M.transpose();
		addLocalDxiNT(out.zeta, secLocal, N);
		out.dzetaDs = -out.zetaStart * A.transpose();
		addLocalDxiNT(out.dzetaDs, secLocal, Mat6d::Identity() - s * A);
		out.Z = matmulLast6(trace.ZStarts[gp.section], M.transpose());
		out.dZDs = matmulLast6(trace.ZStarts[gp.section], -A.transpose());

		for (int c = 0; c < 6; ++c) {
			const int loc = secLocal[static_cast<std::size_t>(c)];
			if (loc < 0)
				continue;
			const Mat6d dAj = adBasisMatrices[static_cast<std::size_t>(c)];
			const Mat6d dM = -s * dAj;
			const Mat6d dN = -0.5 * s * s * dAj;
			MatX6d addZ = out.zetaStart * dM.transpose();
			addLocalDxiNT(addZ, secLocal, dN);
			MatX6d addDZ = -out.zetaStart * dAj.transpose();
			addLocalDxiNT(addDZ, secLocal, -s * dAj);
			addMatrixToTensorColumn(out.Z, loc, addZ);
			addMatrixToTensorColumn(out.dZDs, loc, addDZ);
		}
		return out;
	}

	ZetaSecond zetaTaylor1SecondCompactAtGauss(const std::vector<std::vector<Vec6d>> &q,
											   const unsigned int rod,
											   const GaussPoint &gp,
											   const Eigen::Index prefixRows,
											   const SecondTrace &trace,
											   const AdCache &adCache) const
	{
		SOFA_UNUSED(q);
		const Mat6d &A = adCache[rod][gp.section];
		const double s = localS(gp, rod);
		const Mat6d M = Mat6d::Identity() - s * A;
		const Mat6d N = s * Mat6d::Identity() - 0.5 * s * s * A;

		ZetaSecond out;
		out.zetaStart = trace.zetaStarts[gp.section];
		out.zeta = out.zetaStart * M.transpose();
		addSectionDxiNT(out.zeta, gp.section, N, prefixRows);
		out.dzetaDs = -out.zetaStart * A.transpose();
		addSectionDxiNT(out.dzetaDs, gp.section, Mat6d::Identity() - s * A, prefixRows);

		const Tensor6 &ZStart = trace.ZStarts[gp.section];
		out.Z = matmulLast6(ZStart, M.transpose());
		out.dZDs = matmulLast6(ZStart, -A.transpose());

		const Eigen::Index sectionBase = static_cast<Eigen::Index>(gp.section * 6);
		for (int c = 0; c < 6; ++c) {
			const Eigen::Index loc = sectionBase + c;
			if (loc < 0 || loc >= prefixRows)
				continue;
			const Mat6d dAj = adBasisMatrices[static_cast<std::size_t>(c)];
			const Mat6d dM = -s * dAj;
			const Mat6d dN = -0.5 * s * s * dAj;
			MatX6d addZ = out.zetaStart * dM.transpose();
			addSectionDxiNT(addZ, gp.section, dN, prefixRows);
			MatX6d addDZ = -out.zetaStart * dAj.transpose();
			addSectionDxiNT(addDZ, gp.section, -s * dAj, prefixRows);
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
				q, state.leftRod, gp, context.leftSectionLocals, context.exactLeft.first, exactPointSteps);
		const ZetaFirst z1 = zetaExactLocalAtGauss(
				q, state.rightRod, gp, context.rightSectionLocals, context.exactRight.first, exactPointSteps);
		const auto &sec0 = context.leftSectionLocals[state.section];
		const auto &sec1 = context.rightSectionLocals[state.section];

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

	Mat12x jacobianXiBase(const ShellState &state,
						  const std::vector<Transform> &bases) const
	{
		Mat12x B = Mat12x::Zero(12, 12);
		if (state.leftRod >= bases.size() || state.rightRod >= bases.size())
			return B;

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
		const Vec3d zero = Vec3d::Zero();

		const auto fillColumn = [&](const Eigen::Index col,
									const Vec3d &omega0,
									const Vec3d &rho0,
									const Vec3d &omega1,
									const Vec3d &rho1) {
			const Vec3d c = omega1 - Ct * omega0;
			const Vec3d dtheta = P * c;
			const Vec3d lambdaDtheta = state.lambda * dtheta;
			Vec3d eta = Vec3d::Zero();
			if (!isExactlyZero(lambdaDtheta))
				eta.noalias() = Jlam * lambdaDtheta;
			const Mat3d dP = dRightJacobianInvSO3Cached(dPCache, dtheta);
			const Mat3d dJlam = dRightJacobianSO3Cached(dJlamCache, lambdaDtheta);
			const Vec3d dRelKappa = c.cross(Ctk0);

			const Vec3d deltaKappa1 = -eta.cross(Atk0)
									+ state.lambda
									* (dJlam * relKappaTheta
									   + Jlam * (dP * relKappa + P * dRelKappa));
			const Vec3d dm = state.lambda * (C * c.cross(G1));
			const Vec3d deltaGamma1 = -eta.cross(Atmvec) + At * dm;
			const Vec3d deltaKappa2 = invH * dtheta;
			const Vec3d dn = invH * (-omega0.cross(R0tDr) + C * rho1 - rho0);
			const Vec3d deltaGamma2 = -eta.cross(Atnvec) + At * dn;

			B.col(col) << deltaKappa1, deltaGamma1, deltaKappa2, deltaGamma2;
		};

		const auto fillRigidColumns = [&](const Eigen::Index colOffset,
										  const Transform &base,
										  const Transform &point,
										  const bool leftRod) {
			for (int c = 0; c < 3; ++c) {
				Vec3d direction = Vec3d::Zero();
				direction[c] = 1.0;
				const Vec3d rho = point.R.transpose() * direction;
				if (leftRod)
					fillColumn(colOffset + c, zero, rho, zero, zero);
				else
					fillColumn(colOffset + c, zero, zero, zero, rho);
			}
			const Vec3d lever = point.r - base.r;
			for (int c = 0; c < 3; ++c) {
				Vec3d axis = Vec3d::Zero();
				axis[c] = 1.0;
				const Vec3d omega = point.R.transpose() * axis;
				const Vec3d rho = point.R.transpose() * axis.cross(lever);
				if (leftRod)
					fillColumn(colOffset + 3 + c, omega, rho, zero, zero);
				else
					fillColumn(colOffset + 3 + c, zero, zero, omega, rho);
			}
		};

		fillRigidColumns(0, bases[state.leftRod], state.left.g, true);
		fillRigidColumns(6, bases[state.rightRod], state.right.g, false);
		return B;
	}

	Cache buildCacheFirst(const std::vector<std::vector<Vec6d>> &q,
						  const std::vector<std::vector<Transform>> &starts,
						  const AdCache &adCache,
						  const GaussPoint &gp,
						  const ShellState &state,
						  const StripAssemblyContext &context,
						  const Vec12d &S) const
	{
		const Eigen::Index m = context.m;
		const ZetaFirst d0 = zetaTaylor1LocalAtGauss(
				q, state.leftRod, gp, context.leftSectionLocals, m, context.taylorLeft.first, adCache);
		const ZetaFirst d1 = zetaTaylor1LocalAtGauss(
				q, state.rightRod, gp, context.rightSectionLocals, m, context.taylorRight.first, adCache);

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
						   const AdCache &adCache,
						   const ExactPointCache &exactPointSteps,
						   const GaussPoint &gp,
						   const ShellState &state,
						   const StripAssemblyContext &context,
						   const Vec12d &S) const
	{
		Cache cache;
		cache.S = S;
		const Eigen::Index prefixRows = static_cast<Eigen::Index>(6 * (gp.section + 1));
		cache.compactRows = prefixRows;
		cache.Bpcs = jacobianXiAnalyticCompact(q, starts, exactPointSteps, gp, state, context, prefixRows);
		if (useEnergyGradientResidual)
			return cache;

		const SecondTrace &leftSecond = context.leftCompact
											? context.leftCompact->second
											: context.secondCompactLeft;
		const SecondTrace &rightSecond = context.rightCompact
											 ? context.rightCompact->second
											 : context.secondCompactRight;
		ZetaSecond d0 = zetaTaylor1SecondCompactAtGauss(
				q, state.leftRod, gp, prefixRows, leftSecond, adCache);
		ZetaSecond d1 = zetaTaylor1SecondCompactAtGauss(
				q, state.rightRod, gp, prefixRows, rightSecond, adCache);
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
		const Eigen::Index base = static_cast<Eigen::Index>(section * 6);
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

	void addBaseVector(AssemblyResult &result,
					   const unsigned int rod,
					   const Eigen::Ref<const Eigen::VectorXd> local) const
	{
		const Eigen::Index base = static_cast<Eigen::Index>(rod) * 6;
		if (!result.hasBaseTerms || local.size() < 6 || base + 6 > result.baseForce.size())
			return;
		result.baseForce.segment(base, 6).noalias() += local.segment(0, 6);
	}

	void addBaseMatrixBlock(MatXd &target,
							const unsigned int rowRod,
							const unsigned int colRod,
							const Eigen::Ref<const MatXd> block) const
	{
		const Eigen::Index row = static_cast<Eigen::Index>(rowRod) * 6;
		const Eigen::Index col = static_cast<Eigen::Index>(colRod) * 6;
		if (block.rows() != 6 || block.cols() != 6
			|| row + 6 > target.rows() || col + 6 > target.cols())
			return;
		target.block(row, col, 6, 6).noalias() += block;
	}

	void addQBaseMatrixBlock(MatXd &target,
							 const unsigned int qRod,
							 const unsigned int baseRod,
							 const Eigen::Index qRows,
							 const Eigen::Ref<const MatXd> block) const
	{
		const Eigen::Index qBase = static_cast<Eigen::Index>(qRod) * rodDofCount();
		const Eigen::Index bBase = static_cast<Eigen::Index>(baseRod) * 6;
		if (block.rows() != qRows || block.cols() != 6
			|| qRows < 0
			|| qBase + qRows > target.rows()
			|| bBase + 6 > target.cols())
			return;
		target.block(qBase, bBase, qRows, 6).noalias() += block;
	}

	void addBaseQMatrixBlock(MatXd &target,
							 const unsigned int baseRod,
							 const unsigned int qRod,
							 const Eigen::Index qRows,
							 const Eigen::Ref<const MatXd> block) const
	{
		const Eigen::Index bBase = static_cast<Eigen::Index>(baseRod) * 6;
		const Eigen::Index qBase = static_cast<Eigen::Index>(qRod) * rodDofCount();
		if (block.rows() != 6 || block.cols() != qRows
			|| qRows < 0
			|| bBase + 6 > target.rows()
			|| qBase + qRows > target.cols())
			return;
		target.block(bBase, qBase, 6, qRows).noalias() += block;
	}

	void addBaseForceOnly(AssemblyResult &result,
						  const double weight,
						  const StripAssemblyContext &context,
						  const ShellState &state,
						  const std::vector<Transform> &bases,
						  const Vec12d &S,
						  const SectionStrains &q,
						  const GaussPoint &gp) const
	{
		SOFA_UNUSED(context);
		if (!result.hasBaseTerms)
			return;
		const Mat12x Bbase = jacobianXiBaseFiniteDifference(q, bases, gp);
		const Eigen::VectorXd fBase = weight * Bbase.transpose() * S;
		addBaseVector(result, state.leftRod, fBase.segment(0, 6));
		addBaseVector(result, state.rightRod, fBase.segment(6, 6));
	}

		void addBaseForceAndTangent(AssemblyResult &result,
									const double weight,
									const StripAssemblyContext &context,
									const Cache &cache,
								const ShellState &state,
								const std::vector<Transform> &bases,
								const Mat12d &materialH,
								const SectionStrains &q,
								const GaussPoint &gp) const
	{
		if (!result.hasBaseTerms)
			return;
		const Mat12x Bbase = jacobianXiBaseFiniteDifference(q, bases, gp);
		const Eigen::VectorXd fBase = weight * Bbase.transpose() * cache.S;
		addBaseVector(result, state.leftRod, fBase.segment(0, 6));
		addBaseVector(result, state.rightRod, fBase.segment(6, 6));

		if (result.baseTangent.size() == 0 || result.qBaseTangent.size() == 0 || result.baseQTangent.size() == 0)
			return;

		const Mat12x HBbase = materialH * Bbase;
		const MatXd Kbb = weight * Bbase.transpose() * HBbase;
		addBaseMatrixBlock(result.baseTangent, state.leftRod, state.leftRod, Kbb.block(0, 0, 6, 6));
		addBaseMatrixBlock(result.baseTangent, state.leftRod, state.rightRod, Kbb.block(0, 6, 6, 6));
		addBaseMatrixBlock(result.baseTangent, state.rightRod, state.leftRod, Kbb.block(6, 0, 6, 6));
		addBaseMatrixBlock(result.baseTangent, state.rightRod, state.rightRod, Kbb.block(6, 6, 6, 6));

		const Eigen::Index p = cache.compactRows;
		if (p <= 0 || cache.Bpcs.cols() != 2 * p)
			return;
		const MatXd Kqb = weight * cache.Bpcs.transpose() * HBbase;
		addQBaseMatrixBlock(result.qBaseTangent, context.leftRod, state.leftRod, p, Kqb.block(0, 0, p, 6));
		addQBaseMatrixBlock(result.qBaseTangent, context.leftRod, state.rightRod, p, Kqb.block(0, 6, p, 6));
		addQBaseMatrixBlock(result.qBaseTangent, context.rightRod, state.leftRod, p, Kqb.block(p, 0, p, 6));
		addQBaseMatrixBlock(result.qBaseTangent, context.rightRod, state.rightRod, p, Kqb.block(p, 6, p, 6));

		addBaseQMatrixBlock(result.baseQTangent, state.leftRod, context.leftRod, p, Kqb.block(0, 0, p, 6).transpose());
		addBaseQMatrixBlock(result.baseQTangent, state.rightRod, context.leftRod, p, Kqb.block(0, 6, p, 6).transpose());
		addBaseQMatrixBlock(result.baseQTangent, state.leftRod, context.rightRod, p, Kqb.block(p, 0, p, 6).transpose());
		addBaseQMatrixBlock(result.baseQTangent, state.rightRod, context.rightRod, p, Kqb.block(p, 6, p, 6).transpose());
		}

		Mat12x jacobianXiBaseFiniteDifference(const SectionStrains &q,
											  const std::vector<Transform> &bases,
											  const GaussPoint &gp) const
		{
			Mat12x B = Mat12x::Zero(12, 12);
			if (gp.strip >= stripTopologyCache.size())
				return B;
			const auto &topo = stripTopologyCache[gp.strip];
			if (topo.leftRod >= bases.size() || topo.rightRod >= bases.size())
				return B;

			const auto columnDof = [&](const Eigen::Index localCol) {
				if (localCol < 6)
					return static_cast<Eigen::Index>(topo.leftRod) * 6 + localCol;
				return static_cast<Eigen::Index>(topo.rightRod) * 6 + (localCol - 6);
			};

			for (Eigen::Index col = 0; col < 12; ++col) {
				const Eigen::Index dof = columnDof(col);
				const double eps = baseFiniteDifferenceStep(dof);
				std::vector<Transform> plusBases = bases;
				std::vector<Transform> minusBases = bases;
				perturbBase(plusBases, dof, eps);
				perturbBase(minusBases, dof, -eps);
				const StartPoses startsPlus = Cosserat::shell::rodStartPoses(q, plusBases, rodXNodes);
				const StartPoses startsMinus = Cosserat::shell::rodStartPoses(q, minusBases, rodXNodes);
				const ShellState plus = shellStrainAt(q, startsPlus, gp.strip, gp.x, gp.lambda);
				const ShellState minus = shellStrainAt(q, startsMinus, gp.strip, gp.x, gp.lambda);
				B.col(col).noalias() = (plus.Xi - minus.Xi) / (2.0 * eps);
			}
			return B;
		}

		double baseFiniteDifferenceStep(const Eigen::Index dof) const
		{
			const bool angular = (dof % 6) >= 3;
			return angular ? 1.0e-6 : 1.0e-6 * std::max(1.0, std::abs(length));
		}

		void perturbBase(std::vector<Transform> &dst,
						 const Eigen::Index dof,
						 const double delta) const
		{
			const std::size_t rod = static_cast<std::size_t>(dof / 6);
			const int component = static_cast<int>(dof % 6);
			if (rod >= dst.size())
				return;
			if (component < 3) {
				dst[rod].r[component] += delta;
				return;
			}
			Vec3d axis = Vec3d::Zero();
			axis[component - 3] = 1.0;
			dst[rod].R = so3Exp(delta * axis) * dst[rod].R;
		}

		Eigen::VectorXd finiteDifferenceBaseForce(const VecCoord &x,
												 const std::vector<Transform> &bases) const
		{
			const Eigen::Index bDofs = static_cast<Eigen::Index>(baseDofCount());
			Eigen::VectorXd force = Eigen::VectorXd::Zero(bDofs);
			for (Eigen::Index col = 0; col < bDofs; ++col) {
				const double eps = baseFiniteDifferenceStep(col);
				std::vector<Transform> plusBases = bases;
				std::vector<Transform> minusBases = bases;
				perturbBase(plusBases, col, eps);
				perturbBase(minusBases, col, -eps);
				const AssemblyResult plus = assemble(x, plusBases, false, false, false, false);
				const AssemblyResult minus = assemble(x, minusBases, false, false, false, false);
				force[col] = (plus.energy - minus.energy) / (2.0 * eps);
			}
			return force;
		}

		void fillFiniteDifferenceBaseForce(AssemblyResult &result,
										   const VecCoord &x,
										   const std::vector<Transform> &bases) const
		{
			if (!result.hasBaseTerms
				|| result.baseForce.size() != static_cast<Eigen::Index>(baseDofCount()))
				return;
			result.baseForce = finiteDifferenceBaseForce(x, bases);
		}

		void fillFiniteDifferenceBaseTangent(AssemblyResult &result,
											 const VecCoord &x,
											 const std::vector<Transform> &bases,
											 const bool needGeometric) const
		{
			if (!result.hasBaseTerms
				|| result.qBaseTangent.size() == 0
				|| result.baseQTangent.size() == 0
				|| result.baseTangent.size() == 0)
				return;

			const Eigen::Index qDofs = static_cast<Eigen::Index>(qSize());
			const Eigen::Index bDofs = static_cast<Eigen::Index>(baseDofCount());
			if (result.force.size() != qDofs || result.baseForce.size() != bDofs)
				return;

			result.qBaseTangent.setZero();
			result.baseQTangent.setZero();
			result.baseTangent.setZero();

			const auto qResidualAt = [&](const VecCoord &xEval,
										 const std::vector<Transform> &baseEval) {
				return assemble(xEval, baseEval, true, needGeometric, false, false);
			};

			for (Eigen::Index col = 0; col < bDofs; ++col) {
				const double eps = baseFiniteDifferenceStep(col);
				std::vector<Transform> plusBases = bases;
				std::vector<Transform> minusBases = bases;
				perturbBase(plusBases, col, eps);
				perturbBase(minusBases, col, -eps);
				const AssemblyResult plus = qResidualAt(x, plusBases);
				const AssemblyResult minus = qResidualAt(x, minusBases);
				if (plus.force.size() == qDofs && minus.force.size() == qDofs)
					result.qBaseTangent.col(col).noalias() = (plus.force - minus.force) / (2.0 * eps);

				const Eigen::VectorXd plusBaseForce = finiteDifferenceBaseForce(x, plusBases);
				const Eigen::VectorXd minusBaseForce = finiteDifferenceBaseForce(x, minusBases);
				if (plusBaseForce.size() == bDofs && minusBaseForce.size() == bDofs)
					result.baseTangent.col(col).noalias() = (plusBaseForce - minusBaseForce) / (2.0 * eps);
			}
			result.baseQTangent = result.qBaseTangent.transpose();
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
		if (useEnergyGradientResidual) {
			const Eigen::VectorXd fLocal = weight * cache.Bpcs.transpose() * cache.S;
			const Eigen::Index leftBase = static_cast<Eigen::Index>(context.leftRod) * r;
			const Eigen::Index rightBase = static_cast<Eigen::Index>(context.rightRod) * r;
			for (Eigen::Index i = 0; i < p; ++i) {
				result.force[leftBase + i] += fLocal[i];
				result.force[rightBase + i] += fLocal[p + i];
			}
			return;
		}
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
		if (useEnergyGradientResidual) {
			const MatXd Klocal = weight * cache.Bpcs.transpose() * cache.materialH * cache.Bpcs;
			blocks.self[context.leftRod].topLeftCorner(p, p).noalias() +=
					Klocal.block(0, 0, p, p);
			blocks.self[context.rightRod].topLeftCorner(p, p).noalias() +=
					Klocal.block(p, p, p, p);
			blocks.crossLR[context.strip].topLeftCorner(p, p).noalias() +=
					Klocal.block(0, p, p, p);
			blocks.crossRL[context.strip].topLeftCorner(p, p).noalias() +=
					Klocal.block(p, 0, p, p);
			return;
		}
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
		if (needGeometric && !useEnergyGradientResidual)
			addCompactGeometricTangentToBlocks(*result.tangentBlocks, context, cache, weight);
	}

	MatXd compactMaterialTangentDense(const Cache &cache, const double weight) const
	{
		const Eigen::Index p = cache.compactRows;
		if (useEnergyGradientResidual)
			return weight * cache.Bpcs.transpose() * cache.materialH * cache.Bpcs;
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
			if (needGeometric && !useEnergyGradientResidual)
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
	, d_length(initData(&d_length, Real(1.0), "length", "Cylinder length."))
	, d_rodLengths(initData(&d_rodLengths, "rodLengths",
							"Optional per-rod lengths. If omitted or size != nRods, all rods use length."))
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
									   "Add the zeta-residual geometric tangent Kgeo. The energy-gradient residual uses its matching material tangent."))
	, d_useEnergyGradientResidual(initData(&d_useEnergyGradientResidual, true, "useEnergyGradientResidual",
									   "Assemble the energy-gradient residual B^T H (Xi-Xi0) with its matching material tangent."))
	, d_cacheTangentOnForce(initData(&d_cacheTangentOnForce, true, "cacheTangentOnForce",
									 "In addForce, also assemble and cache the exact tangent for reuse by implicit solvers."))
	, d_parallelAssembly(initData(&d_parallelAssembly, true, "parallelAssembly",
								  "Parallelize exact nonlinear Gauss-point assembly with per-task local reductions."))
	, d_parallelAssemblyThreads(initData(&d_parallelAssemblyThreads, 8u, "parallelAssemblyThreads",
										 "Number of worker tasks for parallelAssembly; 0 uses all available hardware threads."))
	, d_parallelAssemblyMinGaussPoints(initData(&d_parallelAssemblyMinGaussPoints, 64u, "parallelAssemblyMinGaussPoints",
												"Minimum number of Gauss points before parallelAssembly is used."))
	, d_drawStrainEnergy(initData(&d_drawStrainEnergy, true, "drawStrainEnergy",
								  "Draw shell strain energy density overlay when showForceFields is enabled."))
	, d_drawColorQuantity(initData(&d_drawColorQuantity, std::string("strainNorm"), "drawColorQuantity",
								   "Forcefield overlay scalar: 'energyDensity' or 'strainNorm'."))
	, d_drawAutoRange(initData(&d_drawAutoRange, true, "drawAutoRange",
							   "Use the current sampled scalar maximum as the forcefield overlay color range."))
	, d_drawEnergyMin(initData(&d_drawEnergyMin, Real(0.0), "drawEnergyMin",
							   "Minimum strain energy density for forcefield color overlay."))
	, d_drawEnergyMax(initData(&d_drawEnergyMax, Real(1.0), "drawEnergyMax",
							   "Maximum strain energy density for forcefield color overlay."))
	, d_drawOverlayAlpha(initData(&d_drawOverlayAlpha, Real(0.65), "drawOverlayAlpha",
								  "Alpha for the forcefield strain energy overlay."))
	, d_drawSamplesPerSection(initData(&d_drawSamplesPerSection, 6u, "drawSamplesPerSection",
									   "Number of forcefield overlay quads per section in the axial direction."))
		, d_drawSamplesPerStrip(initData(&d_drawSamplesPerStrip, 4u, "drawSamplesPerStrip",
										 "Number of forcefield overlay quads across each strip."))
		, d_useBaseFrameStatesInAssembly(initData(&d_useBaseFrameStatesInAssembly, false,
												  "useBaseFrameStatesInAssembly",
												  "Use linked Rigid3d baseFrameStates when assembling energy/residual/tangent. "
												  "Leave false when baseFrameStates are only used to place the overlay in world coordinates."))
		, d_baseFrameStatesAreIndependent(initData(&d_baseFrameStatesAreIndependent, false,
												   "baseFrameStatesAreIndependent",
												   "True only when baseFrameStates are independent per-rod G_a DOFs. "
												   "False for common shell base states or bases mapped from one common base; "
												   "in that case elastic base residual blocks are disabled."))
		, d_assembleBaseFrameForces(initData(&d_assembleBaseFrameForces, false,
											 "assembleBaseFrameForces",
											 "Also assemble the shell energy residual on per-rod Rigid3d baseFrameStates. "
											 "Direct base tangent blocks are controlled separately by assembleBaseFrameTangent."))
		, d_assembleBaseFrameTangent(initData(&d_assembleBaseFrameTangent, false,
											  "assembleBaseFrameTangent",
											  "Also assemble the direct q-base and base-base tangent blocks for assembleBaseFrameForces. "
											  "This is experimental with mapped parent states; the residual remains active when this is false."))
		, l_drawFrameState(initLink("drawFrameState",
									"Optional Rigid3d state used to place the forcefield overlay in world coordinates."))
		, l_baseFrameStates(initLink("baseFrameStates",
									 "Optional Rigid3d base states, one per rod. When set, shell assembly uses these dynamic bases."))
		, d_enableDiagnostics(initData(&d_enableDiagnostics, false, "enableDiagnostics",
									   "Store the last assembled residual/tangent/energy for Python validation."))
	, d_lastDofCount(initData(&d_lastDofCount, 0u, "lastDofCount",
							   "Number of scalar generalized coordinates in the last shell shell diagnostic assembly."))
	, d_lastEnergy(initData(&d_lastEnergy, Real(0.0), "lastEnergy",
							 "Last assembled shell shell strain energy."))
	, d_visualStrainEnergyDensity(initData(&d_visualStrainEnergyDensity, "visualStrainEnergyDensity",
										   "Cell-averaged shell strain energy density from the Gauss integration loop."))
	, d_visualStrainNorm(initData(&d_visualStrainNorm, "visualStrainNorm",
								  "Cell-averaged norm of Xi-Xi0 from the Gauss integration loop."))
	, d_lastInternalResidual(initData(&d_lastInternalResidual, "lastInternalResidual",
									  "Last positive Python-sign internal residual f_int before SOFA force sign conversion."))
	, d_lastTangentMatrix(initData(&d_lastTangentMatrix, "lastTangentMatrix",
								   "Last positive Python-sign internal tangent flattened row-major."))
	, m_impl(std::make_unique<Impl>())
{
	d_visualStrainEnergyDensity.setReadOnly(true);
	d_visualStrainNorm.setReadOnly(true);
}

template<typename DataTypes>
ShellHookeLawForceField<DataTypes>::~ShellHookeLawForceField() = default;

template<typename DataTypes>
void ShellHookeLawForceField<DataTypes>::init()
{
	Inherit::init();
	m_impl->configure(*this);
	if (d_useBaseFrameStatesInAssembly.getValue()
		&& d_assembleBaseFrameForces.getValue()
		&& !d_baseFrameStatesAreIndependent.getValue()) {
		msg_warning() << "assembleBaseFrameForces is ignored because baseFrameStatesAreIndependent=false. "
					  << "Common shell base states must not receive elastic base residual blocks.";
	}
	this->l_mechanicalStates.clear();
	this->l_mechanicalStates.add(this->mstate);
	if (m_impl->shouldAssembleBaseTerms(*this)) {
		if (l_baseFrameStates.size() == 1) {
			auto *baseState = l_baseFrameStates[0];
			if (baseState != nullptr)
				this->l_mechanicalStates.add(baseState);
		} else {
			for (unsigned int rod = 0; rod < d_nRods.getValue() && rod < l_baseFrameStates.size(); ++rod) {
				auto *baseState = l_baseFrameStates[rod];
				if (baseState != nullptr)
					this->l_mechanicalStates.add(baseState);
			}
		}
	}
	auto *state = this->mstate.get();
	if (!state) {
		msg_error() << "No Vec6d MechanicalObject found.";
		return;
	}
	const auto &rest = state->read(sofa::core::vec_id::read_access::restPosition)->getValue();
	const auto &pos = state->read(sofa::core::vec_id::read_access::position)->getValue();
	const std::size_t expectedEntries = static_cast<std::size_t>(d_nRods.getValue())
									  * d_nSections.getValue();
	m_impl->buildReference(rest.size() == expectedEntries ? rest : pos);
	if (d_enableDiagnostics.getValue() && pos.size() == expectedEntries) {
		const bool diagnosticTangent = true;
			const AssemblyResult &assembled = m_impl->assembleCached(pos, diagnosticTangent, diagnosticTangent && d_useGeometricStiffness.getValue(), *this);
		d_lastDofCount.setValue(static_cast<unsigned int>(assembled.force.size()));
		d_lastEnergy.setValue(static_cast<Real>(assembled.energy));
		writeWeightedAverageData(d_visualStrainEnergyDensity, assembled.cellEnergyDensity, assembled.cellMeasure);
		writeWeightedAverageData(d_visualStrainNorm, assembled.cellStrainNorm, assembled.cellMeasure);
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
	if (d_useBaseFrameStatesInAssembly.getValue()
		&& d_assembleBaseFrameForces.getValue()
		&& !d_baseFrameStatesAreIndependent.getValue()) {
		msg_warning() << "assembleBaseFrameForces is ignored because baseFrameStatesAreIndependent=false. "
					  << "Common shell base states must not receive elastic base residual blocks.";
	}
	this->l_mechanicalStates.clear();
	this->l_mechanicalStates.add(this->mstate);
	if (m_impl->shouldAssembleBaseTerms(*this)) {
		if (l_baseFrameStates.size() == 1) {
			auto *baseState = l_baseFrameStates[0];
			if (baseState != nullptr)
				this->l_mechanicalStates.add(baseState);
		} else {
			for (unsigned int rod = 0; rod < d_nRods.getValue() && rod < l_baseFrameStates.size(); ++rod) {
				auto *baseState = l_baseFrameStates[rod];
				if (baseState != nullptr)
					this->l_mechanicalStates.add(baseState);
			}
		}
	}
	auto *state = this->mstate.get();
	if (!state)
		return;
	const auto &rest = state->read(sofa::core::vec_id::read_access::restPosition)->getValue();
	const auto &pos = state->read(sofa::core::vec_id::read_access::position)->getValue();
	const std::size_t expectedEntries = static_cast<std::size_t>(d_nRods.getValue())
									  * d_nSections.getValue();
	m_impl->buildReference(rest.size() == expectedEntries ? rest : pos);
	if (d_enableDiagnostics.getValue() && pos.size() == expectedEntries) {
		const bool diagnosticTangent = true;
			const AssemblyResult &assembled = m_impl->assembleCached(pos, diagnosticTangent, diagnosticTangent && d_useGeometricStiffness.getValue(), *this);
		d_lastDofCount.setValue(static_cast<unsigned int>(assembled.force.size()));
		d_lastEnergy.setValue(static_cast<Real>(assembled.energy));
		writeWeightedAverageData(d_visualStrainEnergyDensity, assembled.cellEnergyDensity, assembled.cellMeasure);
		writeWeightedAverageData(d_visualStrainNorm, assembled.cellStrainNorm, assembled.cellMeasure);
		writeVectorData(d_lastInternalResidual, assembled.force);
		if (diagnosticTangent) {
			const MatXd K = m_impl->denseTangentOf(assembled);
			writeMatrixData(d_lastTangentMatrix, K);
		}
	}
}

template<typename DataTypes>
void ShellHookeLawForceField<DataTypes>::addForce(const sofa::core::MechanicalParams *mparams,
												  sofa::core::MultiVecDerivId fId)
{
	Inherit::addForce(mparams, fId);
	if (!mparams || !m_impl->shouldAssembleBaseTerms(*this))
		return;
	auto *state = this->mstate.get();
	if (!state)
		return;
	const VecCoord &x = mparams->readX(state)->getValue();
	const std::size_t expectedEntries = static_cast<std::size_t>(d_nRods.getValue())
									  * d_nSections.getValue();
	if (x.size() != expectedEntries)
		return;

	const bool precomputeTangent = d_cacheTangentOnForce.getValue();
	const AssemblyResult &assembled = m_impl->assembleCached(
			x, precomputeTangent, precomputeTangent && d_useGeometricStiffness.getValue(), *this);
	m_impl->addBaseForceToMultiVec(*this, fId, assembled, -1.0);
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
									  * d_nSections.getValue();
	if (x.size() != expectedEntries) {
		msg_error() << "shell shell state size must be nRods*nSections Vec6 entries. Got "
					<< x.size() << ", expected " << expectedEntries << ".";
		return;
	}

		const bool precomputeTangent = d_cacheTangentOnForce.getValue();
		const AssemblyResult &assembled = m_impl->assembleCached(
				x, precomputeTangent, precomputeTangent && d_useGeometricStiffness.getValue(), *this);
	writeWeightedAverageData(d_visualStrainEnergyDensity, assembled.cellEnergyDensity, assembled.cellMeasure);
	writeWeightedAverageData(d_visualStrainNorm, assembled.cellStrainNorm, assembled.cellMeasure);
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
												   sofa::core::MultiVecDerivId dfId)
{
	Inherit::addDForce(mparams, dfId);
	if (!mparams || !m_impl->shouldAssembleBaseTerms(*this))
		return;
	auto *state = this->mstate.get();
	if (!state)
		return;
	const VecCoord &x = mparams->readX(state)->getValue();
	const std::size_t expectedEntries = static_cast<std::size_t>(d_nRods.getValue())
									  * d_nSections.getValue();
	if (x.size() != expectedEntries)
		return;

	const AssemblyResult &assembled = m_impl->assembleCached(
			x, true, d_useGeometricStiffness.getValue(), *this);
	if (!assembled.hasBaseTerms
		|| assembled.qBaseTangent.size() == 0
		|| assembled.baseQTangent.size() == 0
		|| assembled.baseTangent.size() == 0)
		return;

	Eigen::VectorXd dxQ = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(6 * x.size()));
	const VecDeriv &sofaDx = mparams->readDx(state)->getValue();
	for (std::size_t i = 0; i < sofaDx.size() && i < x.size(); ++i)
		for (int c = 0; c < 6; ++c)
			dxQ[static_cast<Eigen::Index>(6 * i + c)] = sofaDx[i][c];

	const Eigen::VectorXd dxBase = m_impl->readBaseDx(*this, mparams);
	const Eigen::VectorXd dfQBase = assembled.qBaseTangent * dxBase;
	const Eigen::VectorXd dfBase = assembled.baseQTangent * dxQ + assembled.baseTangent * dxBase;
	const double kFactor = mparams->kFactorIncludingRayleighDamping(this->rayleighStiffness.getValue());

	auto &qData = *dfId[state].write();
	VecDeriv &dfQ = *qData.beginEdit();
	dfQ.resize(x.size());
	for (std::size_t i = 0; i < x.size(); ++i) {
		const Vec6d dfi = dfQBase.template segment<6>(static_cast<Eigen::Index>(6 * i));
		vec6ToDerivSubtract(dfQ[i], dfi, kFactor);
	}
	qData.endEdit();

	m_impl->addBaseDerivativeToMultiVec(*this, dfId, dfBase, -kFactor);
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
									  * d_nSections.getValue();
	if (x.size() != expectedEntries)
		return;

	const AssemblyResult &assembled = m_impl->assembleCached(x, true, d_useGeometricStiffness.getValue(), *this);
	writeWeightedAverageData(d_visualStrainEnergyDensity, assembled.cellEnergyDensity, assembled.cellMeasure);
	writeWeightedAverageData(d_visualStrainNorm, assembled.cellStrainNorm, assembled.cellMeasure);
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
									  * d_nSections.getValue();
	if (x.size() != expectedEntries)
		return;

	const AssemblyResult &assembled = m_impl->assembleCached(x, true, d_useGeometricStiffness.getValue(), *this);
	writeWeightedAverageData(d_visualStrainEnergyDensity, assembled.cellEnergyDensity, assembled.cellMeasure);
	writeWeightedAverageData(d_visualStrainNorm, assembled.cellStrainNorm, assembled.cellMeasure);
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
	m_impl->addBaseTermsToMatrix(*this, matrix, -kFactor, assembled);
}

template<typename DataTypes>
double ShellHookeLawForceField<DataTypes>::getPotentialEnergy(const sofa::core::MechanicalParams *mparams,
																	const DataVecCoord &d_x) const
{
	SOFA_UNUSED(mparams);
	const VecCoord &x = d_x.getValue();
	const std::size_t expectedEntries = static_cast<std::size_t>(d_nRods.getValue())
									  * d_nSections.getValue();
		if (x.size() != expectedEntries)
			return 0.0;
		return m_impl->assembleCached(x, false, false, *this).energy;
	}

template<typename DataTypes>
void ShellHookeLawForceField<DataTypes>::draw(const sofa::core::visual::VisualParams *vparams)
{
	const auto *state = this->getMState();
	if (!state)
		return;
	const VecCoord &x = state->read(sofa::core::vec_id::read_access::position)->getValue();
	m_impl->drawStrainEnergyOverlay(vparams, x, *this);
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
