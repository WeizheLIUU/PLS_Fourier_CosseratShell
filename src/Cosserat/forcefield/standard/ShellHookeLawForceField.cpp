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
	double x = 0.0;
	double y = 0.0;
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

struct AssemblyResult {
	Eigen::VectorXd force;
	MatXd tangent;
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

Mat3d dRightJacobianSO3(const Vec3d &w, const Vec3d &dw)
{
	const Mat3d W = hat3(w);
	const Mat3d dW = hat3(dw);
	const double th = w.norm();
	if (th < 1e-8)
		return -0.5 * dW + (1.0 / 6.0) * (W * dW + dW * W);

	const double c = std::cos(th);
	const double s = std::sin(th);
	const double dth = w.dot(dw) / th;
	const double A = (1.0 - c) / (th * th);
	const double B = (th - s) / (th * th * th);
	const double dA = ((th * s - 2.0 * (1.0 - c)) / (th * th * th)) * dth;
	const double dB = ((th * (1.0 - c) - 3.0 * (th - s)) / std::pow(th, 4)) * dth;
	return -dA * W - A * dW + dB * (W * W) + B * (W * dW + dW * W);
}

Mat3d dRightJacobianInvSO3(const Vec3d &w, const Vec3d &dw)
{
	const Mat3d W = hat3(w);
	const Mat3d dW = hat3(dw);
	const double th = w.norm();
	if (th < 1e-8)
		return 0.5 * dW + (1.0 / 12.0) * (W * dW + dW * W);

	const double c = std::cos(th);
	const double s = std::sin(th);
	const double dth = w.dot(dw) / th;
	const double coef = 1.0 / (th * th) - (1.0 + c) / (2.0 * th * s);
	const double num = 1.0 + c;
	const double den = 2.0 * th * s;
	const double dnum = -s;
	const double dden = 2.0 * (s + th * c);
	const double dg = (dnum * den - num * dden) / (den * den);
	const double dcoef = (-2.0 / (th * th * th) - dg) * dth;
	return 0.5 * dW + dcoef * (W * W) + coef * (W * dW + dW * W);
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
	bool closed = true;
	double length = 1.0;
	double radius = 0.05;
	double width = 0.10;
	std::string geometryMode = "cylinder";
	std::vector<double> basePositions;
	Mat12d H = Mat12d::Zero();
	bool useLinearizedStiffness = false;
	std::array<Mat6d, 6> adBasisMatrices;
	std::vector<double> xNodes;
	std::vector<Transform> rodBases;
	std::vector<GaussPoint> gaussPoints;
	std::vector<Vec12d> referenceXi;
	VecCoord linearRestX;
	MatXd linearTangent;
	bool linearTangentValid = false;
	bool parallelAssembly = false;
	unsigned int parallelAssemblyThreads = 0;
	unsigned int parallelAssemblyMinGaussPoints = 64;
	bool assemblyCacheValid = false;
	bool assemblyCacheHasTangent = false;
	bool assemblyCacheGeometric = false;
	VecCoord assemblyCacheX;
	AssemblyResult assemblyCache;

	std::size_t qSize() const { return static_cast<std::size_t>(nRods) * nSections * 6; }
	unsigned int stripCount() const { return closed ? nRods : (nRods > 0 ? nRods - 1 : 0); }

	void configure(const ShellHookeLawForceField<DataTypes> &owner)
	{
		nRods = owner.d_nRods.getValue();
		nSections = owner.d_nSections.getValue();
		closed = owner.d_closed.getValue();
		length = owner.d_length.getValue();
		radius = owner.d_radius.getValue();
		width = owner.d_width.getValue();
		geometryMode = owner.d_geometryMode.getValue();
		const auto &basePosData = owner.d_basePositions.getValue();
		basePositions.assign(basePosData.begin(), basePosData.end());
		useLinearizedStiffness = owner.d_useLinearizedStiffness.getValue();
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

		buildGaussPoints();
		invalidateCache();
	}

	void buildReference(const VecCoord &rest)
	{
		referenceXi.clear();
		linearRestX.clear();
		linearTangent.resize(0, 0);
		linearTangentValid = false;
		invalidateCache();
		if (rest.size() != nRods * nSections)
			return;
		linearRestX = rest;
		const auto q = toSections(rest);
		const auto starts = rodStartPoses(q);
		referenceXi.reserve(gaussPoints.size());
		for (const auto &gp : gaussPoints)
			referenceXi.push_back(shellStrain(q, starts, gp).Xi);
		if (useLinearizedStiffness) {
			linearTangent = assemble(rest, true, false).tangent;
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

	const AssemblyResult &assembleCached(const VecCoord &x,
										 const bool needTangent,
										 const bool needGeometric)
	{
		if (useLinearizedStiffness) {
			const bool cacheUsable = assemblyCacheValid
								  && sameCoords(assemblyCacheX, x)
								  && (!needTangent || assemblyCacheHasTangent);
			if (!cacheUsable) {
				assemblyCache = assembleLinearized(x, needTangent);
				assemblyCacheX = x;
				assemblyCacheValid = true;
				assemblyCacheHasTangent = needTangent;
				assemblyCacheGeometric = false;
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
				q[rod][sec] = coordToVec6(x[rod * nSections + sec]);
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

	AssemblyResult assembleLinearized(const VecCoord &x, const bool needTangent) const
	{
		AssemblyResult result;
		result.force = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		if (needTangent)
			result.tangent = MatXd::Zero(static_cast<Eigen::Index>(qSize()), static_cast<Eigen::Index>(qSize()));
		if (!linearTangentValid || x.size() != nRods * nSections || linearRestX.size() != x.size())
			return result;

		Eigen::VectorXd dq = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		for (std::size_t i = 0; i < x.size(); ++i) {
			const Vec6d xi = coordToVec6(x[i]);
			const Vec6d x0 = coordToVec6(linearRestX[i]);
			dq.template segment<6>(static_cast<Eigen::Index>(6 * i)) = xi - x0;
		}
		result.force = linearTangent * dq;
		result.energy = 0.5 * dq.dot(result.force);
		if (needTangent)
			result.tangent = linearTangent;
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

	struct StripAssemblyContext {
		std::vector<int> active;
		std::vector<int> activePos;
		Eigen::Index m = 0;
		FirstTrace exactLeft;
		FirstTrace exactRight;
		FirstTrace taylorLeft;
		FirstTrace taylorRight;
		SecondTrace secondLeft;
		SecondTrace secondRight;
	};

	AssemblyResult assemble(const VecCoord &x, const bool needTangent, const bool needGeometric) const
	{
		AssemblyResult result = makeEmptyAssembly(needTangent);

		const auto q = toSections(x);
		const auto starts = rodStartPoses(q);
		const ExactStepCache exactSteps = needTangent ? buildExactStepCache(q) : ExactStepCache{};
		std::vector<StripAssemblyContext> stripContexts;
		stripContexts.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip)
			stripContexts.push_back(buildStripContext(q, strip, needTangent, exactSteps));

		if (shouldUseParallelAssembly(needTangent))
			return assembleParallel(q, starts, stripContexts, needTangent, needGeometric);

		addGaussRange(result, q, starts, stripContexts, needTangent, needGeometric, 0, gaussPoints.size());
		return result;
	}

private:
	using SectionStrains = std::vector<std::vector<Vec6d>>;
	using StartPoses = std::vector<std::vector<Transform>>;

	struct Cache {
		Vec12d S = Vec12d::Zero();
		Mat12x Bpcs;
		Mat12x Bzeta;
		MatX6d zeta;
		Tensor6 Z;
		Tensor6 dZdx1;
		Tensor6 dZdx2;
		Mat6d Axi1 = Mat6d::Zero();
		Mat6d Axi2 = Mat6d::Zero();
	};

	AssemblyResult makeEmptyAssembly(const bool needTangent) const
	{
		AssemblyResult result;
		const Eigen::Index n = static_cast<Eigen::Index>(qSize());
		result.force = Eigen::VectorXd::Zero(n);
		if (needTangent)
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
							  const std::vector<StripAssemblyContext> &stripContexts,
							  const bool needTangent,
							  const bool needGeometric,
							  const std::size_t gpIndex) const
	{
		const auto &gp = gaussPoints[gpIndex];
		const ShellState state = shellStrain(q, starts, gp);
		const Vec12d xiRef = gpIndex < referenceXi.size() ? referenceXi[gpIndex] : Vec12d::Zero();
		const Vec12d delta = state.Xi - xiRef;
		const Vec12d S = H * delta;
		result.energy += 0.5 * gp.weight * delta.dot(S);

		const auto &context = stripContexts[gp.strip];
		if (needTangent) {
			const Cache cache = buildCacheSecond(q, starts, gp, state, context, S);
			addForceAndTangent(result, gp.weight, context.active, cache, needGeometric);
		} else {
			const Cache cache = buildCacheFirst(q, starts, gp, state, context, S);
			addForceOnly(result, gp.weight, context.active, cache);
		}
	}

	void addGaussRange(AssemblyResult &result,
					   const SectionStrains &q,
					   const StartPoses &starts,
					   const std::vector<StripAssemblyContext> &stripContexts,
					   const bool needTangent,
					   const bool needGeometric,
					   const std::size_t begin,
					   const std::size_t end) const
	{
		for (std::size_t gpIndex = begin; gpIndex < end; ++gpIndex)
			addGaussContribution(result, q, starts, stripContexts, needTangent, needGeometric, gpIndex);
	}

	AssemblyResult assembleParallel(const SectionStrains &q,
									const StartPoses &starts,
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
											[this, &q, &starts, &stripContexts, needTangent, needGeometric, begin, end]() {
												AssemblyResult local = makeEmptyAssembly(needTangent);
												addGaussRange(local, q, starts, stripContexts, needTangent, needGeometric, begin, end);
												return local;
											}));
		}

		AssemblyResult result = makeEmptyAssembly(needTangent);
		for (auto &future : futures) {
			AssemblyResult local = future.get();
			result.force.noalias() += local.force;
			if (needTangent)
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
				for (const double sh : abscissae) {
					for (const double th : abscissae) {
						const double s = 0.5 * Lk * (1.0 + sh);
						const double y = 0.5 * h * (1.0 + th);
						GaussPoint gp;
						gp.strip = strip;
						gp.section = sec;
						gp.x = xNodes[sec] + s;
						gp.y = y;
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
						   const GaussPoint &gp) const
	{
		ShellState state;
		state.strip = gp.strip;
		const auto [left, right] = stripPair(gp.strip);
		state.leftRod = left;
		state.rightRod = right;
		state.left = rodStateAtX(q, starts, left, gp.x);
		state.right = rodStateAtX(q, starts, right, gp.x);
		state.section = state.left.section;
		state.s = state.left.s;
		state.h = stripWidth(gp.strip);
		state.lambda = gp.y / state.h;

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
		active.reserve(2 * nSections * 6);
		for (const unsigned int rod : {rod0, rod1}) {
			const int start = static_cast<int>(rod * nSections * 6);
			for (unsigned int i = 0; i < nSections * 6; ++i)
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
		std::array<int, 6> out{};
		const int base = static_cast<int>((rod * nSections + section) * 6);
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
			const MatX6d dxi = localDxiRows(secLocal, m);
			const Mat6d &P = exactSteps[rod][sec].P;
			const Mat6d &Jloc = exactSteps[rod][sec].Jloc;
			MatX6d zetaEnd = zetaStart * P.transpose() + dxi * Jloc.transpose();
			ends.push_back(zetaEnd);
			zetaStart = zetaEnd;
		}
		return {starts, ends};
	}

	ZetaFirst zetaExactLocalAtX(const std::vector<std::vector<Vec6d>> &q,
								const unsigned int rod,
								const double x,
								const std::vector<int> &active,
								const std::vector<int> &activePos,
								const std::vector<MatX6d> &traceStarts) const
	{
		const Eigen::Index m = static_cast<Eigen::Index>(active.size());
		const auto [sec, s] = findSection(x);
		const Mat6d A = adSE3(q[rod][sec]);
		const auto secLocal = sectionLocalIndices(rod, sec, activePos);
		const MatX6d dxi = localDxiRows(secLocal, m);
		const Mat6d P = adjointExpSE3(q[rod][sec], -s);
		const Mat6d Jloc = s * rightJacobianSE3(s * q[rod][sec]);

		ZetaFirst out;
		out.zetaStart = traceStarts[sec];
		out.zeta = out.zetaStart * P.transpose() + dxi * Jloc.transpose();
		out.dzetaDs = dxi - out.zeta * A.transpose();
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
			const MatX6d dxi = localDxiRows(secLocal, m);
			const Mat6d M = Mat6d::Identity() - Lk * A;
			const Mat6d N = Lk * Mat6d::Identity() - 0.5 * Lk * Lk * A;
			MatX6d zetaEnd = zetaStart * M.transpose() + dxi * N.transpose();
			ends.push_back(zetaEnd);
			zetaStart = zetaEnd;
		}
		return {starts, ends};
	}

	ZetaFirst zetaTaylor1LocalAtX(const std::vector<std::vector<Vec6d>> &q,
								  const unsigned int rod,
								  const double x,
								  const std::vector<int> &activePos,
								  const Eigen::Index m,
								  const std::vector<MatX6d> &traceStarts) const
	{
		const auto [sec, s] = findSection(x);
		const Mat6d A = adSE3(q[rod][sec]);
		const auto secLocal = sectionLocalIndices(rod, sec, activePos);
		const MatX6d dxi = localDxiRows(secLocal, m);
		const Mat6d M = Mat6d::Identity() - s * A;
		const Mat6d N = s * Mat6d::Identity() - 0.5 * s * s * A;
		ZetaFirst out;
		out.zetaStart = traceStarts[sec];
		out.zeta = out.zetaStart * M.transpose() + dxi * N.transpose();
		out.dzetaDs = -out.zetaStart * A.transpose() + dxi - s * (dxi * A.transpose());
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
			const MatX6d dxi = localDxiRows(secLocal, m);
			const Mat6d M = Mat6d::Identity() - Lk * A;
			const Mat6d N = Lk * Mat6d::Identity() - 0.5 * Lk * Lk * A;
			MatX6d zetaEnd = zetaStart * M.transpose() + dxi * N.transpose();
			Tensor6 ZEnd = matmulLast6(ZStart, M.transpose());
			for (int c = 0; c < 6; ++c) {
				const int loc = secLocal[static_cast<std::size_t>(c)];
				if (loc < 0)
					continue;
				const Mat6d dM = -Lk * adBasisMatrices[static_cast<std::size_t>(c)];
				const Mat6d dN = -0.5 * Lk * Lk * adBasisMatrices[static_cast<std::size_t>(c)];
				const MatX6d add = zetaStart * dM.transpose() + dxi * dN.transpose();
				addMatrixToTensorColumn(ZEnd, loc, add);
			}
			zetaStart = zetaEnd;
			ZStart = ZEnd;
		}
		return trace;
	}

	StripAssemblyContext buildStripContext(const std::vector<std::vector<Vec6d>> &q,
										   const unsigned int strip,
										   const bool needTangent,
										   const ExactStepCache &exactSteps) const
	{
		const auto [left, right] = stripPair(strip);
		StripAssemblyContext context;
		context.active = activeDofs(left, right);
		context.activePos = activePositions(context.active);
		context.m = static_cast<Eigen::Index>(context.active.size());
		if (needTangent) {
			context.exactLeft = zetaTraceExactLocal(q, left, context.active, context.activePos, exactSteps);
			context.exactRight = zetaTraceExactLocal(q, right, context.active, context.activePos, exactSteps);
			context.secondLeft = zetaTraceTaylor1SecondLocal(q, left, context.activePos, context.m);
			context.secondRight = zetaTraceTaylor1SecondLocal(q, right, context.activePos, context.m);
		} else {
			context.taylorLeft = zetaTraceTaylor1Local(q, left, context.activePos, context.m);
			context.taylorRight = zetaTraceTaylor1Local(q, right, context.activePos, context.m);
		}
		return context;
	}

	ZetaSecond zetaTaylor1SecondLocalAtX(const std::vector<std::vector<Vec6d>> &q,
										 const unsigned int rod,
										 const double x,
										 const std::vector<int> &activePos,
										 const Eigen::Index m,
										 const SecondTrace &trace) const
	{
		const auto [sec, s] = findSection(x);
		const Mat6d A = adSE3(q[rod][sec]);
		const auto secLocal = sectionLocalIndices(rod, sec, activePos);
		const MatX6d dxi = localDxiRows(secLocal, m);
		const Mat6d M = Mat6d::Identity() - s * A;
		const Mat6d N = s * Mat6d::Identity() - 0.5 * s * s * A;

		ZetaSecond out;
		out.zetaStart = trace.zetaStarts[sec];
		out.zeta = out.zetaStart * M.transpose() + dxi * N.transpose();
		out.dzetaDs = -out.zetaStart * A.transpose() + dxi - s * (dxi * A.transpose());
		out.Z = matmulLast6(trace.ZStarts[sec], M.transpose());
		out.dZDs = matmulLast6(trace.ZStarts[sec], -A.transpose());

		for (int c = 0; c < 6; ++c) {
			const int loc = secLocal[static_cast<std::size_t>(c)];
			if (loc < 0)
				continue;
			const Mat6d dAj = adBasisMatrices[static_cast<std::size_t>(c)];
			const Mat6d dM = -s * dAj;
			const Mat6d dN = -0.5 * s * s * dAj;
			const MatX6d addZ = out.zetaStart * dM.transpose() + dxi * dN.transpose();
			const MatX6d addDZ = -out.zetaStart * dAj.transpose() - s * (dxi * dAj.transpose());
			addMatrixToTensorColumn(out.Z, loc, addZ);
			addMatrixToTensorColumn(out.dZDs, loc, addDZ);
		}
		return out;
	}

	Mat12x jacobianXiAnalyticLocal(const std::vector<std::vector<Vec6d>> &q,
								   const std::vector<std::vector<Transform>> &starts,
								   const GaussPoint &gp,
								   const ShellState &state,
								   const StripAssemblyContext &context) const
	{
		const Eigen::Index m = context.m;
		const ZetaFirst z0 = zetaExactLocalAtX(
				q, state.leftRod, gp.x, context.active, context.activePos, context.exactLeft.first);
		const ZetaFirst z1 = zetaExactLocalAtX(
				q, state.rightRod, gp.x, context.active, context.activePos, context.exactRight.first);
		const auto sec0 = sectionLocalIndices(state.leftRod, state.section, context.activePos);
		const auto sec1 = sectionLocalIndices(state.rightRod, state.section, context.activePos);
		const MatX6d dxi0Rows = localDxiRows(sec0, m);
		const MatX6d dxi1Rows = localDxiRows(sec1, m);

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
		const Mat3d Arot = so3Exp(state.lambda * theta);
		const Mat3d At = Arot.transpose();
		const Mat3d P = so3RightJacobianInv(theta);
		const Mat3d Jlam = so3RightJacobian(state.lambda * theta);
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
			const Vec6d dxi0 = dxi0Rows.row(j).transpose();
			const Vec6d dxi1 = dxi1Rows.row(j).transpose();
			const Vec3d dk0 = dxi0.template segment<3>(0);
			const Vec3d dG0 = dxi0.template segment<3>(3);
			const Vec3d dk1 = dxi1.template segment<3>(0);
			const Vec3d dG1 = dxi1.template segment<3>(3);

			const Vec3d c = omega1 - C.transpose() * omega0;
			const Vec3d dtheta = P * c;
			const Vec3d eta = Jlam * (state.lambda * dtheta);
			const Mat3d dP = dRightJacobianInvSO3(theta, dtheta);
			const Mat3d dJlam = dRightJacobianSO3(state.lambda * theta, state.lambda * dtheta);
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

	Cache buildCacheFirst(const std::vector<std::vector<Vec6d>> &q,
						  const std::vector<std::vector<Transform>> &starts,
						  const GaussPoint &gp,
						  const ShellState &state,
						  const StripAssemblyContext &context,
						  const Vec12d &S) const
	{
		const Eigen::Index m = context.m;
		const ZetaFirst d0 = zetaTaylor1LocalAtX(
				q, state.leftRod, gp.x, context.activePos, m, context.taylorLeft.first);
		const ZetaFirst d1 = zetaTaylor1LocalAtX(
				q, state.rightRod, gp.x, context.activePos, m, context.taylorRight.first);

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
						   const GaussPoint &gp,
						   const ShellState &state,
						   const StripAssemblyContext &context,
						   const Vec12d &S) const
	{
		const Eigen::Index m = context.m;
		const ZetaSecond d0 = zetaTaylor1SecondLocalAtX(
				q, state.leftRod, gp.x, context.activePos, m, context.secondLeft);
		const ZetaSecond d1 = zetaTaylor1SecondLocalAtX(
				q, state.rightRod, gp.x, context.activePos, m, context.secondRight);

		Cache cache;
		cache.S = S;
		cache.Bpcs = jacobianXiAnalyticLocal(q, starts, gp, state, context);
		cache.zeta = (1.0 - state.lambda) * d0.zeta + state.lambda * d1.zeta;
		const MatX6d dzetaDx1 = (1.0 - state.lambda) * d0.dzetaDs + state.lambda * d1.dzetaDs;
		const MatX6d dzetaDx2 = (d1.zeta - d0.zeta) / state.h;
		cache.Axi1 = adSE3(state.xi1);
		cache.Axi2 = adSE3(state.xi2);
		cache.Bzeta = Mat12x::Zero(12, m);
		cache.Bzeta.topRows(6) = (dzetaDx1 + cache.zeta * cache.Axi1.transpose()).transpose();
		cache.Bzeta.bottomRows(6) = (dzetaDx2 + cache.zeta * cache.Axi2.transpose()).transpose();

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

	void addForceOnly(AssemblyResult &result, const double weight, const std::vector<int> &active, const Cache &cache) const
	{
		const Eigen::VectorXd fLocal = weight * cache.Bzeta.transpose() * cache.S;
		for (Eigen::Index i = 0; i < fLocal.size(); ++i)
			result.force[active[static_cast<std::size_t>(i)]] += fLocal[i];
	}

	void addForceAndTangent(AssemblyResult &result,
							const double weight,
							const std::vector<int> &active,
							const Cache &cache,
							const bool needGeometric) const
	{
		addForceOnly(result, weight, active, cache);
		MatXd Klocal = weight * (cache.Bzeta.transpose() * H * cache.Bpcs);
		if (needGeometric)
			Klocal += weight * kgeoFromCache(cache);
		for (Eigen::Index i = 0; i < Klocal.rows(); ++i)
			for (Eigen::Index j = 0; j < Klocal.cols(); ++j)
				result.tangent(active[static_cast<std::size_t>(i)], active[static_cast<std::size_t>(j)]) += Klocal(i, j);
	}

	MatXd kgeoFromCache(const Cache &cache) const
	{
		const Eigen::Index m = cache.zeta.rows();
		MatXd out = MatXd::Zero(m, m);
		const Vec6d S1 = cache.S.template segment<6>(0);
		const Vec6d S2 = cache.S.template segment<6>(6);
		const Vec6d A1tS1 = cache.Axi1.transpose() * S1;
		const Vec6d A2tS2 = cache.Axi2.transpose() * S2;

		for (int a = 0; a < 6; ++a) {
			out.noalias() += S1[a] * cache.dZdx1.a[a];
			out.noalias() += S2[a] * cache.dZdx2.a[a];
			out.noalias() += A1tS1[a] * cache.Z.a[a];
			out.noalias() += A2tS2[a] * cache.Z.a[a];
		}

		MatX6d adjB1(m, 6);
		MatX6d adjB2(m, 6);
		for (Eigen::Index j = 0; j < m; ++j) {
			const Vec6d b1 = cache.Bpcs.template block<6, 1>(0, j);
			const Vec6d b2 = cache.Bpcs.template block<6, 1>(6, j);
			adjB1.row(j) = adTVector(b1, S1).transpose();
			adjB2.row(j) = adTVector(b2, S2).transpose();
		}
		out.noalias() += cache.zeta * adjB1.transpose();
		out.noalias() += cache.zeta * adjB2.transpose();
		return out;
	}
};

template<typename DataTypes>
ShellHookeLawForceField<DataTypes>::ShellHookeLawForceField()
	: d_nRods(initData(&d_nRods, 6u, "nRods", "Number of Cosserat rods around the cylindrical shell."))
	, d_nSections(initData(&d_nSections, 3u, "nSections", "Number of PCS sections per rod."))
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
	m_impl->buildReference(rest.size() == d_nRods.getValue() * d_nSections.getValue() ? rest : pos);
	if (d_enableDiagnostics.getValue() && pos.size() == d_nRods.getValue() * d_nSections.getValue()) {
		const AssemblyResult &assembled = m_impl->assembleCached(pos, true, d_useGeometricStiffness.getValue());
		d_lastDofCount.setValue(static_cast<unsigned int>(assembled.force.size()));
		d_lastEnergy.setValue(static_cast<Real>(assembled.energy));
		writeVectorData(d_lastInternalResidual, assembled.force);
		writeMatrixData(d_lastTangentMatrix, assembled.tangent);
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
	m_impl->buildReference(rest.size() == d_nRods.getValue() * d_nSections.getValue() ? rest : pos);
	if (d_enableDiagnostics.getValue() && pos.size() == d_nRods.getValue() * d_nSections.getValue()) {
		const AssemblyResult &assembled = m_impl->assembleCached(pos, true, d_useGeometricStiffness.getValue());
		d_lastDofCount.setValue(static_cast<unsigned int>(assembled.force.size()));
		d_lastEnergy.setValue(static_cast<Real>(assembled.energy));
		writeVectorData(d_lastInternalResidual, assembled.force);
		writeMatrixData(d_lastTangentMatrix, assembled.tangent);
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
	if (x.size() != d_nRods.getValue() * d_nSections.getValue()) {
		msg_error() << "shell shell state size must be nRods*nSections Vec6 entries. Got "
					<< x.size() << ", expected " << d_nRods.getValue() * d_nSections.getValue() << ".";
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
	if (x.size() != d_nRods.getValue() * d_nSections.getValue())
		return;

	const AssemblyResult &assembled = m_impl->assembleCached(
			x, true, d_useGeometricStiffness.getValue());
	if (d_enableDiagnostics.getValue()) {
		d_lastDofCount.setValue(static_cast<unsigned int>(assembled.force.size()));
		d_lastEnergy.setValue(static_cast<Real>(assembled.energy));
		writeVectorData(d_lastInternalResidual, assembled.force);
		writeMatrixData(d_lastTangentMatrix, assembled.tangent);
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
	if (x.size() != d_nRods.getValue() * d_nSections.getValue())
		return;

	const AssemblyResult &assembled = m_impl->assembleCached(
			x, true, d_useGeometricStiffness.getValue());
	if (d_enableDiagnostics.getValue()) {
		d_lastDofCount.setValue(static_cast<unsigned int>(assembled.force.size()));
		d_lastEnergy.setValue(static_cast<Real>(assembled.energy));
		writeVectorData(d_lastInternalResidual, assembled.force);
		writeMatrixData(d_lastTangentMatrix, assembled.tangent);
	}

	const auto mref = matrix->getMatrix(this->mstate);
	sofa::linearalgebra::BaseMatrix *mat = mref.matrix;
	if (!mat)
		return;
	const unsigned int offset = mref.offset;
	const double kFactor = mparams
								 ? mparams->kFactorIncludingRayleighDamping(-this->rayleighStiffness.getValue())
								 : 1.0;
	for (Eigen::Index i = 0; i < assembled.tangent.rows(); ++i)
		for (Eigen::Index j = 0; j < assembled.tangent.cols(); ++j) {
			const double kij = assembled.tangent(i, j);
			if (kij != 0.0)
				mat->add(offset + static_cast<unsigned int>(i),
						 offset + static_cast<unsigned int>(j),
						 static_cast<SReal>(-kFactor * kij));
		}
}

template<typename DataTypes>
double ShellHookeLawForceField<DataTypes>::getPotentialEnergy(const sofa::core::MechanicalParams *mparams,
																	const DataVecCoord &d_x) const
{
	SOFA_UNUSED(mparams);
	const VecCoord &x = d_x.getValue();
	if (x.size() != d_nRods.getValue() * d_nSections.getValue())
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
