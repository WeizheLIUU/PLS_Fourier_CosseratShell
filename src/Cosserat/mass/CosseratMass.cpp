/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 *                                                                             *
 * This library is free software; you can redistribute it and/or modify it     *
 * under the terms of the GNU Lesser General Public License as published by    *
 * the Free Software Foundation; either version 2.1 of the License, or         *
 * (at your option) any later version.                                         *
 ******************************************************************************/
#define SOFA_COSSERAT_CPP_CosseratMass

#include <Cosserat/mass/CosseratMass.h>
#include <Cosserat/utils/ShellKinematics.h>

#include <sofa/core/MechanicalParams.h>
#include <sofa/core/ObjectFactory.h>
#include <sofa/core/objectmodel/Context.h>
#include <sofa/linearalgebra/BaseMatrix.h>

#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <cmath>
#include <future>
#include <memory>
#include <thread>
#include <vector>

namespace sofa::component::mass {

namespace {

using Vec3d = Eigen::Vector3d;
using Vec6d = Eigen::Matrix<double, 6, 1>;
using Mat3d = Eigen::Matrix3d;
using Mat6d = Eigen::Matrix<double, 6, 6>;
using MatX6d = Eigen::Matrix<double, Eigen::Dynamic, 6>;
using MatXd = Eigen::MatrixXd;
using Transform = Cosserat::shell::Transform;
using Cosserat::shell::coordToVec6;
using Cosserat::shell::hat3;
using Cosserat::shell::multiply;
using Cosserat::shell::se3Exp;
using Cosserat::shell::so3Exp;
using Cosserat::shell::so3Log;

struct RodState {
	unsigned int rod = 0;
	unsigned int section = 0;
	double s = 0.0;
	Transform g;
	Vec6d xi = Vec6d::Zero();
};

struct GaussPoint {
	unsigned int strip = 0;
	unsigned int section = 0;
	double x = 0.0;
	double lambda = 0.0;
	double weight = 0.0;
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

struct GravityAssembly {
	Eigen::VectorXd force;
	MatXd tangent;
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

Vec6d derivToVec6(const sofa::defaulttype::Vec6Types::Deriv &d)
{
	Vec6d out;
	for (int i = 0; i < 6; ++i)
		out[i] = static_cast<double>(d[i]);
	return out;
}

void vec6ToDerivAdd(sofa::defaulttype::Vec6Types::Deriv &dst, const Vec6d &src, const double scale)
{
	for (int i = 0; i < 6; ++i)
		dst[i] += static_cast<SReal>(scale * src[i]);
}

template<typename SofaVec3>
Vec3d sofaVec3ToEigen(const SofaVec3 &v)
{
	return Vec3d(static_cast<double>(v[0]), static_cast<double>(v[1]), static_cast<double>(v[2]));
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
class CosseratMass<DataTypes>::Impl {
public:
	using VecCoord = typename CosseratMass<DataTypes>::VecCoord;
	using VecDeriv = typename CosseratMass<DataTypes>::VecDeriv;

	struct SecondTrace {
		std::vector<MatX6d> zetaStarts;
		std::vector<Tensor6> ZStarts;
	};

	using FirstTrace = std::pair<std::vector<MatX6d>, std::vector<MatX6d>>;

	struct StripAssemblyContext {
		std::vector<int> active;
		std::vector<int> activePos;
		Eigen::Index m = 0;
		FirstTrace firstLeft;
		FirstTrace firstRight;
		SecondTrace secondLeft;
		SecondTrace secondRight;
	};

	unsigned int nRods = 0;
	unsigned int nSections = 0;
	bool closed = true;
	double length = 1.0;
	double radius = 0.05;
	double width = 0.10;
	std::string geometryMode = "cylinder";
	std::vector<double> basePositions;
	double density = 1.0;
	double thickness = 0.01;
	double drillingAlpha = 0.05;
	double massScale = 80.0;
	bool lumped = true;
	double massFloor = 1e-8;
	bool useDiagonalStrainMass = false;
	double diagonalAngularMass = 1e-4;
	double diagonalLinearMass = 1e-3;
	bool enableGravity = false;
	bool useGravityTangent = true;
	bool useConstantGravityForce = false;
	bool enableConvectiveInertia = false;
	bool includeZDot = true;
	bool includeAd = true;
	bool parallelAssembly = false;
	unsigned int parallelAssemblyThreads = 0;
	unsigned int parallelAssemblyMinGaussPoints = 64;
	std::vector<double> xNodes;
	std::vector<Transform> rodBases;
	std::vector<GaussPoint> gaussPoints;
	bool massCacheValid = false;
	VecCoord massCacheX;
	MatXd massCache;
	Eigen::VectorXd massDiagonalCache;
	bool gravityCacheValid = false;
	bool gravityCacheHasTangent = false;
	VecCoord gravityCacheX;
	Vec3d gravityCacheGravity = Vec3d::Zero();
	GravityAssembly gravityCache;
	bool firstStripCacheValid = false;
	VecCoord firstStripCacheX;
	std::vector<StripAssemblyContext> firstStripCache;
	bool secondStripCacheValid = false;
	VecCoord secondStripCacheX;
	std::vector<StripAssemblyContext> secondStripCache;

	std::size_t qSize() const { return static_cast<std::size_t>(nRods) * nSections * 6; }
	unsigned int stripCount() const { return closed ? nRods : (nRods > 0 ? nRods - 1 : 0); }

	void configure(const CosseratMass<DataTypes> &owner)
	{
		nRods = std::max(1u, owner.d_nRods.getValue());
		nSections = std::max(1u, owner.d_nSections.getValue());
		closed = owner.d_closed.getValue();
		length = static_cast<double>(owner.d_length.getValue());
		radius = static_cast<double>(owner.d_radius.getValue());
		width = static_cast<double>(owner.d_width.getValue());
		geometryMode = owner.d_geometryMode.getValue();
		const auto &basePosData = owner.d_basePositions.getValue();
		basePositions.assign(basePosData.begin(), basePosData.end());
		density = static_cast<double>(owner.d_density.getValue());
		thickness = static_cast<double>(owner.d_shellThickness.getValue());
		drillingAlpha = static_cast<double>(owner.d_drillingAlpha.getValue());
		massScale = static_cast<double>(owner.d_massScale.getValue());
		lumped = owner.d_lumped.getValue();
		massFloor = static_cast<double>(owner.d_massFloor.getValue());
		useDiagonalStrainMass = owner.d_useDiagonalStrainMass.getValue();
		diagonalAngularMass = static_cast<double>(owner.d_diagonalAngularMass.getValue());
		diagonalLinearMass = static_cast<double>(owner.d_diagonalLinearMass.getValue());
		enableGravity = owner.d_enableGravity.getValue();
		useGravityTangent = owner.d_useGravityTangent.getValue();
		useConstantGravityForce = owner.d_useConstantGravityForce.getValue();
		enableConvectiveInertia = owner.d_enableConvectiveInertia.getValue();
		includeZDot = owner.d_includeZDot.getValue();
		includeAd = owner.d_includeAd.getValue();
		parallelAssembly = owner.d_parallelAssembly.getValue();
		parallelAssemblyThreads = owner.d_parallelAssemblyThreads.getValue();
		parallelAssemblyMinGaussPoints = owner.d_parallelAssemblyMinGaussPoints.getValue();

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
		invalidateCaches();
	}

	void invalidateCaches()
	{
		massCacheValid = false;
		massCacheX.clear();
		massCache.resize(0, 0);
		massDiagonalCache.resize(0);
		gravityCacheValid = false;
		gravityCacheHasTangent = false;
		gravityCacheX.clear();
		gravityCacheGravity.setZero();
		gravityCache = GravityAssembly();
		firstStripCacheValid = false;
		firstStripCacheX.clear();
		firstStripCache.clear();
		secondStripCacheValid = false;
		secondStripCacheX.clear();
		secondStripCache.clear();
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

	const MatXd &assembleMassCached(const VecCoord &x)
	{
		if (!massCacheValid || !sameCoords(massCacheX, x)) {
			massCache = assembleMass(x);
			massDiagonalCache = massCache.diagonal();
			massCacheX = x;
			massCacheValid = true;
		}
		return massCache;
	}

	const Eigen::VectorXd &assembleMassDiagonalCached(const VecCoord &x)
	{
		if (useDiagonalStrainMass) {
			const Eigen::Index expectedSize = static_cast<Eigen::Index>(qSize());
			if (massDiagonalCache.size() != expectedSize)
				massDiagonalCache = diagonalStrainMassVector();
			return massDiagonalCache;
		}
		assembleMassCached(x);
		if (massDiagonalCache.size() != massCache.rows())
			massDiagonalCache = massCache.diagonal();
		return massDiagonalCache;
	}

	const GravityAssembly &assembleGravityCached(const VecCoord &x,
												 const Vec3d &gravity,
												 const bool needTangent)
	{
		const bool sameGravity = (gravityCacheGravity - gravity).cwiseAbs().maxCoeff() == 0.0;
		if (useConstantGravityForce) {
			const bool cacheUsable = gravityCacheValid
								  && sameGravity
								  && (!needTangent || gravityCacheHasTangent);
			if (!cacheUsable) {
				gravityCache = GravityAssembly();
				gravityCache.force = assembleGravity(x, gravity, false).force;
				if (needTangent)
					gravityCache.tangent = MatXd::Zero(static_cast<Eigen::Index>(qSize()),
													   static_cast<Eigen::Index>(qSize()));
				gravityCacheX = x;
				gravityCacheGravity = gravity;
				gravityCacheValid = true;
				gravityCacheHasTangent = needTangent;
			}
			return gravityCache;
		}

		const bool cacheUsable = gravityCacheValid
							  && sameCoords(gravityCacheX, x)
							  && sameGravity
							  && (!needTangent || gravityCacheHasTangent);
		if (!cacheUsable) {
			gravityCache = assembleGravity(x, gravity, needTangent);
			gravityCacheX = x;
			gravityCacheGravity = gravity;
			gravityCacheValid = true;
			gravityCacheHasTangent = needTangent;
		}
		return gravityCache;
	}

	std::vector<StripAssemblyContext>
	buildStripContexts(const std::vector<std::vector<Vec6d>> &q, const bool needSecond) const
	{
		std::vector<StripAssemblyContext> contexts;
		contexts.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			const auto [left, right] = stripPair(strip);
			StripAssemblyContext context;
			context.active = activeDofs(left, right);
			context.m = static_cast<Eigen::Index>(context.active.size());
			context.activePos = activePositions(context.active);
			if (needSecond) {
				context.secondLeft = zetaTraceTaylor1SecondLocal(q, left, context.activePos, context.m);
				context.secondRight = zetaTraceTaylor1SecondLocal(q, right, context.activePos, context.m);
			} else {
				context.firstLeft = zetaTraceTaylor1Local(q, left, context.activePos, context.m);
				context.firstRight = zetaTraceTaylor1Local(q, right, context.activePos, context.m);
			}
			contexts.push_back(std::move(context));
		}
		return contexts;
	}

	const std::vector<StripAssemblyContext> &
	stripContextsCached(const VecCoord &x,
						 const std::vector<std::vector<Vec6d>> &q,
						 const bool needSecond)
	{
		if (needSecond) {
			if (!secondStripCacheValid || !sameCoords(secondStripCacheX, x)) {
				secondStripCache = buildStripContexts(q, true);
				secondStripCacheX = x;
				secondStripCacheValid = true;
			}
			return secondStripCache;
		}

		if (!firstStripCacheValid || !sameCoords(firstStripCacheX, x)) {
			firstStripCache = buildStripContexts(q, false);
			firstStripCacheX = x;
			firstStripCacheValid = true;
		}
		return firstStripCache;
	}

	bool shouldUseParallelAssembly() const
	{
		return parallelAssembly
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

	GravityAssembly makeEmptyGravityAssembly(const bool needTangent) const
	{
		GravityAssembly result;
		const Eigen::Index n = static_cast<Eigen::Index>(qSize());
		result.force = Eigen::VectorXd::Zero(n);
		if (needTangent)
			result.tangent = MatXd::Zero(n, n);
		return result;
	}

	void addGravityRange(GravityAssembly &result,
						 const std::vector<std::vector<Vec6d>> &q,
						 const std::vector<std::vector<Transform>> &starts,
						 const std::vector<StripAssemblyContext> &stripContexts,
						 const Vec3d &gravity,
						 const bool needTangent,
						 const double massArea,
						 const std::size_t begin,
						 const std::size_t end) const
	{
		for (std::size_t gpIndex = begin; gpIndex < end; ++gpIndex) {
			const auto &gp = gaussPoints[gpIndex];
			const auto [left, right] = stripPair(gp.strip);
			const StripAssemblyContext &context = stripContexts[gp.strip];
			const Transform shell = shellPose(q, starts, gp);
			const Vec3d forceBody = massArea * (shell.R.transpose() * gravity);
			Vec6d wrenchBody = Vec6d::Zero();
			wrenchBody.template segment<3>(3) = forceBody;

			if (needTangent) {
				const ZetaSecond z0 = zetaTaylor1SecondLocalAtX(q, left, gp.x, context.activePos, context.m, context.secondLeft);
				const ZetaSecond z1 = zetaTaylor1SecondLocalAtX(q, right, gp.x, context.activePos, context.m, context.secondRight);
				const MatX6d zeta = (1.0 - gp.lambda) * z0.zeta + gp.lambda * z1.zeta;
				Tensor6 Z = tensorAffine(z0.Z, z1.Z, gp.lambda);
				const Eigen::VectorXd fLocal = gp.weight * (zeta * wrenchBody);
				for (Eigen::Index i = 0; i < fLocal.size(); ++i)
					result.force[context.active[static_cast<std::size_t>(i)]] += fLocal[i];

				MatX6d dWRows = MatX6d::Zero(context.m, 6);
				for (Eigen::Index j = 0; j < context.m; ++j) {
					const Vec6d poseZeta = zeta.row(j).transpose();
					const Vec3d omega = poseZeta.template segment<3>(0);
					dWRows.row(j).template segment<3>(3) = omega.transpose() * hat3(forceBody).transpose();
				}
				MatXd Klocal = MatXd::Zero(context.m, context.m);
				for (int c = 0; c < 6; ++c)
					Klocal.noalias() += wrenchBody[c] * Z.a[static_cast<std::size_t>(c)];
				Klocal.noalias() += zeta * dWRows.transpose();
				Klocal *= gp.weight;
				for (Eigen::Index i = 0; i < Klocal.rows(); ++i)
					for (Eigen::Index j = 0; j < Klocal.cols(); ++j)
						result.tangent(context.active[static_cast<std::size_t>(i)], context.active[static_cast<std::size_t>(j)]) += Klocal(i, j);
			} else {
				const ZetaFirst z0 = zetaTaylor1LocalAtX(q, left, gp.x, context.activePos, context.m, context.firstLeft.first);
				const ZetaFirst z1 = zetaTaylor1LocalAtX(q, right, gp.x, context.activePos, context.m, context.firstRight.first);
				const MatX6d zeta = (1.0 - gp.lambda) * z0.zeta + gp.lambda * z1.zeta;
				const Eigen::VectorXd fLocal = gp.weight * (zeta * wrenchBody);
				for (Eigen::Index i = 0; i < fLocal.size(); ++i)
					result.force[context.active[static_cast<std::size_t>(i)]] += fLocal[i];
			}
		}
	}

	GravityAssembly assembleGravityParallel(const std::vector<std::vector<Vec6d>> &q,
											const std::vector<std::vector<Transform>> &starts,
											const std::vector<StripAssemblyContext> &stripContexts,
											const Vec3d &gravity,
											const bool needTangent,
											const double massArea) const
	{
		const unsigned int threadCount = assemblyThreadCount();
		const std::size_t n = gaussPoints.size();
		const std::size_t chunkSize = (n + threadCount - 1) / threadCount;
		std::vector<std::future<GravityAssembly>> futures;
		futures.reserve(threadCount);

		for (std::size_t begin = 0; begin < n; begin += chunkSize) {
			const std::size_t end = std::min(n, begin + chunkSize);
			futures.emplace_back(std::async(std::launch::async,
											[this, &q, &starts, &stripContexts, &gravity, needTangent, massArea, begin, end]() {
												GravityAssembly local = makeEmptyGravityAssembly(needTangent);
												addGravityRange(local, q, starts, stripContexts, gravity, needTangent, massArea, begin, end);
												return local;
											}));
		}

		GravityAssembly result = makeEmptyGravityAssembly(needTangent);
		for (auto &future : futures) {
			GravityAssembly local = future.get();
			result.force.noalias() += local.force;
			if (needTangent)
				result.tangent.noalias() += local.tangent;
		}
		return result;
	}

	void addConvectiveRange(Eigen::VectorXd &result,
							const std::vector<std::vector<Vec6d>> &q,
							const Eigen::VectorXd &qdot,
							const std::vector<StripAssemblyContext> &stripContexts,
							const Mat6d &M6,
							const std::size_t begin,
							const std::size_t end) const
	{
		for (std::size_t gpIndex = begin; gpIndex < end; ++gpIndex) {
			const auto &gp = gaussPoints[gpIndex];
			const auto [left, right] = stripPair(gp.strip);
			const StripAssemblyContext &context = stripContexts[gp.strip];
			const Eigen::VectorXd qdotActive = gather(qdot, context.active);

			MatX6d zeta;
			Tensor6 Z(context.m);
			if (includeZDot) {
				const ZetaSecond z0 = zetaTaylor1SecondLocalAtX(q, left, gp.x, context.activePos, context.m, context.secondLeft);
				const ZetaSecond z1 = zetaTaylor1SecondLocalAtX(q, right, gp.x, context.activePos, context.m, context.secondRight);
				zeta = (1.0 - gp.lambda) * z0.zeta + gp.lambda * z1.zeta;
				Z = tensorAffine(z0.Z, z1.Z, gp.lambda);
			} else {
				const ZetaFirst z0 = zetaTaylor1LocalAtX(q, left, gp.x, context.activePos, context.m, context.firstLeft.first);
				const ZetaFirst z1 = zetaTaylor1LocalAtX(q, right, gp.x, context.activePos, context.m, context.firstRight.first);
				zeta = (1.0 - gp.lambda) * z0.zeta + gp.lambda * z1.zeta;
			}

			const Vec6d eta = zeta.transpose() * qdotActive;
			Eigen::VectorXd local = Eigen::VectorXd::Zero(context.m);
			if (includeZDot) {
				Vec6d aZ = Vec6d::Zero();
				for (int comp = 0; comp < 6; ++comp)
					aZ[comp] = qdotActive.dot(Z.a[static_cast<std::size_t>(comp)] * qdotActive);
				local.noalias() += zeta * (M6 * aZ);
			}
			if (includeAd)
				local.noalias() -= zeta * (adSE3(eta).transpose() * (M6 * eta));

			local *= gp.weight;
			for (Eigen::Index i = 0; i < local.size(); ++i)
				result[context.active[static_cast<std::size_t>(i)]] += local[i];
		}
	}

	Eigen::VectorXd assembleConvectiveParallel(const std::vector<std::vector<Vec6d>> &q,
											   const Eigen::VectorXd &qdot,
											   const std::vector<StripAssemblyContext> &stripContexts,
											   const Mat6d &M6) const
	{
		const unsigned int threadCount = assemblyThreadCount();
		const std::size_t n = gaussPoints.size();
		const std::size_t chunkSize = (n + threadCount - 1) / threadCount;
		std::vector<std::future<Eigen::VectorXd>> futures;
		futures.reserve(threadCount);

		for (std::size_t begin = 0; begin < n; begin += chunkSize) {
			const std::size_t end = std::min(n, begin + chunkSize);
			futures.emplace_back(std::async(std::launch::async,
											[this, &q, &qdot, &stripContexts, &M6, begin, end]() {
												Eigen::VectorXd local = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
												addConvectiveRange(local, q, qdot, stripContexts, M6, begin, end);
												return local;
											}));
		}

		Eigen::VectorXd result = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		for (auto &future : futures)
			result.noalias() += future.get();
		return result;
	}

	MatXd assembleMass(const VecCoord &x)
	{
		if (useDiagonalStrainMass)
			return diagonalStrainMassMatrix();

		MatXd M = MatXd::Zero(static_cast<Eigen::Index>(qSize()), static_cast<Eigen::Index>(qSize()));
		if (x.size() != nRods * nSections)
			return M;

		const auto q = toSections(x);
		const auto &stripContexts = stripContextsCached(x, q, false);
		const Mat6d M6 = areaInertiaMatrix();
		for (const auto &gp : gaussPoints) {
			const auto [left, right] = stripPair(gp.strip);
			const StripAssemblyContext &context = stripContexts[gp.strip];
			const ZetaFirst z0 = zetaTaylor1LocalAtX(q, left, gp.x, context.activePos, context.m, context.firstLeft.first);
			const ZetaFirst z1 = zetaTaylor1LocalAtX(q, right, gp.x, context.activePos, context.m, context.firstRight.first);
			const MatX6d zeta = (1.0 - gp.lambda) * z0.zeta + gp.lambda * z1.zeta;
			const MatXd Mloc = gp.weight * (zeta * M6 * zeta.transpose());
			for (Eigen::Index i = 0; i < Mloc.rows(); ++i)
				for (Eigen::Index j = 0; j < Mloc.cols(); ++j)
					M(context.active[static_cast<std::size_t>(i)], context.active[static_cast<std::size_t>(j)]) += Mloc(i, j);
		}

		M = 0.5 * (M + M.transpose());
		if (lumped) {
			Eigen::VectorXd diag = M.cwiseAbs().rowwise().sum();
			M.setZero();
			M.diagonal() = diag;
		}
		if (massFloor > 0.0)
			M.diagonal().array() += massFloor;
		return M;
	}

	Eigen::VectorXd diagonalStrainMassVector() const
	{
		Eigen::VectorXd diag = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				const Eigen::Index base = static_cast<Eigen::Index>((rod * nSections + sec) * 6);
				for (int c = 0; c < 3; ++c)
					diag[base + c] = diagonalAngularMass;
				for (int c = 3; c < 6; ++c)
					diag[base + c] = diagonalLinearMass;
			}
		}
		if (massFloor > 0.0)
			diag.array() += massFloor;
		return diag;
	}

	MatXd diagonalStrainMassMatrix() const
	{
		MatXd M = MatXd::Zero(static_cast<Eigen::Index>(qSize()), static_cast<Eigen::Index>(qSize()));
		M.diagonal() = diagonalStrainMassVector();
		return M;
	}

	GravityAssembly assembleGravity(const VecCoord &x, const Vec3d &gravity, const bool needTangent)
	{
		GravityAssembly result;
		result.force = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		if (needTangent)
			result.tangent = MatXd::Zero(static_cast<Eigen::Index>(qSize()), static_cast<Eigen::Index>(qSize()));
		if (x.size() != nRods * nSections)
			return result;

		const auto q = toSections(x);
		const auto starts = rodStartPoses(q);
		const auto &stripContexts = stripContextsCached(x, q, needTangent);
		const double massArea = density * thickness * massScale;
		if (shouldUseParallelAssembly())
			return assembleGravityParallel(q, starts, stripContexts, gravity, needTangent, massArea);

		for (const auto &gp : gaussPoints) {
			const auto [left, right] = stripPair(gp.strip);
			const StripAssemblyContext &context = stripContexts[gp.strip];
			const Transform shell = shellPose(q, starts, gp);
			const Vec3d forceBody = massArea * (shell.R.transpose() * gravity);
			Vec6d wrenchBody = Vec6d::Zero();
			wrenchBody.template segment<3>(3) = forceBody;

			if (needTangent) {
				const ZetaSecond z0 = zetaTaylor1SecondLocalAtX(q, left, gp.x, context.activePos, context.m, context.secondLeft);
				const ZetaSecond z1 = zetaTaylor1SecondLocalAtX(q, right, gp.x, context.activePos, context.m, context.secondRight);
				const MatX6d zeta = (1.0 - gp.lambda) * z0.zeta + gp.lambda * z1.zeta;
				Tensor6 Z = tensorAffine(z0.Z, z1.Z, gp.lambda);
				const Eigen::VectorXd fLocal = gp.weight * (zeta * wrenchBody);
				for (Eigen::Index i = 0; i < fLocal.size(); ++i)
					result.force[context.active[static_cast<std::size_t>(i)]] += fLocal[i];

				MatX6d dWRows = MatX6d::Zero(context.m, 6);
				for (Eigen::Index j = 0; j < context.m; ++j) {
					const Vec6d poseZeta = zeta.row(j).transpose();
					const Vec3d omega = poseZeta.template segment<3>(0);
					dWRows.row(j).template segment<3>(3) = omega.transpose() * hat3(forceBody).transpose();
				}
				MatXd Klocal = MatXd::Zero(context.m, context.m);
				for (int c = 0; c < 6; ++c)
					Klocal.noalias() += wrenchBody[c] * Z.a[static_cast<std::size_t>(c)];
				Klocal.noalias() += zeta * dWRows.transpose();
				Klocal *= gp.weight;
				for (Eigen::Index i = 0; i < Klocal.rows(); ++i)
					for (Eigen::Index j = 0; j < Klocal.cols(); ++j)
						result.tangent(context.active[static_cast<std::size_t>(i)], context.active[static_cast<std::size_t>(j)]) += Klocal(i, j);
			} else {
				const ZetaFirst z0 = zetaTaylor1LocalAtX(q, left, gp.x, context.activePos, context.m, context.firstLeft.first);
				const ZetaFirst z1 = zetaTaylor1LocalAtX(q, right, gp.x, context.activePos, context.m, context.firstRight.first);
				const MatX6d zeta = (1.0 - gp.lambda) * z0.zeta + gp.lambda * z1.zeta;
				const Eigen::VectorXd fLocal = gp.weight * (zeta * wrenchBody);
				for (Eigen::Index i = 0; i < fLocal.size(); ++i)
					result.force[context.active[static_cast<std::size_t>(i)]] += fLocal[i];
			}
		}
		return result;
	}

	bool velocityIsZero(const VecDeriv &v, const std::size_t expectedSize) const
	{
		for (std::size_t i = 0; i < v.size() && i < expectedSize; ++i)
			for (int c = 0; c < 6; ++c)
				if (v[i][c] != 0.0)
					return false;
		return true;
	}

	Eigen::VectorXd assembleConvectiveInertia(const VecCoord &x, const VecDeriv &v)
	{
		Eigen::VectorXd c = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		if (useDiagonalStrainMass)
			return c;
		if (x.size() != nRods * nSections)
			return c;
		if (velocityIsZero(v, x.size()))
			return c;
		if (!includeZDot && !includeAd)
			return c;

		const auto q = toSections(x);
		const Eigen::VectorXd qdot = toVector(v, x.size());
		const auto &stripContexts = stripContextsCached(x, q, includeZDot);
		const Mat6d M6 = areaInertiaMatrix();
		if (shouldUseParallelAssembly())
			return assembleConvectiveParallel(q, qdot, stripContexts, M6);

		for (const auto &gp : gaussPoints) {
			const auto [left, right] = stripPair(gp.strip);
			const StripAssemblyContext &context = stripContexts[gp.strip];
			const Eigen::VectorXd qdotActive = gather(qdot, context.active);

			MatX6d zeta;
			Tensor6 Z(context.m);
			if (includeZDot) {
				const ZetaSecond z0 = zetaTaylor1SecondLocalAtX(q, left, gp.x, context.activePos, context.m, context.secondLeft);
				const ZetaSecond z1 = zetaTaylor1SecondLocalAtX(q, right, gp.x, context.activePos, context.m, context.secondRight);
				zeta = (1.0 - gp.lambda) * z0.zeta + gp.lambda * z1.zeta;
				Z = tensorAffine(z0.Z, z1.Z, gp.lambda);
			} else {
				const ZetaFirst z0 = zetaTaylor1LocalAtX(q, left, gp.x, context.activePos, context.m, context.firstLeft.first);
				const ZetaFirst z1 = zetaTaylor1LocalAtX(q, right, gp.x, context.activePos, context.m, context.firstRight.first);
				zeta = (1.0 - gp.lambda) * z0.zeta + gp.lambda * z1.zeta;
			}

			const Vec6d eta = zeta.transpose() * qdotActive;
			Eigen::VectorXd local = Eigen::VectorXd::Zero(context.m);
			if (includeZDot) {
				Vec6d aZ = Vec6d::Zero();
				for (int comp = 0; comp < 6; ++comp)
					aZ[comp] = qdotActive.dot(Z.a[static_cast<std::size_t>(comp)] * qdotActive);
				local.noalias() += zeta * (M6 * aZ);
			}
			if (includeAd)
				local.noalias() -= zeta * (adSE3(eta).transpose() * (M6 * eta));

			local *= gp.weight;
			for (Eigen::Index i = 0; i < local.size(); ++i)
				c[context.active[static_cast<std::size_t>(i)]] += local[i];
		}
		return c;
	}

private:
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
						gp.lambda = y / h;
						gp.weight = Lk * h / 4.0;
						gaussPoints.push_back(gp);
					}
				}
			}
		}
	}

	Mat6d areaInertiaMatrix() const
	{
		Mat6d M = Mat6d::Zero();
		const double Jscale = density * thickness * thickness * thickness / 12.0;
		M(0, 0) = Jscale;
		M(1, 1) = Jscale;
		M(2, 2) = Jscale * drillingAlpha;
		const double m = density * thickness;
		M(3, 3) = m;
		M(4, 4) = m;
		M(5, 5) = m;
		return massScale * M;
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
		for (unsigned int sec = 0; sec < nSections; ++sec)
			if (x < xNodes[sec + 1] || sec + 1 == nSections)
				return {sec, x - xNodes[sec]};
		return {nSections - 1, xNodes.back() - xNodes[nSections - 1]};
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

	Transform shellPose(const std::vector<std::vector<Vec6d>> &q,
						const std::vector<std::vector<Transform>> &starts,
						const GaussPoint &gp) const
	{
		const auto [left, right] = stripPair(gp.strip);
		const RodState st0 = rodStateAtX(q, starts, left, gp.x);
		const RodState st1 = rodStateAtX(q, starts, right, gp.x);
		const Mat3d A = st0.g.R.transpose() * st1.g.R;
		const Vec3d theta = so3Log(A);
		Transform out;
		out.R = st0.g.R * so3Exp(gp.lambda * theta);
		out.r = (1.0 - gp.lambda) * st0.g.r + gp.lambda * st1.g.r;
		return out;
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

	Eigen::VectorXd toVector(const VecDeriv &v, const std::size_t expectedSize) const
	{
		Eigen::VectorXd out = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(6 * expectedSize));
		for (std::size_t i = 0; i < v.size() && i < expectedSize; ++i)
			out.template segment<6>(static_cast<Eigen::Index>(6 * i)) = derivToVec6(v[i]);
		return out;
	}

	Eigen::VectorXd gather(const Eigen::VectorXd &global, const std::vector<int> &active) const
	{
		Eigen::VectorXd out = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(active.size()));
		for (std::size_t i = 0; i < active.size(); ++i)
			out[static_cast<Eigen::Index>(i)] = global[active[i]];
		return out;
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
		return out;
	}

	SecondTrace zetaTraceTaylor1SecondLocal(const std::vector<std::vector<Vec6d>> &q,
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
				const Mat6d dM = -Lk * basis[static_cast<std::size_t>(c)];
				const Mat6d dN = -0.5 * Lk * Lk * basis[static_cast<std::size_t>(c)];
				const MatX6d add = zetaStart * dM.transpose() + dxi * dN.transpose();
				addMatrixToTensorColumn(ZEnd, loc, add);
			}
			zetaStart = zetaEnd;
			ZStart = ZEnd;
		}
		return trace;
	}

	ZetaSecond zetaTaylor1SecondLocalAtX(const std::vector<std::vector<Vec6d>> &q,
										 const unsigned int rod,
										 const double x,
										 const std::vector<int> &activePos,
										 const Eigen::Index m,
										 const SecondTrace &trace) const
	{
		const auto basis = adBasis();
		const auto [sec, s] = findSection(x);
		const Mat6d A = adSE3(q[rod][sec]);
		const auto secLocal = sectionLocalIndices(rod, sec, activePos);
		const MatX6d dxi = localDxiRows(secLocal, m);
		const Mat6d M = Mat6d::Identity() - s * A;
		const Mat6d N = s * Mat6d::Identity() - 0.5 * s * s * A;

		ZetaSecond out;
		out.zetaStart = trace.zetaStarts[sec];
		out.zeta = out.zetaStart * M.transpose() + dxi * N.transpose();
		out.Z = matmulLast6(trace.ZStarts[sec], M.transpose());
		for (int c = 0; c < 6; ++c) {
			const int loc = secLocal[static_cast<std::size_t>(c)];
			if (loc < 0)
				continue;
			const Mat6d dAj = basis[static_cast<std::size_t>(c)];
			const Mat6d dM = -s * dAj;
			const Mat6d dN = -0.5 * s * s * dAj;
			const MatX6d addZ = out.zetaStart * dM.transpose() + dxi * dN.transpose();
			addMatrixToTensorColumn(out.Z, loc, addZ);
		}
		return out;
	}

	Tensor6 tensorAffine(const Tensor6 &a, const Tensor6 &b, const double lambda) const
	{
		const Eigen::Index n = a.a[0].rows();
		Tensor6 out(n);
		for (int i = 0; i < 6; ++i)
			out.a[i] = (1.0 - lambda) * a.a[i] + lambda * b.a[i];
		return out;
	}
};

template<typename DataTypes>
CosseratMass<DataTypes>::CosseratMass()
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
	, d_density(initData(&d_density, Real(1.0), "density", "Shell material density used by the shell area inertia."))
	, d_shellThickness(initData(&d_shellThickness, Real(0.01), "shellThickness", "Shell thickness."))
	, d_drillingAlpha(initData(&d_drillingAlpha, Real(0.05), "drillingAlpha", "Drilling inertia coefficient."))
	, d_massScale(initData(&d_massScale, Real(80.0), "massScale", "Scalar multiplier for the zeta-projected mass."))
	, d_lumped(initData(&d_lumped, true, "lumped", "Use Python row-sum absolute lumping."))
	, d_massFloor(initData(&d_massFloor, Real(1e-8), "massFloor", "Diagonal mass floor added after optional lumping."))
	, d_useDiagonalStrainMass(initData(&d_useDiagonalStrainMass, false, "useDiagonalStrainMass",
									   "Use a constant diagonal generalized mass in strain coordinates instead of zeta projection."))
	, d_diagonalAngularMass(initData(&d_diagonalAngularMass, Real(1e-4), "diagonalAngularMass",
									 "Diagonal mass value for the first three angular strain coordinates when useDiagonalStrainMass is true."))
	, d_diagonalLinearMass(initData(&d_diagonalLinearMass, Real(1e-3), "diagonalLinearMass",
									"Diagonal mass value for the last three linear strain coordinates when useDiagonalStrainMass is true."))
	, d_enableGravity(initData(&d_enableGravity, false, "enableGravity", "Add shell distributed gravity as a force."))
	, d_useContextGravity(initData(&d_useContextGravity, true, "useContextGravity", "Use the node context gravity instead of the gravity data."))
	, d_gravity(initData(&d_gravity, Vec3(0.0, 0.0, -9.81), "gravity", "Gravity vector used when useContextGravity is false."))
	, d_useGravityTangent(initData(&d_useGravityTangent, true, "useGravityTangent", "Assemble the analytic gravity tangent."))
	, d_cacheGravityTangentOnForce(initData(&d_cacheGravityTangentOnForce, false, "cacheGravityTangentOnForce",
											"In addForce, also assemble and cache the exact gravity tangent for reuse by implicit solvers."))
	, d_useConstantGravityForce(initData(&d_useConstantGravityForce, false, "useConstantGravityForce",
										 "Project gravity once and reuse the same generalized force for faster linearized implicit scenes."))
	, d_enableConvectiveInertia(initData(&d_enableConvectiveInertia, false, "enableConvectiveInertia",
										 "Add the Python shell c_Z + c_ad convective inertia term as a negative force."))
	, d_includeZDot(initData(&d_includeZDot, true, "includeZDot", "Include the c_Z term from the zeta second derivative."))
	, d_includeAd(initData(&d_includeAd, true, "includeAd", "Include the c_ad Lie-algebra inertial term."))
	, d_parallelAssembly(initData(&d_parallelAssembly, false, "parallelAssembly",
								  "Parallelize exact mass/gravity/convective Gauss-point assembly with per-task local reductions."))
	, d_parallelAssemblyThreads(initData(&d_parallelAssemblyThreads, 0u, "parallelAssemblyThreads",
										 "Number of worker tasks for parallelAssembly. 0 uses hardware threads capped at 8."))
	, d_parallelAssemblyMinGaussPoints(initData(&d_parallelAssemblyMinGaussPoints, 64u, "parallelAssemblyMinGaussPoints",
												"Minimum number of Gauss points before parallelAssembly is used."))
	, d_enableDiagnostics(initData(&d_enableDiagnostics, false, "enableDiagnostics",
									"Store the last assembled mass/gravity/convective terms for Python validation."))
	, d_lastDofCount(initData(&d_lastDofCount, 0u, "lastDofCount",
							   "Number of scalar generalized coordinates in the last shell zeta diagnostic assembly."))
	, d_lastMassMatrix(initData(&d_lastMassMatrix, "lastMassMatrix",
								"Last zeta-projected mass matrix flattened row-major."))
	, d_lastGravityForce(initData(&d_lastGravityForce, "lastGravityForce",
								  "Last positive Python-sign distributed gravity generalized force."))
	, d_lastGravityTangent(initData(&d_lastGravityTangent, "lastGravityTangent",
									"Last distributed gravity tangent flattened row-major."))
	, d_lastConvectiveInertia(initData(&d_lastConvectiveInertia, "lastConvectiveInertia",
									   "Last positive Python-sign c_Z + c_ad convective inertia vector."))
	, m_impl(std::make_unique<Impl>())
{
}

template<typename DataTypes>
CosseratMass<DataTypes>::~CosseratMass() = default;

template<typename DataTypes>
void CosseratMass<DataTypes>::init()
{
	Inherit::init();
	m_impl->configure(*this);
	if (!d_enableDiagnostics.getValue())
		return;
	if (!this->mstate)
		return;
	const auto &x = this->mstate->read(sofa::core::vec_id::read_access::position)->getValue();
	if (x.size() != d_nRods.getValue() * d_nSections.getValue())
		return;
	const auto &v = this->mstate->read(sofa::core::vec_id::read_access::velocity)->getValue();
	const MatXd &M = m_impl->assembleMassCached(x);
	d_lastDofCount.setValue(static_cast<unsigned int>(M.rows()));
	writeMatrixData(d_lastMassMatrix, M);
	if (d_enableGravity.getValue()) {
		const Vec3d gravity = d_useContextGravity.getValue()
								  ? sofaVec3ToEigen(this->getContext()->getGravity())
								  : sofaVec3ToEigen(d_gravity.getValue());
		const GravityAssembly &gravityAssembly = m_impl->assembleGravityCached(x, gravity, true);
		writeVectorData(d_lastGravityForce, gravityAssembly.force);
		writeMatrixData(d_lastGravityTangent, gravityAssembly.tangent);
	}
	else {
		writeVectorData(d_lastGravityForce, Eigen::VectorXd::Zero(M.rows()));
		writeMatrixData(d_lastGravityTangent, MatXd::Zero(M.rows(), M.cols()));
	}
	if (d_enableConvectiveInertia.getValue())
		writeVectorData(d_lastConvectiveInertia, m_impl->assembleConvectiveInertia(x, v));
	else
		writeVectorData(d_lastConvectiveInertia, Eigen::VectorXd::Zero(M.rows()));
}

template<typename DataTypes>
void CosseratMass<DataTypes>::reinit()
{
	m_impl->configure(*this);
	if (!d_enableDiagnostics.getValue())
		return;
	if (!this->mstate)
		return;
	const auto &x = this->mstate->read(sofa::core::vec_id::read_access::position)->getValue();
	if (x.size() != d_nRods.getValue() * d_nSections.getValue())
		return;
	const auto &v = this->mstate->read(sofa::core::vec_id::read_access::velocity)->getValue();
	const MatXd &M = m_impl->assembleMassCached(x);
	if (d_enableDiagnostics.getValue()) {
		d_lastDofCount.setValue(static_cast<unsigned int>(M.rows()));
		writeMatrixData(d_lastMassMatrix, M);
	}
	if (d_enableGravity.getValue()) {
		const Vec3d gravity = d_useContextGravity.getValue()
								  ? sofaVec3ToEigen(this->getContext()->getGravity())
								  : sofaVec3ToEigen(d_gravity.getValue());
		const GravityAssembly &gravityAssembly = m_impl->assembleGravityCached(x, gravity, true);
		writeVectorData(d_lastGravityForce, gravityAssembly.force);
		writeMatrixData(d_lastGravityTangent, gravityAssembly.tangent);
	}
	else {
		writeVectorData(d_lastGravityForce, Eigen::VectorXd::Zero(M.rows()));
		writeMatrixData(d_lastGravityTangent, MatXd::Zero(M.rows(), M.cols()));
	}
	if (d_enableConvectiveInertia.getValue())
		writeVectorData(d_lastConvectiveInertia, m_impl->assembleConvectiveInertia(x, v));
	else
		writeVectorData(d_lastConvectiveInertia, Eigen::VectorXd::Zero(M.rows()));
}

template<typename DataTypes>
void CosseratMass<DataTypes>::addMDx(const sofa::core::MechanicalParams *mparams,
									   DataVecDeriv &d_f,
									   const DataVecDeriv &d_dx,
									   const SReal factor)
{
	SOFA_UNUSED(mparams);
	if (!this->mstate)
		return;
	const auto &x = this->mstate->read(sofa::core::vec_id::read_access::position)->getValue();
	if (x.size() != d_nRods.getValue() * d_nSections.getValue())
		return;
	const Eigen::VectorXd *diag = nullptr;
	const MatXd *M = nullptr;
	if (d_lumped.getValue() || d_useDiagonalStrainMass.getValue())
		diag = &m_impl->assembleMassDiagonalCached(x);
	else
		M = &m_impl->assembleMassCached(x);
	if (d_enableDiagnostics.getValue()) {
		const MatXd &diagnosticM = m_impl->assembleMassCached(x);
		d_lastDofCount.setValue(static_cast<unsigned int>(diagnosticM.rows()));
		writeMatrixData(d_lastMassMatrix, diagnosticM);
	}
	Eigen::VectorXd dx = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(6 * x.size()));
	const VecDeriv &sofaDx = d_dx.getValue();
	for (std::size_t i = 0; i < sofaDx.size() && i < x.size(); ++i)
		dx.template segment<6>(static_cast<Eigen::Index>(6 * i)) = derivToVec6(sofaDx[i]);
	Eigen::VectorXd mdx;
	if (diag && diag->size() == dx.size())
		mdx = (diag->array() * dx.array()).matrix();
	else
		mdx = (M ? *M : m_impl->assembleMassCached(x)) * dx;

	VecDeriv &f = *d_f.beginEdit();
	f.resize(x.size());
	for (std::size_t i = 0; i < x.size(); ++i)
		vec6ToDerivAdd(f[i], mdx.template segment<6>(static_cast<Eigen::Index>(6 * i)), static_cast<double>(factor));
	d_f.endEdit();
}

template<typename DataTypes>
void CosseratMass<DataTypes>::accFromF(const sofa::core::MechanicalParams *mparams,
										 DataVecDeriv &d_a,
										 const DataVecDeriv &d_f)
{
	SOFA_UNUSED(mparams);
	if (!this->mstate)
		return;
	const auto &x = this->mstate->read(sofa::core::vec_id::read_access::position)->getValue();
	if (x.size() != d_nRods.getValue() * d_nSections.getValue())
		return;
	const Eigen::VectorXd *diag = nullptr;
	const MatXd *M = nullptr;
	if (d_lumped.getValue() || d_useDiagonalStrainMass.getValue())
		diag = &m_impl->assembleMassDiagonalCached(x);
	else
		M = &m_impl->assembleMassCached(x);
	if (d_enableDiagnostics.getValue()) {
		const MatXd &diagnosticM = m_impl->assembleMassCached(x);
		d_lastDofCount.setValue(static_cast<unsigned int>(diagnosticM.rows()));
		writeMatrixData(d_lastMassMatrix, diagnosticM);
	}
	Eigen::VectorXd fvec = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(6 * x.size()));
	const VecDeriv &sofaF = d_f.getValue();
	for (std::size_t i = 0; i < sofaF.size() && i < x.size(); ++i)
		fvec.template segment<6>(static_cast<Eigen::Index>(6 * i)) = derivToVec6(sofaF[i]);
	Eigen::VectorXd avec;
	if (diag && diag->size() == fvec.size() && (diag->array().abs() > 0.0).all())
		avec = fvec.array() / diag->array();
	else
		avec = M ? M->ldlt().solve(fvec) : m_impl->assembleMassCached(x).ldlt().solve(fvec);

	VecDeriv &a = *d_a.beginEdit();
	a.resize(x.size());
	for (std::size_t i = 0; i < x.size(); ++i) {
		a[i].clear();
		vec6ToDerivAdd(a[i], avec.template segment<6>(static_cast<Eigen::Index>(6 * i)), 1.0);
	}
	d_a.endEdit();
}

template<typename DataTypes>
void CosseratMass<DataTypes>::addForce(const sofa::core::MechanicalParams *mparams,
										 DataVecDeriv &d_f,
										 const DataVecCoord &d_x,
										 const DataVecDeriv &d_v)
{
	SOFA_UNUSED(mparams);
	if (!d_enableGravity.getValue() && !d_enableConvectiveInertia.getValue())
		return;
	const VecCoord &x = d_x.getValue();
	if (x.size() != d_nRods.getValue() * d_nSections.getValue())
		return;
	if (d_enableDiagnostics.getValue()) {
		const MatXd &M = m_impl->assembleMassCached(x);
		d_lastDofCount.setValue(static_cast<unsigned int>(M.rows()));
		writeMatrixData(d_lastMassMatrix, M);
	}
	Eigen::VectorXd force = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(6 * x.size()));
	if (d_enableGravity.getValue() && !this->m_separateGravity.getValue()) {
		const Vec3d gravity = d_useContextGravity.getValue()
								  ? sofaVec3ToEigen(this->getContext()->getGravity())
								  : sofaVec3ToEigen(d_gravity.getValue());
		const bool precomputeTangent = d_cacheGravityTangentOnForce.getValue()
									&& d_useGravityTangent.getValue();
		const GravityAssembly &gravityAssembly = m_impl->assembleGravityCached(
				x, gravity, d_enableDiagnostics.getValue() || precomputeTangent);
		force += gravityAssembly.force;
		if (d_enableDiagnostics.getValue()) {
			writeVectorData(d_lastGravityForce, gravityAssembly.force);
			writeMatrixData(d_lastGravityTangent, gravityAssembly.tangent);
		}
	}
	if (d_enableConvectiveInertia.getValue()) {
		const Eigen::VectorXd convective = m_impl->assembleConvectiveInertia(x, d_v.getValue());
		force -= convective;
		if (d_enableDiagnostics.getValue())
			writeVectorData(d_lastConvectiveInertia, convective);
	}
	else if (d_enableDiagnostics.getValue()) {
		writeVectorData(d_lastConvectiveInertia, Eigen::VectorXd::Zero(static_cast<Eigen::Index>(6 * x.size())));
	}

	VecDeriv &f = *d_f.beginEdit();
	f.resize(x.size());
	for (std::size_t i = 0; i < x.size(); ++i)
		vec6ToDerivAdd(f[i], force.template segment<6>(static_cast<Eigen::Index>(6 * i)), 1.0);
	d_f.endEdit();
}

template<typename DataTypes>
void CosseratMass<DataTypes>::addDForce(const sofa::core::MechanicalParams *mparams,
										  DataVecDeriv &d_df,
										  const DataVecDeriv &d_dx)
{
	if (!d_enableGravity.getValue() || !d_useGravityTangent.getValue())
		return;
	if (!this->mstate)
		return;
	const auto &x = this->mstate->read(sofa::core::vec_id::read_access::position)->getValue();
	if (x.size() != d_nRods.getValue() * d_nSections.getValue())
		return;
	const Vec3d gravity = d_useContextGravity.getValue()
							  ? sofaVec3ToEigen(this->getContext()->getGravity())
							  : sofaVec3ToEigen(d_gravity.getValue());
	const GravityAssembly &assembled = m_impl->assembleGravityCached(x, gravity, true);
	if (d_enableDiagnostics.getValue()) {
		writeVectorData(d_lastGravityForce, assembled.force);
		writeMatrixData(d_lastGravityTangent, assembled.tangent);
	}

	Eigen::VectorXd dx = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(6 * x.size()));
	const VecDeriv &sofaDx = d_dx.getValue();
	for (std::size_t i = 0; i < sofaDx.size() && i < x.size(); ++i)
		dx.template segment<6>(static_cast<Eigen::Index>(6 * i)) = derivToVec6(sofaDx[i]);
	const double kFactor = mparams ? mparams->kFactorIncludingRayleighDamping(this->rayleighStiffness.getValue()) : 1.0;
	const Eigen::VectorXd dfLocal = assembled.tangent * dx;

	VecDeriv &df = *d_df.beginEdit();
	df.resize(x.size());
	for (std::size_t i = 0; i < x.size(); ++i)
		vec6ToDerivAdd(df[i], dfLocal.template segment<6>(static_cast<Eigen::Index>(6 * i)), kFactor);
	d_df.endEdit();
}

template<typename DataTypes>
void CosseratMass<DataTypes>::addMToMatrix(sofa::linearalgebra::BaseMatrix *matrix,
											 const SReal mFact,
											 unsigned int &offset)
{
	if (!this->mstate || !matrix)
		return;
	const auto &x = this->mstate->read(sofa::core::vec_id::read_access::position)->getValue();
	if (x.size() != d_nRods.getValue() * d_nSections.getValue())
		return;
	if (d_lumped.getValue() || d_useDiagonalStrainMass.getValue()) {
		const Eigen::VectorXd &diag = m_impl->assembleMassDiagonalCached(x);
		if (d_enableDiagnostics.getValue()) {
			const MatXd &M = m_impl->assembleMassCached(x);
			d_lastDofCount.setValue(static_cast<unsigned int>(M.rows()));
			writeMatrixData(d_lastMassMatrix, M);
		}
		for (Eigen::Index i = 0; i < diag.size(); ++i)
			if (diag[i] != 0.0)
				matrix->add(offset + static_cast<unsigned int>(i),
							offset + static_cast<unsigned int>(i),
							static_cast<SReal>(mFact * diag[i]));
		return;
	}
	const MatXd &M = m_impl->assembleMassCached(x);
	if (d_enableDiagnostics.getValue()) {
		d_lastDofCount.setValue(static_cast<unsigned int>(M.rows()));
		writeMatrixData(d_lastMassMatrix, M);
	}
	for (Eigen::Index i = 0; i < M.rows(); ++i)
		for (Eigen::Index j = 0; j < M.cols(); ++j)
			if (M(i, j) != 0.0)
				matrix->add(offset + static_cast<unsigned int>(i),
							offset + static_cast<unsigned int>(j),
							static_cast<SReal>(mFact * M(i, j)));
}

template<typename DataTypes>
SReal CosseratMass<DataTypes>::getKineticEnergy(const sofa::core::MechanicalParams *mparams,
												  const DataVecDeriv &d_v) const
{
	SOFA_UNUSED(mparams);
	if (!this->mstate)
		return 0.0;
	const auto &x = this->mstate->read(sofa::core::vec_id::read_access::position)->getValue();
	if (x.size() != d_nRods.getValue() * d_nSections.getValue())
		return 0.0;
	Eigen::VectorXd v = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(6 * x.size()));
	const VecDeriv &sofaV = d_v.getValue();
	for (std::size_t i = 0; i < sofaV.size() && i < x.size(); ++i)
		v.template segment<6>(static_cast<Eigen::Index>(6 * i)) = derivToVec6(sofaV[i]);
	if (d_lumped.getValue() || d_useDiagonalStrainMass.getValue()) {
		const Eigen::VectorXd &diag = m_impl->assembleMassDiagonalCached(x);
		if (diag.size() == v.size())
			return static_cast<SReal>(0.5 * v.dot((diag.array() * v.array()).matrix()));
	}
	const MatXd &M = m_impl->assembleMassCached(x);
	return static_cast<SReal>(0.5 * v.dot(M * v));
}

template<typename DataTypes>
SReal CosseratMass<DataTypes>::getPotentialEnergy(const sofa::core::MechanicalParams *mparams,
													const DataVecCoord &d_x) const
{
	SOFA_UNUSED(mparams);
	SOFA_UNUSED(d_x);
	return 0.0;
}

template<typename DataTypes>
bool CosseratMass<DataTypes>::isDiagonal() const
{
	return d_lumped.getValue() || d_useDiagonalStrainMass.getValue();
}

template class SOFA_COSSERAT_API CosseratMass<sofa::defaulttype::Vec6Types>;

} // namespace sofa::component::mass

namespace Cosserat {

void registerCosseratMass(sofa::core::ObjectFactory *factory)
{
	factory->registerObjects(
			sofa::core::ObjectRegistrationData(
					"Cosserat shell zeta-projected mass and distributed gravity.")
					.addAlias("RouteCZetaMass")
					.add<sofa::component::mass::CosseratMass<sofa::defaulttype::Vec6Types>>(true));
}

} // namespace Cosserat
