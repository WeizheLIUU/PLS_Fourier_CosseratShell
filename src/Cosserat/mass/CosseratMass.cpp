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
#include <Cosserat/utils/ShellAssemblyCommon.h>
#include <Cosserat/utils/ShellKinematics.h>

#include <sofa/core/MechanicalParams.h>
#include <sofa/core/ObjectFactory.h>
#include <sofa/core/objectmodel/Context.h>
#include <sofa/linearalgebra/BaseMatrix.h>

#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <future>
#include <limits>
#include <memory>
#include <string>
#include <thread>
#include <vector>

namespace sofa::component::mass {

namespace {

using Vec3d = Eigen::Vector3d;
using Vec6d = Eigen::Matrix<double, 6, 1>;
using Mat3d = Eigen::Matrix3d;
using Mat6d = Eigen::Matrix<double, 6, 6>;
using MatX3d = Eigen::Matrix<double, Eigen::Dynamic, 3>;
using MatX6d = Eigen::Matrix<double, Eigen::Dynamic, 6>;
using MatXd = Eigen::MatrixXd;
using AdCache = std::vector<std::vector<Mat6d>>;
using RodState = Cosserat::shell::RodState;
using SectionStrains = Cosserat::shell::SectionStrains;
using StartPoses = Cosserat::shell::StartPoses;
using Tensor6 = Cosserat::shell::Tensor6;
using Transform = Cosserat::shell::Transform;
using Cosserat::shell::adSE3;
using Cosserat::shell::activeDofs;
using Cosserat::shell::activePositions;
using Cosserat::shell::addLocalDxiNT;
using Cosserat::shell::addMatrixToTensorColumn;
using Cosserat::shell::addSectionDxiNT;
using Cosserat::shell::coordToVec6;
using Cosserat::shell::derivToVec6;
using Cosserat::shell::findSection;
using Cosserat::shell::hat3;
using Cosserat::shell::localDirection;
using Cosserat::shell::matmulLast6;
using Cosserat::shell::multiply;
using Cosserat::shell::rodStateAtX;
using Cosserat::shell::se3Exp;
using Cosserat::shell::sectionLocalIndices;
using Cosserat::shell::shellStateEntryCount;
using Cosserat::shell::sofaVec3ToEigen;
using Cosserat::shell::so3Exp;
using Cosserat::shell::so3Log;
using Cosserat::shell::toSectionStrains;
using Cosserat::shell::vec6ToDerivAdd;
using Cosserat::shell::writeMatrixData;
using Cosserat::shell::writeVectorData;

struct GaussPoint {
	unsigned int strip = 0;
	unsigned int section = 0;
	double x = 0.0;
	double s = 0.0;
	double lambda = 0.0;
	double weight = 0.0;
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

struct ZetaDirectional {
	MatX6d zeta;
	MatX6d zetaDot;
};

struct GravityAssembly {
	Eigen::VectorXd force;
	MatXd tangent;
	std::shared_ptr<struct GravityTangentBlocks> ownedBlocks;
};

struct GravityTangentBlocks {
	std::vector<MatXd> self;
	std::vector<MatXd> crossLR;
	std::vector<MatXd> crossRL;
};

std::size_t expectedEntryCount(const unsigned int nRods,
							   const unsigned int nSections)
{
	return shellStateEntryCount(nRods, nSections);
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

	struct RodFirstTrace {
		std::vector<MatX6d> starts;
	};

	using RodFirstTraceCache = std::vector<RodFirstTrace>;
	using RodSecondTrace = SecondTrace;
	using RodSecondTraceCache = std::vector<RodSecondTrace>;

	struct StripAssemblyContext {
		std::vector<int> active;
		std::vector<int> activePos;
		Eigen::Index m = 0;
		FirstTrace firstLeft;
		FirstTrace firstRight;
			SecondTrace secondLeft;
			SecondTrace secondRight;
			const RodFirstTrace *firstCompactLeft = nullptr;
			const RodFirstTrace *firstCompactRight = nullptr;
			const RodSecondTrace *secondCompactLeft = nullptr;
			const RodSecondTrace *secondCompactRight = nullptr;
		};

	struct MassBlocks {
		std::vector<MatXd> self;
		std::vector<MatXd> cross;
	};

	struct StripVelocityContext {
		Eigen::VectorXd qdotActive;
		Eigen::VectorXd qdotLeft;
		Eigen::VectorXd qdotRight;
		std::vector<MatX6d> zetaDotLeftStarts;
		std::vector<MatX6d> zetaDotRightStarts;
		std::vector<MatX6d> zetaDotLeftRodStarts;
		std::vector<MatX6d> zetaDotRightRodStarts;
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
	bool enableGravity = false;
	bool useGravityTangent = true;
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
	bool massBlocksCacheValid = false;
	VecCoord massBlocksCacheX;
	MassBlocks massBlocksCache;
	bool gravityCacheValid = false;
	bool gravityCacheHasTangent = false;
	VecCoord gravityCacheX;
	Vec3d gravityCacheGravity = Vec3d::Zero();
	GravityAssembly gravityCache;
	bool firstStripCacheValid = false;
	VecCoord firstStripCacheX;
		std::vector<StripAssemblyContext> firstStripCache;
		RodFirstTraceCache firstRodTraceCache;
		bool secondStripCacheValid = false;
		VecCoord secondStripCacheX;
		std::vector<StripAssemblyContext> secondStripCache;
		RodSecondTraceCache secondRodTraceCache;

		std::size_t stateEntryCount() const { return static_cast<std::size_t>(nRods) * nSections; }
		std::size_t qSize() const { return stateEntryCount() * 6; }
		Eigen::Index rodDofCount() const { return static_cast<Eigen::Index>(nSections * 6); }
	unsigned int stripCount() const { return closed ? nRods : (nRods > 0 ? nRods - 1 : 0); }

	void configure(const CosseratMass<DataTypes> &owner)
	{
			nRods = std::max(1u, owner.d_nRods.getValue());
			nSections = std::max(1u, owner.d_nSections.getValue());
			length = static_cast<double>(owner.d_length.getValue());
		radius = static_cast<double>(owner.d_radius.getValue());
		width = static_cast<double>(owner.d_width.getValue());
		geometryMode = owner.d_geometryMode.getValue();
		closed = owner.d_closed.getValue() && !Cosserat::shell::isPlateGeometry(geometryMode);
		const auto &basePosData = owner.d_basePositions.getValue();
		basePositions.assign(basePosData.begin(), basePosData.end());
		density = static_cast<double>(owner.d_density.getValue());
		thickness = static_cast<double>(owner.d_shellThickness.getValue());
		drillingAlpha = static_cast<double>(owner.d_drillingAlpha.getValue());
		massScale = static_cast<double>(owner.d_massScale.getValue());
		enableGravity = owner.d_enableGravity.getValue();
		useGravityTangent = owner.d_useGravityTangent.getValue();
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
		massBlocksCacheValid = false;
		massBlocksCacheX.clear();
		massBlocksCache = MassBlocks();
		gravityCacheValid = false;
		gravityCacheHasTangent = false;
		gravityCacheX.clear();
		gravityCacheGravity.setZero();
		gravityCache = GravityAssembly();
		firstStripCacheValid = false;
		firstStripCacheX.clear();
		firstStripCache.clear();
		firstRodTraceCache.clear();
			secondStripCacheValid = false;
			secondStripCacheX.clear();
			secondStripCache.clear();
			secondRodTraceCache.clear();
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

	bool canUseFullMassBlocks(const VecCoord &x) const
	{
		return x.size() == stateEntryCount()
			&& nRods >= 2
			&& stripCount() > 0;
	}

	AdCache buildAdCache(const SectionStrains &q) const
	{
		AdCache cache(nRods, std::vector<Mat6d>(nSections));
		for (unsigned int rod = 0; rod < nRods; ++rod)
			for (unsigned int sec = 0; sec < nSections; ++sec)
				cache[rod][sec] = adSE3(q[rod][sec]);
		return cache;
	}

	const MatXd &assembleMassCached(const VecCoord &x)
	{
		if (!massCacheValid || !sameCoords(massCacheX, x)) {
			if (canUseFullMassBlocks(x))
				massCache = denseMassFromBlocks(assembleFullMassBlocksCached(x));
			else
				massCache = assembleMass(x);
			massCacheX = x;
			massCacheValid = true;
		}
		return massCache;
	}

	const GravityAssembly &assembleGravityCached(const VecCoord &x,
												 const Vec3d &gravity,
												 const bool needTangent)
	{
		const bool sameGravity = (gravityCacheGravity - gravity).cwiseAbs().maxCoeff() == 0.0;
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

	template<typename SectionStrains>
	std::vector<StripAssemblyContext>
	buildStripContexts(const SectionStrains &q, const bool needSecond) const
	{
		const AdCache adCache = needSecond ? AdCache{} : buildAdCache(q);
		std::vector<StripAssemblyContext> contexts;
		contexts.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			const auto [left, right] = stripPair(strip);
			StripAssemblyContext context;
				context.active = activeDofs(nSections, left, right);
				context.m = static_cast<Eigen::Index>(context.active.size());
				context.activePos = activePositions(qSize(), context.active);
				if (needSecond) {
					if (secondRodTraceCache.size() == nRods) {
						context.secondCompactLeft = &secondRodTraceCache[left];
						context.secondCompactRight = &secondRodTraceCache[right];
					} else {
						context.secondLeft = zetaTraceTaylor1SecondLocal(q, left, context.activePos, context.m);
						context.secondRight = zetaTraceTaylor1SecondLocal(q, right, context.activePos, context.m);
					}
				} else {
					if (firstRodTraceCache.size() == nRods) {
						context.firstCompactLeft = &firstRodTraceCache[left];
						context.firstCompactRight = &firstRodTraceCache[right];
				}
				context.firstLeft = zetaTraceTaylor1Local(q, left, context.activePos, context.m, adCache);
				context.firstRight = zetaTraceTaylor1Local(q, right, context.activePos, context.m, adCache);
			}
			contexts.push_back(std::move(context));
		}
		return contexts;
	}

	template<typename SectionStrains>
	const std::vector<StripAssemblyContext> &
	stripContextsCached(const VecCoord &x,
						 const SectionStrains &q,
						 const bool needSecond)
	{
			if (needSecond) {
				if (!secondStripCacheValid || !sameCoords(secondStripCacheX, x)) {
					secondRodTraceCache = buildRodSecondTraceCache(q);
					secondStripCache = buildStripContexts(q, true);
					secondStripCacheX = x;
					secondStripCacheValid = true;
				}
			return secondStripCache;
		}

		if (!firstStripCacheValid || !sameCoords(firstStripCacheX, x)) {
			firstRodTraceCache = buildRodFirstTraceCache(q);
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
		const unsigned int autoThreads = hardware;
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
		if (needTangent) {
			if (stripCount() > 0) {
				result.ownedBlocks = makeEmptyGravityTangentBlocks();
			} else {
				result.tangent = MatXd::Zero(n, n);
			}
		}
		return result;
	}

	std::shared_ptr<GravityTangentBlocks> makeEmptyGravityTangentBlocks() const
	{
		auto blocks = std::make_shared<GravityTangentBlocks>();
		const Eigen::Index r = rodDofCount();
		blocks->self.resize(nRods);
		for (auto &block : blocks->self)
			block = MatXd::Zero(r, r);
		blocks->crossLR.resize(stripCount());
		blocks->crossRL.resize(stripCount());
		for (std::size_t i = 0; i < stripCount(); ++i) {
			blocks->crossLR[i] = MatXd::Zero(r, r);
			blocks->crossRL[i] = MatXd::Zero(r, r);
		}
		return blocks;
	}

	void mergeGravityTangentBlocks(GravityTangentBlocks &dst, const GravityTangentBlocks &src) const
	{
		for (std::size_t i = 0; i < dst.self.size() && i < src.self.size(); ++i)
			dst.self[i].noalias() += src.self[i];
		for (std::size_t i = 0; i < dst.crossLR.size() && i < src.crossLR.size(); ++i)
			dst.crossLR[i].noalias() += src.crossLR[i];
		for (std::size_t i = 0; i < dst.crossRL.size() && i < src.crossRL.size(); ++i)
			dst.crossRL[i].noalias() += src.crossRL[i];
	}

	MatXd denseGravityTangent(const GravityAssembly &assembly) const
	{
		const Eigen::Index n = static_cast<Eigen::Index>(qSize());
		if (!assembly.ownedBlocks) {
			if (assembly.tangent.rows() == n && assembly.tangent.cols() == n)
				return assembly.tangent;
			return MatXd::Zero(n, n);
		}
		const Eigen::Index r = rodDofCount();
		MatXd out = MatXd::Zero(n, n);
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			const Eigen::Index base = static_cast<Eigen::Index>(rod) * r;
			out.block(base, base, r, r).noalias() += assembly.ownedBlocks->self[rod];
		}
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			const auto [left, right] = stripPair(strip);
			const Eigen::Index leftBase = static_cast<Eigen::Index>(left) * r;
			const Eigen::Index rightBase = static_cast<Eigen::Index>(right) * r;
			out.block(leftBase, rightBase, r, r).noalias() += assembly.ownedBlocks->crossLR[strip];
			out.block(rightBase, leftBase, r, r).noalias() += assembly.ownedBlocks->crossRL[strip];
		}
		return out;
	}

	Eigen::VectorXd multiplyGravityTangent(const GravityAssembly &assembly, const Eigen::VectorXd &dx) const
	{
		const Eigen::Index n = static_cast<Eigen::Index>(qSize());
		if (!assembly.ownedBlocks) {
			if (assembly.tangent.rows() == n && assembly.tangent.cols() == n)
				return assembly.tangent * dx;
			return Eigen::VectorXd::Zero(n);
		}
		const Eigen::Index r = rodDofCount();
		Eigen::VectorXd out = Eigen::VectorXd::Zero(n);
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			const Eigen::Index base = static_cast<Eigen::Index>(rod) * r;
			out.segment(base, r).noalias() += assembly.ownedBlocks->self[rod] * dx.segment(base, r);
		}
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			const auto [left, right] = stripPair(strip);
			const Eigen::Index leftBase = static_cast<Eigen::Index>(left) * r;
			const Eigen::Index rightBase = static_cast<Eigen::Index>(right) * r;
			out.segment(leftBase, r).noalias() += assembly.ownedBlocks->crossLR[strip] * dx.segment(rightBase, r);
			out.segment(rightBase, r).noalias() += assembly.ownedBlocks->crossRL[strip] * dx.segment(leftBase, r);
		}
		return out;
	}

	template<typename SectionStrains>
	void addGravityRange(GravityAssembly &result,
						 const SectionStrains &q,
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
					if (context.secondCompactLeft && context.secondCompactRight) {
						const Eigen::Index r = rodDofCount();
						const Eigen::Index leftBase = static_cast<Eigen::Index>(left) * r;
						const Eigen::Index rightBase = static_cast<Eigen::Index>(right) * r;
						const double leftScale = 1.0 - gp.lambda;
						const double rightScale = gp.lambda;
						const ZetaSecond z0 = zetaTaylor1SecondRodAtX(q, left, gp.x, *context.secondCompactLeft);
						const ZetaSecond z1 = zetaTaylor1SecondRodAtX(q, right, gp.x, *context.secondCompactRight);
						const MatX6d zLeft = leftScale * z0.zeta;
						const MatX6d zRight = rightScale * z1.zeta;
						result.force.segment(leftBase, r).noalias() += gp.weight * (zLeft * wrenchBody);
						result.force.segment(rightBase, r).noalias() += gp.weight * (zRight * wrenchBody);

						const Mat3d hatForceT = hat3(forceBody).transpose();
						const MatX3d dWLeftLinear = zLeft.leftCols(3) * hatForceT;
						const MatX3d dWRightLinear = zRight.leftCols(3) * hatForceT;

						MatXd Kll = gp.weight * (zLeft.rightCols(3) * dWLeftLinear.transpose());
						MatXd Klr = gp.weight * (zLeft.rightCols(3) * dWRightLinear.transpose());
						MatXd Krl = gp.weight * (zRight.rightCols(3) * dWLeftLinear.transpose());
						MatXd Krr = gp.weight * (zRight.rightCols(3) * dWRightLinear.transpose());
						for (int c = 3; c < 6; ++c) {
							Kll.noalias() += gp.weight * (leftScale * wrenchBody[c])
										  * z0.Z.a[static_cast<std::size_t>(c)];
							Krr.noalias() += gp.weight * (rightScale * wrenchBody[c])
										  * z1.Z.a[static_cast<std::size_t>(c)];
						}
						if (result.ownedBlocks) {
							result.ownedBlocks->self[left].noalias() += Kll;
							result.ownedBlocks->crossLR[gp.strip].noalias() += Klr;
							result.ownedBlocks->crossRL[gp.strip].noalias() += Krl;
							result.ownedBlocks->self[right].noalias() += Krr;
						} else {
							result.tangent.block(leftBase, leftBase, r, r).noalias() += Kll;
							result.tangent.block(leftBase, rightBase, r, r).noalias() += Klr;
							result.tangent.block(rightBase, leftBase, r, r).noalias() += Krl;
							result.tangent.block(rightBase, rightBase, r, r).noalias() += Krr;
						}
						continue;
					}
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
				if (result.ownedBlocks && context.m == 2 * rodDofCount()) {
					const Eigen::Index r = rodDofCount();
					result.ownedBlocks->self[left].noalias() += Klocal.block(0, 0, r, r);
					result.ownedBlocks->crossLR[gp.strip].noalias() += Klocal.block(0, r, r, r);
					result.ownedBlocks->crossRL[gp.strip].noalias() += Klocal.block(r, 0, r, r);
					result.ownedBlocks->self[right].noalias() += Klocal.block(r, r, r, r);
				} else {
					for (Eigen::Index i = 0; i < Klocal.rows(); ++i)
						for (Eigen::Index j = 0; j < Klocal.cols(); ++j)
							result.tangent(context.active[static_cast<std::size_t>(i)], context.active[static_cast<std::size_t>(j)]) += Klocal(i, j);
				}
				} else {
					if (context.firstCompactLeft && context.firstCompactRight) {
						const Eigen::Index r = rodDofCount();
						const Eigen::Index leftBase = static_cast<Eigen::Index>(left) * r;
						const Eigen::Index rightBase = static_cast<Eigen::Index>(right) * r;
						const ZetaFirst z0 = zetaTaylor1RodAtGauss(q, left, gp, context.firstCompactLeft->starts);
						const ZetaFirst z1 = zetaTaylor1RodAtGauss(q, right, gp, context.firstCompactRight->starts);
						result.force.segment(leftBase, r).noalias() +=
								gp.weight * ((1.0 - gp.lambda) * z0.zeta * wrenchBody);
						result.force.segment(rightBase, r).noalias() +=
								gp.weight * (gp.lambda * z1.zeta * wrenchBody);
						continue;
					}
					const ZetaFirst z0 = zetaTaylor1LocalAtX(q, left, gp.x, context.activePos, context.m, context.firstLeft.first);
					const ZetaFirst z1 = zetaTaylor1LocalAtX(q, right, gp.x, context.activePos, context.m, context.firstRight.first);
					const MatX6d zeta = (1.0 - gp.lambda) * z0.zeta + gp.lambda * z1.zeta;
					const Eigen::VectorXd fLocal = gp.weight * (zeta * wrenchBody);
				for (Eigen::Index i = 0; i < fLocal.size(); ++i)
					result.force[context.active[static_cast<std::size_t>(i)]] += fLocal[i];
			}
		}
	}

	template<typename SectionStrains>
	GravityAssembly assembleGravityParallel(const SectionStrains &q,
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
			if (needTangent) {
				if (result.ownedBlocks && local.ownedBlocks)
					mergeGravityTangentBlocks(*result.ownedBlocks, *local.ownedBlocks);
				else if (local.tangent.size() > 0)
					result.tangent.noalias() += local.tangent;
			}
		}
		return result;
	}

	template<typename SectionStrains>
	std::vector<StripVelocityContext>
	buildStripVelocityContexts(const SectionStrains &q,
							   const Eigen::VectorXd &qdot,
							   const std::vector<StripAssemblyContext> &stripContexts) const
	{
		std::vector<StripVelocityContext> contexts;
		contexts.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			const auto [left, right] = stripPair(strip);
			const StripAssemblyContext &stripContext = stripContexts[strip];
				StripVelocityContext velocityContext;
				velocityContext.qdotActive = gather(qdot, stripContext.active);
				if (stripContext.firstCompactLeft && stripContext.firstCompactRight) {
					velocityContext.qdotLeft = rodSegment(qdot, left);
					velocityContext.qdotRight = rodSegment(qdot, right);
					if (includeZDot) {
						velocityContext.zetaDotLeftRodStarts = zetaTraceTaylor1DirectionalRod(
								q, velocityContext.qdotLeft, left, stripContext.firstCompactLeft->starts);
						velocityContext.zetaDotRightRodStarts = zetaTraceTaylor1DirectionalRod(
								q, velocityContext.qdotRight, right, stripContext.firstCompactRight->starts);
					}
				} else if (includeZDot) {
						velocityContext.zetaDotLeftStarts = zetaTraceTaylor1DirectionalLocal(
								q, velocityContext.qdotActive, left, stripContext.activePos,
								stripContext.m, stripContext.firstLeft.first);
						velocityContext.zetaDotRightStarts = zetaTraceTaylor1DirectionalLocal(
								q, velocityContext.qdotActive, right, stripContext.activePos,
								stripContext.m, stripContext.firstRight.first);
				}
				contexts.push_back(std::move(velocityContext));
			}
			return contexts;
	}

	template<typename SectionStrains>
	void addConvectiveRange(Eigen::VectorXd &result,
							const SectionStrains &q,
							const std::vector<StripAssemblyContext> &stripContexts,
							const std::vector<StripVelocityContext> &velocityContexts,
							const Mat6d &M6,
							const std::size_t begin,
							const std::size_t end) const
	{
		for (std::size_t gpIndex = begin; gpIndex < end; ++gpIndex) {
			const auto &gp = gaussPoints[gpIndex];
			const auto [left, right] = stripPair(gp.strip);
			const StripAssemblyContext &context = stripContexts[gp.strip];
			const StripVelocityContext &velocityContext = velocityContexts[gp.strip];
				if (context.firstCompactLeft && context.firstCompactRight
					&& context.firstCompactLeft->starts.size() == nSections
					&& context.firstCompactRight->starts.size() == nSections
						&& velocityContext.qdotLeft.size() == rodDofCount()
						&& velocityContext.qdotRight.size() == rodDofCount()
						&& (!includeZDot
							|| (velocityContext.zetaDotLeftRodStarts.size() == nSections
								&& velocityContext.zetaDotRightRodStarts.size() == nSections))) {
						MatX6d zLeft;
						MatX6d zRight;
						MatX6d zLeftDot;
						MatX6d zRightDot;
						if (includeZDot) {
							const ZetaDirectional z0 = zetaTaylor1DirectionalRodAtGauss(
									q, velocityContext.qdotLeft, left, gp,
									context.firstCompactLeft->starts,
									velocityContext.zetaDotLeftRodStarts);
							const ZetaDirectional z1 = zetaTaylor1DirectionalRodAtGauss(
									q, velocityContext.qdotRight, right, gp,
									context.firstCompactRight->starts,
									velocityContext.zetaDotRightRodStarts);
							zLeft = (1.0 - gp.lambda) * z0.zeta;
							zRight = gp.lambda * z1.zeta;
							zLeftDot = (1.0 - gp.lambda) * z0.zetaDot;
							zRightDot = gp.lambda * z1.zetaDot;
						} else {
							const ZetaFirst z0 = zetaTaylor1RodAtGauss(q, left, gp, context.firstCompactLeft->starts);
							const ZetaFirst z1 = zetaTaylor1RodAtGauss(q, right, gp, context.firstCompactRight->starts);
							zLeft = (1.0 - gp.lambda) * z0.zeta;
							zRight = gp.lambda * z1.zeta;
						}

						const Vec6d eta = zLeft.transpose() * velocityContext.qdotLeft
										+ zRight.transpose() * velocityContext.qdotRight;
						Vec6d generalized = Vec6d::Zero();
						if (includeZDot) {
							const Vec6d aZ = zLeftDot.transpose() * velocityContext.qdotLeft
										  + zRightDot.transpose() * velocityContext.qdotRight;
							generalized.noalias() += M6 * aZ;
						}
						if (includeAd)
							generalized.noalias() -= adSE3(eta).transpose() * (M6 * eta);

				const Eigen::Index r = rodDofCount();
				const Eigen::Index leftBase = static_cast<Eigen::Index>(left) * r;
				const Eigen::Index rightBase = static_cast<Eigen::Index>(right) * r;
				result.segment(leftBase, r).noalias() += gp.weight * (zLeft * generalized);
				result.segment(rightBase, r).noalias() += gp.weight * (zRight * generalized);
				continue;
			}
			const Eigen::VectorXd &qdotActive = velocityContext.qdotActive;

			MatX6d zeta;
			MatX6d zetaDot;
			if (includeZDot) {
				const ZetaDirectional z0 = zetaTaylor1DirectionalLocalAtGauss(
						q, qdotActive, left, gp, context.activePos,
						context.firstLeft.first, velocityContext.zetaDotLeftStarts);
				const ZetaDirectional z1 = zetaTaylor1DirectionalLocalAtGauss(
						q, qdotActive, right, gp, context.activePos,
						context.firstRight.first, velocityContext.zetaDotRightStarts);
				zeta = (1.0 - gp.lambda) * z0.zeta + gp.lambda * z1.zeta;
				zetaDot = (1.0 - gp.lambda) * z0.zetaDot + gp.lambda * z1.zetaDot;
			} else {
				const ZetaFirst z0 = zetaTaylor1LocalAtX(q, left, gp.x, context.activePos, context.m, context.firstLeft.first);
				const ZetaFirst z1 = zetaTaylor1LocalAtX(q, right, gp.x, context.activePos, context.m, context.firstRight.first);
				zeta = (1.0 - gp.lambda) * z0.zeta + gp.lambda * z1.zeta;
			}

			const Vec6d eta = zeta.transpose() * qdotActive;
			Eigen::VectorXd local = Eigen::VectorXd::Zero(context.m);
			if (includeZDot) {
				const Vec6d aZ = zetaDot.transpose() * qdotActive;
				local.noalias() += zeta * (M6 * aZ);
			}
			if (includeAd)
				local.noalias() -= zeta * (adSE3(eta).transpose() * (M6 * eta));

			local *= gp.weight;
			for (Eigen::Index i = 0; i < local.size(); ++i)
				result[context.active[static_cast<std::size_t>(i)]] += local[i];
		}
	}

	template<typename SectionStrains>
	Eigen::VectorXd assembleConvectiveParallel(const SectionStrains &q,
											   const std::vector<StripAssemblyContext> &stripContexts,
											   const std::vector<StripVelocityContext> &velocityContexts,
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
											[this, &q, &stripContexts, &velocityContexts, &M6, begin, end]() {
												Eigen::VectorXd local = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
												addConvectiveRange(local, q, stripContexts, velocityContexts, M6, begin, end);
												return local;
											}));
		}

		Eigen::VectorXd result = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		for (auto &future : futures)
			result.noalias() += future.get();
		return result;
	}

	MatXd makeEmptyMassMatrix() const
	{
		const Eigen::Index n = static_cast<Eigen::Index>(qSize());
		return MatXd::Zero(n, n);
	}

	template<typename SectionStrains>
	void addMassRange(MatXd &M,
					  const SectionStrains &q,
					  const std::vector<StripAssemblyContext> &stripContexts,
					  const Vec6d &massDiag,
					  const std::size_t begin,
					  const std::size_t end) const
	{
		for (std::size_t gpIndex = begin; gpIndex < end; ++gpIndex) {
			const auto &gp = gaussPoints[gpIndex];
			const auto [left, right] = stripPair(gp.strip);
			const StripAssemblyContext &context = stripContexts[gp.strip];
			const ZetaFirst z0 = zetaTaylor1LocalAtX(q, left, gp.x, context.activePos, context.m, context.firstLeft.first);
			const ZetaFirst z1 = zetaTaylor1LocalAtX(q, right, gp.x, context.activePos, context.m, context.firstRight.first);
			const MatX6d zeta = (1.0 - gp.lambda) * z0.zeta + gp.lambda * z1.zeta;

			for (Eigen::Index i = 0; i < context.m; ++i) {
				const int gi = context.active[static_cast<std::size_t>(i)];
				for (Eigen::Index j = 0; j < context.m; ++j) {
					double value = 0.0;
					for (int c = 0; c < 6; ++c)
						value += massDiag[c] * zeta(i, c) * zeta(j, c);
					M(gi, context.active[static_cast<std::size_t>(j)]) += gp.weight * value;
				}
			}
		}
	}

	template<typename SectionStrains>
	MatXd assembleMassParallel(const SectionStrains &q,
							   const std::vector<StripAssemblyContext> &stripContexts,
							   const Vec6d &massDiag) const
	{
		const unsigned int threadCount = assemblyThreadCount();
		const std::size_t n = gaussPoints.size();
		const std::size_t chunkSize = (n + threadCount - 1) / threadCount;
		std::vector<std::future<MatXd>> futures;
		futures.reserve(threadCount);

		for (std::size_t begin = 0; begin < n; begin += chunkSize) {
			const std::size_t end = std::min(n, begin + chunkSize);
			futures.emplace_back(std::async(std::launch::async,
											[this, &q, &stripContexts, &massDiag, begin, end]() {
												MatXd local = makeEmptyMassMatrix();
												addMassRange(local, q, stripContexts, massDiag, begin, end);
												return local;
											}));
		}

		MatXd M = makeEmptyMassMatrix();
		for (auto &future : futures)
			M.noalias() += future.get();
		return M;
	}

	MassBlocks makeEmptyMassBlocks() const
	{
		const Eigen::Index r = rodDofCount();
		MassBlocks blocks;
		blocks.self.reserve(nRods);
		for (unsigned int rod = 0; rod < nRods; ++rod)
			blocks.self.emplace_back(MatXd::Zero(r, r));
		blocks.cross.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip)
			blocks.cross.emplace_back(MatXd::Zero(r, r));
		return blocks;
	}

	template<typename SectionStrains>
	void addMassBlockRange(MassBlocks &blocks,
								 const SectionStrains &q,
								 const std::vector<StripAssemblyContext> &stripContexts,
								 const Vec6d &massDiag,
								 const std::size_t begin,
								 const std::size_t end) const
	{
		const Eigen::Index r = rodDofCount();
		for (std::size_t gpIndex = begin; gpIndex < end; ++gpIndex) {
			const auto &gp = gaussPoints[gpIndex];
			const auto [left, right] = stripPair(gp.strip);
			const StripAssemblyContext &context = stripContexts[gp.strip];
			if (context.firstCompactLeft && context.firstCompactRight) {
				const ZetaFirst z0 = zetaTaylor1RodAtGauss(q, left, gp, context.firstCompactLeft->starts);
				const ZetaFirst z1 = zetaTaylor1RodAtGauss(q, right, gp, context.firstCompactRight->starts);
				MatX6d zLeft = (1.0 - gp.lambda) * z0.zeta;
				MatX6d zRight = gp.lambda * z1.zeta;
				MatX6d wLeft = zLeft;
				MatX6d wRight = zRight;
				for (int c = 0; c < 6; ++c) {
					const double scale = gp.weight * massDiag[c];
					wLeft.col(c) *= scale;
					wRight.col(c) *= scale;
				}
				blocks.self[left].noalias() += zLeft * wLeft.transpose();
				blocks.self[right].noalias() += zRight * wRight.transpose();
				blocks.cross[gp.strip].noalias() += zLeft * wRight.transpose();
				continue;
			}
			const ZetaFirst z0 = zetaTaylor1LocalAtX(q, left, gp.x, context.activePos, context.m, context.firstLeft.first);
			const ZetaFirst z1 = zetaTaylor1LocalAtX(q, right, gp.x, context.activePos, context.m, context.firstRight.first);
			const MatX6d zeta = (1.0 - gp.lambda) * z0.zeta + gp.lambda * z1.zeta;
			MatX6d weighted = zeta;
			for (int c = 0; c < 6; ++c)
				weighted.col(c) *= gp.weight * massDiag[c];

			const auto zLeft = zeta.topRows(r);
			const auto zRight = zeta.bottomRows(r);
			const auto wLeft = weighted.topRows(r);
			const auto wRight = weighted.bottomRows(r);
			blocks.self[left].noalias() += zLeft * wLeft.transpose();
			blocks.self[right].noalias() += zRight * wRight.transpose();
			blocks.cross[gp.strip].noalias() += zLeft * wRight.transpose();
		}
	}

	template<typename SectionStrains>
	MassBlocks assembleMassBlocksParallel(const SectionStrains &q,
													  const std::vector<StripAssemblyContext> &stripContexts,
													  const Vec6d &massDiag) const
	{
		const unsigned int threadCount = assemblyThreadCount();
		const std::size_t n = gaussPoints.size();
		const std::size_t chunkSize = (n + threadCount - 1) / threadCount;
		std::vector<std::future<MassBlocks>> futures;
		futures.reserve(threadCount);

		for (std::size_t begin = 0; begin < n; begin += chunkSize) {
			const std::size_t end = std::min(n, begin + chunkSize);
			futures.emplace_back(std::async(std::launch::async,
											[this, &q, &stripContexts, &massDiag, begin, end]() {
												MassBlocks local = makeEmptyMassBlocks();
												addMassBlockRange(local, q, stripContexts, massDiag, begin, end);
												return local;
											}));
		}

		MassBlocks blocks = makeEmptyMassBlocks();
		for (auto &future : futures) {
			MassBlocks local = future.get();
			for (unsigned int rod = 0; rod < nRods; ++rod)
				blocks.self[rod].noalias() += local.self[rod];
			for (unsigned int strip = 0; strip < stripCount(); ++strip)
				blocks.cross[strip].noalias() += local.cross[strip];
		}
		return blocks;
	}

	void symmetrizeMassBlocks(MassBlocks &blocks) const
	{
		for (auto &selfBlock : blocks.self)
			selfBlock = (0.5 * (selfBlock + selfBlock.transpose())).eval();
	}

	MassBlocks assembleProjectedMassBlocks(const VecCoord &x)
	{
		MassBlocks blocks = makeEmptyMassBlocks();
		if (x.size() != stateEntryCount() || nRods < 2 || stripCount() == 0)
			return blocks;

		const Vec6d massDiag = areaInertiaDiagonal();
		const auto q = toSectionStrains(x, nRods, nSections);
		const auto &stripContexts = stripContextsCached(x, q, false);
		if (shouldUseParallelAssembly())
			blocks = assembleMassBlocksParallel(q, stripContexts, massDiag);
		else
			addMassBlockRange(blocks, q, stripContexts, massDiag, 0, gaussPoints.size());
		symmetrizeMassBlocks(blocks);
		return blocks;
	}

	const MassBlocks &assembleFullMassBlocksCached(const VecCoord &x)
	{
		if (!massBlocksCacheValid || !sameCoords(massBlocksCacheX, x)) {
			massBlocksCache = assembleProjectedMassBlocks(x);
			massBlocksCacheX = x;
			massBlocksCacheValid = true;
		}
		return massBlocksCache;
	}

	MatXd denseMassFromBlocks(const MassBlocks &blocks) const
	{
		const Eigen::Index r = rodDofCount();
		MatXd M = makeEmptyMassMatrix();
		for (unsigned int rod = 0; rod < nRods && rod < blocks.self.size(); ++rod) {
			const Eigen::Index base = static_cast<Eigen::Index>(rod) * r;
			M.block(base, base, r, r).noalias() += blocks.self[rod];
		}
		for (unsigned int strip = 0; strip < stripCount() && strip < blocks.cross.size(); ++strip) {
			const auto [left, right] = stripPair(strip);
			const Eigen::Index leftBase = static_cast<Eigen::Index>(left) * r;
			const Eigen::Index rightBase = static_cast<Eigen::Index>(right) * r;
			if (left == right) {
				M.block(leftBase, leftBase, r, r).noalias() += blocks.cross[strip];
				M.block(leftBase, leftBase, r, r).noalias() += blocks.cross[strip].transpose();
			} else {
				M.block(leftBase, rightBase, r, r).noalias() += blocks.cross[strip];
				M.block(rightBase, leftBase, r, r).noalias() += blocks.cross[strip].transpose();
			}
		}
		return M;
	}

	Eigen::VectorXd multiplyMassBlocks(const MassBlocks &blocks, const Eigen::VectorXd &v) const
	{
		const Eigen::Index r = rodDofCount();
		Eigen::VectorXd out = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		for (unsigned int rod = 0; rod < nRods && rod < blocks.self.size(); ++rod) {
			const Eigen::Index base = static_cast<Eigen::Index>(rod) * r;
			out.segment(base, r).noalias() += blocks.self[rod] * v.segment(base, r);
		}
		for (unsigned int strip = 0; strip < stripCount() && strip < blocks.cross.size(); ++strip) {
			const auto [left, right] = stripPair(strip);
			const Eigen::Index leftBase = static_cast<Eigen::Index>(left) * r;
			const Eigen::Index rightBase = static_cast<Eigen::Index>(right) * r;
			if (left == right) {
				out.segment(leftBase, r).noalias() += blocks.cross[strip] * v.segment(leftBase, r);
				out.segment(leftBase, r).noalias() += blocks.cross[strip].transpose() * v.segment(leftBase, r);
			} else {
				out.segment(leftBase, r).noalias() += blocks.cross[strip] * v.segment(rightBase, r);
				out.segment(rightBase, r).noalias() += blocks.cross[strip].transpose() * v.segment(leftBase, r);
			}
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
			for (Eigen::Index j = 0; j < block.cols(); ++j)
				if (block(i, j) != 0.0)
					matrix->add(rowBase + static_cast<unsigned int>(i),
								colBase + static_cast<unsigned int>(j),
								static_cast<SReal>(factor * block(i, j)));
	}

	void addMassBlocksToMatrix(sofa::linearalgebra::BaseMatrix *matrix,
							   const unsigned int offset,
							   const double mFact,
							   const MassBlocks &blocks) const
	{
		const Eigen::Index r = rodDofCount();
		const unsigned int ur = static_cast<unsigned int>(r);
		for (unsigned int rod = 0; rod < nRods && rod < blocks.self.size(); ++rod) {
			const unsigned int base = offset + rod * ur;
			addDenseBlockToMatrix(matrix, base, base, mFact, blocks.self[rod]);
		}
		for (unsigned int strip = 0; strip < stripCount() && strip < blocks.cross.size(); ++strip) {
			const auto [left, right] = stripPair(strip);
			const unsigned int leftBase = offset + left * ur;
			const unsigned int rightBase = offset + right * ur;
			if (left == right) {
				addDenseBlockToMatrix(matrix, leftBase, leftBase, mFact, blocks.cross[strip]);
				addDenseBlockToMatrix(matrix, leftBase, leftBase, mFact, blocks.cross[strip].transpose());
			} else {
				addDenseBlockToMatrix(matrix, leftBase, rightBase, mFact, blocks.cross[strip]);
				addDenseBlockToMatrix(matrix, rightBase, leftBase, mFact, blocks.cross[strip].transpose());
			}
		}
	}

	MatXd assembleProjectedMass(const VecCoord &x)
	{
		MatXd M = makeEmptyMassMatrix();
		if (x.size() != stateEntryCount())
			return M;

		const Vec6d massDiag = areaInertiaDiagonal();
		const auto q = toSectionStrains(x, nRods, nSections);
		const auto &stripContexts = stripContextsCached(x, q, false);
		if (shouldUseParallelAssembly())
			M = assembleMassParallel(q, stripContexts, massDiag);
		else
			addMassRange(M, q, stripContexts, massDiag, 0, gaussPoints.size());
		M = 0.5 * (M + M.transpose());
		return M;
	}

	MatXd assembleMass(const VecCoord &x)
	{
		return assembleProjectedMass(x);
	}

	GravityAssembly assembleGravity(const VecCoord &x,
									const Vec3d &gravity,
									const bool needTangent)
	{
		GravityAssembly result = makeEmptyGravityAssembly(needTangent);
		if (x.size() != stateEntryCount())
			return result;

		const double massArea = density * thickness * massScale;
		const auto q = toSectionStrains(x, nRods, nSections);
		const auto starts = Cosserat::shell::rodStartPoses(q, rodBases, xNodes);
		const auto &stripContexts = stripContextsCached(x, q, needTangent);
		if (shouldUseParallelAssembly())
			return assembleGravityParallel(q, starts, stripContexts, gravity, needTangent, massArea);

		addGravityRange(result, q, starts, stripContexts, gravity, needTangent, massArea, 0, gaussPoints.size());
		return result;
	}

	bool velocityIsZero(const VecDeriv &v, const std::size_t expectedSize) const
	{
		if (v.size() == 0)
			return true;
		for (std::size_t i = 0; i < v.size() && i < expectedSize; ++i)
			for (int c = 0; c < 6; ++c)
				if (v[i][c] != 0.0)
					return false;
		return true;
	}

	Eigen::VectorXd assembleConvectiveInertia(const VecCoord &x, const VecDeriv &v)
	{
		Eigen::VectorXd c = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		if (x.size() != stateEntryCount())
			return c;
		if (velocityIsZero(v, x.size()))
			return c;
		if (!includeZDot && !includeAd)
			return c;

		const Eigen::VectorXd qdot = toVector(v, x.size());
		const Mat6d M6 = areaInertiaMatrix();
		const auto q = toSectionStrains(x, nRods, nSections);
		const auto &stripContexts = stripContextsCached(x, q, false);
		const auto velocityContexts = buildStripVelocityContexts(q, qdot, stripContexts);
		if (shouldUseParallelAssembly())
			return assembleConvectiveParallel(q, stripContexts, velocityContexts, M6);

		for (const auto &gp : gaussPoints) {
			const auto [left, right] = stripPair(gp.strip);
			const StripAssemblyContext &context = stripContexts[gp.strip];
			const StripVelocityContext &velocityContext = velocityContexts[gp.strip];
			const Eigen::VectorXd &qdotActive = velocityContext.qdotActive;

			MatX6d zeta;
			MatX6d zetaDot;
			if (includeZDot) {
				const ZetaDirectional z0 = zetaTaylor1DirectionalLocalAtGauss(
						q, qdotActive, left, gp, context.activePos,
						context.firstLeft.first, velocityContext.zetaDotLeftStarts);
				const ZetaDirectional z1 = zetaTaylor1DirectionalLocalAtGauss(
						q, qdotActive, right, gp, context.activePos,
						context.firstRight.first, velocityContext.zetaDotRightStarts);
				zeta = (1.0 - gp.lambda) * z0.zeta + gp.lambda * z1.zeta;
				zetaDot = (1.0 - gp.lambda) * z0.zetaDot + gp.lambda * z1.zetaDot;
			} else {
				const ZetaFirst z0 = zetaTaylor1LocalAtX(q, left, gp.x, context.activePos, context.m, context.firstLeft.first);
				const ZetaFirst z1 = zetaTaylor1LocalAtX(q, right, gp.x, context.activePos, context.m, context.firstRight.first);
				zeta = (1.0 - gp.lambda) * z0.zeta + gp.lambda * z1.zeta;
			}

			const Vec6d eta = zeta.transpose() * qdotActive;
			Eigen::VectorXd local = Eigen::VectorXd::Zero(context.m);
			if (includeZDot) {
				const Vec6d aZ = zetaDot.transpose() * qdotActive;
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
						gp.s = s;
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
		M.diagonal() = areaInertiaDiagonal();
		return M;
	}

	Vec6d areaInertiaDiagonal() const
	{
		Vec6d diag = Vec6d::Zero();
		const double Jscale = density * thickness * thickness * thickness / 12.0;
		diag[0] = Jscale;
		diag[1] = Jscale;
		diag[2] = Jscale * drillingAlpha;
		const double m = density * thickness;
		diag[3] = m;
		diag[4] = m;
		diag[5] = m;
		return massScale * diag;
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

	Transform shellPose(const std::vector<std::vector<Vec6d>> &q,
						const std::vector<std::vector<Transform>> &starts,
						const GaussPoint &gp) const
	{
		const auto [left, right] = stripPair(gp.strip);
		const RodState st0 = rodStateAtX(q, starts, xNodes, left, gp.x);
		const RodState st1 = rodStateAtX(q, starts, xNodes, right, gp.x);
		const Mat3d A = st0.g.R.transpose() * st1.g.R;
		const Vec3d theta = so3Log(A);
		Transform out;
		out.R = st0.g.R * so3Exp(gp.lambda * theta);
		out.r = (1.0 - gp.lambda) * st0.g.r + gp.lambda * st1.g.r;
		return out;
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
			if (active[i] >= 0 && active[i] < global.size())
				out[static_cast<Eigen::Index>(i)] = global[active[i]];
		return out;
	}

	Eigen::VectorXd rodSegment(const Eigen::VectorXd &global, const unsigned int rod) const
	{
		const Eigen::Index r = rodDofCount();
		const Eigen::Index base = static_cast<Eigen::Index>(rod) * r;
		Eigen::VectorXd out = Eigen::VectorXd::Zero(r);
		if (base >= 0 && base + r <= global.size())
			out = global.segment(base, r);
		return out;
	}

		const std::array<Mat6d, 6> &adBasis() const
		{
			static const std::array<Mat6d, 6> basis = [] {
				std::array<Mat6d, 6> out{};
				for (int c = 0; c < 6; ++c) {
					Vec6d e = Vec6d::Zero();
					e[c] = 1.0;
					out[static_cast<std::size_t>(c)] = adSE3(e);
				}
				return out;
			}();
			return basis;
		}

	std::pair<std::vector<MatX6d>, std::vector<MatX6d>>
	zetaTraceTaylor1Local(const std::vector<std::vector<Vec6d>> &q,
						  const unsigned int rod,
						  const std::vector<int> &activePos,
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
			const double Lk = xNodes[sec + 1] - xNodes[sec];
			const Mat6d &A = adCache[rod][sec];
			const auto secLocal = sectionLocalIndices(nSections, rod, sec, activePos);
			const Mat6d M = Mat6d::Identity() - Lk * A;
			const Mat6d N = Lk * Mat6d::Identity() - 0.5 * Lk * Lk * A;
			MatX6d zetaEnd = zetaStart * M.transpose();
			addLocalDxiNT(zetaEnd, secLocal, N);
			ends.push_back(zetaEnd);
			zetaStart = zetaEnd;
		}
		return {starts, ends};
	}

	std::vector<MatX6d> zetaTraceTaylor1Rod(const std::vector<std::vector<Vec6d>> &q,
											const unsigned int rod,
											const AdCache &adCache) const
	{
		SOFA_UNUSED(q);
		const Eigen::Index r = rodDofCount();
		MatX6d zetaStart = MatX6d::Zero(r, 6);
		std::vector<MatX6d> starts;
		starts.reserve(nSections);
		for (unsigned int sec = 0; sec < nSections; ++sec) {
			starts.push_back(zetaStart);
			const double Lk = xNodes[sec + 1] - xNodes[sec];
			const Mat6d &A = adCache[rod][sec];
			const Mat6d M = Mat6d::Identity() - Lk * A;
			const Mat6d N = Lk * Mat6d::Identity() - 0.5 * Lk * Lk * A;
			MatX6d zetaEnd = zetaStart * M.transpose();
			addSectionDxiNT(zetaEnd, sec, N, r);
			zetaStart = zetaEnd;
		}
		return starts;
	}

		template<typename SectionStrains>
	RodFirstTraceCache buildRodFirstTraceCache(const SectionStrains &q) const
	{
		const AdCache adCache = buildAdCache(q);
		RodFirstTraceCache cache(nRods);
		for (unsigned int rod = 0; rod < nRods; ++rod)
			cache[rod].starts = zetaTraceTaylor1Rod(q, rod, adCache);
		return cache;
	}

		RodSecondTrace zetaTraceTaylor1SecondRod(const std::vector<std::vector<Vec6d>> &q,
												const unsigned int rod) const
		{
			const auto basis = adBasis();
			const Eigen::Index r = rodDofCount();
			MatX6d zetaStart = MatX6d::Zero(r, 6);
			Tensor6 ZStart(r);
			RodSecondTrace trace;
			trace.zetaStarts.reserve(nSections);
			trace.ZStarts.reserve(nSections);
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				trace.zetaStarts.push_back(zetaStart);
				trace.ZStarts.push_back(ZStart);
				const double Lk = xNodes[sec + 1] - xNodes[sec];
				const Mat6d A = adSE3(q[rod][sec]);
				const Mat6d M = Mat6d::Identity() - Lk * A;
				const Mat6d N = Lk * Mat6d::Identity() - 0.5 * Lk * Lk * A;
				MatX6d zetaEnd = zetaStart * M.transpose();
				addSectionDxiNT(zetaEnd, sec, N, r);
				Tensor6 ZEnd = matmulLast6(ZStart, M.transpose());
				for (int c = 0; c < 6; ++c) {
					const Eigen::Index row = static_cast<Eigen::Index>(sec * 6 + c);
					if (row < 0 || row >= r)
						continue;
					const Mat6d dM = -Lk * basis[static_cast<std::size_t>(c)];
					const Mat6d dN = -0.5 * Lk * Lk * basis[static_cast<std::size_t>(c)];
					MatX6d add = zetaStart * dM.transpose();
					addSectionDxiNT(add, sec, dN, r);
					addMatrixToTensorColumn(ZEnd, row, add);
				}
				zetaStart = zetaEnd;
				ZStart = ZEnd;
			}
			return trace;
		}

		template<typename SectionStrains>
		RodSecondTraceCache buildRodSecondTraceCache(const SectionStrains &q) const
		{
			RodSecondTraceCache cache(nRods);
			for (unsigned int rod = 0; rod < nRods; ++rod)
				cache[rod] = zetaTraceTaylor1SecondRod(q, rod);
			return cache;
		}

	std::vector<MatX6d>
	zetaTraceTaylor1DirectionalLocal(const std::vector<std::vector<Vec6d>> &q,
									 const Eigen::VectorXd &qdotActive,
									 const unsigned int rod,
									 const std::vector<int> &activePos,
									 const Eigen::Index m,
									 const std::vector<MatX6d> &traceStarts) const
	{
		MatX6d zetaDotStart = MatX6d::Zero(m, 6);
		std::vector<MatX6d> starts;
		starts.reserve(nSections);
		if (traceStarts.size() < nSections) {
			for (unsigned int sec = 0; sec < nSections; ++sec)
				starts.push_back(zetaDotStart);
			return starts;
		}
		for (unsigned int sec = 0; sec < nSections; ++sec) {
			starts.push_back(zetaDotStart);
			const double Lk = xNodes[sec + 1] - xNodes[sec];
			const Mat6d A = adSE3(q[rod][sec]);
			const auto secLocal = sectionLocalIndices(nSections, rod, sec, activePos);
			const Vec6d dq = localDirection(secLocal, qdotActive);
			const Mat6d dA = adSE3(dq);
			const Mat6d M = Mat6d::Identity() - Lk * A;
			const Mat6d dM = -Lk * dA;
			const Mat6d dN = -0.5 * Lk * Lk * dA;
			MatX6d zetaDotEnd = zetaDotStart * M.transpose() + traceStarts[sec] * dM.transpose();
			addLocalDxiNT(zetaDotEnd, secLocal, dN);
			zetaDotStart = zetaDotEnd;
			}
			return starts;
		}

		std::vector<MatX6d>
		zetaTraceTaylor1DirectionalRod(const std::vector<std::vector<Vec6d>> &q,
									   const Eigen::VectorXd &qdotRod,
									   const unsigned int rod,
									   const std::vector<MatX6d> &traceStarts) const
		{
			const Eigen::Index r = rodDofCount();
			MatX6d zetaDotStart = MatX6d::Zero(r, 6);
			std::vector<MatX6d> starts;
			starts.reserve(nSections);
			if (traceStarts.size() < nSections || qdotRod.size() != r) {
				for (unsigned int sec = 0; sec < nSections; ++sec)
					starts.push_back(zetaDotStart);
				return starts;
			}
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				starts.push_back(zetaDotStart);
				const double Lk = xNodes[sec + 1] - xNodes[sec];
				const Mat6d A = adSE3(q[rod][sec]);
				const Vec6d dq = qdotRod.template segment<6>(static_cast<Eigen::Index>(6 * sec));
				const Mat6d dA = adSE3(dq);
				const Mat6d M = Mat6d::Identity() - Lk * A;
				const Mat6d dM = -Lk * dA;
				const Mat6d dN = -0.5 * Lk * Lk * dA;
				MatX6d zetaDotEnd = zetaDotStart * M.transpose() + traceStarts[sec] * dM.transpose();
				addSectionDxiNT(zetaDotEnd, sec, dN, r);
				zetaDotStart = zetaDotEnd;
			}
			return starts;
		}

			ZetaFirst zetaTaylor1LocalAtX(const std::vector<std::vector<Vec6d>> &q,
										  const unsigned int rod,
										  const double x,
								  const std::vector<int> &activePos,
								  const Eigen::Index,
								  const std::vector<MatX6d> &traceStarts) const
	{
		const auto [sec, s] = findSection(xNodes, x);
		const Mat6d A = adSE3(q[rod][sec]);
		const auto secLocal = sectionLocalIndices(nSections, rod, sec, activePos);
		const Mat6d M = Mat6d::Identity() - s * A;
		const Mat6d N = s * Mat6d::Identity() - 0.5 * s * s * A;
		ZetaFirst out;
		out.zetaStart = traceStarts[sec];
		out.zeta = out.zetaStart * M.transpose();
		addLocalDxiNT(out.zeta, secLocal, N);
		return out;
	}

	ZetaFirst zetaTaylor1RodAtX(const std::vector<std::vector<Vec6d>> &q,
									const unsigned int rod,
									const double x,
									const std::vector<MatX6d> &traceStarts) const
	{
		const auto [sec, s] = findSection(xNodes, x);
		const Eigen::Index r = rodDofCount();
		const Mat6d A = adSE3(q[rod][sec]);
		const Mat6d M = Mat6d::Identity() - s * A;
		const Mat6d N = s * Mat6d::Identity() - 0.5 * s * s * A;
		ZetaFirst out;
		out.zetaStart = traceStarts[sec];
		out.zeta = out.zetaStart * M.transpose();
			addSectionDxiNT(out.zeta, sec, N, r);
			return out;
		}

	ZetaFirst zetaTaylor1RodAtGauss(const std::vector<std::vector<Vec6d>> &q,
									const unsigned int rod,
									const GaussPoint &gp,
									const std::vector<MatX6d> &traceStarts) const
	{
		const unsigned int sec = gp.section;
		const double s = gp.s;
		const Eigen::Index r = rodDofCount();
		const Mat6d A = adSE3(q[rod][sec]);
		const Mat6d M = Mat6d::Identity() - s * A;
		const Mat6d N = s * Mat6d::Identity() - 0.5 * s * s * A;
		ZetaFirst out;
		out.zetaStart = traceStarts[sec];
		out.zeta = out.zetaStart * M.transpose();
		addSectionDxiNT(out.zeta, sec, N, r);
		return out;
	}

		ZetaSecond zetaTaylor1SecondRodAtX(const std::vector<std::vector<Vec6d>> &q,
										  const unsigned int rod,
										  const double x,
										  const RodSecondTrace &trace) const
		{
			const auto basis = adBasis();
			const auto [sec, s] = findSection(xNodes, x);
			const Eigen::Index r = rodDofCount();
			const Mat6d A = adSE3(q[rod][sec]);
			const Mat6d M = Mat6d::Identity() - s * A;
			const Mat6d N = s * Mat6d::Identity() - 0.5 * s * s * A;

			ZetaSecond out;
			out.zetaStart = trace.zetaStarts[sec];
			out.zeta = out.zetaStart * M.transpose();
			addSectionDxiNT(out.zeta, sec, N, r);
			out.Z = matmulLast6(trace.ZStarts[sec], M.transpose());
			for (int c = 0; c < 6; ++c) {
				const Eigen::Index row = static_cast<Eigen::Index>(sec * 6 + c);
				if (row < 0 || row >= r)
					continue;
				const Mat6d dAj = basis[static_cast<std::size_t>(c)];
				const Mat6d dM = -s * dAj;
				const Mat6d dN = -0.5 * s * s * dAj;
				MatX6d addZ = out.zetaStart * dM.transpose();
				addSectionDxiNT(addZ, sec, dN, r);
				addMatrixToTensorColumn(out.Z, row, addZ);
			}
			return out;
		}

		ZetaDirectional zetaTaylor1DirectionalLocalAtX(const std::vector<std::vector<Vec6d>> &q,
													   const Eigen::VectorXd &qdotActive,
												   const unsigned int rod,
												   const double x,
												   const std::vector<int> &activePos,
												   const std::vector<MatX6d> &traceStarts,
												   const std::vector<MatX6d> &zetaDotTraceStarts) const
	{
		const auto [sec, s] = findSection(xNodes, x);
		const Mat6d A = adSE3(q[rod][sec]);
		const auto secLocal = sectionLocalIndices(nSections, rod, sec, activePos);
		const Vec6d dq = localDirection(secLocal, qdotActive);
		const Mat6d dA = adSE3(dq);
		const Mat6d M = Mat6d::Identity() - s * A;
		const Mat6d N = s * Mat6d::Identity() - 0.5 * s * s * A;
		const Mat6d dM = -s * dA;
		const Mat6d dN = -0.5 * s * s * dA;

		ZetaDirectional out;
		if (traceStarts.size() <= sec || zetaDotTraceStarts.size() <= sec) {
			out.zeta = MatX6d::Zero(qdotActive.size(), 6);
			out.zetaDot = MatX6d::Zero(qdotActive.size(), 6);
			return out;
		}
		out.zeta = traceStarts[sec] * M.transpose();
		addLocalDxiNT(out.zeta, secLocal, N);
			out.zetaDot = zetaDotTraceStarts[sec] * M.transpose() + traceStarts[sec] * dM.transpose();
			addLocalDxiNT(out.zetaDot, secLocal, dN);
			return out;
		}

		ZetaDirectional zetaTaylor1DirectionalRodAtGauss(const std::vector<std::vector<Vec6d>> &q,
														 const Eigen::VectorXd &qdotRod,
														 const unsigned int rod,
														 const GaussPoint &gp,
														 const std::vector<MatX6d> &traceStarts,
														 const std::vector<MatX6d> &zetaDotTraceStarts) const
		{
			const unsigned int sec = gp.section;
			const double s = gp.s;
			const Eigen::Index r = rodDofCount();
			ZetaDirectional out;
			if (traceStarts.size() <= sec || zetaDotTraceStarts.size() <= sec || qdotRod.size() != r) {
				out.zeta = MatX6d::Zero(r, 6);
				out.zetaDot = MatX6d::Zero(r, 6);
				return out;
			}

			const Mat6d A = adSE3(q[rod][sec]);
			const Vec6d dq = qdotRod.template segment<6>(static_cast<Eigen::Index>(6 * sec));
			const Mat6d dA = adSE3(dq);
			const Mat6d M = Mat6d::Identity() - s * A;
			const Mat6d N = s * Mat6d::Identity() - 0.5 * s * s * A;
			const Mat6d dM = -s * dA;
			const Mat6d dN = -0.5 * s * s * dA;

			out.zeta = traceStarts[sec] * M.transpose();
			addSectionDxiNT(out.zeta, sec, N, r);
			out.zetaDot = zetaDotTraceStarts[sec] * M.transpose() + traceStarts[sec] * dM.transpose();
			addSectionDxiNT(out.zetaDot, sec, dN, r);
			return out;
		}

		ZetaDirectional zetaTaylor1DirectionalLocalAtGauss(const std::vector<std::vector<Vec6d>> &q,
														   const Eigen::VectorXd &qdotActive,
														   const unsigned int rod,
													   const GaussPoint &gp,
													   const std::vector<int> &activePos,
													   const std::vector<MatX6d> &traceStarts,
													   const std::vector<MatX6d> &zetaDotTraceStarts) const
	{
		const unsigned int sec = gp.section;
		const double s = gp.s;
		const Mat6d A = adSE3(q[rod][sec]);
		const auto secLocal = sectionLocalIndices(nSections, rod, sec, activePos);
		const Vec6d dq = localDirection(secLocal, qdotActive);
		const Mat6d dA = adSE3(dq);
		const Mat6d M = Mat6d::Identity() - s * A;
		const Mat6d N = s * Mat6d::Identity() - 0.5 * s * s * A;
		const Mat6d dM = -s * dA;
		const Mat6d dN = -0.5 * s * s * dA;

		ZetaDirectional out;
		if (traceStarts.size() <= sec || zetaDotTraceStarts.size() <= sec) {
			out.zeta = MatX6d::Zero(qdotActive.size(), 6);
			out.zetaDot = MatX6d::Zero(qdotActive.size(), 6);
			return out;
		}
		out.zeta = traceStarts[sec] * M.transpose();
		addLocalDxiNT(out.zeta, secLocal, N);
		out.zetaDot = zetaDotTraceStarts[sec] * M.transpose() + traceStarts[sec] * dM.transpose();
		addLocalDxiNT(out.zetaDot, secLocal, dN);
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
			const auto secLocal = sectionLocalIndices(nSections, rod, sec, activePos);
			const Mat6d M = Mat6d::Identity() - Lk * A;
			const Mat6d N = Lk * Mat6d::Identity() - 0.5 * Lk * Lk * A;
			MatX6d zetaEnd = zetaStart * M.transpose();
			addLocalDxiNT(zetaEnd, secLocal, N);
			Tensor6 ZEnd = matmulLast6(ZStart, M.transpose());
			for (int c = 0; c < 6; ++c) {
				const int loc = secLocal[static_cast<std::size_t>(c)];
				if (loc < 0)
					continue;
				const Mat6d dM = -Lk * basis[static_cast<std::size_t>(c)];
				const Mat6d dN = -0.5 * Lk * Lk * basis[static_cast<std::size_t>(c)];
				MatX6d add = zetaStart * dM.transpose();
				addLocalDxiNT(add, secLocal, dN);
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
										 const Eigen::Index,
										 const SecondTrace &trace) const
	{
		const auto basis = adBasis();
		const auto [sec, s] = findSection(xNodes, x);
		const Mat6d A = adSE3(q[rod][sec]);
		const auto secLocal = sectionLocalIndices(nSections, rod, sec, activePos);
		const Mat6d M = Mat6d::Identity() - s * A;
		const Mat6d N = s * Mat6d::Identity() - 0.5 * s * s * A;

		ZetaSecond out;
		out.zetaStart = trace.zetaStarts[sec];
		out.zeta = out.zetaStart * M.transpose();
		addLocalDxiNT(out.zeta, secLocal, N);
		out.Z = matmulLast6(trace.ZStarts[sec], M.transpose());
		for (int c = 0; c < 6; ++c) {
			const int loc = secLocal[static_cast<std::size_t>(c)];
			if (loc < 0)
				continue;
			const Mat6d dAj = basis[static_cast<std::size_t>(c)];
			const Mat6d dM = -s * dAj;
			const Mat6d dN = -0.5 * s * s * dAj;
			MatX6d addZ = out.zetaStart * dM.transpose();
			addLocalDxiNT(addZ, secLocal, dN);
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
	, d_enableGravity(initData(&d_enableGravity, false, "enableGravity", "Add shell distributed gravity as a force."))
	, d_useContextGravity(initData(&d_useContextGravity, true, "useContextGravity", "Use the node context gravity instead of the gravity data."))
	, d_gravity(initData(&d_gravity, Vec3(0.0, 0.0, -9.81), "gravity", "Gravity vector used when useContextGravity is false."))
	, d_useGravityTangent(initData(&d_useGravityTangent, true, "useGravityTangent", "Assemble the analytic gravity tangent."))
		, d_cacheGravityTangentOnForce(initData(&d_cacheGravityTangentOnForce, false, "cacheGravityTangentOnForce",
												"In addForce, also assemble and cache the exact gravity tangent for reuse by implicit solvers."))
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
	const std::size_t expected = expectedEntryCount(d_nRods.getValue(), d_nSections.getValue());
	if (x.size() != expected)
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
		writeMatrixData(d_lastGravityTangent, m_impl->denseGravityTangent(gravityAssembly));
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
	const std::size_t expected = expectedEntryCount(d_nRods.getValue(), d_nSections.getValue());
	if (x.size() != expected)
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
		writeMatrixData(d_lastGravityTangent, m_impl->denseGravityTangent(gravityAssembly));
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
	const std::size_t expected = expectedEntryCount(d_nRods.getValue(), d_nSections.getValue());
	if (x.size() != expected)
		return;
	const MatXd *M = nullptr;
	const bool useFullBlocks = m_impl->canUseFullMassBlocks(x);
	if (!useFullBlocks)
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
	if (useFullBlocks)
		mdx = m_impl->multiplyMassBlocks(m_impl->assembleFullMassBlocksCached(x), dx);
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
	const std::size_t expected = expectedEntryCount(d_nRods.getValue(), d_nSections.getValue());
	if (x.size() != expected)
		return;
	const MatXd &M = m_impl->assembleMassCached(x);
	if (d_enableDiagnostics.getValue()) {
		const MatXd &diagnosticM = m_impl->assembleMassCached(x);
		d_lastDofCount.setValue(static_cast<unsigned int>(diagnosticM.rows()));
		writeMatrixData(d_lastMassMatrix, diagnosticM);
	}
	Eigen::VectorXd fvec = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(6 * x.size()));
	const VecDeriv &sofaF = d_f.getValue();
	for (std::size_t i = 0; i < sofaF.size() && i < x.size(); ++i)
		fvec.template segment<6>(static_cast<Eigen::Index>(6 * i)) = derivToVec6(sofaF[i]);
	const Eigen::VectorXd avec = M.ldlt().solve(fvec);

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
	const std::size_t expected = expectedEntryCount(d_nRods.getValue(), d_nSections.getValue());
	if (x.size() != expected)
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
			writeMatrixData(d_lastGravityTangent, m_impl->denseGravityTangent(gravityAssembly));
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
	const std::size_t expected = expectedEntryCount(d_nRods.getValue(), d_nSections.getValue());
	if (x.size() != expected)
		return;
	const Vec3d gravity = d_useContextGravity.getValue()
							  ? sofaVec3ToEigen(this->getContext()->getGravity())
							  : sofaVec3ToEigen(d_gravity.getValue());
	const GravityAssembly &assembled = m_impl->assembleGravityCached(x, gravity, true);
	if (d_enableDiagnostics.getValue()) {
		writeVectorData(d_lastGravityForce, assembled.force);
		writeMatrixData(d_lastGravityTangent, m_impl->denseGravityTangent(assembled));
	}

	Eigen::VectorXd dx = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(6 * x.size()));
	const VecDeriv &sofaDx = d_dx.getValue();
	for (std::size_t i = 0; i < sofaDx.size() && i < x.size(); ++i)
		dx.template segment<6>(static_cast<Eigen::Index>(6 * i)) = derivToVec6(sofaDx[i]);
	const double kFactor = mparams ? mparams->kFactorIncludingRayleighDamping(this->rayleighStiffness.getValue()) : 1.0;
	const Eigen::VectorXd dfLocal = m_impl->multiplyGravityTangent(assembled, dx);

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
	const std::size_t expected = expectedEntryCount(d_nRods.getValue(), d_nSections.getValue());
	if (x.size() != expected)
		return;
	if (m_impl->canUseFullMassBlocks(x)) {
		const auto &blocks = m_impl->assembleFullMassBlocksCached(x);
		if (d_enableDiagnostics.getValue()) {
			const MatXd M = m_impl->denseMassFromBlocks(blocks);
			d_lastDofCount.setValue(static_cast<unsigned int>(M.rows()));
			writeMatrixData(d_lastMassMatrix, M);
		}
		m_impl->addMassBlocksToMatrix(matrix, offset, static_cast<double>(mFact), blocks);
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
	const std::size_t expected = expectedEntryCount(d_nRods.getValue(), d_nSections.getValue());
	if (x.size() != expected)
		return 0.0;
	Eigen::VectorXd v = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(6 * x.size()));
	const VecDeriv &sofaV = d_v.getValue();
	for (std::size_t i = 0; i < sofaV.size() && i < x.size(); ++i)
		v.template segment<6>(static_cast<Eigen::Index>(6 * i)) = derivToVec6(sofaV[i]);
	if (m_impl->canUseFullMassBlocks(x))
		return static_cast<SReal>(0.5 * v.dot(m_impl->multiplyMassBlocks(m_impl->assembleFullMassBlocksCached(x), v)));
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
	return false;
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
