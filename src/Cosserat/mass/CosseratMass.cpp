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
using Cosserat::shell::rodStateAtSectionS;
using Cosserat::shell::se3Exp;
using Cosserat::shell::sectionLocalIndices;
using Cosserat::shell::shellStateEntryCount;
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
	double alpha = 0.0;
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

	struct CoupledMassBlocks {
		MassBlocks q;
		MatXd qBase;
		MatXd baseBase;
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
	bool enableConvectiveInertia = false;
	bool includeZDot = true;
	bool includeAd = true;
	bool parallelAssembly = false;
	unsigned int parallelAssemblyThreads = 0;
	unsigned int parallelAssemblyMinGaussPoints = 64;
	bool useBaseFrameStatesInAssembly = false;
	bool baseFrameStatesAreIndependent = false;
	bool assembleBaseFrameMass = false;
	bool assembleGravity = false;
	bool assembleBaseFrameGravity = false;
	std::vector<double> xNodes;
	std::vector<double> rodLengths;
	std::vector<std::vector<double>> rodXNodes;
	std::vector<Transform> rodBases;
	std::vector<GaussPoint> gaussPoints;
	bool massCacheValid = false;
	VecCoord massCacheX;
	MatXd massCache;
	bool massBlocksCacheValid = false;
	VecCoord massBlocksCacheX;
	MassBlocks massBlocksCache;
	bool coupledMassCacheValid = false;
	VecCoord coupledMassCacheX;
	std::vector<Transform> coupledMassCacheBases;
	CoupledMassBlocks coupledMassCache;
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
		enableConvectiveInertia = owner.d_enableConvectiveInertia.getValue();
		includeZDot = owner.d_includeZDot.getValue();
		includeAd = owner.d_includeAd.getValue();
		parallelAssembly = owner.d_parallelAssembly.getValue();
		parallelAssemblyThreads = owner.d_parallelAssemblyThreads.getValue();
		parallelAssemblyMinGaussPoints = owner.d_parallelAssemblyMinGaussPoints.getValue();
		useBaseFrameStatesInAssembly = owner.d_useBaseFrameStatesInAssembly.getValue();
		baseFrameStatesAreIndependent = owner.d_baseFrameStatesAreIndependent.getValue();
		assembleBaseFrameMass = owner.d_assembleBaseFrameMass.getValue();
		assembleGravity = owner.d_assembleGravity.getValue();
		assembleBaseFrameGravity = owner.d_assembleBaseFrameGravity.getValue();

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
		rodBases.resize(nRods);
		for (unsigned int a = 0; a < nRods; ++a) {
			rodBases[a].R = Mat3d::Identity();
			rodBases[a].r = generatedBases[a];
		}
		buildGaussPoints();
		invalidateCaches();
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

	std::pair<unsigned int, double> sectionAndSFromUnitX(const unsigned int rod, const double x) const
	{
		const double scaled = std::clamp(x, 0.0, 1.0) * static_cast<double>(nSections);
		const unsigned int sec = std::min<unsigned int>(nSections - 1, static_cast<unsigned int>(scaled));
		const double alpha = std::min(1.0, std::max(0.0, scaled - static_cast<double>(sec)));
		return {sec, alpha * sectionLength(rod, sec)};
	}

	void invalidateCaches()
	{
		massCacheValid = false;
		massCacheX.clear();
		massCache.resize(0, 0);
		massBlocksCacheValid = false;
		massBlocksCacheX.clear();
		massBlocksCache = MassBlocks();
		coupledMassCacheValid = false;
		coupledMassCacheX.clear();
		coupledMassCacheBases.clear();
		coupledMassCache = CoupledMassBlocks();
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

	std::size_t baseDofCount() const { return static_cast<std::size_t>(nRods) * 6; }

	std::vector<Transform> currentRodBases(const CosseratMass<DataTypes> &owner,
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

	bool hasPerRodBaseState(const CosseratMass<DataTypes> &owner) const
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

	bool shouldAssembleBaseMass(const CosseratMass<DataTypes> &owner) const
	{
		return assembleBaseFrameMass
			&& useBaseFrameStatesInAssembly
			&& baseFrameStatesAreIndependent
			&& hasPerRodBaseState(owner);
	}

	Eigen::VectorXd readBaseDeriv(const CosseratMass<DataTypes> &owner,
								  const sofa::core::MechanicalParams *mparams,
								  const bool dx) const
	{
		Eigen::VectorXd out = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(baseDofCount()));
		if (!mparams)
			return out;
		const auto readOne = [&](const sofa::defaulttype::Rigid3Types::Deriv &value, const unsigned int rod) {
			const Eigen::Index base = static_cast<Eigen::Index>(6 * rod);
			const auto &linear = sofa::defaulttype::getVCenter(value);
			const auto &angular = sofa::defaulttype::getVOrientation(value);
			for (int c = 0; c < 3; ++c) {
				out[base + c] = static_cast<double>(linear[c]);
				out[base + 3 + c] = static_cast<double>(angular[c]);
			}
		};
		if (owner.l_baseFrameStates.size() == 1) {
			const auto *baseState = owner.l_baseFrameStates[0];
			if (baseState == nullptr)
				return out;
			const auto *data = dx ? mparams->readDx(baseState) : mparams->readV(baseState);
			if (data == nullptr)
				return out;
			const auto &values = data->getValue();
			for (unsigned int rod = 0; rod < nRods && rod < values.size(); ++rod)
				readOne(values[rod], rod);
			return out;
		}
		for (unsigned int rod = 0; rod < nRods && rod < owner.l_baseFrameStates.size(); ++rod) {
			const auto *baseState = owner.l_baseFrameStates[rod];
			if (baseState == nullptr)
				continue;
			const auto *data = dx ? mparams->readDx(baseState) : mparams->readV(baseState);
			if (data == nullptr)
				continue;
			const auto &values = data->getValue();
			if (!values.empty())
				readOne(values[0], rod);
		}
		return out;
	}

	Eigen::VectorXd readBaseForce(const CosseratMass<DataTypes> &owner,
								  const sofa::core::MechanicalParams *mparams) const
	{
		Eigen::VectorXd out = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(baseDofCount()));
		if (!mparams)
			return out;
		const auto readOne = [&](const sofa::defaulttype::Rigid3Types::Deriv &value, const unsigned int rod) {
			const Eigen::Index base = static_cast<Eigen::Index>(6 * rod);
			const auto &linear = sofa::defaulttype::getVCenter(value);
			const auto &angular = sofa::defaulttype::getVOrientation(value);
			for (int c = 0; c < 3; ++c) {
				out[base + c] = static_cast<double>(linear[c]);
				out[base + 3 + c] = static_cast<double>(angular[c]);
			}
		};
		if (owner.l_baseFrameStates.size() == 1) {
			const auto *baseState = owner.l_baseFrameStates[0];
			if (baseState == nullptr)
				return out;
			const auto *data = mparams->readF(baseState);
			if (data == nullptr)
				return out;
			const auto &values = data->getValue();
			for (unsigned int rod = 0; rod < nRods && rod < values.size(); ++rod)
				readOne(values[rod], rod);
			return out;
		}
		for (unsigned int rod = 0; rod < nRods && rod < owner.l_baseFrameStates.size(); ++rod) {
			const auto *baseState = owner.l_baseFrameStates[rod];
			if (baseState == nullptr)
				continue;
			const auto *data = mparams->readF(baseState);
			if (data == nullptr)
				continue;
			const auto &values = data->getValue();
			if (!values.empty())
				readOne(values[0], rod);
		}
		return out;
	}

	void addBaseVectorToDeriv(sofa::defaulttype::Rigid3Types::Deriv &dst,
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

	void addBaseVectorToMultiVec(const CosseratMass<DataTypes> &owner,
								 sofa::core::MultiVecDerivId id,
								 const Eigen::VectorXd &values,
								 const double factor) const
	{
		if (values.size() != static_cast<Eigen::Index>(baseDofCount()))
			return;
		if (owner.l_baseFrameStates.size() == 1) {
			auto *baseState = owner.l_baseFrameStates[0];
			if (baseState == nullptr)
				return;
			auto &data = *id[baseState].write();
			auto &out = *data.beginEdit();
			if (out.size() < nRods)
				out.resize(nRods);
			for (unsigned int rod = 0; rod < nRods; ++rod)
				addBaseVectorToDeriv(out[rod], values.segment(static_cast<Eigen::Index>(6 * rod), 6), factor);
			data.endEdit();
			return;
		}
		for (unsigned int rod = 0; rod < nRods && rod < owner.l_baseFrameStates.size(); ++rod) {
			auto *baseState = owner.l_baseFrameStates[rod];
			if (baseState == nullptr)
				continue;
			auto &data = *id[baseState].write();
			auto &out = *data.beginEdit();
			if (out.empty())
				out.resize(1);
			addBaseVectorToDeriv(out[0], values.segment(static_cast<Eigen::Index>(6 * rod), 6), factor);
			data.endEdit();
		}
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

	Mat6d baseVelocityJacobian(const Transform &base, const Transform &point) const
	{
		Mat6d J = Mat6d::Zero();
		const Mat3d Rt = point.R.transpose();
		const Vec3d lever = point.r - base.r;
		J.template block<3, 3>(0, 3) = Rt;
		J.template block<3, 3>(3, 0) = Rt;
		J.template block<3, 3>(3, 3) = -Rt * hat3(lever);
		return J;
	}

	Vec6d baseVelocityJacobianDotTimesVelocity(const Transform &base,
											   const Transform &point,
											   const Vec6d &pointEta,
											   const Eigen::Ref<const Eigen::VectorXd> baseVelocity) const
	{
		Vec6d out = Vec6d::Zero();
		if (baseVelocity.size() < 6)
			return out;
		const Vec3d omegaPoint = pointEta.template segment<3>(0);
		const Vec3d vPointLocal = pointEta.template segment<3>(3);
		const Vec3d baseV = baseVelocity.template segment<3>(0);
		const Vec3d baseOmega = baseVelocity.template segment<3>(3);
		const Vec3d lever = point.r - base.r;
		const Mat3d Rt = point.R.transpose();
		const Vec3d omegaBaseLocal = Rt * baseOmega;
		const Vec3d vBaseLocal = Rt * (baseV + baseOmega.cross(lever));
		const Vec3d leverDot = point.R * vPointLocal - baseV;
		out.template segment<3>(0) = -omegaPoint.cross(omegaBaseLocal);
		out.template segment<3>(3) =
				-omegaPoint.cross(vBaseLocal) + Rt * (baseOmega.cross(leverDot));
		return out;
	}

	CoupledMassBlocks makeEmptyCoupledMassBlocks() const
	{
		CoupledMassBlocks blocks;
		blocks.q = makeEmptyMassBlocks();
		blocks.qBase = MatXd::Zero(static_cast<Eigen::Index>(qSize()),
								   static_cast<Eigen::Index>(baseDofCount()));
		blocks.baseBase = MatXd::Zero(static_cast<Eigen::Index>(baseDofCount()),
									  static_cast<Eigen::Index>(baseDofCount()));
		return blocks;
	}

	void addBaseMassMatrixBlock(MatXd &target,
								const unsigned int rowRod,
								const unsigned int colRod,
								const Eigen::Ref<const MatXd> block) const
	{
		const Eigen::Index row = static_cast<Eigen::Index>(6 * rowRod);
		const Eigen::Index col = static_cast<Eigen::Index>(6 * colRod);
		if (block.rows() != 6 || block.cols() != 6
			|| row + 6 > target.rows() || col + 6 > target.cols())
			return;
		target.block(row, col, 6, 6).noalias() += block;
	}

	void addQBaseMassMatrixBlock(MatXd &target,
								 const unsigned int qRod,
								 const unsigned int baseRod,
								 const Eigen::Ref<const MatXd> block) const
	{
		const Eigen::Index qBase = static_cast<Eigen::Index>(qRod) * rodDofCount();
		const Eigen::Index bBase = static_cast<Eigen::Index>(6 * baseRod);
		if (block.rows() != rodDofCount() || block.cols() != 6
			|| qBase + rodDofCount() > target.rows()
			|| bBase + 6 > target.cols())
			return;
		target.block(qBase, bBase, rodDofCount(), 6).noalias() += block;
	}

	CoupledMassBlocks assembleCoupledMassBlocks(const VecCoord &x,
												const std::vector<Transform> &bases)
	{
		CoupledMassBlocks blocks = makeEmptyCoupledMassBlocks();
		if (x.size() != stateEntryCount() || nRods < 2 || stripCount() == 0)
			return blocks;

		const Mat6d M6 = areaInertiaMatrix();
		const Vec6d massDiag = areaInertiaDiagonal();
		const auto q = toSectionStrains(x, nRods, nSections);
		const auto starts = rodStartPoses(q, bases, rodXNodes);
		const auto &stripContexts = stripContextsCached(x, q, false);
		const Eigen::Index r = rodDofCount();

		for (const auto &gp : gaussPoints) {
			const auto [left, right] = stripPair(gp.strip);
			const StripAssemblyContext &context = stripContexts[gp.strip];
			if (!context.firstCompactLeft || !context.firstCompactRight)
				continue;
			const ZetaFirst z0 = zetaTaylor1RodAtGauss(q, left, gp, context.firstCompactLeft->starts);
			const ZetaFirst z1 = zetaTaylor1RodAtGauss(q, right, gp, context.firstCompactRight->starts);
			const MatX6d zLeft = (1.0 - gp.lambda) * z0.zeta;
			const MatX6d zRight = gp.lambda * z1.zeta;
			MatX6d wLeft = zLeft;
			MatX6d wRight = zRight;
			for (int c = 0; c < 6; ++c) {
				const double scale = gp.weight * massDiag[c];
				wLeft.col(c) *= scale;
				wRight.col(c) *= scale;
			}
			blocks.q.self[left].noalias() += zLeft * wLeft.transpose();
			blocks.q.self[right].noalias() += zRight * wRight.transpose();
			blocks.q.cross[gp.strip].noalias() += zLeft * wRight.transpose();

			const RodState stLeft = rodStateAtSectionS(q, starts, left, gp.section, localS(gp, left));
			const RodState stRight = rodStateAtSectionS(q, starts, right, gp.section, localS(gp, right));
			const Mat6d jLeft = (1.0 - gp.lambda) * baseVelocityJacobian(bases[left], stLeft.g);
			const Mat6d jRight = gp.lambda * baseVelocityJacobian(bases[right], stRight.g);
			const Mat6d weightedJLeft = gp.weight * M6 * jLeft;
			const Mat6d weightedJRight = gp.weight * M6 * jRight;

			addQBaseMassMatrixBlock(blocks.qBase, left, left, zLeft * weightedJLeft);
			addQBaseMassMatrixBlock(blocks.qBase, left, right, zLeft * weightedJRight);
			addQBaseMassMatrixBlock(blocks.qBase, right, left, zRight * weightedJLeft);
			addQBaseMassMatrixBlock(blocks.qBase, right, right, zRight * weightedJRight);

			addBaseMassMatrixBlock(blocks.baseBase, left, left, jLeft.transpose() * weightedJLeft);
			addBaseMassMatrixBlock(blocks.baseBase, left, right, jLeft.transpose() * weightedJRight);
			addBaseMassMatrixBlock(blocks.baseBase, right, left, jRight.transpose() * weightedJLeft);
			addBaseMassMatrixBlock(blocks.baseBase, right, right, jRight.transpose() * weightedJRight);
		}
		symmetrizeMassBlocks(blocks.q);
		blocks.baseBase = (0.5 * (blocks.baseBase + blocks.baseBase.transpose())).eval();
		SOFA_UNUSED(r);
		return blocks;
	}

	const CoupledMassBlocks &assembleCoupledMassBlocksCached(const VecCoord &x,
															 const std::vector<Transform> &bases)
	{
		if (!coupledMassCacheValid
			|| !sameCoords(coupledMassCacheX, x)
			|| !sameBases(coupledMassCacheBases, bases)) {
			coupledMassCache = assembleCoupledMassBlocks(x, bases);
			coupledMassCacheX = x;
			coupledMassCacheBases = bases;
			coupledMassCacheValid = true;
		}
		return coupledMassCache;
	}

	Eigen::VectorXd multiplyCoupledMass(const CoupledMassBlocks &blocks,
										const Eigen::VectorXd &qVelocity,
										const Eigen::VectorXd &baseVelocity,
										Eigen::VectorXd *baseOut = nullptr) const
	{
		Eigen::VectorXd qOut = multiplyMassBlocks(blocks.q, qVelocity);
		if (blocks.qBase.cols() == baseVelocity.size())
			qOut.noalias() += blocks.qBase * baseVelocity;
		if (baseOut) {
			*baseOut = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(baseDofCount()));
			if (blocks.qBase.rows() == qVelocity.size())
				baseOut->noalias() += blocks.qBase.transpose() * qVelocity;
			if (blocks.baseBase.cols() == baseVelocity.size())
				baseOut->noalias() += blocks.baseBase * baseVelocity;
		}
		return qOut;
	}

	void addCoupledMassToMatrix(const CosseratMass<DataTypes> &owner,
								const sofa::core::behavior::MultiMatrixAccessor *matrix,
								const double mFact,
								const CoupledMassBlocks &blocks) const
	{
		if (!matrix || !owner.mstate)
			return;
		const auto *qState = owner.mstate.get();
		const auto qRef = matrix->getMatrix(qState);
		if (qRef)
			addMassBlocksToMatrix(qRef.matrix, qRef.offset, mFact, blocks.q);

		if (owner.l_baseFrameStates.size() == 1) {
			const auto *baseState = owner.l_baseFrameStates[0];
			if (baseState == nullptr)
				return;
			const auto qb = matrix->getMatrix(qState, baseState);
			const auto bq = matrix->getMatrix(baseState, qState);
			const auto bb = matrix->getMatrix(baseState);
			if (qb)
				addDenseBlockToMatrix(qb.matrix, qb.offRow, qb.offCol, mFact, blocks.qBase);
			if (bq)
				addDenseBlockToMatrix(bq.matrix, bq.offRow, bq.offCol, mFact, blocks.qBase.transpose());
			if (bb)
				addDenseBlockToMatrix(bb.matrix, bb.offset, bb.offset, mFact, blocks.baseBase);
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
									  mFact, blocks.qBase.middleCols(b, 6));
			if (bq)
				addDenseBlockToMatrix(bq.matrix, bq.offRow, bq.offCol,
									  mFact, blocks.qBase.middleCols(b, 6).transpose());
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
										  mFact, blocks.baseBase.block(rowB, colB, 6, 6));
			}
		}
	}

	void addGravityContribution(Eigen::VectorXd &qForce,
								Eigen::VectorXd *baseForce,
								const std::vector<std::vector<Vec6d>> &q,
								const StartPoses &starts,
								const std::vector<StripAssemblyContext> &stripContexts,
								const std::vector<Transform> &bases,
								const Vec3d &gravity) const
	{
		if (gravity.squaredNorm() == 0.0)
			return;
		const double translationalMass = areaInertiaDiagonal()[3];
		for (const auto &gp : gaussPoints) {
			const auto [left, right] = stripPair(gp.strip);
			const StripAssemblyContext &context = stripContexts[gp.strip];
			if (!context.firstCompactLeft || !context.firstCompactRight)
				continue;
			const ZetaFirst z0 = zetaTaylor1RodAtGauss(q, left, gp, context.firstCompactLeft->starts);
			const ZetaFirst z1 = zetaTaylor1RodAtGauss(q, right, gp, context.firstCompactRight->starts);
			const MatX6d zLeft = (1.0 - gp.lambda) * z0.zeta;
			const MatX6d zRight = gp.lambda * z1.zeta;
			const Transform pose = shellPose(q, starts, gp);
			Vec6d localGravity = Vec6d::Zero();
			localGravity.template segment<3>(3) = translationalMass * (pose.R.transpose() * gravity);
			localGravity *= gp.weight;

			const Eigen::Index leftQ = static_cast<Eigen::Index>(left) * rodDofCount();
			const Eigen::Index rightQ = static_cast<Eigen::Index>(right) * rodDofCount();
			qForce.segment(leftQ, rodDofCount()).noalias() += zLeft * localGravity;
			qForce.segment(rightQ, rodDofCount()).noalias() += zRight * localGravity;

			const RodState stLeft = rodStateAtSectionS(q, starts, left, gp.section, localS(gp, left));
			const RodState stRight = rodStateAtSectionS(q, starts, right, gp.section, localS(gp, right));
			const Mat6d jLeft = (1.0 - gp.lambda) * baseVelocityJacobian(bases[left], stLeft.g);
			const Mat6d jRight = gp.lambda * baseVelocityJacobian(bases[right], stRight.g);
			if (baseForce && baseForce->size() == static_cast<Eigen::Index>(baseDofCount())) {
				baseForce->segment(static_cast<Eigen::Index>(6 * left), 6).noalias() += jLeft.transpose() * localGravity;
				baseForce->segment(static_cast<Eigen::Index>(6 * right), 6).noalias() += jRight.transpose() * localGravity;
			}
		}
	}

	void addCoupledConvectiveContribution(Eigen::VectorXd &qConvective,
										  Eigen::VectorXd &baseConvective,
										  const std::vector<std::vector<Vec6d>> &q,
										  const StartPoses &starts,
										  const std::vector<StripAssemblyContext> &stripContexts,
										  const std::vector<StripVelocityContext> &velocityContexts,
										  const std::vector<Transform> &bases,
										  const Eigen::VectorXd &qdot,
										  const Eigen::VectorXd &baseVelocity) const
	{
		if (!includeZDot && !includeAd)
			return;
		const Mat6d M6 = areaInertiaMatrix();
		for (const auto &gp : gaussPoints) {
			const auto [left, right] = stripPair(gp.strip);
			const StripAssemblyContext &context = stripContexts[gp.strip];
			const StripVelocityContext &velocityContext = velocityContexts[gp.strip];
			if (!context.firstCompactLeft || !context.firstCompactRight)
				continue;
			const Eigen::VectorXd qdotLeft = velocityContext.qdotLeft.size() == rodDofCount()
												? velocityContext.qdotLeft
												: rodSegment(qdot, left);
			const Eigen::VectorXd qdotRight = velocityContext.qdotRight.size() == rodDofCount()
												 ? velocityContext.qdotRight
												 : rodSegment(qdot, right);
			const ZetaFirst z0 = zetaTaylor1RodAtGauss(q, left, gp, context.firstCompactLeft->starts);
			const ZetaFirst z1 = zetaTaylor1RodAtGauss(q, right, gp, context.firstCompactRight->starts);
			const MatX6d zLeft = (1.0 - gp.lambda) * z0.zeta;
			const MatX6d zRight = gp.lambda * z1.zeta;

			MatX6d zLeftDot = MatX6d::Zero(rodDofCount(), 6);
			MatX6d zRightDot = MatX6d::Zero(rodDofCount(), 6);
			if (includeZDot
				&& velocityContext.zetaDotLeftRodStarts.size() == nSections
				&& velocityContext.zetaDotRightRodStarts.size() == nSections) {
				zLeftDot = (1.0 - gp.lambda) * zetaTaylor1DirectionalRodAtGauss(
						q, qdotLeft, left, gp,
						context.firstCompactLeft->starts,
						velocityContext.zetaDotLeftRodStarts).zetaDot;
				zRightDot = gp.lambda * zetaTaylor1DirectionalRodAtGauss(
						q, qdotRight, right, gp,
						context.firstCompactRight->starts,
						velocityContext.zetaDotRightRodStarts).zetaDot;
			}

			const RodState stLeft = rodStateAtSectionS(q, starts, left, gp.section, localS(gp, left));
			const RodState stRight = rodStateAtSectionS(q, starts, right, gp.section, localS(gp, right));
			const Mat6d rawJLeft = baseVelocityJacobian(bases[left], stLeft.g);
			const Mat6d rawJRight = baseVelocityJacobian(bases[right], stRight.g);
			const Mat6d jLeft = (1.0 - gp.lambda) * rawJLeft;
			const Mat6d jRight = gp.lambda * rawJRight;
			const Eigen::VectorXd baseVelLeft =
					baseVelocity.segment(static_cast<Eigen::Index>(6 * left), 6);
			const Eigen::VectorXd baseVelRight =
					baseVelocity.segment(static_cast<Eigen::Index>(6 * right), 6);

			const Vec6d etaLeftPoint = z0.zeta.transpose() * qdotLeft + rawJLeft * baseVelLeft;
			const Vec6d etaRightPoint = z1.zeta.transpose() * qdotRight + rawJRight * baseVelRight;
			Vec6d eta = zLeft.transpose() * qdotLeft
					  + zRight.transpose() * qdotRight
					  + jLeft * baseVelLeft
					  + jRight * baseVelRight;
			Vec6d aZ = Vec6d::Zero();
			if (includeZDot) {
				aZ.noalias() += zLeftDot.transpose() * qdotLeft;
				aZ.noalias() += zRightDot.transpose() * qdotRight;
				aZ.noalias() += (1.0 - gp.lambda)
							  * baseVelocityJacobianDotTimesVelocity(
									  bases[left], stLeft.g, etaLeftPoint, baseVelLeft);
				aZ.noalias() += gp.lambda
							  * baseVelocityJacobianDotTimesVelocity(
									  bases[right], stRight.g, etaRightPoint, baseVelRight);
			}

			Vec6d generalized = Vec6d::Zero();
			if (includeZDot)
				generalized.noalias() += M6 * aZ;
			if (includeAd)
				generalized.noalias() -= adSE3(eta).transpose() * (M6 * eta);
			generalized *= gp.weight;

			const Eigen::Index leftQ = static_cast<Eigen::Index>(left) * rodDofCount();
			const Eigen::Index rightQ = static_cast<Eigen::Index>(right) * rodDofCount();
			qConvective.segment(leftQ, rodDofCount()).noalias() += zLeft * generalized;
			qConvective.segment(rightQ, rodDofCount()).noalias() += zRight * generalized;
			baseConvective.segment(static_cast<Eigen::Index>(6 * left), 6).noalias() += jLeft.transpose() * generalized;
			baseConvective.segment(static_cast<Eigen::Index>(6 * right), 6).noalias() += jRight.transpose() * generalized;
		}
	}

	void assembleCoupledForces(CosseratMass<DataTypes> &owner,
							   const VecCoord &x,
							   const VecDeriv &v,
							   const std::vector<Transform> &bases,
							   const Eigen::VectorXd &baseVelocity,
							   Eigen::VectorXd &qForce,
							   Eigen::VectorXd &baseForce)
	{
		qForce = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		baseForce = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(baseDofCount()));
		if (x.size() != stateEntryCount())
			return;
		const auto q = toSectionStrains(x, nRods, nSections);
		const auto starts = rodStartPoses(q, bases, rodXNodes);
		const auto &stripContexts = stripContextsCached(x, q, false);

		if ((assembleGravity || assembleBaseFrameGravity) && !owner.m_separateGravity.getValue()) {
			const auto &g = owner.getContext()->getGravity();
			addGravityContribution(qForce, assembleBaseFrameGravity ? &baseForce : nullptr,
							   q, starts, stripContexts, bases,
							   Vec3d(g[0], g[1], g[2]));
		}

		if (enableConvectiveInertia && (!velocityIsZero(v, x.size()) || baseVelocity.squaredNorm() != 0.0)) {
			const Eigen::VectorXd qdot = toVector(v, x.size());
			const auto velocityContexts = buildStripVelocityContexts(q, qdot, stripContexts);
			Eigen::VectorXd qConvective = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
			Eigen::VectorXd baseConvective = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(baseDofCount()));
			addCoupledConvectiveContribution(qConvective, baseConvective, q, starts, stripContexts,
											 velocityContexts, bases, qdot, baseVelocity);
			qForce.noalias() -= qConvective;
			baseForce.noalias() -= baseConvective;
			if (owner.d_enableDiagnostics.getValue())
				writeVectorData(owner.d_lastConvectiveInertia, qConvective);
		} else if (owner.d_enableDiagnostics.getValue()) {
			writeVectorData(owner.d_lastConvectiveInertia,
							Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize())));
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
			const auto [left, right] = stripPair(strip);
			const double h = stripWidth(strip);
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				const double Lk = 0.5 * (sectionLength(left, sec) + sectionLength(right, sec));
				for (const double sh : abscissae) {
					for (const double th : abscissae) {
						const double alpha = 0.5 * (1.0 + sh);
						const double s = alpha * Lk;
						const double y = 0.5 * h * (1.0 + th);
						GaussPoint gp;
						gp.strip = strip;
						gp.section = sec;
						gp.x = (static_cast<double>(sec) + alpha) / static_cast<double>(nSections);
						gp.s = s;
						gp.alpha = alpha;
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
		const RodState st0 = rodStateAtSectionS(q, starts, left, gp.section, localS(gp, left));
		const RodState st1 = rodStateAtSectionS(q, starts, right, gp.section, localS(gp, right));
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
			const double Lk = sectionLength(rod, sec);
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
			const double Lk = sectionLength(rod, sec);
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
				const double Lk = sectionLength(rod, sec);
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
			const double Lk = sectionLength(rod, sec);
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
				const double Lk = sectionLength(rod, sec);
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
		const auto [sec, s] = sectionAndSFromUnitX(rod, x);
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
		const auto [sec, s] = sectionAndSFromUnitX(rod, x);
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
		const double s = localS(gp, rod);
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
			const auto [sec, s] = sectionAndSFromUnitX(rod, x);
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
		const auto [sec, s] = sectionAndSFromUnitX(rod, x);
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
			const double s = localS(gp, rod);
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
		const double s = localS(gp, rod);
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
			const double Lk = sectionLength(rod, sec);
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
		const auto [sec, s] = sectionAndSFromUnitX(rod, x);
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
	, d_rodLengths(initData(&d_rodLengths, "rodLengths",
							"Optional per-rod lengths. If omitted or size != nRods, all rods use length."))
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
	, d_enableConvectiveInertia(initData(&d_enableConvectiveInertia, false, "enableConvectiveInertia",
										 "Add the Python shell c_Z + c_ad convective inertia term as a negative force."))
	, d_includeZDot(initData(&d_includeZDot, true, "includeZDot", "Include the c_Z term from the zeta second derivative."))
	, d_includeAd(initData(&d_includeAd, true, "includeAd", "Include the c_ad Lie-algebra inertial term."))
	, d_parallelAssembly(initData(&d_parallelAssembly, false, "parallelAssembly",
								  "Parallelize exact mass/convective Gauss-point assembly with per-task local reductions."))
	, d_parallelAssemblyThreads(initData(&d_parallelAssemblyThreads, 0u, "parallelAssemblyThreads",
										 "Number of worker tasks for parallelAssembly. 0 uses hardware threads capped at 8."))
	, d_parallelAssemblyMinGaussPoints(initData(&d_parallelAssemblyMinGaussPoints, 64u, "parallelAssemblyMinGaussPoints",
												"Minimum number of Gauss points before parallelAssembly is used."))
	, d_useBaseFrameStatesInAssembly(initData(&d_useBaseFrameStatesInAssembly, false,
											  "useBaseFrameStatesInAssembly",
											  "Read linked Rigid3d base states when assembling coupled shell inertia."))
	, d_baseFrameStatesAreIndependent(initData(&d_baseFrameStatesAreIndependent, false,
											   "baseFrameStatesAreIndependent",
											   "True only when baseFrameStates are independent per-rod G_a DOFs. "
											   "False for common shell base states or bases mapped from one common base; "
											   "in that case coupled base mass/gravity blocks are disabled."))
	, d_assembleBaseFrameMass(initData(&d_assembleBaseFrameMass, false,
									   "assembleBaseFrameMass",
									   "Assemble analytic q-base and base-base mass blocks from the shell continuum."))
	, d_assembleGravity(initData(&d_assembleGravity, false,
									 "assembleGravity",
									 "Assemble shell Gauss-point gravity on the strain state. "
									 "For a free shell base, also enable assembleBaseFrameGravity."))
	, d_assembleBaseFrameGravity(initData(&d_assembleBaseFrameGravity, false,
										  "assembleBaseFrameGravity",
										  "Assemble analytic generalized gravity on q and linked base states."))
	, l_baseFrameStates(initLink("baseFrameStates",
								 "Optional per-rod Rigid3d base MechanicalState links for coupled shell inertia."))
	, d_enableDiagnostics(initData(&d_enableDiagnostics, false, "enableDiagnostics",
									"Store the last assembled mass/convective terms for Python validation."))
	, d_lastDofCount(initData(&d_lastDofCount, 0u, "lastDofCount",
							   "Number of scalar generalized coordinates in the last shell zeta diagnostic assembly."))
	, d_lastMassMatrix(initData(&d_lastMassMatrix, "lastMassMatrix",
								"Last zeta-projected mass matrix flattened row-major."))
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
	if (d_useBaseFrameStatesInAssembly.getValue()
		&& d_assembleBaseFrameMass.getValue()
		&& !d_baseFrameStatesAreIndependent.getValue()) {
		msg_warning() << "assembleBaseFrameMass is ignored because baseFrameStatesAreIndependent=false. "
					  << "Common shell base states must use their own SOFA Rigid3d mass path.";
	}
	this->l_mechanicalStates.clear();
	this->l_mechanicalStates.add(this->mstate);
	if (m_impl->shouldAssembleBaseMass(*this)) {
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
	if (d_enableConvectiveInertia.getValue())
		writeVectorData(d_lastConvectiveInertia, m_impl->assembleConvectiveInertia(x, v));
	else
		writeVectorData(d_lastConvectiveInertia, Eigen::VectorXd::Zero(M.rows()));
}

template<typename DataTypes>
void CosseratMass<DataTypes>::reinit()
{
	m_impl->configure(*this);
	if (d_useBaseFrameStatesInAssembly.getValue()
		&& d_assembleBaseFrameMass.getValue()
		&& !d_baseFrameStatesAreIndependent.getValue()) {
		msg_warning() << "assembleBaseFrameMass is ignored because baseFrameStatesAreIndependent=false. "
					  << "Common shell base states must use their own SOFA Rigid3d mass path.";
	}
	this->l_mechanicalStates.clear();
	this->l_mechanicalStates.add(this->mstate);
	if (m_impl->shouldAssembleBaseMass(*this)) {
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
	if (d_enableConvectiveInertia.getValue())
		writeVectorData(d_lastConvectiveInertia, m_impl->assembleConvectiveInertia(x, v));
	else
		writeVectorData(d_lastConvectiveInertia, Eigen::VectorXd::Zero(M.rows()));
}

template<typename DataTypes>
void CosseratMass<DataTypes>::addForce(const sofa::core::MechanicalParams *mparams,
										sofa::core::MultiVecDerivId fId)
{
	if (!mparams || !m_impl->shouldAssembleBaseMass(*this)) {
		Inherit::addForce(mparams, fId);
		return;
	}
	auto *state = this->mstate.get();
	if (!state)
		return;
	const VecCoord &x = mparams->readX(state)->getValue();
	const std::size_t expected = expectedEntryCount(d_nRods.getValue(), d_nSections.getValue());
	if (x.size() != expected)
		return;
	const VecDeriv &v = mparams->readV(state)->getValue();
	const std::vector<Transform> bases = m_impl->currentRodBases(*this, true);
	const Eigen::VectorXd baseVelocity = m_impl->readBaseDeriv(*this, mparams, false);
	Eigen::VectorXd qForce;
	Eigen::VectorXd baseForce;
	m_impl->assembleCoupledForces(*this, x, v, bases, baseVelocity, qForce, baseForce);

	auto &qData = *fId[state].write();
	VecDeriv &qOut = *qData.beginEdit();
	qOut.resize(x.size());
	for (std::size_t i = 0; i < x.size(); ++i)
		vec6ToDerivAdd(qOut[i], qForce.template segment<6>(static_cast<Eigen::Index>(6 * i)), 1.0);
	qData.endEdit();
	m_impl->addBaseVectorToMultiVec(*this, fId, baseForce, 1.0);
}

template<typename DataTypes>
void CosseratMass<DataTypes>::addMDx(const sofa::core::MechanicalParams *mparams,
									 sofa::core::MultiVecDerivId fId,
									 const SReal factor)
{
	if (!mparams || !m_impl->shouldAssembleBaseMass(*this)) {
		Inherit::addMDx(mparams, fId, factor);
		return;
	}
	auto *state = this->mstate.get();
	if (!state)
		return;
	const VecCoord &x = mparams->readX(state)->getValue();
	const std::size_t expected = expectedEntryCount(d_nRods.getValue(), d_nSections.getValue());
	if (x.size() != expected)
		return;
	const std::vector<Transform> bases = m_impl->currentRodBases(*this, true);
	const auto &blocks = m_impl->assembleCoupledMassBlocksCached(x, bases);
	const VecDeriv &sofaDx = mparams->readDx(state)->getValue();
	Eigen::VectorXd dxQ = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(6 * x.size()));
	for (std::size_t i = 0; i < sofaDx.size() && i < x.size(); ++i)
		dxQ.template segment<6>(static_cast<Eigen::Index>(6 * i)) = derivToVec6(sofaDx[i]);
	const Eigen::VectorXd dxBase = m_impl->readBaseDeriv(*this, mparams, true);
	Eigen::VectorXd baseResult;
	const Eigen::VectorXd qResult = m_impl->multiplyCoupledMass(blocks, dxQ, dxBase, &baseResult);

	auto &qData = *fId[state].write();
	VecDeriv &qOut = *qData.beginEdit();
	qOut.resize(x.size());
	for (std::size_t i = 0; i < x.size(); ++i)
		vec6ToDerivAdd(qOut[i], qResult.template segment<6>(static_cast<Eigen::Index>(6 * i)),
						static_cast<double>(factor));
	qData.endEdit();
	m_impl->addBaseVectorToMultiVec(*this, fId, baseResult, static_cast<double>(factor));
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
									   sofa::core::MultiVecDerivId aId)
{
	if (!mparams || !m_impl->shouldAssembleBaseMass(*this)) {
		Inherit::accFromF(mparams, aId);
		return;
	}
	auto *state = this->mstate.get();
	if (!state)
		return;
	const VecCoord &x = mparams->readX(state)->getValue();
	const std::size_t expected = expectedEntryCount(d_nRods.getValue(), d_nSections.getValue());
	if (x.size() != expected)
		return;
	const std::vector<Transform> bases = m_impl->currentRodBases(*this, true);
	const auto &blocks = m_impl->assembleCoupledMassBlocksCached(x, bases);
	Eigen::VectorXd rhs = Eigen::VectorXd::Zero(
			static_cast<Eigen::Index>(6 * x.size() + m_impl->baseDofCount()));
	const VecDeriv &qForce = mparams->readF(state)->getValue();
	for (std::size_t i = 0; i < qForce.size() && i < x.size(); ++i)
		rhs.template segment<6>(static_cast<Eigen::Index>(6 * i)) = derivToVec6(qForce[i]);
	const Eigen::VectorXd baseForce = m_impl->readBaseForce(*this, mparams);
	rhs.tail(static_cast<Eigen::Index>(m_impl->baseDofCount())) = baseForce;

	const Eigen::Index qDofs = static_cast<Eigen::Index>(6 * x.size());
	const Eigen::Index bDofs = static_cast<Eigen::Index>(m_impl->baseDofCount());
	MatXd M = MatXd::Zero(qDofs + bDofs, qDofs + bDofs);
	M.topLeftCorner(qDofs, qDofs) = m_impl->denseMassFromBlocks(blocks.q);
	M.topRightCorner(qDofs, bDofs) = blocks.qBase;
	M.bottomLeftCorner(bDofs, qDofs) = blocks.qBase.transpose();
	M.bottomRightCorner(bDofs, bDofs) = blocks.baseBase;
	const Eigen::VectorXd accel = M.ldlt().solve(rhs);

	auto &qData = *aId[state].write();
	VecDeriv &qOut = *qData.beginEdit();
	qOut.resize(x.size());
	for (std::size_t i = 0; i < x.size(); ++i) {
		qOut[i].clear();
		vec6ToDerivAdd(qOut[i], accel.template segment<6>(static_cast<Eigen::Index>(6 * i)), 1.0);
	}
	qData.endEdit();
	m_impl->addBaseVectorToMultiVec(*this, aId, accel.tail(bDofs), 1.0);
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
	const bool assembleGravity = m_impl->assembleGravity || m_impl->assembleBaseFrameGravity;
	if (!assembleGravity && !d_enableConvectiveInertia.getValue())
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
	if (assembleGravity && !this->m_separateGravity.getValue()) {
		const auto q = toSectionStrains(x, m_impl->nRods, m_impl->nSections);
		const std::vector<Transform> bases = m_impl->currentRodBases(*this, false);
		const auto starts = rodStartPoses(q, bases, m_impl->rodXNodes);
		const auto &stripContexts = m_impl->stripContextsCached(x, q, false);
		const auto &g = this->getContext()->getGravity();
		m_impl->addGravityContribution(force, nullptr, q, starts, stripContexts, bases,
								   Vec3d(g[0], g[1], g[2]));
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
	SOFA_UNUSED(mparams);
	SOFA_UNUSED(d_df);
	SOFA_UNUSED(d_dx);
}

template<typename DataTypes>
void CosseratMass<DataTypes>::addMToMatrix(
		const sofa::core::MechanicalParams *mparams,
		const sofa::core::behavior::MultiMatrixAccessor *matrix)
{
	if (!mparams || !matrix || !m_impl->shouldAssembleBaseMass(*this)) {
		Inherit::addMToMatrix(mparams, matrix);
		return;
	}
	if (!this->mstate)
		return;
	const auto &x = this->mstate->read(sofa::core::vec_id::read_access::position)->getValue();
	const std::size_t expected = expectedEntryCount(d_nRods.getValue(), d_nSections.getValue());
	if (x.size() != expected)
		return;
	const std::vector<Transform> bases = m_impl->currentRodBases(*this, true);
	const auto &blocks = m_impl->assembleCoupledMassBlocksCached(x, bases);
	if (d_enableDiagnostics.getValue()) {
		const MatXd M = m_impl->denseMassFromBlocks(blocks.q);
		d_lastDofCount.setValue(static_cast<unsigned int>(M.rows()));
		writeMatrixData(d_lastMassMatrix, M);
	}
	const double mFact = mparams->mFactorIncludingRayleighDamping(this->rayleighMass.getValue());
	m_impl->addCoupledMassToMatrix(*this, matrix, mFact, blocks);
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
void CosseratMass<DataTypes>::addMBKdx(const sofa::core::MechanicalParams *mparams,
									   sofa::core::MultiVecDerivId dfId)
{
	sofa::core::behavior::ForceField<DataTypes>::addMBKdx(mparams, dfId);
	if (mparams
		&& mparams->mFactorIncludingRayleighDamping(this->rayleighMass.getValue()) != 0.0
		&& this->mstate) {
		addMDx(mparams, dfId,
			   mparams->mFactorIncludingRayleighDamping(this->rayleighMass.getValue()));
	}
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
					"Cosserat shell zeta-projected mass and convective inertia.")
					.addAlias("RouteCZetaMass")
					.add<sofa::component::mass::CosseratMass<sofa::defaulttype::Vec6Types>>(true));
}

} // namespace Cosserat
