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
#include <sofa/core/behavior/BaseLocalMassMatrix.h>
#include <sofa/core/objectmodel/Context.h>
#include <sofa/helper/ScopedAdvancedTimer.h>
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
using Transform = Cosserat::shell::Transform;
using Cosserat::shell::adSE3;
using Cosserat::shell::rightJacobianDirectionalSE3;
using Cosserat::shell::rightJacobianSE3;
using Cosserat::shell::addDenseBlock;
using Cosserat::shell::addSectionDxiNT;
using Cosserat::shell::derivToVec6;
using Cosserat::shell::hat3;
using Cosserat::shell::rodStateAtSectionS;
using Cosserat::shell::se3Exp;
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
	unsigned int axialPoint = 0;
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
#include <Cosserat/mass/CosseratMassStorage.inl>
#include <Cosserat/mass/CosseratMassAssembly.inl>
#include <Cosserat/mass/CosseratMassCoupling.inl>
#include <Cosserat/mass/CosseratMassKinematics.inl>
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
	, d_inertiaKinematics(initData(&d_inertiaKinematics, std::string("exact_recursive"), "inertiaKinematics",
								  "Inertial kinematics: 'exact_recursive' (exact SE(3) adjoint/right-Jacobian recursion) or "
								  "'taylor1_zeta' (first-order approximation)."))
	, d_enableConsistentGravity(initData(&d_enableConsistentGravity, false, "enableConsistentGravity",
										 "Assemble root gravity with the same shell Gauss points, zeta Jacobian, and area inertia as the mass matrix."))
	, d_enableConvectiveInertia(initData(&d_enableConvectiveInertia, true, "enableConvectiveInertia",
										 "Add the shell c_Z + c_ad convective inertia term as a negative generalized force."))
	, d_includeZDot(initData(&d_includeZDot, true, "includeZDot", "Include the c_Z term from the zeta second derivative."))
	, d_includeAd(initData(&d_includeAd, true, "includeAd", "Include the c_ad Lie-algebra inertial term."))
	, d_parallelAssembly(initData(&d_parallelAssembly, true, "parallelAssembly",
								  "Parallelize exact mass/convective Gauss-point assembly with per-task local reductions."))
	, d_parallelAssemblyThreads(initData(&d_parallelAssemblyThreads, 8u, "parallelAssemblyThreads",
									 "Number of worker tasks for parallelAssembly; 0 uses all available hardware threads."))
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
	, d_lastGravityForce(initData(&d_lastGravityForce, "lastGravityForce",
								 "Last consistently assembled generalized shell gravity force."))
	, m_impl(std::make_unique<Impl>())
{
}

template<typename DataTypes>
CosseratMass<DataTypes>::~CosseratMass() = default;

template<typename DataTypes>
void CosseratMass<DataTypes>::init()
{
	Inherit::init();
	if (d_inertiaKinematics.getValue() != "taylor1_zeta"
		&& d_inertiaKinematics.getValue() != "exact_recursive") {
		msg_warning() << "Unknown inertiaKinematics='" << d_inertiaKinematics.getValue()
					  << "'; using 'exact_recursive'.";
		d_inertiaKinematics.setValue("exact_recursive");
	}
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
	if (d_enableConsistentGravity.getValue()) {
		const auto &g = this->getContext()->getGravity();
		writeVectorData(d_lastGravityForce,
						m_impl->assembleConsistentGravity(x, Vec3d(g[0], g[1], g[2])));
	} else {
		writeVectorData(d_lastGravityForce, Eigen::VectorXd::Zero(M.rows()));
	}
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
	sofa::helper::ScopedAdvancedTimer timer("CosseratMass::addForce");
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
void CosseratMass<DataTypes>::buildMassMatrixForStates(
		sofa::core::behavior::MassMatrixAccumulator *matrices,
		sofa::core::behavior::BaseMechanicalState *state1,
		sofa::core::behavior::BaseMechanicalState *state2)
{
	if (!matrices || !this->mstate || state1 == nullptr || state2 == nullptr)
		return;

	const auto *qState = this->mstate.get();
	if (!m_impl->shouldAssembleBaseMass(*this)) {
		if (state1 == qState && state2 == qState) {
			const VecCoord &x = qState->read(sofa::core::vec_id::read_access::position)->getValue();
			const std::size_t expected = expectedEntryCount(d_nRods.getValue(), d_nSections.getValue());
			if (x.size() == expected) {
				const auto &mass = m_impl->assembleMassCached(x);
				for (Eigen::Index row = 0; row < mass.rows(); ++row)
					for (Eigen::Index col = 0; col < mass.cols(); ++col)
						if (mass(row, col) != 0.0)
							matrices->add(static_cast<sofa::SignedIndex>(row),
											 static_cast<sofa::SignedIndex>(col), mass(row, col));
			}
		}
		return;
	}

	const VecCoord &x = qState->read(sofa::core::vec_id::read_access::position)->getValue();
	const std::size_t expected = expectedEntryCount(d_nRods.getValue(), d_nSections.getValue());
	if (x.size() != expected)
		return;

	const std::vector<Transform> bases = m_impl->currentRodBases(*this, true);
	const auto &blocks = m_impl->assembleCoupledMassBlocksCached(x, bases);
	const auto addBlock = [matrices](const Eigen::Index row0,
									const Eigen::Index col0,
									const auto &block) {
		for (Eigen::Index row = 0; row < block.rows(); ++row)
			for (Eigen::Index col = 0; col < block.cols(); ++col) {
				const double value = block(row, col);
				if (value != 0.0)
					matrices->add(static_cast<sofa::SignedIndex>(row0 + row),
									 static_cast<sofa::SignedIndex>(col0 + col), value);
		}
	};

	if (state1 == qState && state2 == qState) {
		addBlock(0, 0, m_impl->denseMassFromBlocks(blocks.q));
		return;
	}

	if (l_baseFrameStates.size() == 1) {
		const auto *baseState = l_baseFrameStates[0];
		if (baseState == nullptr || (state1 != baseState && state2 != baseState))
			return;
		if (state1 == qState && state2 == baseState) {
			addBlock(0, 0, blocks.qBase);
			return;
		}
		if (state1 == baseState && state2 == qState) {
			addBlock(0, 0, blocks.qBase.transpose());
			return;
		}
		if (state1 == baseState && state2 == baseState) {
			addBlock(0, 0, blocks.baseBase);
			return;
		}
		return;
	}

	const auto baseIndex = [this](const sofa::core::behavior::BaseMechanicalState *state) {
		for (unsigned int rod = 0; rod < d_nRods.getValue() && rod < l_baseFrameStates.size(); ++rod)
			if (l_baseFrameStates[rod] == state)
				return static_cast<int>(rod);
		return -1;
	};
	const int rod1 = baseIndex(state1);
	const int rod2 = baseIndex(state2);
	if (state1 == qState && rod2 >= 0) {
		addBlock(0, 0, blocks.qBase.middleCols(6 * rod2, 6));
		return;
	}
	if (rod1 >= 0 && state2 == qState) {
		addBlock(0, 0, blocks.qBase.middleCols(6 * rod1, 6).transpose());
		return;
	}
	if (rod1 >= 0 && rod2 >= 0)
		addBlock(0, 0, blocks.baseBase.block(6 * rod1, 6 * rod2, 6, 6));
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
	sofa::helper::ScopedAdvancedTimer timer("CosseratMass::addMDx");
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
	if (!d_enableConvectiveInertia.getValue())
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
	const Eigen::VectorXd convective = m_impl->assembleConvectiveInertia(x, d_v.getValue());
	force -= convective;
	if (d_enableConsistentGravity.getValue()) {
		const auto &g = this->getContext()->getGravity();
		const Eigen::VectorXd gravity = m_impl->assembleConsistentGravity(x, Vec3d(g[0], g[1], g[2]));
		force += gravity;
		if (d_enableDiagnostics.getValue())
			writeVectorData(d_lastGravityForce, gravity);
	} else if (d_enableDiagnostics.getValue()) {
		writeVectorData(d_lastGravityForce,
						Eigen::VectorXd::Zero(static_cast<Eigen::Index>(6 * x.size())));
	}
	if (d_enableDiagnostics.getValue())
		writeVectorData(d_lastConvectiveInertia, convective);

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
	sofa::helper::ScopedAdvancedTimer timer("CosseratMass::addMToMatrix");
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
	if (!d_enableConsistentGravity.getValue())
		return 0.0;
	const auto &g = this->getContext()->getGravity();
	return static_cast<SReal>(m_impl->consistentGravityPotential(
			d_x.getValue(), Vec3d(g[0], g[1], g[2])));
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
					.add<sofa::component::mass::CosseratMass<sofa::defaulttype::Vec6Types>>(true));
}

} // namespace Cosserat
