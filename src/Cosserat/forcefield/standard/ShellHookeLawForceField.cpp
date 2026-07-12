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
#include <Cosserat/utils/ShellConstitutive.h>
#include <Cosserat/utils/ShellKinematics.h>
#include <Cosserat/utils/ShellSO3Differential.h>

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
using Cosserat::shell::addDenseBlock;
using Cosserat::shell::addMatrixToTensorColumn;
using Cosserat::shell::addSectionDxiNT;
using Cosserat::shell::coordToVec6;
using Cosserat::shell::findSection;
using Cosserat::shell::hat3;
using Cosserat::shell::inverseTransform;
using Cosserat::shell::matmulLast6;
using Cosserat::shell::makeShellMaterialMatrix;
using Cosserat::shell::multiply;
using Cosserat::shell::rightJacobianSE3;
using Cosserat::shell::rodStateAtSectionS;
using Cosserat::shell::se3Exp;
using Cosserat::shell::sectionLocalIndices;
using Cosserat::shell::so3Exp;
using Cosserat::shell::so3Log;
using Cosserat::shell::SO3RightJacobianDerivativeCache;
using Cosserat::shell::makeSO3RightJacobianDerivativeCache;
using Cosserat::shell::so3RightJacobian;
using Cosserat::shell::so3RightJacobianInv;
using Cosserat::shell::dRightJacobianSO3Cached;
using Cosserat::shell::dRightJacobianInvSO3Cached;
using Cosserat::shell::isExactlyZero;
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
#include <Cosserat/forcefield/standard/ShellHookeLawForceFieldStorage.inl>
#include <Cosserat/forcefield/standard/ShellHookeLawForceFieldAssembly.inl>
#include <Cosserat/forcefield/standard/ShellHookeLawForceFieldKinematics.inl>
#include <Cosserat/forcefield/standard/ShellHookeLawForceFieldTangent.inl>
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
	, d_constitutiveModel(initData(&d_constitutiveModel, std::string("legacy"), "constitutiveModel",
									 "Constitutive matrix: 'legacy' or Python-compatible 'six_parameter'."))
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
