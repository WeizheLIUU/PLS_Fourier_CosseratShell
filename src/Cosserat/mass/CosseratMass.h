/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 *                                                                             *
 * This library is free software; you can redistribute it and/or modify it     *
 * under the terms of the GNU Lesser General Public License as published by    *
 * the Free Software Foundation; either version 2.1 of the License, or         *
 * (at your option) any later version.                                         *
 ******************************************************************************/
#pragma once

#include <Cosserat/config.h>

#include <sofa/core/behavior/MechanicalState.h>
#include <sofa/core/behavior/Mass.h>
#include <sofa/core/behavior/MultiMatrixAccessor.h>
#include <sofa/core/objectmodel/Link.h>
#include <sofa/defaulttype/RigidTypes.h>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/type/Vec.h>
#include <sofa/type/vector.h>

#include <memory>
#include <string>

namespace sofa::component::mass {

/**
 * Cosserat shell zeta-projected mass on the concatenated PCS strain state q.
 *
 * This ports the standalone multisection zeta mass matrix to a SOFA Mass component.
 */
template<typename DataTypes>
class CosseratMass : public sofa::core::behavior::Mass<DataTypes> {
public:
	SOFA_CLASS(SOFA_TEMPLATE(CosseratMass, DataTypes),
			   SOFA_TEMPLATE(sofa::core::behavior::Mass, DataTypes));

	using Inherit = sofa::core::behavior::Mass<DataTypes>;
	using Real = typename DataTypes::Real;
	using VecCoord = typename DataTypes::VecCoord;
	using VecDeriv = typename DataTypes::VecDeriv;
	using DataVecCoord = sofa::Data<VecCoord>;
	using DataVecDeriv = sofa::Data<VecDeriv>;
	using BaseFrameState = sofa::core::behavior::MechanicalState<sofa::defaulttype::Rigid3Types>;

	CosseratMass();
	~CosseratMass() override;

	void init() override;
	void reinit() override;

	void addForce(const sofa::core::MechanicalParams *mparams,
				  sofa::core::MultiVecDerivId fId) override;

	using Inherit::addMDx;
	void addMDx(const sofa::core::MechanicalParams *mparams,
				sofa::core::MultiVecDerivId fId,
				SReal factor) override;

	void addMDx(const sofa::core::MechanicalParams *mparams,
				DataVecDeriv &f,
				const DataVecDeriv &dx,
				SReal factor) override;

	using Inherit::accFromF;
	void accFromF(const sofa::core::MechanicalParams *mparams,
				  sofa::core::MultiVecDerivId aId) override;

	void accFromF(const sofa::core::MechanicalParams *mparams,
				  DataVecDeriv &a,
				  const DataVecDeriv &f) override;

	void addForce(const sofa::core::MechanicalParams *mparams,
				  DataVecDeriv &f,
				  const DataVecCoord &x,
				  const DataVecDeriv &v) override;

	void addDForce(const sofa::core::MechanicalParams *mparams,
				   DataVecDeriv &df,
				   const DataVecDeriv &dx) override;

	using Inherit::addMToMatrix;
	// Pair assembly is only required when this component owns q-base and
	// base-base continuum blocks.  Advertising it for the usual q-only shell
	// makes SOFA project an otherwise identical dense matrix through every
	// mapping layer.
	bool supportsPairMassAssembly() const override
	{
		return d_useBaseFrameStatesInAssembly.getValue()
			&& d_baseFrameStatesAreIndependent.getValue()
			&& d_assembleBaseFrameMass.getValue();
	}
	void buildMassMatrixForStates(
		sofa::core::behavior::MassMatrixAccumulator *matrices,
		sofa::core::behavior::BaseMechanicalState *state1,
		sofa::core::behavior::BaseMechanicalState *state2) override;
	void addMToMatrix(const sofa::core::MechanicalParams *mparams,
					  const sofa::core::behavior::MultiMatrixAccessor *matrix) override;

	void addMToMatrix(sofa::linearalgebra::BaseMatrix *matrix,
					  SReal mFact,
					  unsigned int &offset) override;

	void addMBKdx(const sofa::core::MechanicalParams *mparams,
				  sofa::core::MultiVecDerivId dfId) override;

	SReal getKineticEnergy(const sofa::core::MechanicalParams *mparams,
						   const DataVecDeriv &v) const override;

	SReal getPotentialEnergy(const sofa::core::MechanicalParams *mparams,
							 const DataVecCoord &x) const override;

	bool isDiagonal() const override;

protected:
	sofa::Data<unsigned int> d_nRods;
	sofa::Data<unsigned int> d_nSections;
	sofa::Data<Real> d_length;
	sofa::Data<sofa::type::vector<Real>> d_rodLengths;
	sofa::Data<Real> d_radius;
	sofa::Data<std::string> d_geometryMode;
	sofa::Data<Real> d_width;
	sofa::Data<sofa::type::vector<Real>> d_basePositions;
	sofa::Data<sofa::type::vector<Real>> d_baseRotations;
	sofa::Data<bool> d_closed;
	sofa::Data<Real> d_density;
	sofa::Data<Real> d_shellThickness;
	sofa::Data<Real> d_drillingAlpha;
	sofa::Data<Real> d_massScale;
	sofa::Data<bool> d_enableConsistentGravity;
	sofa::Data<bool> d_enableConvectiveInertia;
	sofa::Data<bool> d_includeZDot;
	sofa::Data<bool> d_includeAd;
	sofa::Data<bool> d_parallelAssembly;
	sofa::Data<unsigned int> d_parallelAssemblyThreads;
	sofa::Data<unsigned int> d_parallelAssemblyMinGaussPoints;
	sofa::Data<bool> d_useBaseFrameStatesInAssembly;
	sofa::Data<bool> d_baseFrameStatesAreIndependent;
	sofa::Data<bool> d_assembleBaseFrameMass;
	sofa::MultiLink<CosseratMass<DataTypes>, BaseFrameState,
					sofa::BaseLink::FLAG_STOREPATH | sofa::BaseLink::FLAG_STRONGLINK>
			l_baseFrameStates;
	sofa::Data<bool> d_enableDiagnostics;
	sofa::Data<unsigned int> d_lastDofCount;
	sofa::Data<sofa::type::vector<Real>> d_lastMassMatrix;
	sofa::Data<sofa::type::vector<Real>> d_lastConvectiveInertia;
	sofa::Data<sofa::type::vector<Real>> d_lastGravityForce;

private:
	class Impl;
	std::unique_ptr<Impl> m_impl;
};

#if !defined(SOFA_COSSERAT_CPP_CosseratMass)
extern template class SOFA_COSSERAT_API CosseratMass<sofa::defaulttype::Vec6Types>;
#endif

} // namespace sofa::component::mass
