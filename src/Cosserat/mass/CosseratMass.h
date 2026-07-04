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

#include <sofa/core/behavior/Mass.h>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/type/Vec.h>
#include <sofa/type/vector.h>

#include <memory>
#include <string>

namespace sofa::component::mass {

/**
 * Cosserat shell zeta-projected mass on the concatenated PCS strain state q.
 *
 * This ports the standalone multisection zeta mass matrix and matching
 * distributed gravity projection to a SOFA Mass component.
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
	using Vec3 = sofa::type::Vec<3, Real>;

	CosseratMass();
	~CosseratMass() override;

	void init() override;
	void reinit() override;

	using Inherit::addMDx;
	void addMDx(const sofa::core::MechanicalParams *mparams,
				DataVecDeriv &f,
				const DataVecDeriv &dx,
				SReal factor) override;

	using Inherit::accFromF;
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
	void addMToMatrix(sofa::linearalgebra::BaseMatrix *matrix,
					  SReal mFact,
					  unsigned int &offset) override;

	SReal getKineticEnergy(const sofa::core::MechanicalParams *mparams,
						   const DataVecDeriv &v) const override;

	SReal getPotentialEnergy(const sofa::core::MechanicalParams *mparams,
							 const DataVecCoord &x) const override;

	bool isDiagonal() const override;

protected:
	sofa::Data<unsigned int> d_nRods;
	sofa::Data<unsigned int> d_nSections;
	sofa::Data<unsigned int> d_axialStrainOrder;
	sofa::Data<Real> d_length;
	sofa::Data<Real> d_radius;
	sofa::Data<std::string> d_geometryMode;
	sofa::Data<Real> d_width;
	sofa::Data<sofa::type::vector<Real>> d_basePositions;
	sofa::Data<bool> d_closed;
	sofa::Data<Real> d_density;
	sofa::Data<Real> d_shellThickness;
	sofa::Data<Real> d_drillingAlpha;
	sofa::Data<Real> d_massScale;
	sofa::Data<bool> d_lumped;
	sofa::Data<bool> d_useBlockMassAssembly;
	sofa::Data<std::string> d_lumpingMode;
	sofa::Data<Real> d_massFloor;
	sofa::Data<bool> d_useDiagonalStrainMass;
	sofa::Data<Real> d_diagonalAngularMass;
	sofa::Data<Real> d_diagonalLinearMass;
	sofa::Data<bool> d_enableGravity;
	sofa::Data<bool> d_useContextGravity;
	sofa::Data<Vec3> d_gravity;
	sofa::Data<bool> d_useGravityTangent;
	sofa::Data<bool> d_cacheGravityTangentOnForce;
	sofa::Data<bool> d_useConstantGravityForce;
	sofa::Data<bool> d_useUpdatedGravityLinearization;
	sofa::Data<unsigned int> d_updatedGravityLinearizationRefreshSteps;
	sofa::Data<Real> d_updatedGravityLinearizationRefreshThreshold;
	sofa::Data<bool> d_enableConvectiveInertia;
	sofa::Data<bool> d_includeZDot;
	sofa::Data<bool> d_includeAd;
	sofa::Data<bool> d_parallelAssembly;
	sofa::Data<unsigned int> d_parallelAssemblyThreads;
	sofa::Data<unsigned int> d_parallelAssemblyMinGaussPoints;
	sofa::Data<bool> d_enableDiagnostics;
	sofa::Data<unsigned int> d_lastDofCount;
	sofa::Data<sofa::type::vector<Real>> d_lastMassMatrix;
	sofa::Data<sofa::type::vector<Real>> d_lastGravityForce;
	sofa::Data<sofa::type::vector<Real>> d_lastGravityTangent;
	sofa::Data<sofa::type::vector<Real>> d_lastConvectiveInertia;

private:
	class Impl;
	std::unique_ptr<Impl> m_impl;
};

#if !defined(SOFA_COSSERAT_CPP_CosseratMass)
extern template class SOFA_COSSERAT_API CosseratMass<sofa::defaulttype::Vec6Types>;
#endif

} // namespace sofa::component::mass
