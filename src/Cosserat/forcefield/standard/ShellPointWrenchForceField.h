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

#include <sofa/core/behavior/MultiMatrixAccessor.h>
#include <sofa/core/behavior/ForceField.h>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/type/Vec.h>
#include <sofa/type/vector.h>

#include <memory>
#include <string>

namespace sofa::component::forcefield {

/**
 * shell endpoint wrench load projected through the same Taylor1 zeta path
 * used by the standalone shell backend.
 *
 * The mechanical state is the concatenated PCS strain vector q, ordered
 * rod-major then section-major. This force field adds the Python
 * follower-load force and tangent contribution to that q state.
 */
template<typename DataTypes>
class ShellPointWrenchForceField : public sofa::core::behavior::ForceField<DataTypes> {
public:
	SOFA_CLASS(SOFA_TEMPLATE(ShellPointWrenchForceField, DataTypes),
			   SOFA_TEMPLATE(sofa::core::behavior::ForceField, DataTypes));

	using Inherit = sofa::core::behavior::ForceField<DataTypes>;
	using Real = typename DataTypes::Real;
	using VecCoord = typename DataTypes::VecCoord;
	using VecDeriv = typename DataTypes::VecDeriv;
	using DataVecCoord = sofa::Data<VecCoord>;
	using DataVecDeriv = sofa::Data<VecDeriv>;
	using Vec3 = sofa::type::Vec<3, Real>;

	ShellPointWrenchForceField();
	~ShellPointWrenchForceField() override;

	void init() override;
	void reinit() override;

	void addForce(const sofa::core::MechanicalParams *mparams,
				  DataVecDeriv &f,
				  const DataVecCoord &x,
				  const DataVecDeriv &v) override;

	void addDForce(const sofa::core::MechanicalParams *mparams,
				   DataVecDeriv &df,
				   const DataVecDeriv &dx) override;

	void addKToMatrix(const sofa::core::MechanicalParams *mparams,
					  const sofa::core::behavior::MultiMatrixAccessor *matrix) override;

	double getPotentialEnergy(const sofa::core::MechanicalParams *mparams,
							  const DataVecCoord &x) const override;

protected:
	sofa::Data<unsigned int> d_nRods;
	sofa::Data<unsigned int> d_nSections;
	sofa::Data<Real> d_length;
	sofa::Data<sofa::type::vector<Real>> d_rodLengths;
	sofa::Data<Real> d_radius;
	sofa::Data<std::string> d_geometryMode;
	sofa::Data<Real> d_width;
	sofa::Data<sofa::type::vector<Real>> d_basePositions;
	sofa::Data<bool> d_closed;
	sofa::Data<sofa::type::vector<unsigned int>> d_rods;
	sofa::Data<unsigned int> d_section;
	sofa::Data<Real> d_xi;
	sofa::Data<Vec3> d_force;
	sofa::Data<Vec3> d_moment;
	sofa::Data<std::string> d_momentApplication;
	sofa::Data<std::string> d_frame;
	sofa::Data<std::string> d_mode;
	sofa::Data<Real> d_scale;
	sofa::Data<bool> d_wrenchIsTotal;
	sofa::Data<bool> d_useFollowerTangent;
	sofa::Data<bool> d_cacheTangentOnForce;
	sofa::Data<bool> d_enableDiagnostics;
	sofa::Data<unsigned int> d_lastDofCount;
	sofa::Data<sofa::type::vector<Real>> d_lastExternalForce;
	sofa::Data<sofa::type::vector<Real>> d_lastExternalTangent;

private:
	class Impl;
	std::unique_ptr<Impl> m_impl;
};

#if !defined(SOFA_COSSERAT_CPP_ShellPointWrenchForceField)
extern template class SOFA_COSSERAT_API ShellPointWrenchForceField<sofa::defaulttype::Vec6Types>;
#endif

} // namespace sofa::component::forcefield
