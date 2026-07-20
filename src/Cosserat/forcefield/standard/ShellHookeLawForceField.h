/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 *                                                                             *
 * This library is free software; you can redistribute it and/or modify it     *
 * under the terms of the GNU Lesser General Public License as published by    *
 * the Free Software Foundation; either version 2.1 of the License, or (at     *
 * your option) any later version.                                             *
 ******************************************************************************/
#pragma once

#include <Cosserat/config.h>

#include <sofa/core/behavior/MultiMatrixAccessor.h>
#include <sofa/core/behavior/MechanicalState.h>
#include <sofa/core/behavior/ForceField.h>
#include <sofa/core/objectmodel/Link.h>
#include <sofa/defaulttype/RigidTypes.h>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/type/vector.h>

#include <memory>
#include <string>

namespace sofa::component::forcefield {

/**
 * shell cylindrical shell internal model.
 *
 * The mechanical state is the concatenated PCS strain vector q:
 * one Vec6d per rod section, ordered rod-major then section-major. This mirrors
 * standalone shell backend and is intended to sit behind the
 * Frames2StrainCosseratMapping rod formulation.
 */
template<typename DataTypes>
class ShellHookeLawForceField : public sofa::core::behavior::ForceField<DataTypes> {
public:
	SOFA_CLASS(SOFA_TEMPLATE(ShellHookeLawForceField, DataTypes),
			   SOFA_TEMPLATE(sofa::core::behavior::ForceField, DataTypes));

	using Inherit = sofa::core::behavior::ForceField<DataTypes>;
	using Real = typename DataTypes::Real;
	using VecCoord = typename DataTypes::VecCoord;
	using VecDeriv = typename DataTypes::VecDeriv;
	using Coord = typename DataTypes::Coord;
	using Deriv = typename DataTypes::Deriv;
	using DataVecCoord = sofa::Data<VecCoord>;
	using DataVecDeriv = sofa::Data<VecDeriv>;
	using DrawFrameState = sofa::core::behavior::MechanicalState<sofa::defaulttype::Rigid3Types>;
	using BaseFrameState = sofa::core::behavior::MechanicalState<sofa::defaulttype::Rigid3Types>;

	ShellHookeLawForceField();
	~ShellHookeLawForceField() override;

	void init() override;
	void reinit() override;

	void addForce(const sofa::core::MechanicalParams *mparams,
				  sofa::core::MultiVecDerivId fId) override;

	void addForce(const sofa::core::MechanicalParams *mparams,
				  DataVecDeriv &f,
				  const DataVecCoord &x,
				  const DataVecDeriv &v) override;

	void addDForce(const sofa::core::MechanicalParams *mparams,
				   sofa::core::MultiVecDerivId dfId) override;

	void addDForce(const sofa::core::MechanicalParams *mparams,
				   DataVecDeriv &df,
				   const DataVecDeriv &dx) override;

	void addKToMatrix(const sofa::core::MechanicalParams *mparams,
					  const sofa::core::behavior::MultiMatrixAccessor *matrix) override;

	double getPotentialEnergy(const sofa::core::MechanicalParams *mparams,
							  const DataVecCoord &x) const override;

	void draw(const sofa::core::visual::VisualParams *vparams) override;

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
	sofa::Data<Real> d_youngModulus;
	sofa::Data<Real> d_poissonRatio;
	sofa::Data<Real> d_shellThickness;
	sofa::Data<Real> d_shearCorrection;
	sofa::Data<Real> d_drillingCorrection;
	sofa::Data<Real> d_axialKinematicScale;
	sofa::Data<Real> d_transverseKinematicScale;
	sofa::Data<std::string> d_constitutiveModel;
	sofa::Data<bool> d_cacheTangentOnForce;
	sofa::Data<bool> d_parallelAssembly;
	sofa::Data<unsigned int> d_parallelAssemblyThreads;
	sofa::Data<unsigned int> d_parallelAssemblyMinGaussPoints;
	sofa::Data<bool> d_drawStrainEnergy;
	sofa::Data<std::string> d_drawColorQuantity;
	sofa::Data<bool> d_drawAutoRange;
	sofa::Data<Real> d_drawEnergyMin;
	sofa::Data<Real> d_drawEnergyMax;
	sofa::Data<Real> d_drawOverlayAlpha;
	sofa::Data<unsigned int> d_drawSamplesPerSection;
	sofa::Data<unsigned int> d_drawSamplesPerStrip;
	sofa::Data<bool> d_useBaseFrameStatesInAssembly;
	sofa::Data<bool> d_baseFrameStatesAreIndependent;
	sofa::Data<bool> d_assembleBaseFrameForces;
	sofa::Data<bool> d_assembleBaseFrameTangent;
	sofa::Data<Real> d_tipClampStiffness;
	sofa::Data<Real> d_tipClampAngularStiffness;
	sofa::SingleLink<ShellHookeLawForceField<DataTypes>, DrawFrameState,
					 sofa::BaseLink::FLAG_STOREPATH | sofa::BaseLink::FLAG_STRONGLINK>
		l_drawFrameState;
	sofa::MultiLink<ShellHookeLawForceField<DataTypes>, BaseFrameState,
					sofa::BaseLink::FLAG_STOREPATH | sofa::BaseLink::FLAG_STRONGLINK>
		l_baseFrameStates;
	sofa::Data<bool> d_enableDiagnostics;
	sofa::Data<unsigned int> d_lastDofCount;
	sofa::Data<Real> d_lastEnergy;
	sofa::Data<sofa::type::vector<Real>> d_visualStrainEnergyDensity;
	sofa::Data<sofa::type::vector<Real>> d_visualStrainNorm;
	sofa::Data<sofa::type::vector<Real>> d_lastInternalResidual;
	sofa::Data<sofa::type::vector<Real>> d_lastTangentMatrix;

private:
	class Impl;
	std::unique_ptr<Impl> m_impl;
};

#if !defined(SOFA_COSSERAT_CPP_ShellHookeLawForceField)
extern template class SOFA_COSSERAT_API ShellHookeLawForceField<sofa::defaulttype::Vec6Types>;
#endif

} // namespace sofa::component::forcefield
