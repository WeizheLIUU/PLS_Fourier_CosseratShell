/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Cosserat/config.h>

#include <sofa/core/Mapping.h>
#include <sofa/defaulttype/RigidTypes.h>
#include <sofa/defaulttype/VecTypes.h>

namespace Cosserat::mapping {

/**
 * Maps a scalar vine eversion length l to one rod's Rigid3 frame chain.
 *
 * This mapping is intended to connect pressure work pA dl to actual shell
 * geometry without directly applying a force to frame DOFs.
 */
template<class TIn, class TOut>
class VineEversionFrameMapping : public sofa::core::Mapping<TIn, TOut> {
public:
	SOFA_CLASS(SOFA_TEMPLATE2(VineEversionFrameMapping, TIn, TOut),
			   SOFA_TEMPLATE2(sofa::core::Mapping, TIn, TOut));

	using Inherit = sofa::core::Mapping<TIn, TOut>;
	using InDataVecCoord = sofa::Data<typename TIn::VecCoord>;
	using InDataVecDeriv = sofa::Data<typename TIn::VecDeriv>;
	using InDataMatrixDeriv = sofa::Data<typename TIn::MatrixDeriv>;
	using OutDataVecCoord = sofa::Data<typename TOut::VecCoord>;
	using OutDataVecDeriv = sofa::Data<typename TOut::VecDeriv>;
	using OutDataMatrixDeriv = sofa::Data<typename TOut::MatrixDeriv>;
	using InCoord = typename TIn::Coord;
	using InDeriv = typename TIn::Deriv;
	using OutCoord = typename TOut::Coord;
	using OutDeriv = typename TOut::Deriv;
	using Real = typename TIn::Real;
	using Vec3 = sofa::type::Vec<3, Real>;
	using Quat = sofa::type::Quat<Real>;

	sofa::Data<unsigned int> d_rodIndex;
	sofa::Data<unsigned int> d_nRods;
	sofa::Data<unsigned int> d_nSections;
	sofa::Data<Real> d_length;
	sofa::Data<Real> d_radius;
	sofa::Data<Real> d_innerRadiusScale;
	sofa::Data<Real> d_foldLength;
	sofa::Data<Real> d_foldBulge;
	sofa::Data<Real> d_minOuterLength;
	sofa::Data<Real> d_maxOuterLength;
	sofa::Data<Real> d_jacobianStep;

	void init() override;
	void reinit() override;

	void apply(const sofa::core::MechanicalParams *mparams,
			   OutDataVecCoord &dataOutPos,
			   const InDataVecCoord &dataInPos) override;

	void applyJ(const sofa::core::MechanicalParams *mparams,
				OutDataVecDeriv &dataOutVel,
				const InDataVecDeriv &dataInVel) override;

	void applyJT(const sofa::core::MechanicalParams *mparams,
				 InDataVecDeriv &dataOutForce,
				 const OutDataVecDeriv &dataInForce) override;

	void applyJT(const sofa::core::ConstraintParams *cparams,
				 InDataMatrixDeriv &dataMatOutConst,
				 const OutDataMatrixDeriv &dataMatInConst) override;

protected:
	VineEversionFrameMapping();
	~VineEversionFrameMapping() override = default;

	Real clampedLength(Real value) const;
	OutCoord frameAt(Real materialS, Real outerLength) const;
	Vec3 positionAt(Real materialS, Real outerLength) const;
	Vec3 positionDerivative(Real materialS, Real outerLength) const;
};

#if !defined(SOFA_COSSERAT_CPP_VineEversionFrameMapping)
extern template class SOFA_COSSERAT_API VineEversionFrameMapping<sofa::defaulttype::Vec1Types,
																 sofa::defaulttype::Rigid3Types>;
#endif

} // namespace Cosserat::mapping
