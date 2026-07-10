/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Cosserat/mapping/VineEversionFrameMapping.h>

#include <sofa/core/MechanicalParams.h>
#include <sofa/helper/logging/Message.h>

#include <algorithm>
#include <cmath>

namespace Cosserat::mapping {

namespace vine_detail {
template<typename Real>
Real pi()
{
	return static_cast<Real>(3.141592653589793238462643383279502884);
}

template<typename Real>
sofa::type::Vec<3, Real> normalized(const sofa::type::Vec<3, Real> &v)
{
	const Real n = v.norm();
	if (n <= static_cast<Real>(1e-14))
		return sofa::type::Vec<3, Real>(1, 0, 0);
	return v / n;
}
} // namespace vine_detail

template<class TIn, class TOut>
VineEversionFrameMapping<TIn, TOut>::VineEversionFrameMapping()
	: Inherit()
	, d_rodIndex(initData(&d_rodIndex, 0u, "rodIndex", "Rod index around the vine shell."))
	, d_nRods(initData(&d_nRods, 6u, "nRods", "Number of rods around the shell."))
	, d_nSections(initData(&d_nSections, 16u, "nSections", "Number of material sections in this rod."))
	, d_length(initData(&d_length, Real(1.0), "length", "Total allocated material length."))
	, d_radius(initData(&d_radius, Real(0.035), "radius", "Outer tube radius."))
	, d_innerRadiusScale(initData(&d_innerRadiusScale, Real(0.56), "innerRadiusScale", "Stored inner radius divided by outer radius."))
	, d_foldLength(initData(&d_foldLength, Real(0.16), "foldLength", "Eversion fold material length."))
	, d_foldBulge(initData(&d_foldBulge, Real(0.055), "foldBulge", "Forward bulge of the eversion fold."))
	, d_minOuterLength(initData(&d_minOuterLength, Real(0.0), "minOuterLength", "Minimum active outer length."))
	, d_maxOuterLength(initData(&d_maxOuterLength, Real(1.0), "maxOuterLength", "Maximum active outer length."))
	, d_jacobianStep(initData(&d_jacobianStep, Real(1.0e-5), "jacobianStep", "Finite difference step for dr/dl."))
{
}

template<class TIn, class TOut>
void VineEversionFrameMapping<TIn, TOut>::init()
{
	Inherit::init();
	reinit();
}

template<class TIn, class TOut>
void VineEversionFrameMapping<TIn, TOut>::reinit()
{
	if (d_nRods.getValue() == 0) {
		msg_warning("VineEversionFrameMapping") << "nRods must be >= 1; using 1.";
		d_nRods.setValue(1);
	}
	if (d_nSections.getValue() == 0) {
		msg_warning("VineEversionFrameMapping") << "nSections must be >= 1; using 1.";
		d_nSections.setValue(1);
	}
}

template<class TIn, class TOut>
typename VineEversionFrameMapping<TIn, TOut>::Real
VineEversionFrameMapping<TIn, TOut>::clampedLength(const Real value) const
{
	return std::max(d_minOuterLength.getValue(), std::min(value, d_maxOuterLength.getValue()));
}

template<class TIn, class TOut>
typename VineEversionFrameMapping<TIn, TOut>::Vec3
VineEversionFrameMapping<TIn, TOut>::positionAt(const Real materialS, const Real outerLength) const
{
	const unsigned int nRods = std::max(1u, d_nRods.getValue());
	const Real phi = static_cast<Real>(2) * vine_detail::pi<Real>() * static_cast<Real>(d_rodIndex.getValue() % nRods)
			/ static_cast<Real>(nRods);
	const Real radius = d_radius.getValue();
	const Real innerRadius = d_innerRadiusScale.getValue() * radius;
	const Real foldLength = std::max(Real(1.0e-12), d_foldLength.getValue());
	const Real foldEnd = outerLength + foldLength;
	const Real radialDrop = radius - innerRadius;
	const Vec3 er(0, std::cos(phi), std::sin(phi));

	Real x = outerLength;
	Real rho = innerRadius;
	if (materialS <= outerLength) {
		x = materialS;
		rho = radius;
	}
	else if (materialS <= foldEnd) {
		const Real u = (materialS - outerLength) / foldLength;
		const Real theta = vine_detail::pi<Real>() * u;
		x = outerLength + d_foldBulge.getValue() * std::sin(theta);
		rho = radius - static_cast<Real>(0.5) * radialDrop * (static_cast<Real>(1) - std::cos(theta));
	}
	else {
		const Real u = materialS - foldEnd;
		x = outerLength - u;
		rho = innerRadius;
	}
	return Vec3(x, rho * er[1], rho * er[2]);
}

template<class TIn, class TOut>
typename VineEversionFrameMapping<TIn, TOut>::Vec3
VineEversionFrameMapping<TIn, TOut>::positionDerivative(const Real materialS, const Real outerLength) const
{
	const Real h0 = std::max(Real(1.0e-8), d_jacobianStep.getValue());
	const Real lo = d_minOuterLength.getValue();
	const Real hi = d_maxOuterLength.getValue();
	const Real lp = std::min(hi, outerLength + h0);
	const Real lm = std::max(lo, outerLength - h0);
	if (lp <= lm)
		return Vec3(0, 0, 0);
	return (positionAt(materialS, lp) - positionAt(materialS, lm)) / (lp - lm);
}

template<class TIn, class TOut>
typename VineEversionFrameMapping<TIn, TOut>::OutCoord
VineEversionFrameMapping<TIn, TOut>::frameAt(const Real materialS, const Real outerLength) const
{
	const Vec3 p = positionAt(materialS, outerLength);
	const Vec3 dpds = positionAt(materialS + Real(1.0e-6), outerLength)
			- positionAt(materialS - Real(1.0e-6), outerLength);
	const Vec3 e1 = vine_detail::normalized(dpds);
	Vec3 up(0, 0, 1);
	if (std::abs(e1 * up) > Real(0.95))
		up = Vec3(0, 1, 0);
	Vec3 e2 = up.cross(e1);
	e2 = vine_detail::normalized(e2);
	Vec3 e3 = e1.cross(e2);
	e3 = vine_detail::normalized(e3);
	Quat q = Quat::createQuaterFromFrame(e1, e2, e3);
	q.normalize();
	return OutCoord(p, q);
}

template<class TIn, class TOut>
void VineEversionFrameMapping<TIn, TOut>::apply(
	const sofa::core::MechanicalParams * /*mparams*/,
	OutDataVecCoord &dataOutPos,
	const InDataVecCoord &dataInPos)
{
	const auto &in = dataInPos.getValue();
	if (in.empty())
		return;
	const Real outerLength = clampedLength(in[0][0]);
	const unsigned int nSections = std::max(1u, d_nSections.getValue());
	const Real totalLength = std::max(Real(1.0e-12), d_length.getValue());

	this->getToModel()->resize(nSections + 1);
	auto &out = *dataOutPos.beginEdit();
	out.resize(nSections + 1);
	for (unsigned int i = 0; i <= nSections; ++i) {
		const Real s = totalLength * static_cast<Real>(i) / static_cast<Real>(nSections);
		out[i] = frameAt(s, outerLength);
	}
	dataOutPos.endEdit();
}

template<class TIn, class TOut>
void VineEversionFrameMapping<TIn, TOut>::applyJ(
	const sofa::core::MechanicalParams * /*mparams*/,
	OutDataVecDeriv &dataOutVel,
	const InDataVecDeriv &dataInVel)
{
	const auto &vin = dataInVel.getValue();
	const auto *from = this->getFromModel();
	if (vin.empty() || from == nullptr)
		return;
	const auto &xin = from->read(sofa::core::vec_id::read_access::position)->getValue();
	if (xin.empty())
		return;
	const Real outerLength = clampedLength(xin[0][0]);
	const Real ldot = vin[0][0];
	const unsigned int nSections = std::max(1u, d_nSections.getValue());
	const Real totalLength = std::max(Real(1.0e-12), d_length.getValue());

	auto &out = *dataOutVel.beginEdit();
	out.resize(nSections + 1);
	for (unsigned int i = 0; i <= nSections; ++i) {
		const Real s = totalLength * static_cast<Real>(i) / static_cast<Real>(nSections);
		const Vec3 v = positionDerivative(s, outerLength) * ldot;
		out[i] = OutDeriv(v, Vec3(0, 0, 0));
	}
	dataOutVel.endEdit();
}

template<class TIn, class TOut>
void VineEversionFrameMapping<TIn, TOut>::applyJT(
	const sofa::core::MechanicalParams * /*mparams*/,
	InDataVecDeriv &dataOutForce,
	const OutDataVecDeriv &dataInForce)
{
	SOFA_UNUSED(dataOutForce);
	SOFA_UNUSED(dataInForce);
}

template<class TIn, class TOut>
void VineEversionFrameMapping<TIn, TOut>::applyJT(
	const sofa::core::ConstraintParams * /*cparams*/,
	InDataMatrixDeriv & /*dataMatOutConst*/,
	const OutDataMatrixDeriv & /*dataMatInConst*/)
{
}

} // namespace Cosserat::mapping
