/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <Eigen/Dense>

#include <algorithm>
#include <array>

namespace Cosserat::utils {

using Vec6d = Eigen::Matrix<double, 6, 1>;
using Mat6d = Eigen::Matrix<double, 6, 6>;

inline double axialBasis(const unsigned int coefficient, const double t)
{
	if (coefficient == 0)
		return 1.0;
	if (coefficient == 1)
		return t;
	if (coefficient == 2)
		return 0.5 * (3.0 * t * t - 1.0);
	return 0.0;
}

inline std::array<double, 3> axialBasisValues(const double t)
{
	return {axialBasis(0, t), axialBasis(1, t), axialBasis(2, t)};
}

inline double localT(const double u, const double sectionLength)
{
	const double L = std::max(1.0e-12, sectionLength);
	return 2.0 * u / L - 1.0;
}

inline Vec6d interpolateStrain(const std::array<Vec6d, 3> &coefficients,
							   const unsigned int order,
							   const double u,
							   const double sectionLength)
{
	const auto basis = axialBasisValues(localT(u, sectionLength));
	Vec6d xi = Vec6d::Zero();
	const unsigned int count = std::min(2u, order) + 1u;
	for (unsigned int k = 0; k < count; ++k)
		xi.noalias() += basis[k] * coefficients[k];
	return xi;
}

inline double basisIntegral(const unsigned int coefficient,
							const double s,
							const double sectionLength)
{
	const double L = std::max(1.0e-12, sectionLength);
	const double z = s / L;
	if (coefficient == 0)
		return s;
	if (coefficient == 1)
		return L * (z * z - z);
	if (coefficient == 2)
		return L * (2.0 * z * z * z - 3.0 * z * z + z);
	return 0.0;
}

inline double basisPairIntegral(const unsigned int k,
								const unsigned int l,
								const double s,
								const double sectionLength)
{
	const double L = std::max(1.0e-12, sectionLength);
	const double z = s / L;
	const double z2 = z * z;
	const double z3 = z2 * z;
	const double z4 = z3 * z;
	const double z5 = z4 * z;
	const double z6 = z5 * z;

	// C_kl(s) = int_0^s b_k(u) int_u^s b_l(v) dv du.
	if (k == 0 && l == 0)
		return L * L * (0.5 * z2);
	if (k == 0 && l == 1)
		return L * L * ((2.0 / 3.0) * z3 - 0.5 * z2);
	if (k == 1 && l == 0)
		return L * L * ((1.0 / 3.0) * z3 - 0.5 * z2);
	if (k == 1 && l == 1)
		return L * L * (0.5 * z4 - z3 + 0.5 * z2);
	if (k == 0 && l == 2)
		return L * L * (1.5 * z4 - 2.0 * z3 + 0.5 * z2);
	if (k == 2 && l == 0)
		return L * L * (0.5 * z4 - z3 + 0.5 * z2);
	if (k == 1 && l == 2)
		return L * L * ((6.0 / 5.0) * z5 - 3.0 * z4 + (7.0 / 3.0) * z3 - 0.5 * z2);
	if (k == 2 && l == 1)
		return L * L * (0.8 * z5 - 2.0 * z4 + (5.0 / 3.0) * z3 - 0.5 * z2);
	if (k == 2 && l == 2)
		return L * L * (2.0 * z6 - 6.0 * z5 + 6.5 * z4 - 3.0 * z3 + 0.5 * z2);
	return 0.0;
}

inline Vec6d integratedStrain(const std::array<Vec6d, 3> &coefficients,
							  const unsigned int order,
							  const double s,
							  const double sectionLength)
{
	Vec6d out = Vec6d::Zero();
	const unsigned int count = std::min(2u, order) + 1u;
	for (unsigned int k = 0; k < count; ++k)
		out.noalias() += basisIntegral(k, s, sectionLength) * coefficients[k];
	return out;
}

inline Mat6d adSE3(const Vec6d &xi)
{
	const auto hat3 = [](const Eigen::Vector3d &v) {
		Eigen::Matrix3d m;
		m << 0.0, -v.z(), v.y(),
			 v.z(), 0.0, -v.x(),
			 -v.y(), v.x(), 0.0;
		return m;
	};
	const Eigen::Vector3d w = xi.template segment<3>(0);
	const Eigen::Vector3d v = xi.template segment<3>(3);
	Mat6d A = Mat6d::Zero();
	A.template block<3, 3>(0, 0) = hat3(w);
	A.template block<3, 3>(3, 0) = hat3(v);
	A.template block<3, 3>(3, 3) = hat3(w);
	return A;
}

struct HighOrderTaylorStep {
	Mat6d M = Mat6d::Identity();
	std::array<Mat6d, 3> N{Mat6d::Zero(), Mat6d::Zero(), Mat6d::Zero()};
	Vec6d xi = Vec6d::Zero();
	Vec6d integratedXi = Vec6d::Zero();
};

inline HighOrderTaylorStep highOrderTaylorStep(const std::array<Vec6d, 3> &coefficients,
											   const unsigned int order,
											   const double s,
											   const double sectionLength)
{
	HighOrderTaylorStep step;
	const unsigned int count = std::min(2u, order) + 1u;
	step.xi = interpolateStrain(coefficients, order, s, sectionLength);
	step.integratedXi = integratedStrain(coefficients, order, s, sectionLength);
	step.M = Mat6d::Identity() - adSE3(step.integratedXi);
	for (unsigned int k = 0; k < count; ++k) {
		Vec6d transport = Vec6d::Zero();
		for (unsigned int l = 0; l < count; ++l)
			transport.noalias() += basisPairIntegral(k, l, s, sectionLength) * coefficients[l];
		step.N[k] = basisIntegral(k, s, sectionLength) * Mat6d::Identity() - adSE3(transport);
	}
	return step;
}

} // namespace Cosserat::utils
